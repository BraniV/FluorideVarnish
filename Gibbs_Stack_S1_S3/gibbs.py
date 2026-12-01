"""Gibbs-slice sampler for the hierarchical log-ratio 
"""
import numpy as np
from scipy.special import expit, logit

TAY = dict(np.load(__file__.replace("gibbs.py", "taylor_post.npz")))
C0, C1 = TAY["c0"].mean(), TAY["c1"].mean()
SW, SE_ = TAY["sw"].mean(), TAY["se"].mean()
ELL = 1.5
NU = 4.0
PRIOR_SD = {"t": 0.25, "B": 0.5, "D": 0.5, "E": 0.5}


#data prep
def prepare(df, covs, gp=False):
    """Turn a data frame (fv_data.load()) into arrays for the sampler."""
    d = df.reset_index(drop=True)
    K = len(d)
    arm = (d.kind == "arm").values
    X = np.column_stack([np.ones(K)] + [d[c].values.astype(float) for c in covs])
    psd = np.array([1.0] + [PRIOR_SD[c] for c in covs])
    dat = dict(K=K, arm=arm, X=X, prior_sd=psd, t=d.t.values.astype(float), gp=gp,
               names=list(d.study), covs=list(covs))
    a = np.where(arm)[0]
    dat["ia"] = a
    dat["ip"] = np.where(~arm)[0]
    mT, mC = d.mT.values[a].astype(float), d.mC.values[a].astype(float)
    nT, nC = d.nT.values[a].astype(float), d.nC.values[a].astype(float)
    sT2, sC2 = d.sT.values[a].astype(float) ** 2, d.sC.values[a].astype(float) ** 2
    dat.update(y=np.log(mT / mC), mT=mT, mC=mC, nT=nT, nC=nC, sT2=sT2, sC2=sC2,
               h2=d.h2.values[a].astype(float), m=d.m.values[a].astype(float))
    dat["miss"] = np.where(np.isnan(sT2))[0]            # positions within arm trials
    icc = d.icc.values[a]
    dat["clus"] = np.array([j for j in range(len(a)) if isinstance(icc[j], str)], dtype=int)
    dat["icc_mu"] = np.array([logit(0.20) if icc[j] == "wang" else logit(0.05) for j in dat["clus"]])
    dat["icc_sd"] = np.array([0.8 if icc[j] == "wang" else 1.2 for j in dat["clus"]])
    dat["z"] = d.pf.values[dat["ip"]].astype(float)
    dat["s"] = d.pf_se.values[dat["ip"]].astype(float)
    if gp:
        T = dat["t"][:, None] - dat["t"][None, :]
        dat["Kt"] = np.exp(-T ** 2 / (2 * ELL ** 2)) + 1e-6 * np.eye(K)
    return dat


def arm_variance(dat, sT2, sC2, rho, idx=slice(None)):
    """Sampling variance of each arm-level log ratio, given (completed) SDs and ICCs.
    With idx, sT2/sC2/rho refer to the subset dat[...][idx] only."""
    m, nT, nC, mT, mC, h2 = (dat[k][idx] for k in ("m", "nT", "nC", "mT", "mC", "h2"))
    DE = 1.0 + (m - 1.0) * rho
    V = DE * (sT2 / (nT * mT ** 2) + sC2 / (nC * mC ** 2))
    return V + h2 / 12.0 * (1 / mT ** 2 + 1 / mC ** 2)


#slice sampler
def slice_vec(x0, logf, w=1.0, m=30, rng=None):
    """Univariate slice sampling (stepping out, shrinkage) applied to a vector of
    conditionally independent coordinates; logf(x) returns a vector of log densities."""
    n = x0.size
    f0 = logf(x0)
    logy = f0 - rng.exponential(size=n)
    L = x0 - w * rng.uniform(size=n)
    R = L + w
    for _ in range(m):
        go = logf(L) > logy
        if not go.any():
            break
        L = np.where(go, L - w, L)
    for _ in range(m):
        go = logf(R) > logy
        if not go.any():
            break
        R = np.where(go, R + w, R)
    x1 = x0.copy()
    todo = np.ones(n, bool)
    for _ in range(200):
        prop = L + (R - L) * rng.uniform(size=n)
        fp = logf(prop)
        acc = todo & (fp > logy)
        x1 = np.where(acc, prop, x1)
        todo &= ~acc
        if not todo.any():
            break
        lo = todo & (prop < x0)
        hi = todo & (prop >= x0)
        L = np.where(lo, prop, L)
        R = np.where(hi, prop, R)
    return x1


def norm_logpdf(x, m, v):
    return -0.5 * (np.log(2 * np.pi * v) + (x - m) ** 2 / v)


#one chain
def run_chain(dat, re="normal", n_iter=8000, burn=2000, seed=0, init=None):
    rng = np.random.default_rng(seed)
    K, X, ia, ip = dat["K"], dat["X"], dat["ia"], dat["ip"]
    p = X.shape[1]
    P = np.diag(1 / dat["prior_sd"] ** 2)
    miss, clus = dat["miss"], dat["clus"]
    nmiss = miss.size
    # state
    beta = np.zeros(p); beta[0] = -0.4 + 0.2 * rng.standard_normal()
    tau = 0.2 + 0.1 * rng.uniform()
    eta = 0.1
    g = np.zeros(K)
    lam = np.ones(K)
    theta = X @ beta + 0.1 * rng.standard_normal(K)
    lr = dat["icc_mu"].copy()
    wm = np.zeros(nmiss); eT = np.zeros(nmiss); eC = np.zeros(nmiss)
    sT2, sC2 = dat["sT2"].copy(), dat["sC2"].copy()
    rho = np.zeros(ia.size)

    def refresh():
        if nmiss:
            sT2[miss] = np.exp(C0 + C1 * np.log(dat["mT"][miss]) + wm + eT)
            sC2[miss] = np.exp(C0 + C1 * np.log(dat["mC"][miss]) + wm + eC)
        rho[:] = 0.0
        if clus.size:
            rho[clus] = expit(lr)
        return arm_variance(dat, sT2, sC2, rho)

    V = refresh()
    keep = n_iter - burn
    out = dict(beta=np.empty((keep, p)), tau=np.empty(keep), theta=np.empty((keep, K)),
               g=np.empty((keep, K)), eta=np.empty(keep), lam=np.empty((keep, K)),
               rho=np.empty((keep, clus.size)), sT=np.empty((keep, nmiss)),
               sC=np.empty((keep, nmiss)))
    for it in range(n_iter):
        su2 = tau ** 2 / (2 * lam) if re == "t4" else np.full(K, tau ** 2)
        mean = X @ beta + g
        #arm-trial effects
        pv = 1 / (1 / su2[ia] + 1 / V)
        pm = pv * (mean[ia] / su2[ia] + dat["y"] / V)
        theta[ia] = pm + np.sqrt(pv) * rng.standard_normal(ia.size)
        # PF-trial effects: slice
        if ip.size:
            mi, vi, z, s = mean[ip], su2[ip], dat["z"], dat["s"]
            theta[ip] = slice_vec(theta[ip], lambda th: norm_logpdf(z, 1 - np.exp(th), s ** 2)
                                  + norm_logpdf(th, mi, vi), w=0.5, rng=rng)
        #latent variance components one coord type at a time
        if clus.size:
            yc, thc = dat["y"][clus], theta[ia][clus]
            s2c, c2c = sT2[clus], sC2[clus]
            def f_lr(x):
                VV = arm_variance(dat, s2c, c2c, expit(x), clus)
                return norm_logpdf(yc, thc, VV) + \
                    norm_logpdf(x, dat["icc_mu"], dat["icc_sd"] ** 2)
            lr = slice_vec(lr, f_lr, w=1.0, rng=rng)
            V = refresh()
        if nmiss:
            ym, thm, rm = dat["y"][miss], theta[ia][miss], rho[miss]
            lmT, lmC = C0 + C1 * np.log(dat["mT"][miss]), C0 + C1 * np.log(dat["mC"][miss])
            for which in ("w", "T", "C"):
                def f_m(x, which=which):
                    w_, T_, C_ = (x, eT, eC) if which == "w" else (wm, x, eC) if which == "T" else (wm, eT, x)
                    VV = arm_variance(dat, np.exp(lmT + w_ + T_), np.exp(lmC + w_ + C_), rm, miss)
                    sd = SW if which == "w" else SE_
                    return norm_logpdf(ym, thm, VV) + norm_logpdf(x, 0.0, sd ** 2)
                if which == "w":
                    wm = slice_vec(wm, f_m, w=1.0, rng=rng)
                elif which == "T":
                    eT = slice_vec(eT, f_m, w=0.5, rng=rng)
                else:
                    eC = slice_vec(eC, f_m, w=0.5, rng=rng)
            V = refresh()
        # regression coefficients
        W = 1 / su2
        r = theta - g
        A = X.T @ (X * W[:, None]) + P
        Ainv = np.linalg.inv(A)
        bm = Ainv @ (X.T @ (W * r))
        beta = bm + np.linalg.cholesky(Ainv) @ rng.standard_normal(p)
        # GP drift: conjugate
        if dat["gp"]:
            Kg = eta ** 2 * dat["Kt"]
            r = theta - X @ beta
            S = Kg + np.diag(su2)
            Sinv_r = np.linalg.solve(S, r)
            gm = Kg @ Sinv_r
            gV = Kg - Kg @ np.linalg.solve(S, Kg)
            gV = 0.5 * (gV + gV.T) + 1e-9 * np.eye(K)
            g = gm + np.linalg.cholesky(gV) @ rng.standard_normal(K)
            Lk = np.linalg.cholesky(dat["Kt"])
            a_ = np.linalg.solve(Lk, g)
            q = a_ @ a_
            def f_eta(le):
                e = np.exp(le)
                return -K * le - 0.5 * q / e ** 2 - 0.5 * e ** 2 / 0.25 ** 2 + le
            eta = float(np.exp(slice_vec(np.array([np.log(eta)]), f_eta, w=1.0, rng=rng))[0])
        # random-effect scale
        u = theta - X @ beta - g
        scale = (lam * 2) if re == "t4" else np.ones(K)
        ss = np.sum(scale * u ** 2)
        def f_tau(lt):
            tt = np.exp(lt)
            return -K * lt - 0.5 * ss / tt ** 2 - 0.5 * tt ** 2 / 0.5 ** 2 + lt
        tau = float(np.exp(slice_vec(np.array([np.log(tau)]), f_tau, w=1.0, rng=rng))[0])
        if re == "t4":
            eps2 = 2 * u ** 2 / tau ** 2
            lam = rng.gamma((NU + 1) / 2, 2 / (NU + eps2))
        if it >= burn:
            j = it - burn
            out["beta"][j] = beta; out["tau"][j] = tau; out["theta"][j] = theta
            out["g"][j] = g; out["eta"][j] = eta; out["lam"][j] = lam
            out["rho"][j] = rho[clus] if clus.size else []
            if nmiss:
                out["sT"][j] = np.sqrt(sT2[miss]); out["sC"][j] = np.sqrt(sC2[miss])
    return out


def fit(dat, re="normal", chains=4, n_iter=8000, burn=2000, seed=1):
    res = [run_chain(dat, re, n_iter, burn, seed=seed * 100 + c) for c in range(chains)]
    out = {k: np.stack([r[k] for r in res]) for k in res[0]}   # chains x draws x ...
    out["re"] = re
    return out


def flat(x):
    return x.reshape(-1, *x.shape[2:])


def split_rhat(x):
    """Split-R-hat for draws shaped"""
    c, n = x.shape
    h = n // 2
    s = np.concatenate([x[:, :h], x[:, h:2 * h]])
    m, n2 = s.shape
    W = s.var(axis=1, ddof=1).mean()
    B = n2 * s.mean(axis=1).var(ddof=1)
    return np.sqrt(((n2 - 1) / n2 * W + B / n2) / W)


#comparator model
def fit_comparator(t, B, prior_sd=(2.5, 2.5), n_iter=8000, burn=2000, chains=4, seed=7):
    """Random-walk Metropolis for logit Pr(B=1|t) = pi0 + pi1 t (B may be fractional)."""
    t, B = np.asarray(t, float), np.asarray(B, float)
    def lp(p):
        e = p[0] + p[1] * t
        return np.sum(B * -np.logaddexp(0, -e) + (1 - B) * -np.logaddexp(0, e)) \
            - 0.5 * (p[0] / prior_sd[0]) ** 2 - 0.5 * (p[1] / prior_sd[1]) ** 2
    draws = []
    for c in range(chains):
        rng = np.random.default_rng(seed + c)
        p = np.zeros(2); l = lp(p); step = np.array([0.6, 0.35]); acc = 0
        ch = []
        for it in range(n_iter):
            q = p + step * rng.standard_normal(2)
            lq = lp(q)
            if np.log(rng.uniform()) < lq - l:
                p, l = q, lq
            if it >= burn:
                ch.append(p.copy())
        draws.append(np.array(ch))
    return np.stack(draws) # chains x draws x 2
