"""Simulation studies S1-S3
"""
import sys, json
import numpy as np
from scipy.special import expit, logsumexp
import fv_data, gibbs as G

TG = np.linspace(0.0, 1.5, 61)[1:] # tau grid
LPT = -0.5 * (TG / 0.5) ** 2  # Half-N(0, 0.5^2) up to constant
T0, T1 = 0.5, 2.5


def fourteen():
    df = fv_data.load()
    keep = ["Koch", "Modeer", "Clark", "Tewari", "Bravo", "Skold", "Arruda", "Tagliaferro",
            "Milsom", "Munoz-Millan", "Latifi-Xhemajli", "McMahon", "Zeng", "Wang"]
    d = df.set_index("study").loc[keep]
    de = np.where(d.index == "Wang", 1 + 39 * 0.20, 1.0)
    V = de * (d.sT ** 2 / (d.nT * d.mT ** 2) + d.sC ** 2 / (d.nC * d.mC ** 2))
    return d, V.values.astype(float)


D14, V14 = fourteen()
HIST9 = ["Koch", "Modeer", "Clark", "Tewari", "Bravo", "Skold", "Arruda", "Tagliaferro", "Milsom"]
V9 = V14[:9]


#collapsed regression
def collapsed(y, V, X, psd):
    """Posterior of beta integrated over the tau grid. Returns grid weights, means, covs."""
    P = np.diag(1 / np.asarray(psd) ** 2)
    W = 1 / (TG[:, None] ** 2 + V[None, :])# T x n
    A = np.einsum("ni,tn,nj->tij", X, W, X) + P
    b = np.einsum("ni,tn,n->ti", X, W, y)
    Ainv = np.linalg.inv(A)
    m = np.einsum("tij,tj->ti", Ainv, b)
    #log marginal likelihood of y given tau
    ld = -0.5 * (np.sum(np.log(1 / W), axis=1) + np.linalg.slogdet(A)[1] + np.log(np.prod(psd ** 2)))
    q = np.einsum("tn,n->t", W, y ** 2) - np.einsum("ti,ti->t", b, m)
    lw = ld - 0.5 * q + LPT
    w = np.exp(lw - lw.max()); w /= w.sum()
    return w, m, Ainv


def draw_coef(w, m, C, j, n, rng):
    k = rng.choice(len(w), size=n, p=w)
    return m[k, j] + np.sqrt(C[k, j, j]) * rng.standard_normal(n)


def summarize(draws, truth):
    lo, md, hi = np.quantile(draws, [.025, .5, .975])
    return dict(est=md, cov=float(lo <= truth <= hi), width=hi - lo, ppos=float(np.mean(draws > 0)))


#comparator model on a grid
P0G = np.linspace(-9, 5, 141)
P1G = np.linspace(-4, 7, 111)


def comparator_draws(t, B, sd1, n, rng):
    e = P0G[:, None, None] + P1G[None, :, None] * t[None, None, :]
    ll = np.sum(B * -np.logaddexp(0, -e) + (1 - B) * -np.logaddexp(0, e), axis=2)
    ll += -0.5 * (P0G[:, None] / 2.5) ** 2 - 0.5 * (P1G[None, :] / sd1) ** 2
    p = np.exp(ll - ll.max()).ravel(); p /= p.sum()
    k = rng.choice(p.size, size=n, p=p)
    i, j = np.unravel_index(k, ll.shape)
    p0 = P0G[i] + (P0G[1] - P0G[0]) * (rng.uniform(size=n) - .5)
    p1 = P1G[j] + (P1G[1] - P1G[0]) * (rng.uniform(size=n) - .5)
    return expit(p0 + p1 * T1) - expit(p0 + p1 * T0)


#S1
PI0, PI1 = None, None


def s1_setup():
    from scipy.special import logit
    p1 = (logit(0.60) - logit(0.15)) / (T1 - T0)
    p0 = logit(0.15) - p1 * T0
    return p0, p1


SCEN = {"null": (0.0, 0.0), "comparator only": (0.0, 0.3), "direct only": (0.1, 0.0),
        "both": (0.05, 0.2)}   # (beta1 per decade, beta_B)


def s1_rep(K, scen, rng, sdB=0.5, sdpi1=2.5, oracle=False, misclass=0.0, ndraw=2000):
    p0, p1 = s1_setup()
    b1, bB = SCEN[scen]
    t = (rng.uniform(1975, 2025, K) - 2000) / 10
    B = (rng.uniform(size=K) < expit(p0 + p1 * t)).astype(float)
    V = rng.choice(V14, K)
    y = -0.5 + b1 * t + bB * B + 0.25 * rng.standard_normal(K) + np.sqrt(V) * rng.standard_normal(K)
    Bobs = B.copy()
    if misclass:
        flip = rng.uniform(size=K) < misclass
        Bobs[flip] = 1 - Bobs[flip]
    dpi_true = expit(p0 + p1 * T1) - expit(p0 + p1 * T0)
    X = np.column_stack([np.ones(K), t, Bobs])
    w, m, C = collapsed(y, V, X, np.array([1, .25, sdB]))
    k = rng.choice(len(w), size=ndraw, p=w)
    L = np.linalg.cholesky(C[k])
    bd = m[k] + np.einsum("nij,nj->ni", L, rng.standard_normal((ndraw, 3)))
    dpi = np.full(ndraw, dpi_true) if oracle else comparator_draws(t, Bobs, sdpi1, ndraw, rng)
    drift = bd[:, 1] * (T1 - T0)
    comp = bd[:, 2] * dpi
    Xt = X[:, :2]
    wt, mt, Ct = collapsed(y, V, Xt, np.array([1, .25]))
    slope = draw_coef(wt, mt, Ct, 1, ndraw, rng) * (T1 - T0)
    return dict(drift=summarize(drift, b1 * (T1 - T0)), comp=summarize(comp, bB * dpi_true),
                time=summarize(slope, b1 * (T1 - T0)), comp_true=bB * dpi_true, drift_true=b1 * (T1 - T0))


def agg(reps, key):
    est = np.array([r[key]["est"] for r in reps])
    truth = reps[0][key + "_true"] if key != "time" else reps[0]["drift_true"]
    return dict(bias=float(np.mean(est - truth)), cover=float(np.mean([r[key]["cov"] for r in reps])),
                ppos=float(np.mean([r[key]["ppos"] for r in reps])))


def run_s1(R=1000, seed=1):
    rng = np.random.default_rng(seed)
    out = {}
    for K in (20, 40):
        for sc in SCEN:
            reps = [s1_rep(K, sc, rng) for _ in range(R)]
            out[f"{K}|{sc}"] = dict(truth_drift=reps[0]["drift_true"], truth_comp=reps[0]["comp_true"],
                                    drift=agg(reps, "drift"), comp=agg(reps, "comp"), time=agg(reps, "time"))
            print("S1", K, sc, out[f"{K}|{sc}"], flush=True)
    variants = {"0.25,1": dict(sdB=.25, sdpi1=1), "0.5,1": dict(sdB=.5, sdpi1=1), "1,1": dict(sdB=1, sdpi1=1),
                "0.5,oracle": dict(sdB=.5, oracle=True), "0.5,2.5": dict(sdB=.5, sdpi1=2.5),
                "misclass": dict(sdB=.5, sdpi1=2.5, misclass=0.15)}
    for K in (20, 40):
        for sc in ("comparator only", "both"):
            for vn, kw in variants.items():
                if vn == "0.5,2.5": # primary specification
                    out[f"S1b|{K}|{sc}|{vn}"] = out[f"{K}|{sc}"]["comp"]
                    continue
                reps = [s1_rep(K, sc, rng, **kw) for _ in range(R)]
                a = agg(reps, "comp")
                out[f"S1b|{K}|{sc}|{vn}"] = a
                print("S1b", K, sc, vn, a, flush=True)
    return out


#S2
GHX, GHW = np.polynomial.hermite_e.hermegauss(30)
GHW = GHW / GHW.sum()
MUG = np.linspace(-1.6, 0.6, 111)
PF_SE4 = np.array([0.078, 0.106, 0.451, 0.832]) # Holm, Borutta, Hardman, Gugwad
COCH_SE = dict(Koch=0.126, Modeer=0.154, Clark=0.077) # moved to PF-only in the 6+7 setting


def nn_mu(y, V, rng, n=4000):
    w, m, C = collapsed(y, V, np.ones((len(y), 1)), np.array([1.0]))
    return draw_coef(w, m, C, 0, n, rng)


def bridged_mu(y, V, z, s):
    lp = -0.5 * (MUG[:, None] / 1.0) ** 2 + LPT[None, :]
    tot = np.zeros((MUG.size, TG.size))
    tot += np.sum(G.norm_logpdf(y[None, None, :], MUG[:, None, None],
                                TG[None, :, None] ** 2 + V[None, None, :]), axis=2)
    th = MUG[:, None, None] + TG[None, :, None] * GHX[None, None, :] # mu x tau x node
    for zi, si in zip(z, s):
        lz = G.norm_logpdf(zi, 1 - np.exp(th), si ** 2)
        tot += logsumexp(lz + np.log(GHW), axis=2)
    lpost = tot + lp
    pm = np.exp(lpost - lpost.max()).sum(axis=1)
    pm /= pm.sum()
    return pm


def grid_summary(pm, truth):
    c = np.cumsum(pm)
    q = lambda a: np.interp(a, c, MUG)
    lo, md, hi = q(.025), q(.5), q(.975)
    return md, float(lo <= truth <= hi), hi - lo


def s2_rep(rng, setting, errors, mu=-0.5, tau=0.28):
    if setting == "9+4":
        Va, spf = V9, PF_SE4
    else:
        Va = V9[3:]
        spf = np.r_[[COCH_SE[k] for k in ("Koch", "Modeer", "Clark")], PF_SE4]
    ka, kp = len(Va), len(spf)
    th_a = mu + tau * rng.standard_normal(ka)
    th_p = mu + tau * rng.standard_normal(kp)
    y = th_a + np.sqrt(Va) * rng.standard_normal(ka)
    if errors == "Gaussian":
        z = 1 - np.exp(th_p) + spf * rng.standard_normal(kp)
    else:
        z = 1 - np.exp(th_p + spf * np.exp(-th_p) * rng.standard_normal(kp))
    res = {}
    d = nn_mu(y, Va, rng)
    res["arm-level trials only"] = (np.median(d), *cov_w(d, mu))
    ok = z < 0.95
    yt = np.r_[y, np.log(1 - z[ok])]
    vt = np.r_[Va, (spf[ok] / (1 - z[ok])) ** 2]
    d = nn_mu(yt, vt, rng)
    res["transformation log(1-z)"] = (np.median(d), *cov_w(d, mu))
    zp = np.r_[1 - np.exp(y), z]
    sp = np.r_[np.exp(y) * np.sqrt(Va), spf]
    dp = nn_mu(zp, sp ** 2, rng) # mu on the PF scale
    dp = dp[dp < 1]
    d = np.log(1 - dp)
    res["Gaussian on PF scale"] = (np.median(d), *cov_w(d, mu))
    pm = bridged_mu(y, Va, z, spf)
    res["scale-bridging"] = grid_summary(pm, mu)
    return res


def cov_w(d, truth):
    lo, hi = np.quantile(d, [.025, .975])
    return float(lo <= truth <= hi), hi - lo


def run_s2(R=2000, seed=2):
    rng = np.random.default_rng(seed)
    out = {}
    for setting in ("9+4", "6+7"):
        for errors in ("Gaussian", "skewed"):
            reps = [s2_rep(rng, setting, errors) for _ in range(R)]
            for an in reps[0]:
                e = np.array([r[an][0] for r in reps])
                out[f"{setting}|{errors}|{an}"] = dict(
                    bias=float(np.mean(e + 0.5)), rmse=float(np.sqrt(np.mean((e + 0.5) ** 2))),
                    cover=float(np.mean([r[an][1] for r in reps])), width=float(np.mean([r[an][2] for r in reps])))
                print("S2", setting, errors, an, out[f"{setting}|{errors}|{an}"], flush=True)
    return out


#S3
def s3_rep(rng, scen, M=300, b1=0.08, b0=-0.5, tau=0.25):
    K = 16
    yrs = np.r_[np.sort(rng.uniform(1975, 2012.99, 10)), np.sort(rng.uniform(2013, 2025, 6))]
    t = (yrs - 2000) / 10
    pick = rng.integers(0, 14, K)
    mC = D14.mC.values[pick].astype(float)
    n = np.minimum(D14.nC.values[pick].astype(float), 600)
    clus = np.array([10, 11, 12]) # three contemporary cluster trials
    miss = 13 # one contemporary trial without SDs
    n[clus] = 160
    m = np.ones(K); m[clus] = 80
    th = b0 + b1 * t + tau * rng.standard_normal(K)
    mT = mC * np.exp(th)
    w = G.SW * rng.standard_normal(K)
    sT2 = np.exp(G.C0 + G.C1 * np.log(mT) + w + G.SE_ * rng.standard_normal(K))
    sC2 = np.exp(G.C0 + G.C1 * np.log(mC) + w + G.SE_ * rng.standard_normal(K))
    if scen in ("negative-binomial SDs", "both misspecified"):
        sT2[miss] = mT[miss] + mT[miss] ** 2 / 0.3
        sC2[miss] = mC[miss] + mC[miss] ** 2 / 0.3
    if scen == "contemporary variances x3":
        sT2[10:] *= 3; sC2[10:] *= 3
    if scen in ("ICC ~ U(0.15,0.35)", "both misspecified"):
        rho = rng.uniform(0.15, 0.35, 3)
    else:
        rho = expit(G.logit(0.05) + 1.2 * rng.standard_normal(3))
    DE = np.ones(K); DE[clus] = 1 + (m[clus] - 1) * rho
    base = lambda a, c: a / (n * mT ** 2) + c / (n * mC ** 2)
    Vtrue = DE * base(sT2, sC2)
    y = th + np.sqrt(Vtrue) * rng.standard_normal(K)
    X = np.column_stack([np.ones(K), t])
    psd = np.array([1.0, 0.25])
    pT2 = np.exp(G.C0 + G.C1 * np.log(mT[miss]))
    pC2 = np.exp(G.C0 + G.C1 * np.log(mC[miss]))
    res = {}
    inc = np.ones(K, bool); inc[clus] = False; inc[miss] = False
    Vrep = base(sT2, sC2) # reported-SD variance (no design effect)
    d = draw_coef(*collapsed(y[inc], Vrep[inc], X[inc], psd), 1, 4000, rng)
    res["complete case"] = summ3(d, b1)
    Vn = Vrep.copy(); Vn[miss] = pT2 / (n[miss] * mT[miss] ** 2) + pC2 / (n[miss] * mC[miss] ** 2)
    d = draw_coef(*collapsed(y, Vn, X, psd), 1, 4000, rng)
    res["naive"] = summ3(d, b1)
    Vs = Vn.copy(); Vs[clus] *= 1 + (m[clus] - 1) * 0.05
    d = draw_coef(*collapsed(y, Vs, X, psd), 1, 4000, rng)
    res["single imputation"] = summ3(d, b1)
    # Bayesian completion integrate the unknown ICCs and SDs over their priors
    r = expit(G.logit(0.05) + 1.2 * rng.standard_normal((M, 3)))
    ww = G.SW * rng.standard_normal(M)
    a2 = pT2 * np.exp(ww + G.SE_ * rng.standard_normal(M))
    c2 = pC2 * np.exp(ww + G.SE_ * rng.standard_normal(M))
    VB = np.tile(Vrep, (M, 1))
    VB[:, clus] *= 1 + (m[clus] - 1) * r
    VB[:, miss] = a2 / (n[miss] * mT[miss] ** 2) + c2 / (n[miss] * mC[miss] ** 2)
    lw_all, mm, vv = [], [], []
    for j in range(M):
        w_, m_, C_ = collapsed_lml(y, VB[j], X, psd)
        lw_all.append(w_); mm.append(m_[:, 1]); vv.append(C_[:, 1, 1])
    lw_all = np.array(lw_all); mm = np.array(mm); vv = np.array(vv)
    p = np.exp(lw_all - lw_all.max()).ravel(); p /= p.sum()
    k = rng.choice(p.size, size=4000, p=p)
    d = mm.ravel()[k] + np.sqrt(vv.ravel()[k]) * rng.standard_normal(4000)
    res["Bayesian completion"] = summ3(d, b1)
    return res


def collapsed_lml(y, V, X, psd):
    """As collapsed(), but returns unnormalized log weights (for mixing over imputations)."""
    P = np.diag(1 / psd ** 2)
    W = 1 / (TG[:, None] ** 2 + V[None, :])
    A = np.einsum("ni,tn,nj->tij", X, W, X) + P
    b = np.einsum("ni,tn,n->ti", X, W, y)
    Ainv = np.linalg.inv(A)
    m = np.einsum("tij,tj->ti", Ainv, b)
    ld = -0.5 * (np.sum(np.log(1 / W), axis=1) + np.linalg.slogdet(A)[1] + np.log(np.prod(psd ** 2)))
    q = np.einsum("tn,n->t", W, y ** 2) - np.einsum("ti,ti->t", b, m)
    return ld - 0.5 * q + LPT, m, Ainv


def summ3(d, truth):
    lo, md, hi = np.quantile(d, [.025, .5, .975])
    return md, float(lo <= truth <= hi), hi - lo


S3SCEN = ["correct models", "negative-binomial SDs", "contemporary variances x3",
          "ICC ~ U(0.15,0.35)", "both misspecified"]


def run_s3(R=1000, seed=3):
    rng = np.random.default_rng(seed)
    out = {}
    for sc in S3SCEN:
        reps = [s3_rep(rng, sc) for _ in range(R)]
        for an in reps[0]:
            e = np.array([r[an][0] for r in reps])
            out[f"{sc}|{an}"] = dict(bias=float(np.mean(e - 0.08)), rmse=float(np.sqrt(np.mean((e - 0.08) ** 2))),
                                     cover=float(np.mean([r[an][1] for r in reps])),
                                     width=float(np.mean([r[an][2] for r in reps])))
            print("S3", sc, an, out[f"{sc}|{an}"], flush=True)
    return out


if __name__ == "__main__":
    which = sys.argv[1]
    R = int(sys.argv[2]) if len(sys.argv) > 2 else None
    f = dict(s1=run_s1, s2=run_s2, s3=run_s3)[which]
    res = f(R) if R else f()
    json.dump(res, open(f"results/{which}.json", "w"), indent=1)
