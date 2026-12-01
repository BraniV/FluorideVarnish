"""Predictive densities for held-out trials and stacking"""
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, logsumexp
import gibbs as G

GH_X, GH_W = np.polynomial.hermite_e.hermegauss(40)# probabilists' Hermite
GH_W = GH_W / GH_W.sum()


def draws_for_prediction(fit, n=4000, seed=0):
    rng = np.random.default_rng(seed)
    N = fit["tau"].size
    idx = rng.choice(N, size=min(n, N), replace=False)
    return dict(beta=G.flat(fit["beta"])[idx], tau=G.flat(fit["tau"])[idx],
                g=G.flat(fit["g"])[idx], eta=G.flat(fit["eta"])[idx], re=fit["re"])


def latent_mean(dr, train, x_new, t_new, rng):
    """Draws of the structural mean x'beta + g(t) for one new trial."""
    m = dr["beta"] @ x_new
    sv = np.zeros_like(m)
    if train["gp"]:
        tt = train["t"]
        k = np.exp(-(tt - t_new) ** 2 / (2 * G.ELL ** 2))
        Kinv_k = np.linalg.solve(train["Kt"], k)
        m = m + dr["g"] @ Kinv_k
        cv = (1.0 + 1e-6) - k @ Kinv_k
        sv = dr["eta"] ** 2 * max(cv, 0.0)
        m = m + np.sqrt(sv) * rng.standard_normal(m.size)
    return m


def re_var(dr, rng):
    if dr["re"] == "t4":
        lam = rng.gamma(G.NU / 2, 2 / G.NU, size=dr["tau"].size)
        return dr["tau"] ** 2 / (2 * lam)
    return dr["tau"] ** 2


def prior_variance(row, rng, n):
    """Sampling variance of a held-out arm-level trial, unknown components from priors."""
    mT, mC, nT, nC = row.mT, row.mC, row.nT, row.nC
    if np.isnan(row.sT):
        w = G.SW * rng.standard_normal(n)
        sT2 = np.exp(G.C0 + G.C1 * np.log(mT) + w + G.SE_ * rng.standard_normal(n))
        sC2 = np.exp(G.C0 + G.C1 * np.log(mC) + w + G.SE_ * rng.standard_normal(n))
    else:
        sT2, sC2 = np.full(n, row.sT ** 2), np.full(n, row.sC ** 2)
    rho = np.zeros(n)
    if isinstance(row.icc, str):
        mu, sd = (G.logit(0.20), 0.8) if row.icc == "wang" else (G.logit(0.05), 1.2)
        rho = expit(mu + sd * rng.standard_normal(n))
    DE = 1 + (row.m - 1) * rho
    V = DE * (sT2 / (nT * mT ** 2) + sC2 / (nC * mC ** 2))
    return V + row.h2 / 12 * (1 / mT ** 2 + 1 / mC ** 2)


def log_pred_density(fit, train, row, covs, seed=0):
    """log p(obs_i | training data) for one held-out trial (a row of fv_data.load())."""
    rng = np.random.default_rng(seed)
    dr = draws_for_prediction(fit, seed=seed)
    x = np.r_[1.0, [float(getattr(row, c)) for c in covs]]
    m = latent_mean(dr, train, x, float(row.t), rng)
    s2 = re_var(dr, rng)
    if row.kind == "arm":
        V = prior_variance(row, rng, m.size)
        y = np.log(row.mT / row.mC)
        lp = G.norm_logpdf(y, m, s2 + V)
    else:
        th = m[:, None] + np.sqrt(s2)[:, None] * GH_X[None, :]
        lz = G.norm_logpdf(row.pf, 1 - np.exp(th), row.pf_se ** 2)
        lp = logsumexp(lz + np.log(GH_W)[None, :], axis=1)
    return float(logsumexp(lp) - np.log(lp.size))


def predictive_draws(fit, train, row, covs, seed=0):
    """Draws of a new observation's log ratio (for interval coverage)."""
    rng = np.random.default_rng(seed)
    dr = draws_for_prediction(fit, seed=seed)
    x = np.r_[1.0, [float(getattr(row, c)) for c in covs]]
    m = latent_mean(dr, train, x, float(row.t), rng)
    th = m + np.sqrt(re_var(dr, rng)) * rng.standard_normal(m.size)
    if row.kind == "arm":
        return th + np.sqrt(prior_variance(row, rng, m.size)) * rng.standard_normal(m.size)
    return th


def stack_weights(L, alpha=None):
    """Maximize sum_i alpha_i log sum_k w_k exp(L_ik) over the simplex.
    L: (n trials x k models) log predictive densities."""
    n, k = L.shape
    alpha = np.ones(n) if alpha is None else alpha
    Lm = L - L.max(axis=1, keepdims=True)
    P = np.exp(Lm)
    def negf(v):
        w = np.exp(v - v.max()); w /= w.sum()
        s = P @ w
        return -np.sum(alpha * np.log(s))
    best = None
    for start in [np.zeros(k)] + [np.eye(k)[j] * 3 for j in range(k)]:
        r = minimize(negf, start, method="L-BFGS-B")
        if best is None or r.fun < best.fun:
            best = r
    w = np.exp(best.x - best.x.max()); w /= w.sum()
    w[w < 1e-4] = 0; w /= w.sum()
    return w
