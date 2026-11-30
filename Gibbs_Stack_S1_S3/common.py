"""Shared pieces: analytic Gaussian meta-regression over a tau grid, and a 2-param logistic Laplace fit.
Reconstructed from meta19 Sec 3 / Simulation Study. NumPy/SciPy only."""
import numpy as np
from scipy.special import expit, logsumexp

def normal_logpdf(x, mean, cov):
    # multivariate normal logpdf, cov is a full matrix
    k = len(x); s, ld = np.linalg.slogdet(cov)
    sol = np.linalg.solve(cov, x - mean)
    return -0.5*(k*np.log(2*np.pi) + ld + (x-mean)@sol)

def metareg_grid(y, V, X, prior_sd, tau_grid=None, half_normal_tau=0.5, ndraw=4000, rng=None):
    """Bayesian linear meta-regression y ~ N(X beta, V+tau^2), beta~N(0,diag(prior_sd^2)),
    tau~Half-Normal(0,half_normal_tau^2). Collapse beta analytically; integrate tau on a grid.
    Returns posterior draws of beta (ndraw x p) and tau."""
    rng = rng or np.random.default_rng(0)
    y = np.asarray(y, float); V = np.asarray(V, float); X = np.asarray(X, float)
    n, p = X.shape
    Sig0 = np.diag(np.asarray(prior_sd, float)**2)
    Sig0_inv = np.diag(1/np.asarray(prior_sd, float)**2)
    if tau_grid is None:
        tau_grid = np.linspace(1e-3, 1.2, 60)
    logw = np.empty(len(tau_grid)); means = []; covs = []
    for g, tau in enumerate(tau_grid):
        C = np.diag(V + tau**2)
        Cinv = np.diag(1/(V + tau**2))
        S = np.linalg.inv(X.T@Cinv@X + Sig0_inv)
        m = S@(X.T@Cinv@y)
        means.append(m); covs.append(S)
        marg_cov = X@Sig0@X.T + C
        logw[g] = normal_logpdf(y, np.zeros(n), marg_cov) - 0.5*(tau/half_normal_tau)**2
    logw -= logsumexp(logw); w = np.exp(logw)
    gidx = rng.choice(len(tau_grid), size=ndraw, p=w)
    # batched draws: one Cholesky per used grid cell, vectorized standard-normal transform
    beta = np.empty((ndraw, p))
    for g in np.unique(gidx):
        sel = np.where(gidx == g)[0]
        L = np.linalg.cholesky(covs[g])
        z = rng.standard_normal((len(sel), p))
        beta[sel] = means[g] + z @ L.T
    return beta, tau_grid[gidx]

def logistic_laplace(t, B, prior_sd=2.5, ndraw=4000, rng=None):
    """P(B=1|t)=expit(pi0+pi1 t), pi~N(0,prior_sd^2). Laplace posterior -> draws of (pi0,pi1)."""
    rng = rng or np.random.default_rng(0)
    Xl = np.column_stack([np.ones_like(t), t])
    b = np.zeros(2); pr = 1/prior_sd**2
    for _ in range(50):
        eta = Xl@b; mu = expit(eta); Wd = mu*(1-mu)
        grad = Xl.T@(B-mu) - pr*b
        H = -(Xl.T*(Wd))@Xl - pr*np.eye(2)
        step = np.linalg.solve(H, grad); b = b - step
        if np.max(np.abs(step)) < 1e-8: break
    cov = -np.linalg.inv(H)
    draws = rng.multivariate_normal(b, cov, size=ndraw)
    return draws[:,0], draws[:,1]
