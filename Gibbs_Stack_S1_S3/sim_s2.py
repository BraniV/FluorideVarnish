"""S2: nonlinear scale-bridging likelihood (self-contained).
Four ways to include PF-only trials; validates meta19 Table S2: scale bridging is the only
analysis that is unbiased AND calibrated. True mu=-0.5, tau=0.28."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import metareg_grid
from numpy.polynomial.hermite import hermgauss
from scipy.special import logsumexp

MU_T, TAU_T = -0.5, 0.28
V_ARM = np.array([0.3115,0.0281,0.0121,0.2252,0.0155,0.0370,0.0139,0.1782,0.0246])  # 9 historical
S_PF4 = np.array([0.078,0.106,0.451,0.832])      # Holm, Borutta, Hardman, Gugwad (Cochrane SEs)
GHx, GHw = hermgauss(24)

def gen(n_arm, s_pf, errors, rng):
    th_a = rng.normal(MU_T, TAU_T, n_arm)
    y = th_a + rng.normal(0, np.sqrt(V_ARM[:n_arm]))
    th_p = rng.normal(MU_T, TAU_T, len(s_pf))
    if errors == "gaussian":
        z = 1 - np.exp(th_p) + rng.normal(0, s_pf)
    else:  # skewed: generate on log-ratio scale
        eps = rng.normal(0, s_pf*np.exp(-th_p)); z = 1 - np.exp(th_p + eps)
    return y, V_ARM[:n_arm], z, s_pf

def est_intercept(y, v, rng):
    b, _ = metareg_grid(y, v, np.ones((len(y),1)), prior_sd=[1.0], ndraw=2000, rng=rng)
    return b[:,0]

def A_armonly(y,v,z,s,rng):   return est_intercept(y, v, rng)
def A_transform(y,v,z,s,rng):
    keep = z < 0.95
    yt = np.log(1-z[keep]); vt = (s[keep]/(1-z[keep]))**2
    return est_intercept(np.r_[y,yt], np.r_[v,vt], rng)
def A_pfscale(y,v,z,s,rng):
    pf_arm = 1-np.exp(y); var_arm = np.exp(2*y)*v
    mu_pf = est_intercept(np.r_[pf_arm, z], np.r_[var_arm, s**2], rng)
    return np.log(np.clip(1-mu_pf, 1e-6, None))
def A_bridge(y,v,z,s,rng):
    mug = np.linspace(-1.3, 0.3, 65); taug = np.linspace(1e-3, 1.0, 45)
    logpost = np.full((len(mug), len(taug)), 0.0)
    for j,tau in enumerate(taug):
        # arm: y_i ~ N(mu, v_i+tau^2)
        la = -0.5*np.sum(np.log(2*np.pi*(v[:,None]+tau**2)) +
                         (y[:,None]-mug[None,:])**2/(v[:,None]+tau**2), axis=0)
        # pf: GH over theta = mu + sqrt(2) tau x
        th = mug[:,None] + np.sqrt(2)*tau*GHx[None,:]          # (M,Q)
        pfpred = 1-np.exp(th)
        lp = np.zeros(len(mug))
        for zi, si in zip(z, s):
            comp = -0.5*np.log(2*np.pi*si**2) - 0.5*((zi-pfpred)/si)**2 + np.log(GHw[None,:]/np.sqrt(np.pi))
            lp = lp + logsumexp(comp, axis=1)
        logpost[:,j] = la + lp - 0.5*(mug/1.0)**2 - 0.5*(tau/0.5)**2
    logpost -= logpost.max()
    post_mu = np.exp(logsumexp(logpost, axis=1)); post_mu /= post_mu.sum()
    cdf = np.cumsum(post_mu)
    mean = np.sum(mug*post_mu)
    lo = mug[np.searchsorted(cdf,0.025)]; hi = mug[np.searchsorted(cdf,0.975)]
    return mean, lo, hi

ANAL = {"arm-level only":A_armonly, "transformation log(1-z)":A_transform,
        "Gaussian on PF":A_pfscale, "scale-bridging":A_bridge}

def run(n_arm, s_pf, errors, reps=400, seed=0):
    rng = np.random.default_rng(seed)
    out = {k:{"pt":[], "cov":[], "w":[]} for k in ANAL}
    for _ in range(reps):
        d = gen(n_arm, s_pf, errors, rng)
        for name, fn in ANAL.items():
            if name == "scale-bridging":
                m, lo, hi = fn(*d, rng)
            else:
                draws = fn(*d, rng); m = draws.mean(); lo,hi = np.quantile(draws,[.025,.975])
            out[name]["pt"].append(m); out[name]["cov"].append(int(lo<=MU_T<=hi)); out[name]["w"].append(hi-lo)
    rows=[]
    for name in ANAL:
        pt=np.array(out[name]["pt"])
        rows.append(f"  {name:24s} bias {pt.mean()-MU_T:+.3f}  RMSE {np.sqrt(np.mean((pt-MU_T)**2)):.3f}"
                    f"  cov {np.mean(out[name]['cov']):.3f}  width {np.mean(out[name]['w']):.3f}")
    return rows

if __name__ == "__main__":
    for errors in ("gaussian","skewed"):
        print(f"== 9 arm + 4 PF, {errors} errors (truth mu=-0.5) ==")
        for r in run(9, S_PF4, errors, reps=400, seed={'gaussian':1,'skewed':2}[errors]): print(r)
