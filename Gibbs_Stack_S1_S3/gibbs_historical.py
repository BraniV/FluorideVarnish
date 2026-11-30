"""
From-scratch Gibbs--slice sampler for the normal-normal random-effects meta-analysis
(eq. in meta19 Sec 3.2 / supplement S3). Reconstructed only from the paper's equations.
Conjugate Gibbs for theta_i and mu; slice sampling for tau (non-conjugate Half-Normal prior).
Validation target (supplement Table S-bayesmeta, Half-N(0,0.5^2) row):
   pooled PF 0.389 [0.215,0.556], tau 0.302 [0.100,0.661], P(benefit)=0.927, P(PF>0.2)=0.809
"""
import numpy as np

# 9 historical log ratios y_i and first-order SEs (supplement Table S-h9-effects)
y  = np.array([-1.4917,-0.3920,-0.2467,-1.3679,-0.5557,-0.8509,-0.5156,-0.5465, 0.0465])
se = np.array([ 0.5581, 0.1675, 0.1100, 0.4745, 0.1246, 0.1924, 0.1180, 0.4222, 0.1567])
v  = se**2
k  = len(y)

# priors: mu ~ N(0,1), tau ~ Half-Normal(0,0.5^2)
m0, s0sq = 0.0, 1.0
tau_scale = 0.5

def log_tau_cond(tau, theta, mu):
    if tau <= 0: return -np.inf
    # likelihood of theta_i | mu, tau  +  Half-Normal(0,0.5^2) log-prior
    ll = -k*np.log(tau) - 0.5*np.sum((theta-mu)**2)/tau**2
    lp = -0.5*(tau/tau_scale)**2
    return ll + lp

def slice_tau(tau, theta, mu, w=0.3, rng=None):
    # univariate stepping-out slice sampler on tau>0
    logy = log_tau_cond(tau, theta, mu) + np.log(rng.random())
    L = max(1e-6, tau - w*rng.random()); R = L + w
    while L > 1e-6 and log_tau_cond(L,theta,mu) > logy: L = max(1e-6, L - w)
    while log_tau_cond(R,theta,mu) > logy: R += w
    for _ in range(100):
        prop = L + rng.random()*(R-L)
        if log_tau_cond(prop,theta,mu) > logy: return prop
        if prop < tau: L = prop
        else: R = prop
    return tau

def run_chain(seed, n_iter=8000, burn=2000):
    rng = np.random.default_rng(seed)
    mu, tau = 0.0, 0.3
    theta = y.copy()
    keep = {"mu":[], "tau":[], "theta_new":[]}
    for it in range(n_iter):
        # theta_i | . conjugate Normal
        prec = 1/v + 1/tau**2
        mean = (y/v + mu/tau**2)/prec
        theta = rng.normal(mean, np.sqrt(1/prec))
        # mu | . conjugate Normal
        prec_mu = k/tau**2 + 1/s0sq
        mean_mu = (np.sum(theta)/tau**2 + m0/s0sq)/prec_mu
        mu = rng.normal(mean_mu, np.sqrt(1/prec_mu))
        # tau | . slice
        tau = slice_tau(tau, theta, mu, rng=rng)
        if it >= burn:
            keep["mu"].append(mu); keep["tau"].append(tau)
            keep["theta_new"].append(rng.normal(mu, tau))  # predictive true effect
    return {k2: np.array(v2) for k2,v2 in keep.items()}

chains = [run_chain(s) for s in (11,22,33,44)]
mu   = np.concatenate([c["mu"] for c in chains])
tau  = np.concatenate([c["tau"] for c in chains])
thnew= np.concatenate([c["theta_new"] for c in chains])

# split-Rhat for mu (quick convergence check)
def split_rhat(draws_list):
    halves=[]
    for d in draws_list:
        h=len(d)//2; halves += [d[:h], d[h:]]
    m=len(halves); n=min(len(x) for x in halves)
    halves=[x[:n] for x in halves]
    means=np.array([x.mean() for x in halves]); vars=np.array([x.var(ddof=1) for x in halves])
    B=n*means.var(ddof=1); W=vars.mean()
    return np.sqrt(((n-1)/n*W + B/n)/W)

PFpool = 1-np.exp(mu)
PFnew  = 1-np.exp(thnew)
def q(x): return f"{np.median(x):.3f} [{np.quantile(x,.025):.3f}, {np.quantile(x,.975):.3f}]"
print("RECONSTRUCTED Gibbs-slice sampler, 9 historical trials, Half-N(0,0.5^2)")
print("  pooled PF        :", q(PFpool), "   (paper 0.389 [0.215,0.556])")
print("  tau              :", q(tau),    "   (paper 0.302 [0.100,0.661])")
print("  P(benefit)=P(th_new<0)   : %.3f   (paper 0.927)"%np.mean(thnew<0))
print("  P(PF_new>0.20)           : %.3f   (paper 0.809)"%np.mean(thnew<np.log(0.8)))
print("  split-Rhat(mu)           : %.4f"%split_rhat([c["mu"] for c in chains]))
