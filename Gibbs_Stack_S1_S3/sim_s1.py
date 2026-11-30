"""S1: decomposition of the secular change (self-contained).
Reproduces the logic of meta19 Table S1: the comparator-shift decomposition stays calibrated,
while a time-only meta-regression grows overconfident that the treatment weakened."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import metareg_grid, logistic_laplace
from scipy.special import expit

# comparator prevalence: pi(0.5)=0.15, pi(2.5)=0.60  -> logistic params
PI1 = (np.log(0.60/0.40) - np.log(0.15/0.85))/2.0
PI0 = np.log(0.15/0.85) - PI1*0.5
T0, T1 = 0.5, 2.5
DPI_TRUE = expit(PI0+PI1*T1) - expit(PI0+PI1*T0)   # = 0.45

# complete-data sampling variances to resample from (9 historical + typical contemporary)
VPOOL = np.array([0.3115,0.0281,0.0121,0.2252,0.0155,0.0370,0.0139,0.1782,0.0246,
                  0.010,0.012,0.020,0.030,0.045])
SCEN = {"null":(0.0,0.0), "comparator only":(0.0,0.3),
        "direct only":(0.1,0.0), "both":(0.05,0.2)}  # (beta1, betaB)

def one_rep(K, beta1, betaB, tau, rng):
    year = rng.uniform(1975, 2025, K); t = (year-2000)/10
    B = (rng.random(K) < expit(PI0+PI1*t)).astype(float)
    theta = beta1*t + betaB*B + rng.normal(0, tau, K)   # beta0 = 0
    V = rng.choice(VPOOL, K, replace=True)
    y = theta + rng.normal(0, np.sqrt(V))
    # --- decomposition: effect model (t,B) + comparator model ---
    Xe = np.column_stack([np.ones(K), t, B])
    beta, _ = metareg_grid(y, V, Xe, prior_sd=[1,0.25,0.5], ndraw=2000, rng=rng)
    p0, p1 = logistic_laplace(t, B, prior_sd=2.5, ndraw=2000, rng=rng)
    dpi = expit(p0+p1*T1) - expit(p0+p1*T0)
    drift = beta[:,1]*(T1-T0)
    comp  = beta[:,2]*dpi
    # --- time-only model ---
    Xt = np.column_stack([np.ones(K), t])
    bt, _ = metareg_grid(y, V, Xt, prior_sd=[1,0.25], ndraw=2000, rng=rng)
    change_to = bt[:,1]*(T1-T0)   # interpreted (wrongly) as treatment change
    return drift, comp, change_to

def summarize(draws, truth):
    lo, hi = np.quantile(draws, [.025,.975])
    return dict(mean=draws.mean(), cover=int(lo<=truth<=hi), ppos=np.mean(draws>0))

def run(K, scenario, reps=200, tau=0.26, seed=0):
    rng = np.random.default_rng(seed)
    beta1, betaB = SCEN[scenario]
    drift_true = beta1*(T1-T0); comp_true = betaB*DPI_TRUE
    acc = {k:[] for k in ["d_bias","d_cov","d_pp","c_bias","c_cov","c_pp","to_cov","to_pp"]}
    for _ in range(reps):
        drift, comp, change_to = one_rep(K, beta1, betaB, tau, rng)
        sd = summarize(drift, drift_true); sc = summarize(comp, comp_true)
        acc["d_bias"].append(sd["mean"]-drift_true); acc["d_cov"].append(sd["cover"]); acc["d_pp"].append(sd["ppos"])
        acc["c_bias"].append(sc["mean"]-comp_true); acc["c_cov"].append(sc["cover"]); acc["c_pp"].append(sc["ppos"])
        lo,hi = np.quantile(change_to,[.025,.975])
        acc["to_cov"].append(int(lo<=drift_true<=hi)); acc["to_pp"].append(np.mean(change_to>0))
    m = {k:np.mean(v) for k,v in acc.items()}
    return (f"K={K:2d} {scenario:16s} | DECOMP drift bias {m['d_bias']:+.3f} cov {m['d_cov']:.3f} P>0 {m['d_pp']:.2f}"
            f" | comp bias {m['c_bias']:+.3f} cov {m['c_cov']:.3f} P>0 {m['c_pp']:.2f}"
            f" | TIME-ONLY cov {m['to_cov']:.3f} P>0 {m['to_pp']:.2f}")

if __name__ == "__main__":
    print("pi0=%.3f pi1=%.3f  Dpi_true=%.3f  comp_true(comparator)=%.3f"%(PI0,PI1,DPI_TRUE,0.3*DPI_TRUE))
    print("-"*140)
    for K in (20,40):
        for sc in SCEN: print(run(K, sc, reps=200, seed=hash((K,sc))%2**31))
