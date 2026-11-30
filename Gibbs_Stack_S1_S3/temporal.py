"""Seven temporal structures (M0-M6) + LOO predictive stacking, prequential scoring, and
chronological validation. Exact Gaussian LOO (no refit) integrated over a (tau,eta) grid.
Reconstructs meta19 Table 10 / Sec 5.2-5.4. APPROXIMATE (depends on the assembled dataset)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from data import load
from scipy.special import logsumexp
from scipy.optimize import minimize

d = load(); y=d["y"]; V=d["V"]; t=d["t"]; B=d["B"]; year=d["year"]; K=len(y)
TAU = np.linspace(1e-3,0.9,36); ETA = np.linspace(1e-3,0.6,14); ELL=1.5
def rbf(tt): T=tt[:,None]-tt[None,:]; return np.exp(-T**2/(2*ELL**2))

MODELS = {
 "M0 constant":       dict(cols=["1"],      gp=False),
 "M1 linear time":    dict(cols=["1","t"],  gp=False),
 "M2 era step":       dict(cols=["1","era"],gp=False),
 "M3 time+prev":      dict(cols=["1","t","B"], gp=False),
 "M4 prev only":      dict(cols=["1","B"],  gp=False),
 "M5 GP drift":       dict(cols=["1"],      gp=True),
 "M6 GP drift+prev":  dict(cols=["1","B"],  gp=True),
}
PSD = {"1":1.0,"t":0.25,"B":0.5,"era":0.5}
def design(cols, idx):
    out=[]
    for c in cols:
        if c=="1": out.append(np.ones(len(idx)))
        elif c=="t": out.append(t[idx])
        elif c=="B": out.append(B[idx])
        elif c=="era": out.append((year[idx]>=2013).astype(float))
    return np.column_stack(out)

def grid_evidence(idx, cols, gp):
    """return list of (tau,eta,logevidence, m_beta, S_beta) over grid for subset idx."""
    yy=y[idx]; VV=V[idx]; X=design(cols,idx); n,p=X.shape
    Sig0=np.diag([PSD[c]**2 for c in cols]); Sig0i=np.diag([1/PSD[c]**2 for c in cols])
    Km = rbf(t[idx]) if gp else None
    etas = ETA if gp else np.array([0.0])
    cells=[]
    for tau in TAU:
        for eta in etas:
            Cov = np.diag(VV+tau**2) + (eta**2*Km if gp else 0.0)
            Ci = np.linalg.inv(Cov)
            S = np.linalg.inv(X.T@Ci@X + Sig0i); m = S@(X.T@Ci@yy)
            Marg = X@Sig0@X.T + Cov
            s,ld=np.linalg.slogdet(Marg); sol=np.linalg.solve(Marg,yy)
            le = -0.5*(n*np.log(2*np.pi)+ld+yy@sol) -0.5*(tau/0.5)**2 -(0.5*(eta/0.25)**2 if gp else 0)
            cells.append((tau,eta,le,m,S,Ci,Cov))
    return cells

def fit_report(name, cfg):
    cells=grid_evidence(np.arange(K), cfg["cols"], cfg["gp"])
    le=np.array([c[2] for c in cells]); w=np.exp(le-logsumexp(le))
    rng=np.random.default_rng(0); gi=rng.choice(len(cells),4000,p=w)
    cols=cfg["cols"]; draws=np.array([np.random.default_rng(i).multivariate_normal(cells[g][3],cells[g][4]) for i,g in enumerate(gi)])
    tau_draw=np.array([cells[g][0] for g in gi])
    out={}
    for j,c in enumerate(cols):
        if c in ("t","B","era"):
            x=draws[:,j]; out[c]=(np.median(x),np.quantile(x,.025),np.quantile(x,.975),np.mean(x>0))
    pf0 = 1-np.exp(draws[:,0])  # intercept -> PF for constant-type
    return out, np.median(tau_draw), np.median(pf0), draws, cells

def loo_logpred(cols, gp):
    """exact Gaussian LOO: for each i, p(y_i | y_{-i}) integrated over grid weighted by evidence on y_{-i}."""
    idx=np.arange(K); lp=np.zeros(K)
    for i in idx:
        mi=np.delete(idx,i)
        cells=grid_evidence(mi, cols, gp)       # evidence weights from y_{-i}
        le=np.array([c[2] for c in cells]); w=np.exp(le-logsumexp(le))
        # conditional predictive of y_i given y_{-i} per cell, using full-data joint cov
        yy=y; dens=0.0
        Sig0=np.diag([PSD[c]**2 for c in cols])
        for (tau,eta,_,_,_,_,_),wg in zip(cells,w):
            Kf = rbf(t) if gp else None
            Cov = np.diag(V+tau**2) + (eta**2*Kf if gp else 0.0)
            Marg = design(cols,idx)@Sig0@design(cols,idx).T + Cov
            A=Marg[np.ix_(mi,mi)]; b=Marg[np.ix_([i],mi)]; c0=Marg[i,i]
            sol=np.linalg.solve(A, yy[mi]); mu=(b@sol)[0]
            var=c0-(b@np.linalg.solve(A,b.T))[0,0]
            dens += wg*np.exp(-0.5*np.log(2*np.pi*var)-0.5*(yy[i]-mu)**2/var)
        lp[i]=np.log(dens)
    return lp

def preq_logpred(cols, gp, start=10):
    """prequential: trials ordered by year; from the 'start'-th onward predict from earlier only."""
    order=np.argsort(year); lp=[]
    for r in range(start-1, K):
        i=order[r]; prev=order[:r]
        cells=grid_evidence(prev, cols, gp); le=np.array([c[2] for c in cells]); w=np.exp(le-logsumexp(le))
        Sig0=np.diag([PSD[c]**2 for c in cols]); dens=0.0
        Xall=design(cols,np.arange(K))
        for (tau,eta,_,mb,Sb,_,_),wg in zip(cells,w):
            xi=design(cols,[i])[0]; mu=xi@mb; var=xi@Sb@xi + V[i]+tau**2 + (eta**2 if gp else 0)
            dens+=wg*np.exp(-0.5*np.log(2*np.pi*var)-0.5*(y[i]-mu)**2/var)
        lp.append(np.log(dens))
    return np.array(lp)

def stack(P):
    """P: (K, nmodels) predictive densities -> weights maximizing sum log (P w)."""
    nk=P.shape[1]
    def neg(u):
        w=np.exp(u-logsumexp(u)); return -np.sum(np.log(P@w+1e-300))
    from scipy.optimize import minimize
    best=None
    for s in range(4):
        r=minimize(neg, np.random.default_rng(s).normal(0,1,nk), method="Nelder-Mead",
                   options=dict(maxiter=4000,xatol=1e-6,fatol=1e-8))
        if best is None or r.fun<best.fun: best=r
    w=np.exp(best.x-logsumexp(best.x)); return w/w.sum()

if __name__=="__main__":
    print("Temporal models on 25 assembled trials (approximate reconstruction of Table 10)\n")
    names=list(MODELS); loo={}; preq={}
    for nm in names:
        out,tau,pf0,draws,cells=fit_report(nm,MODELS[nm])
        key=" ".join(f"{c}={out[c][0]:+.3f}[{out[c][1]:+.3f},{out[c][2]:+.3f}];P>0={out[c][3]:.2f}" for c in out)
        extra = f"PF0={pf0:.3f}" if nm.startswith("M0") else ""
        print(f"  {nm:18s} tau={tau:.2f}  {key}  {extra}")
    print("\nComputing LOO and prequential predictive densities ...")
    Ploo=np.column_stack([np.exp(loo_logpred(MODELS[nm]["cols"],MODELS[nm]["gp"])) for nm in names])
    loo_score={nm:np.log(Ploo[:,j]).sum() for j,nm in enumerate(names)}
    wl=stack(Ploo)
    # prequential excludes M2 (era) per paper
    pnames=[nm for nm in names if not nm.startswith("M2")]
    Ppre=np.column_stack([np.exp(preq_logpred(MODELS[nm]["cols"],MODELS[nm]["gp"])) for nm in pnames])
    preq_score={nm:np.log(Ppre[:,j]).sum() for j,nm in enumerate(pnames)}
    wp=stack(Ppre)
    print("\n  %-18s %8s %6s | %10s %6s"%("Model","LOOscore","w_LOO","PreqScore","w_Preq"))
    for j,nm in enumerate(names):
        wpv = wp[pnames.index(nm)] if nm in pnames else float('nan')
        ps  = preq_score[nm] if nm in pnames else float('nan')
        print("  %-18s %8.2f %6.2f | %10s %6s"%(nm, loo_score[nm], wl[j],
              ("%.2f"%ps if nm in pnames else "  --"), ("%.2f"%wpv if nm in pnames else " --")))
