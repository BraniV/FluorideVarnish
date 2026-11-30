"""Chronological validation (meta19 Sec 5.4): fit each model to trials up to a cutoff year,
score the sum of log predictive densities for all later trials."""
import numpy as np, sys, os
sys.path.insert(0,'.')
import temporal as TP
from scipy.special import logsumexp

def chrono(cols, gp, cutoff):
    d=TP.d; year=d["year"]; y=d["y"]; V=d["V"]; t=d["t"]
    train=np.where(year<=cutoff)[0]; test=np.where(year>cutoff)[0]
    cells=TP.grid_evidence(train, cols, gp); le=np.array([c[2] for c in cells]); w=np.exp(le-logsumexp(le))
    Sig0=np.diag([TP.PSD[c]**2 for c in cols]); tot=0.0
    for i in test:
        dens=0.0
        for (tau,eta,_,mb,Sb,_,_),wg in zip(cells,w):
            xi=TP.design(cols,[i])[0]; mu=xi@mb; var=xi@Sb@xi+V[i]+tau**2+(eta**2 if gp else 0)
            dens+=wg*np.exp(-0.5*np.log(2*np.pi*var)-0.5*(y[i]-mu)**2/var)
        tot+=np.log(dens)
    return tot, len(test)

print("Chronological validation: fit <= cutoff, predict later (higher = better)\n")
for cutoff in (2012, 2019):
    print(f"-- cutoff {cutoff} --")
    for nm in TP.MODELS:
        sc,nt=chrono(TP.MODELS[nm]["cols"], TP.MODELS[nm]["gp"], cutoff)
        print(f"   {nm:18s} score {sc:7.2f}  (predicting {nt} later trials)")
