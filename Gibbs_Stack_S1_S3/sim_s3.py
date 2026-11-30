"""S3: Bayesian variance completion (self-contained).
Does including incompletely-reported trials improve the calendar slope? Validates meta19 Table S3:
Bayesian completion (BC) lowers RMSE of beta1 vs complete-case (CC) and keeps ~0.95 coverage;
ignoring clustering (naive) undercovers. True beta1=0.08."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import metareg_grid
from scipy.special import expit, logit

B0, B1, TAU = -0.5, 0.08, 0.26
C0, C1, SW, SE = np.log(4.7), 0.91, 0.82, 0.40     # hierarchical Taylor law
YEARS = np.r_[np.linspace(1980,2012,10), np.linspace(2014,2025,6)]
T = (YEARS-2000)/10
N_IND, N_CL, MCL = 200, 320, 80                    # per-arm n; cluster: 4x80
CLUST = [10,11,12]; NOSD = [13]; INCOMPLETE = CLUST+NOSD
GEN_LOGIT_MED, GEN_LOGIT_SD = logit(0.05), 1.2

def taylor_sd(xbar, rng, w): return np.sqrt(np.exp(C0 + C1*np.log(xbar) + w + rng.normal(0,SE)))

def gen(rng, icc_law="generic"):
    u = rng.normal(0,TAU,16); theta = B0 + B1*T + u
    xC = rng.uniform(1.5,4.0,16); xT = xC*np.exp(theta)
    w = rng.normal(0,SW,16)
    sT = np.array([taylor_sd(xT[i],rng,w[i]) for i in range(16)])
    sC = np.array([taylor_sd(xC[i],rng,w[i]) for i in range(16)])
    nT = np.full(16,float(N_IND)); nC = nT.copy()
    DE = np.ones(16); rho_true=np.zeros(16)
    for i in CLUST:
        nT[i]=nC[i]=N_CL
        if icc_law=="generic": rho_true[i]=expit(rng.normal(GEN_LOGIT_MED,GEN_LOGIT_SD))
        else: rho_true[i]=rng.uniform(0.15,0.35)
        DE[i]=1+(MCL-1)*rho_true[i]
    Varm = sT**2/(nT*xT**2) + sC**2/(nC*xC**2)
    V_true = DE*Varm
    y = theta + rng.normal(0,np.sqrt(V_true))
    return dict(y=y,xT=xT,xC=xC,sT=sT,sC=sC,nT=nT,nC=nC,Varm=Varm)

def Xmat(idx): return np.column_stack([np.ones(len(idx)), T[idx]])

def fit_b1(y,V,idx,rng,ndraw=400):
    b,_ = metareg_grid(y[idx], V[idx], Xmat(idx), prior_sd=[1,0.25], ndraw=ndraw, rng=rng)
    return b[:,1]

def recon_known(d):  # V reconstruction for fully/known trials (DE=1)
    V = d["Varm"].copy()
    # no-SD trial: Taylor prediction (mean law, no w/e)
    for i in NOSD:
        sT2 = np.exp(C0+C1*np.log(d["xT"][i])); sC2 = np.exp(C0+C1*np.log(d["xC"][i]))
        V[i] = sT2/(d["nT"][i]*d["xT"][i]**2) + sC2/(d["nC"][i]*d["xC"][i]**2)
    return V

def run(reps=160, icc_law="generic", seed=0):
    rng = np.random.default_rng(seed)
    res = {m:{"pt":[], "cov":[]} for m in ["CC","naive","SI","BC"]}
    complete_idx = [i for i in range(16) if i not in INCOMPLETE]
    for _ in range(reps):
        d = gen(rng, icc_law); y = d["y"]; Vk = recon_known(d)
        # CC
        b = fit_b1(y, Vk, complete_idx, rng); res["CC"]["pt"].append(b.mean()); lo,hi=np.quantile(b,[.025,.975]); res["CC"]["cov"].append(int(lo<=B1<=hi))
        # naive: cluster DE=1
        Vn = Vk.copy()
        b = fit_b1(y, Vn, list(range(16)), rng); res["naive"]["pt"].append(b.mean()); lo,hi=np.quantile(b,[.025,.975]); res["naive"]["cov"].append(int(lo<=B1<=hi))
        # SI: cluster rho=0.05
        Vs = Vk.copy()
        for i in CLUST: Vs[i] = d["Varm"][i]*(1+(MCL-1)*0.05)
        b = fit_b1(y, Vs, list(range(16)), rng); res["SI"]["pt"].append(b.mean()); lo,hi=np.quantile(b,[.025,.975]); res["SI"]["cov"].append(int(lo<=B1<=hi))
        # BC: integrate rho (generic prior) and missing SD (Taylor predictive) via MC completions
        draws=[]
        for _c in range(15):
            Vb = d["Varm"].copy()
            for i in CLUST:
                rho = expit(rng.normal(GEN_LOGIT_MED,GEN_LOGIT_SD)); Vb[i]=d["Varm"][i]*(1+(MCL-1)*rho)
            for i in NOSD:
                sT2=np.exp(C0+C1*np.log(d["xT"][i])+rng.normal(0,SW)+rng.normal(0,SE))
                sC2=np.exp(C0+C1*np.log(d["xC"][i])+rng.normal(0,SW)+rng.normal(0,SE))
                Vb[i]=sT2/(d["nT"][i]*d["xT"][i]**2)+sC2/(d["nC"][i]*d["xC"][i]**2)
            draws.append(fit_b1(y, Vb, list(range(16)), rng, ndraw=300))
        b = np.concatenate(draws); res["BC"]["pt"].append(b.mean()); lo,hi=np.quantile(b,[.025,.975]); res["BC"]["cov"].append(int(lo<=B1<=hi))
    rmse = {m: np.sqrt(np.mean((np.array(res[m]["pt"])-B1)**2)) for m in res}
    cov  = {m: np.mean(res[m]["cov"]) for m in res}
    red = 100*(1 - rmse["BC"]/rmse["CC"])
    return rmse, cov, red

if __name__ == "__main__":
    for law,label in [("generic","correct models"),("high","ICC ~ U(0.15,0.35) [misspecified]")]:
        rmse,cov,red = run(reps=160, icc_law=law, seed={'generic':1,'high':2}[law])
        print(f"== {label} ==")
        print("   RMSE : " + "  ".join(f"{m} {rmse[m]:.4f}" for m in ["CC","naive","SI","BC"]))
        print("   cover: " + "  ".join(f"{m} {cov[m]:.3f}"  for m in ["CC","naive","SI","BC"]))
        print(f"   BC reduces RMSE vs CC by {red:.0f}%   (paper: 14% correct; 11-17% misspecified)")
