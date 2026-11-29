import numpy as np, pickle, warnings; warnings.filterwarnings("ignore")
from scipy.special import expit
from data import load
from model import get_taylor, build, sample, plug_se


def main():
    tay = get_taylor()
    def q(x): return f"{np.median(x):.3f} [{np.quantile(x,.025):.3f}, {np.quantile(x,.975):.3f}]; P>0={np.mean(x>0):.2f}"
    for lab, drop in [("no Gugwad", ["Gugwad"]), ("arm-level only (no PF trials)", ["Holm","Borutta","Hardman","Gugwad"])]:
        df = load(); df = df[~df.study.isin(drop)]
        m, names, d = build(df, ("t","B"), tay, comp_vars=("B",), ss=True)
        tr = sample(m); P = tr.posterior
        b = P["beta"].values.reshape(-1, len(names))
        p0=P["pi0_B"].values.ravel(); p1=P["pi1_B"].values.ravel()
        comp = b[:,1]*(expit(p0+p1*2.5)-expit(p0+p1*.5))
        print(lab, "| t:", q(b[:,0]), "| B:", q(b[:,1]), "| ss:", q(b[:,2]), "| comp:", q(comp), "| div", int(tr.sample_stats.diverging.sum()))
    df = load(); m,n,d = build(df,("t","B"),tay,comp_vars=(),ss=False)
    print(np.round(plug_se(d,tay),2), list(d.study))


if __name__ == "__main__":
    main()
