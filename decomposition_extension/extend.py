import os
import numpy as np, pickle, warnings, json; warnings.filterwarnings("ignore")
import arviz as az
from scipy.special import expit
from data import load
from model import get_taylor, build, sample


def main():
    tay = get_taylor()
    t0, t1 = 0.5, 2.5
    def q(x): return f"{np.median(x):.3f} [{np.quantile(x,.025):.3f}, {np.quantile(x,.975):.3f}]; P>0={np.mean(x>0):.2f}"
    specs = [
      ("M3  t+B (paper)", ("t","B"), ("B",),False,0.5, "normal"),
      ("M3D t+B+D", ("t","B","D"),("B","D"), False,0.5, "normal"),
      ("M3D Zeng D=0",("t","B","D"),("B","D"), False, 0.0, "normal"),
      ("M3D Zeng D=1",("t","B","D"),("B","D"), False, 1.0, "normal"),
      ("M3D t4 RE", ("t","B","D"),("B","D"), False, 0.5, "t4"),
      ("M3S t+B+SE",("t","B"),("B",), True, 0.5, "normal"),
      ("M3DS t+B+D+SE", ("t","B","D"), ("B","D"), True, 0.5, "normal"),
      ("M1D t+D", ("t","D"), ("D",), False, 0.5, "normal"),
    ]
    res = {}
    for lab, covs, comp, ss, zd, re in specs:
        df = load(zeng_dent=zd)
        m, names, d = build(df, covs, tay, re=re, comp_vars=comp, ss=ss)
        tr = sample(m)
        P = tr.posterior
        b = P["beta"].values.reshape(-1, len(names))
        co = {n: b[:,j] for j,n in enumerate(names)}
        out = {f"beta_{n}": q(co[n]) for n in names}
        total = 2*co.get("t", 0)
        drift = 2*co["t"] if "t" in co else None
        out["drift"] = q(drift) if drift is not None else "-"
        for v in comp:
            p0 = P[f"pi0_{v}"].values.ravel(); p1 = P[f"pi1_{v}"].values.ravel()
            dpi = expit(p0+p1*t1) - expit(p0+p1*t0)
            c = co[v]*dpi; total = total + c
            out[f"comp_{v}"] = q(c)
            out[f"pi_{v}_2005_2025"] = f"{np.median(expit(p0+p1*t0)):.2f} -> {np.median(expit(p0+p1*t1)):.2f}"
        out["total"] = q(total)
        for v in comp:
            p0 = P[f"pi0_{v}"].values.ravel(); p1 = P[f"pi1_{v}"].values.ravel()
            c = co[v]*(expit(p0+p1*t1)-expit(p0+p1*t0))
            out[f"share_{v}"] = f"{c.mean()/total.mean():.2f}"
        if drift is not None: out["share_drift"] = f"{drift.mean()/total.mean():.2f}"
        s = az.summary(tr, var_names=["beta","tau"])
        out["tau"] = f"{np.median(P['tau']):.3f}"; out["rhat_max"] = round(float(s.r_hat.max()),4)
        out["div"] = int(tr.sample_stats.diverging.sum())
        res[lab] = out
        print("\n==", lab); [print(f"  {k}: {v}") for k,v in out.items()]
    json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "extended_results.json"),"w"), indent=1)


if __name__ == "__main__":
    main()
