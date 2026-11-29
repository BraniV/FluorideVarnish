import numpy as np, pickle, warnings; warnings.filterwarnings("ignore")
import logging; logging.getLogger("pymc").setLevel(logging.ERROR)
import arviz as az
from data import load
from model import get_taylor, fit_taylor, build, sample


def main():
    df = load()
    tay = get_taylor(df); k = 18
    print("Taylor law on", k, "trials:", {v: round(float(np.mean(x)),3) for v,x in tay.items()})
    def q(x): return f"{np.median(x):.3f} [{np.quantile(x,.025):.3f}, {np.quantile(x,.975):.3f}]; P>0={np.mean(x>0):.3f}"
    for covs in [("t",), ("t","B")]:
        m, names, d = build(df, covs, tay, comp_vars=())
        tr = sample(m)
        b = tr.posterior["beta"].values.reshape(-1, len(names))
        print(covs, {n: q(b[:,j]) for j,n in enumerate(names)}, "tau", round(float(np.median(tr.posterior["tau"])),3),
              "rhat max", float(az.summary(tr, var_names=["beta","tau"])["r_hat"].max()), "div", int(tr.sample_stats.diverging.sum()))


if __name__ == "__main__":
    main()
