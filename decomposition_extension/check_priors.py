"""prior sensitivity for the new coefficients in the t + B + D + SE model"""
import numpy as np, warnings; warnings.filterwarnings("ignore")
from scipy.special import expit
from data import load
from model import get_taylor, build, sample
from helpers import q, draws, diag, comp_B, T0, T1


def main():
    tay = get_taylor()
    df = load()
    for lab, ps in [("half-width priors (D 0.25, SE 0.5)", {"D": 0.25, "ss": 0.5}),
                    ("primary priors (D 0.5, SE 1.0)", {"D": 0.5, "ss": 1.0}),
                    ("double-width priors (D 1.0, SE 2.0)", {"D": 1.0, "ss": 2.0})]:
        m, names, d = build(df, ("t", "B", "D"), tay, comp_vars=("B", "D"), ss=True, prior_sd=ps)
        tr = sample(m)
        b = draws(tr, "beta"); co = dict(zip(names, b.T))
        cB = comp_B(tr, co["B"])
        p0, p1 = draws(tr, "pi0_D"), draws(tr, "pi1_D")
        cD = co["D"] * (expit(p0 + p1 * T1) - expit(p0 + p1 * T0))
        tot = 2 * co["t"] + cB + cD
        print(f"== {lab}")
        print(f" comparator {q(cB)} | dentition {q(cD)} | beta_S {q(co['ss'], 2)}")
        print(f" shares B/D/drift {cB.mean()/tot.mean():.2f}/{cD.mean()/tot.mean():.2f}/{2*co['t'].mean()/tot.mean():.2f} | {diag(tr, ['beta','tau'])}")


if __name__ == "__main__":
    main()
