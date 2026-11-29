"""how much do the comparator results change if Tagliaferro is coded B = 0"""
import numpy as np, warnings; warnings.filterwarnings("ignore")
from data import load
from model import get_taylor, build, sample
from helpers import q, draws, diag, comp_B
from check_assurance import predictive, power, n_for, TSTAR


def main():
    tay = get_taylor()
    rng = np.random.default_rng(7)
    for lab, recode in [("Tagliaferro B = 1 (manuscript)", False), ("Tagliaferro B = 0 (Cochrane)", True)]:
        df = load()
        if recode:
            df.loc[df.study == "Tagliaferro", "B"] = 0
        print(f"\n{lab}")
        tr3 = sample(build(df, ("t", "B"), tay, comp_vars=("B",))[0])
        b = draws(tr3, "beta"); c = comp_B(tr3, b[:, 1]); tot = 2 * b[:, 0] + c
        print(f" M3: b_t {q(b[:,0])} | b_B {q(b[:,1])}")
        print(f" comparator component {q(c)} | total {q(tot)} | share {c.mean()/tot.mean():.2f} | {diag(tr3, ['beta','tau'])}")
        tr1 = sample(build(df, ("t",), tay, comp_vars=())[0])
        tr4 = sample(build(df, ("B",), tay, comp_vars=())[0])
        print(f"  M4 (prevention only): b_B {q(draws(tr4,'beta')[:,0])}")
        for Bstar, nm in [(0, "ordinary care"), (1, "organized prevention")]:
            th = predictive(tr1, tr4, 0.28, Bstar, rng)
            pf = 1 - np.exp(th)
            print(f"  2026 prediction, {nm}: median PF {100*np.median(pf):.1f}%, P(PF>0) {np.mean(pf>0):.2f}, "
                  f"n/arm for 80% power at median {n_for(0.8, np.median(th), 2.0, tay)}, "
                  f"assurance of 190/arm trial {power(th, 190, 2.0, tay, False).mean():.2f}")


if __name__ == "__main__":
    main()
