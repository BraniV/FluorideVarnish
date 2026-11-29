"""Check 4: continuous comparator = latent annualized control-arm caries burden"""
import numpy as np, warnings; warnings.filterwarnings("ignore")
from data import load
from model import get_taylor
from model_ext import build_ext
from model import sample
from helpers import q, draws, diag, comp_B, T0, T1


def main():
    tay = get_taylor()
    df = load()
    for covs in [("t",), ("t", "B")]:
        m, meta = build_ext(df, covs, tay, burden=True, comp_B=("B" in covs))
        tr = sample(m)
        bt, bC, g1 = draws(tr, "b_t"), draws(tr, "b_C"), draws(tr, "g1")
        drift = 2 * bt
        cC = bC * g1 * (T1 - T0) / meta["sdL"]
        tot = drift + cC
        out = [f"b_t {q(bt)}", f"b_C (per SD burden) {q(bC)}",
               f"burden trend g1 {q(g1)} (x{np.exp(np.median(g1)):.2f} per decade)",
               f"drift {q(drift)}", f"burden component {q(cC)}"]
        if "B" in covs:
            cB = comp_B(tr, draws(tr, "b_B")); tot = tot + cB
            out += [f"b_B {q(draws(tr,'b_B'))}", f"B component {q(cB)}"]
            shares = f"shares burden/B/drift {cC.mean()/tot.mean():.2f}/{cB.mean()/tot.mean():.2f}/{drift.mean()/tot.mean():.2f}"
        else:
            shares = f"shares burden/drift {cC.mean()/tot.mean():.2f}/{drift.mean()/tot.mean():.2f}"
        print(f"== {' + '.join(covs)} + burden")
        for o in out: print("  " + o)
        print(f"  total {q(tot)} | {shares} | {diag(tr, ['b_t','b_C','g1','tau'])}")


if __name__ == "__main__":
    main()
