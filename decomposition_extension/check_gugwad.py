"""Check 1: Gugwad in the historical synthesis and the temporal models."""
import numpy as np, warnings; warnings.filterwarnings("ignore")
from data import load
from model import get_taylor, build, sample
from helpers import q, draws, diag, comp_B


def main():
    tay = get_taylor()
    df = load()
    hist = df[df.year <= 2012]
    rng = np.random.default_rng(1)
    print("== Historical synthesis (scale-bridging, normal RE)")
    for lab, d in [("13 trials", hist), ("12 trials, without Gugwad", hist[hist.study != "Gugwad"])]:
        m, names, _ = build(d, (), tay, comp_vars=())
        tr = sample(m)
        b0, tau = draws(tr, "b0"), draws(tr, "tau")
        new = 1 - np.exp(b0 + tau * rng.standard_normal(b0.size))
        print(f"  {lab}: pooled PF {q(1-np.exp(b0))} | tau {np.median(tau):.3f} | "
              f"predictive PF {q(new)} | {diag(tr, ['b0','tau'])}")
    print("== Temporal models, 24 trials without Gugwad")
    d = df[df.study != "Gugwad"]
    for covs, comp in [(("t",), ()), (("t", "B"), ("B",))]:
        m, names, _ = build(d, covs, tay, comp_vars=comp)
        tr = sample(m)
        b = draws(tr, "beta")
        out = {n: q(b[:, j]) for j, n in enumerate(names)}
        if comp:
            out["comparator component 2005-2025"] = q(comp_B(tr, b[:, 1]))
        print(f"  {covs}: {out} | {diag(tr, ['beta','tau'])}")


if __name__ == "__main__":
    main()
