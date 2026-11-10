"""Check 3: uncertainty in the comparator code B"""
import numpy as np, warnings; warnings.filterwarnings("ignore")
from data import load, AMBIGUOUS_B
from model import get_taylor, build, sample
from model_ext import build_ext
from helpers import q, draws, diag, comp_B


def summarize(tr, lab):
    bt, bB = draws(tr, "b_t"), draws(tr, "b_B")
    c = comp_B(tr, bB); tot = 2 * bt + c
    print(f"  {lab}: b_t {q(bt)} | b_B {q(bB)} | comparator {q(c)} | share {c.mean()/tot.mean():.2f} | "
          f"{diag(tr, ['b_t','b_B','tau'])}")


def main():
    tay = get_taylor()
    df = load()
    print("== (a) hard codes (should match M3: b_t 0.045, b_B 0.220, comparator 0.125)")
    summarize(sample(build_ext(df, ("t", "B"), tay)[0]), "hard codes")
    print(f"== (b) ambiguous codes marginalized: {AMBIGUOUS_B}")
    summarize(sample(build_ext(df, ("t", "B"), tay, soft_B=AMBIGUOUS_B)[0]), "soft codes")
    print("== (c) leave one B = 1 trial out (M3)")
    for s in df[df.B == 1].study:
        d = df[df.study != s]
        m, names, _ = build(d, ("t", "B"), tay, comp_vars=("B",))
        tr = sample(m)
        b = draws(tr, "beta"); c = comp_B(tr, b[:, 1]); tot = 2 * b[:, 0] + c
        print(f"  without {s:14s}: b_B {q(b[:,1])} | comparator {q(c)} | share {c.mean()/tot.mean():.2f}")


if __name__ == "__main__":
    main()
