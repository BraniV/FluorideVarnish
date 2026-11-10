"""Check 2 for assurance of a new trial reproduced and corrected."""
import numpy as np, warnings; warnings.filterwarnings("ignore")
from scipy.stats import norm
from data import load
from model import get_taylor, build, sample
from helpers import draws

TSTAR = 2.6  # 2026
Z = norm.ppf(0.975)


def predictive(tr_m1, tr_m4, w_m1, Bstar, rng, ndraw=40000):
    out = []
    for tr, w, kind in [(tr_m1, w_m1, "t"), (tr_m4, 1 - w_m1, "B")]:
        k = int(round(w * ndraw))
        b0, b, tau = draws(tr, "b0"), draws(tr, "beta")[:, 0], draws(tr, "tau")
        idx = rng.integers(0, b0.size, k)
        mu = b0[idx] + b[idx] * (TSTAR if kind == "t" else Bstar)
        out.append(mu + tau[idx] * rng.standard_normal(k))
    return np.concatenate(out)


def se_logratio(theta, n, mC, tay):
    c0, c1 = tay["c0"].mean(), tay["c1"].mean()
    mT = mC * np.exp(theta)
    sd2 = lambda m: np.exp(c0) * m ** c1
    return np.sqrt(sd2(mT) / (n * mT ** 2) + sd2(mC) / (n * mC ** 2))


def power(theta, n, mC, tay, two_sided=True):
    se = se_logratio(theta, n, mC, tay)
    benefit = norm.cdf(-Z - theta / se) # significant reduction
    return benefit + (norm.cdf(-Z + theta / se) if two_sided else 0.0)


def n_for(target, theta, mC, tay, two_sided=True):
    for n in range(10, 20001, 10):
        if power(theta, n, mC, tay, two_sided) >= target:
            return n
    return None


def main():
    tay = get_taylor()
    df = load()
    rng = np.random.default_rng(2026)
    tr1 = sample(build(df, ("t",), tay, comp_vars=())[0])
    tr4 = sample(build(df, ("B",), tay, comp_vars=())[0])
    th_hist = np.log(1 - 0.40)
    mC_unc = np.exp(np.log(2.0) + 0.35 * rng.standard_normal(40000))  # control mean
    for wlab, w in [("LOO weights 0.28/0.72", 0.28), ("prequential weights 0.45/0.55", 0.45)]:
        print(f"\n===== {wlab}")
        for Bstar, lab in [(0, "ordinary care"), (1, "organized prevention")]:
            th = predictive(tr1, tr4, w, Bstar, rng)
            med = np.median(th)
            pf = 1 - np.exp(th)
            print(f"\n-- {lab}: predictive PF median {100*np.median(pf):.1f}% "
                  f"[{100*np.quantile(pf,.025):.1f}%, {100*np.quantile(pf,.975):.1f}%]; "
                  f"P(PF>0)={np.mean(pf>0):.2f} (ceiling of one-sided assurance)")
            n80 = n_for(0.8, med, 2.0, tay); n80h = n_for(0.8, th_hist, 2.0, tay)
            print(f"   n/arm for 80% power: at predictive median {n80}; at historical PF 40% {n80h}")
            print("   n | power@median (2-sided, paper) | assurance 2-sided (paper) | assurance 1-sided "
                  "| assurance 1-sided, control mean uncertain | power@40% | assurance at n powered for 40%")
            rows = [100, 200, 400, 800, 1600]
            for n in rows:
                a2 = power(th, n, 2.0, tay).mean()
                a1 = power(th, n, 2.0, tay, False).mean()
                a1u = power(th, n, mC_unc[:th.size], tay, False).mean()
                print(f"   {n:5d} | {power(med, n, 2.0, tay):.2f} | {a2:.2f} | {a1:.2f} | {a1u:.2f} | "
                      f"{power(th_hist, n, 2.0, tay):.2f} |")
            print(f"   trial powered at 80% for PF 40% (n={n80h}/arm): one-sided assurance "
                  f"{power(th, n80h, 2.0, tay, False).mean():.2f}")


if __name__ == "__main__":
    main()
