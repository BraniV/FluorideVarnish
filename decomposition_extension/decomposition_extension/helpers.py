import numpy as np
from scipy.special import expit
import arviz as az

T0, T1 = 0.5, 2.5   # 2005, 2025


def q(x, d=3):
    x = np.asarray(x)
    return f"{np.median(x):.{d}f} [{np.quantile(x,.025):.{d}f}, {np.quantile(x,.975):.{d}f}]; P>0={np.mean(x>0):.2f}"

def draws(tr, v):
    return tr.posterior[v].values.reshape(-1, *tr.posterior[v].shape[2:])

def diag(tr, vars_):
    s = az.summary(tr, var_names=vars_)
    return f"rhat_max={s.r_hat.max():.4f}, div={int(tr.sample_stats.diverging.sum())}"
def comp_B(tr, bB):
    p0, p1 = draws(tr, "pi0_B"), draws(tr, "pi1_B")
    return bB * (expit(p0 + p1 * T1) - expit(p0 + p1 * T0))
