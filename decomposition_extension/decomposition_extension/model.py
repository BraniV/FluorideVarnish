"""hierarchical log-ratio meta-regression with scale bridging, Taylor-law SD completion, ICC priors and rounding variance"""
import os
import pickle
import numpy as np
import pymc as pm
import pytensor.tensor as pt
from scipy.special import logit
from data import load

RNG = 20261109
HERE = os.path.dirname(os.path.abspath(__file__))


def get_taylor(df=None):
    """Fit the hierarchical Taylor law once and cache it as taylor.pkl next to this file."""
    path = os.path.join(HERE, "taylor.pkl")
    if os.path.exists(path):
        return pickle.load(open(path, "rb"))
    post, _ = fit_taylor(load() if df is None else df)
    pickle.dump(post, open(path, "wb"))
    return post


def fit_taylor(df):
    a = df[(df.kind == "arm") & df.sT.notna()]
    lx = np.log(np.r_[a.mT.values, a.mC.values])
    ls2 = np.log(np.r_[a.sT.values, a.sC.values] ** 2)
    k = len(a)
    sid = np.r_[np.arange(k), np.arange(k)]
    with pm.Model():
        c0 = pm.Flat("c0"); c1 = pm.Flat("c1")
        sw = pm.HalfCauchy("sw", 1.0); se = pm.HalfCauchy("se", 1.0)
        w = pm.Normal("w", 0, sw, shape=k)
        pm.Normal("obs", c0 + c1 * lx + w[sid], se, observed=ls2)
        tr = pm.sample(2000, tune=2000, chains=4, random_seed=RNG, progressbar=False,
                       target_accept=0.95)
    post = {v: tr.posterior[v].values.ravel() for v in ["c0", "c1", "sw", "se"]}
    return post, k


def build(df, covs, taylor, re="normal", comp_vars=("B",), ss=False, B_override=None, prior_sd=None):
    arm = df[df.kind == "arm"].reset_index(drop=True)
    pf = df[df.kind == "pf"].reset_index(drop=True)
    order = list(arm.study) + list(pf.study)
    d = df.set_index("study").loc[order].reset_index()
    if B_override is not None:
        d["B"] = d.study.map(B_override).fillna(d.B)
    K, KA = len(d), len(arm)
    X = np.column_stack([np.ones(K)] + [d[c].values.astype(float) for c in covs])
    if ss: # small-study term: plug-in SE, centered
        se_plug = plug_se(d, taylor)
        X = np.column_stack([X, se_plug - se_plug.mean()])
    y = np.log(arm.mT / arm.mC).values
    c0, c1 = taylor["c0"].mean(), taylor["c1"].mean()
    sw, sE = taylor["sw"].mean(), taylor["se"].mean()
    miss = np.where(arm.sT.isna())[0]
    with pm.Model() as m:
        beta0 = pm.Normal("b0", 0, 1)
        names = list(covs) + (["ss"] if ss else [])
        sds = [0.5 if c in ("B", "D", "E") else 0.25 for c in covs] + ([1.0] if ss else [])
        if prior_sd: # optional override, e.g. {"D": 1.0, "ss": 2.0}
            sds = [prior_sd.get(n, s_) for n, s_ in zip(names, sds)]
        beta = pm.Normal("beta", 0, np.array(sds), shape=len(names)) if names else None
        tau = pm.HalfNormal("tau", 0.5)
        mu = beta0 + (pt.dot(X[:, 1:], beta) if names else 0)
        if re == "normal":
            u = pm.Normal("u", 0, 1, shape=K)
            theta = mu + tau * u
        else:
            u = pm.StudentT("u", nu=4, mu=0, sigma=1, shape=K)
            theta = mu + tau * np.sqrt(0.5) * u
        # arm-level variances
        sT2 = arm.sT.values ** 2; sC2 = arm.sC.values ** 2
        sT2 = pt.as_tensor(np.nan_to_num(sT2)); sC2 = pt.as_tensor(np.nan_to_num(sC2))
        if len(miss):
            wm = pm.Normal("w_miss", 0, sw, shape=len(miss))
            eT = pm.Normal("eT_miss", 0, sE, shape=len(miss))
            eC = pm.Normal("eC_miss", 0, sE, shape=len(miss))
            lT = c0 + c1 * np.log(arm.mT.values[miss]) + wm + eT
            lC = c0 + c1 * np.log(arm.mC.values[miss]) + wm + eC
            sT2 = pt.set_subtensor(sT2[miss], pt.exp(lT))
            sC2 = pt.set_subtensor(sC2[miss], pt.exp(lC))
        DE = pt.ones(KA)
        for i, r in arm.iterrows():
            if r.icc is not None and isinstance(r.icc, str):
                mu_r, sd_r = (logit(0.20), 0.8) if r.icc == "wang" else (logit(0.05), 1.2)
                lr = pm.Normal(f"logit_icc_{r.study}", mu_r, sd_r)
                DE = pt.set_subtensor(DE[i], 1 + (r.m - 1) * pm.math.invlogit(lr))
        V = DE * (sT2 / (arm.nT.values * arm.mT.values ** 2) +
                  sC2 / (arm.nC.values * arm.mC.values ** 2))
        V = V + arm.h2.values / 12 * (1 / arm.mT.values ** 2 + 1 / arm.mC.values ** 2)
        pm.Normal("y_arm", theta[:KA], pt.sqrt(V), observed=y)
        if len(pf):
            pm.Normal("z_pf", 1 - pt.exp(theta[KA:]), pf.pf_se.values, observed=pf.pf.values)
        #comparator/composition models
        for v in comp_vars:
            p0 = pm.Normal(f"pi0_{v}", 0, 2.5); p1 = pm.Normal(f"pi1_{v}", 0, 2.5)
            vals = d[v].values.astype(float)
            # fractional codes (Zeng D=0.5) enter as a Bernoulli log-likelihood with soft labels
            lp = p0 + p1 * d.t.values
            pm.Potential(f"lik_{v}", pt.sum(vals * (-pt.softplus(-lp)) +
                                            (1 - vals) * (-pt.softplus(lp))))
    return m, names, d


def plug_se(d, taylor):
    c0, c1 = taylor["c0"].mean(), taylor["c1"].mean()
    out = []
    for _, r in d.iterrows():
        if r.kind == "pf":
            out.append(r.pf_se / max(1 - r.pf, 0.05) if r.pf < 1 else r.pf_se / 0.5)
            continue
        sT = r.sT if np.isfinite(r.sT) else np.exp(0.5 * (c0 + c1 * np.log(r.mT)))
        sC = r.sC if np.isfinite(r.sC) else np.exp(0.5 * (c0 + c1 * np.log(r.mC)))
        de = 1 + (r.m - 1) * (0.20 if r.icc == "wang" else 0.05) if r.m > 1 else 1
        out.append(np.sqrt(de * (sT ** 2 / (r.nT * r.mT ** 2) + sC ** 2 / (r.nC * r.mC ** 2))))
    return np.array(out)


def sample(m, draws=3000):
    with m:
        return pm.sample(draws, tune=2000, chains=4, random_seed=RNG, progressbar=False,
                         target_accept=0.97)
