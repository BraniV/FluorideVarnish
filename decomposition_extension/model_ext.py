"""Extended builder: comparator-coding uncertainty (soft B) and an error-aware, annualized control-burden comparator"""
import numpy as np
import pymc as pm
import pytensor.tensor as pt
from scipy.special import logit

LOG2PI = np.log(2 * np.pi)


def _normlogp(x, mu, sd):
    return -0.5 * LOG2PI - pt.log(sd) - 0.5 * ((x - mu) / sd) ** 2


def build_ext(df, covs, taylor, soft_B=None, burden=False, comp_B=True):
    """covs: subset of ('t','B')
    soft_B: {study: P(B=1)} for arm-level trials whose comparator code is uncertain."""
    soft_B = soft_B or {}
    arm = df[df.kind == "arm"].reset_index(drop=True)
    pf = df[df.kind == "pf"].reset_index(drop=True)
    d = df.set_index("study").loc[list(arm.study) + list(pf.study)].reset_index()
    K, KA = len(d), len(arm)
    t = d.t.values
    Bobs = d.B.values.astype(float)
    soft_idx = np.array([i for i in range(KA) if arm.study[i] in soft_B], dtype=int)
    hard = np.setdiff1d(np.arange(K), soft_idx)
    psoft = np.array([soft_B[arm.study[i]] for i in soft_idx])
    c0, c1 = taylor["c0"].mean(), taylor["c1"].mean()
    sw, sE = taylor["sw"].mean(), taylor["se"].mean()
    miss = np.where(arm.sT.isna())[0]
    logyrs = np.log(d.months.values / 12.0)
    xC_obs = np.log(arm.mC.values) - logyrs[:KA] # observed log annual control burden
    Lbar, sdL = xC_obs.mean(), xC_obs.std()

    with pm.Model() as m:
        b0 = pm.Normal("b0", 0, 1)
        mu = b0 + pt.zeros(K)
        coef = {}
        if "t" in covs:
            coef["t"] = pm.Normal("b_t", 0, 0.25); mu = mu + coef["t"] * t
        useB = "B" in covs
        if useB:
            coef["B"] = pm.Normal("b_B", 0, 0.5)
            Bhard = Bobs.copy(); Bhard[soft_idx] = 0.0
            mu = mu + coef["B"] * Bhard
        if burden:
            g0 = pm.Normal("g0", Lbar, 2.0); g1 = pm.Normal("g1", 0, 1.0)
            sL = pm.HalfNormal("sL", 1.0)
            L = pm.Normal("L", g0 + g1 * t, sL, shape=K) # latent log annual control burden
            coef["C"] = pm.Normal("b_C", 0, 0.5) # per SD of observed burden
            mu = mu + coef["C"] * (L - Lbar) / sdL
        tau = pm.HalfNormal("tau", 0.5)
        u = pm.Normal("u", 0, 1, shape=K)
        theta = mu + tau * u

        # arm-level variances (Taylor-law completion for missing SDs)
        sT2 = pt.as_tensor(np.nan_to_num(arm.sT.values ** 2))
        sC2 = pt.as_tensor(np.nan_to_num(arm.sC.values ** 2))
        if len(miss):
            wm = pm.Normal("w_miss", 0, sw, shape=len(miss))
            eT = pm.Normal("eT_miss", 0, sE, shape=len(miss))
            eC= pm.Normal("eC_miss", 0, sE, shape=len(miss))
            sT2 = pt.set_subtensor(sT2[miss], pt.exp(c0 + c1 * np.log(arm.mT.values[miss]) + wm + eT))
            sC2 = pt.set_subtensor(sC2[miss], pt.exp(c0 + c1 * np.log(arm.mC.values[miss]) + wm + eC))
        DE = pt.ones(KA)
        for i, r in arm.iterrows():
            if isinstance(r.icc, str):
                mu_r, sd_r = (logit(0.20), 0.8) if r.icc == "wang" else (logit(0.05), 1.2)
                lr = pm.Normal(f"logit_icc_{r.study}", mu_r, sd_r)
                DE = pt.set_subtensor(DE[i], 1 + (r.m - 1) * pm.math.invlogit(lr))
        vT = DE * sT2 / (arm.nT.values * arm.mT.values ** 2) + arm.h2.values / 12 / arm.mT.values ** 2
        vC = DE * sC2 / (arm.nC.values * arm.mC.values ** 2) + arm.h2.values / 12 / arm.mC.values ** 2

        lmT, lmC = np.log(arm.mT.values), np.log(arm.mC.values)

        def arm_logp(th, idx):
            if burden:
                Lc = L[idx] + logyrs[idx]
                return (_normlogp(lmT[idx], Lc + th, pt.sqrt(vT[idx])) +
                        _normlogp(lmC[idx], Lc, pt.sqrt(vC[idx])))
            return _normlogp(lmT[idx] - lmC[idx], th, pt.sqrt(vT[idx] + vC[idx]))

        hard_arm = np.array([i for i in range(KA) if i not in set(soft_idx)], dtype=int)
        pm.Potential("arm_hard", pt.sum(arm_logp(theta[hard_arm], hard_arm)))
        if len(pf):
            pm.Normal("z_pf", 1 - pt.exp(theta[KA:]), pf.pf_se.values, observed=pf.pf.values)

        if comp_B:
            p0 = pm.Normal("pi0_B", 0, 2.5); p1 = pm.Normal("pi1_B", 0, 2.5)
            lp = p0 + p1 * t
            lpi1, lpi0 = -pt.softplus(-lp), -pt.softplus(lp)
            pm.Potential("comp_hard", pt.sum(Bobs[hard] * lpi1[hard] + (1 - Bobs[hard]) * lpi0[hard]))
            if len(soft_idx):
                # marginalize the uncertain code: coder weight x comparator model x likelihood
                bB = coef["B"] if useB else 0.0
                l1 = np.log(psoft) + lpi1[soft_idx] + arm_logp(theta[soft_idx] + bB, soft_idx)
                l0 = np.log(1 - psoft) + lpi0[soft_idx] + arm_logp(theta[soft_idx], soft_idx)
                pm.Potential("soft", pt.sum(pt.logaddexp(l1, l0)))
    meta = dict(Lbar=Lbar, sdL=sdL, order=list(d.study))
    return m, meta
