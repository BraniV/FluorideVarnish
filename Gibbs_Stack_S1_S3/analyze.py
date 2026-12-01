"""Assemble the application results of Section 5 from the cached fits in results/."""
import os, json, pickle
import numpy as np
from scipy.stats import norm
from scipy.special import expit
import gibbs as G, predict as PR
from jobs import MODELS, OUT, data

T0, T1, TSTAR = 0.5, 2.5, 2.6
rng = np.random.default_rng(2026)
R = {}


def load(key):
    return pickle.load(open(os.path.join(OUT, key + ".pkl"), "rb"))


def q(x, d=3):
    x = np.asarray(x)
    return f"{np.median(x):.{d}f} [{np.quantile(x, .025):.{d}f}, {np.quantile(x, .975):.{d}f}]"


def qp(x, d=3):
    return q(x, d) + f"; P(>0)={np.mean(np.asarray(x) > 0):.3f}"


df = data()
allst = list(df.study)

# historical
def new_trial_theta(fit, n=40000):
    b0, tau = G.flat(fit["beta"])[:, 0], G.flat(fit["tau"])
    k = rng.integers(0, b0.size, n)
    if fit["re"] == "t4":
        u = tau[k] * np.sqrt(0.5) * rng.standard_t(4, n)
    else:
        u = tau[k] * rng.standard_normal(n)
    return b0[k] + u


hist = {}
for key in ("hist13_normal", "hist13_t4", "hist12_noGugwad"):
    f = load(key)["fit"]
    b0 = G.flat(f["beta"])[:, 0]
    th = new_trial_theta(f)
    hist[key] = dict(pooled_PF=q(1 - np.exp(b0)), tau=float(np.median(f["tau"])),
                     new_PF=q(1 - np.exp(th)), P_benefit=float(np.mean(th < 0)),
                     rhat_b0=float(G.split_rhat(f["beta"][:, :, 0])))
    if key == "hist13_normal":
        names = load(key)["job"]["train"]
        hd = df[df.study.isin(names)].reset_index(drop=True)
        thf = G.flat(f["theta"])
        hist["PF_only_posterior"] = {s: q(1 - np.exp(thf[:, j]), 2) for j, s in enumerate(hd.study)
                                     if hd.kind[j] == "pf"}
R["historical"] = hist

#full temporal fits
full = {mk: load(f"full_{mk}")["fit"] for mk in MODELS}
tab10 = {}
for mk, (covs, gp) in MODELS.items():
    f = full[mk]
    b = G.flat(f["beta"])
    row = dict(tau=round(float(np.median(f["tau"])), 2),
               rhat=float(max([G.split_rhat(f["beta"][:, :, j]) for j in range(b.shape[1])] +
                              [G.split_rhat(f["tau"])])))
    for j, c in enumerate(covs, 1):
        row[c] = qp(b[:, j])
    if mk == "M0":
        row["PF"] = q(1 - np.exp(b[:, 0]))
    tab10[mk] = row

# leave-one-out
Lloo = np.array([[load(f"loo_{mk}_{s}")["lpd"][s] for mk in MODELS] for s in allst])
w_loo = PR.stack_weights(Lloo)
bb = []
r2 = np.random.default_rng(11)
for _ in range(1000):
    bb.append(PR.stack_weights(Lloo, r2.dirichlet(np.ones(len(allst))) * len(allst)))
w_bb = np.mean(bb, axis=0)
# prequential
years = sorted(set(df.year[9:]))
preq_targets = list(df.study[9:])
Lp = []
for s in preq_targets:
    Y = int(df.year[df.study == s].iloc[0])
    Lp.append([load(f"preq_{mk}_{Y}")["lpd"][s] for mk in MODELS])
Lp = np.array(Lp)
w_p = PR.stack_weights(Lp)
w_p_noM2 = PR.stack_weights(np.delete(Lp, 2, axis=1))
for k, mk in enumerate(MODELS):
    tab10[mk].update(LOO=round(float(Lloo[:, k].sum()), 2), w=round(float(w_loo[k]), 2),
                     w_BB=round(float(w_bb[k]), 2), preq=round(float(Lp[:, k].sum()), 2),
                     w_P=round(float(w_p[k]), 2))
R["table10"] = tab10
R["prequential_weights_without_M2"] = dict(zip([m for m in MODELS if m != "M2"], np.round(w_p_noM2, 2).tolist()))
R["n_prequential_trials"] = len(preq_targets)

#decomp
def decomposition(fit, Bvec, tvec):
    b = G.flat(fit["beta"])
    cp = G.flat(G.fit_comparator(tvec, Bvec))
    n = min(len(b), len(cp))
    k1, k2 = rng.permutation(len(b))[:n], rng.permutation(len(cp))[:n]
    b, cp = b[k1], cp[k2]
    pi = lambda t: expit(cp[:, 0] + cp[:, 1] * t)
    drift = b[:, 1] * (T1 - T0)
    comp = b[:, 2] * (pi(T1) - pi(T0))
    tot = drift + comp
    return dict(total=qp(tot), drift=qp(drift), comp=qp(comp), share=round(float(comp.mean() / tot.mean()), 2),
                P_comp_gt_drift=round(float(np.mean(comp > drift)), 2), pi2005=q(pi(T0), 2), pi2025=q(pi(T1), 2),
                comp_median=float(np.median(comp)),
                PF_2005_ordinary=float(np.median(1 - np.exp(b[:, 0] + b[:, 1] * T0))),
                PF_2025_ordinary=float(np.median(1 - np.exp(b[:, 0] + b[:, 1] * T1))),
                PF_2025_organized=float(np.median(1 - np.exp(b[:, 0] + b[:, 1] * T1 + b[:, 2]))))


R["decomposition_M3"] = decomposition(full["M3"], df.B.values, df.t.values)
sens = {}
for key in ("M3_tightB", "M3_wideB", "M3_t4", "M3_noSecondary", "M3_noTurska", "M3_noGhasemi"):
    o = load(key)
    d = df[df.study.isin(o["job"]["train"])]
    b = G.flat(o["fit"]["beta"])
    dd = decomposition(o["fit"], d.B.values, d.t.values)
    sens[key] = dict(beta1=qp(b[:, 1]), betaB=qp(b[:, 2]), share=dd["share"], comp=dd["comp"])
b = G.flat(full["M3"]["beta"])
sens["primary"] = dict(beta1=qp(b[:, 1]), betaB=qp(b[:, 2]), share=R["decomposition_M3"]["share"])
sens["M1_t4_slope"] = qp(G.flat(load("M1_t4")["fit"]["beta"])[:, 1])
R["table13"] = sens

#var mponents under M1 and M3
vc = {}
for mk in ("M1", "M3"):
    f = full[mk]
    dat = G.prepare(df, MODELS[mk][0])
    names = [dat["names"][dat["ia"][j]] for j in dat["clus"]]
    rho = G.flat(f["rho"])
    vc[mk] = {n: round(float(np.median(rho[:, j])), 2) for j, n in enumerate(names)}
    mnames = [dat["names"][dat["ia"][j]] for j in dat["miss"]]
    sT, sC = G.flat(f["sT"]), G.flat(f["sC"])
    for j, n in enumerate(mnames):
        vc[mk][n + "_SD"] = (q(sT[:, j], 1), q(sC[:, j], 1))
R["variance_components"] = vc

#chronological validation
chrono = {}
for cut in (2012, 2019):
    later = list(df.study[df.year > cut])
    row = {}
    for mk in MODELS:
        o = load(f"chrono_{mk}_{cut}")
        lpd = sum(o["lpd"][s] for s in later)
        inside = 0
        for s in later:
            r_ = df[df.study == s].iloc[0]
            yobs = np.log(r_.mT / r_.mC) if r_.kind == "arm" else np.nan
            lo, hi = o["pred"][s][2], o["pred"][s][4]
            inside += int(lo <= yobs <= hi)
        row[mk] = dict(score=round(lpd, 2), in50=inside, n=len(later))
    trn = list(df.study[df.year <= cut])
    Lw = np.array([[load(f"wloo{cut}_{mk}_{s}")["lpd"][s] for mk in MODELS] for s in trn])
    row["within_era_LOO_weights"] = dict(zip(MODELS, np.round(PR.stack_weights(Lw), 2).tolist()))
    chrono[cut] = row
R["chrono"] = chrono

#pred for 2026
def model_pred(mk, Bstar, n=20000):
    covs, gp = MODELS[mk]
    dat = G.prepare(df, covs, gp)
    f = full[mk]
    dr = PR.draws_for_prediction(f, n=n, seed=5)
    vals = {"t": TSTAR, "B": Bstar, "E": 1.0}
    x = np.r_[1.0, [vals[c] for c in covs]]
    m = PR.latent_mean(dr, dat, x, TSTAR, rng)
    return m + np.sqrt(PR.re_var(dr, rng)) * rng.standard_normal(m.size)


def stacked(weights, Bstar, n=40000):
    out = []
    for k, mk in enumerate(MODELS):
        nk = int(round(weights[k] * n))
        if nk:
            d = model_pred(mk, Bstar)
            out.append(rng.choice(d, nk))
    return np.concatenate(out)


Z = norm.ppf(0.975)
c0, c1 = G.C0, G.C1


def power(theta, n, mC=2.0):
    mT = mC * np.exp(theta)
    se = np.sqrt(np.exp(c0) * mT ** c1 / (n * mT ** 2) + np.exp(c0) * mC ** c1 / (n * mC ** 2))
    return norm.cdf(-Z - theta / se)# significant reduction


def n_for(theta, target=0.8):
    for n in range(10, 20001, 10):
        if power(theta, n) >= target:
            return n


pred = {}
for wl, w in (("LOO", w_loo), ("prequential", w_p)):
    pred[wl] = {}
    for Bstar, lab in ((0, "ordinary care"), (1, "organized prevention")):
        th = stacked(w, Bstar)
        pf = 1 - np.exp(th)
        med = np.median(th)
        n80 = n_for(med)
        pred[wl][lab] = dict(PF=q(100 * pf, 1), P_benefit=round(float(np.mean(pf > 0)), 2),
                             P_PF_gt_20=round(float(np.mean(pf > 0.2)), 2), n80_at_median=n80,
                             assurance_at_n80=round(float(power(th, n80).mean()), 2),
                             table={n: (round(float(power(med, n)), 2), round(float(power(th, n).mean()), 2))
                                    for n in (100, 200, 400, 800)})
        nh = n_for(np.log(0.6))
        pred[wl][lab]["n80_hist40"] = nh
        pred[wl][lab]["assurance_at_n80_hist40"] = round(float(power(th, nh).mean()), 2)
R["prediction_2026"] = pred

json.dump(R, open(os.path.join(OUT, "application.json"), "w"), indent=1, default=str)
print(json.dumps(R, indent=1, default=str))
