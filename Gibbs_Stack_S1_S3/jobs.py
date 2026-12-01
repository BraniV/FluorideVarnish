import os, sys, pickle, itertools
import numpy as np
from multiprocessing import Pool
import fv_data, gibbs as G, predict as PR

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
os.makedirs(OUT, exist_ok=True)

MODELS = {  # name: (covariates, Gaussian-process drift)
    "M0": ((), False), "M1": (("t",), False), "M2": (("E",), False), "M3": (("t", "B"), False),
    "M4": (("B",), False), "M5": ((), True), "M6": (("B",), True)}
FULL = dict(n_iter=8000, burn=2000) #four chains of 8000, first 2000 discarded
REFIT = dict(n_iter=3000, burn=1000) # held-out refits (LOO, prequential, chronological)


def data():
    df = fv_data.load()
    df["E"] = (df.year >= 2013).astype(float)
    return df.sort_values(["year", "study"]).reset_index(drop=True)


def run_job(job):
    key = job["key"]
    path = os.path.join(OUT, key + ".pkl")
    if os.path.exists(path):
        return key
    df = data()
    train = df[df.study.isin(job["train"])].reset_index(drop=True)
    covs, gp = job["covs"], job["gp"]
    dat = G.prepare(train, covs, gp)
    if job.get("prior_sd"):
        for c, sd in job["prior_sd"].items():
            dat["prior_sd"][1 + list(covs).index(c)] = sd
    it = FULL if job["size"] == "full" else REFIT
    fit = G.fit(dat, re=job.get("re", "normal"), seed=job.get("seed", 1), **it)
    res = dict(job=job)
    if job["size"] == "full":
        res["fit"] = fit
    if job.get("targets"):
        tg = df[df.study.isin(job["targets"])]
        res["lpd"] = {r.study: PR.log_pred_density(fit, dat, r, covs, seed=7) for r in tg.itertuples()}
        res["pred"] = {r.study: np.quantile(PR.predictive_draws(fit, dat, r, covs, seed=8),
                                            [.025, .1, .25, .5, .75, .9, .975])
                       for r in tg.itertuples()}
    pickle.dump(res, open(path, "wb"))
    return key


def build_jobs():
    df = data()
    allst = list(df.study)
    jobs = []
    for mk, (covs, gp) in MODELS.items():
        base = dict(covs=covs, gp=gp)
        jobs.append(dict(base, key=f"full_{mk}", train=allst, size="full"))
        for s in allst:   # leave-one-out
            jobs.append(dict(base, key=f"loo_{mk}_{s}", train=[x for x in allst if x != s],
                             targets=[s], size="refit"))
        for Y in sorted(set(df.year[9:])): # prequential: trials from the tenth onward
            jobs.append(dict(base, key=f"preq_{mk}_{Y}", train=list(df.study[df.year < Y]),
                             targets=list(df.study[df.year == Y]), size="refit"))
        for cut in (2012, 2019): # chronological validation and within-era LOO
            tr = list(df.study[df.year <= cut])
            jobs.append(dict(base, key=f"chrono_{mk}_{cut}", train=tr,
                             targets=list(df.study[df.year > cut]), size="refit"))
            for s in tr:
                jobs.append(dict(base, key=f"wloo{cut}_{mk}_{s}", train=[x for x in tr if x != s],
                                 targets=[s], size="refit"))
    hist = list(df.study[df.year <= 2012])
    jobs += [dict(key="hist13_normal", covs=(), gp=False, train=hist, size="full"),
             dict(key="hist13_t4", covs=(), gp=False, train=hist, size="full", re="t4"),
             dict(key="hist12_noGugwad", covs=(), gp=False, train=[s for s in hist if s != "Gugwad"], size="full"),
             dict(key="M1_t4", covs=("t",), gp=False, train=allst, size="full", re="t4")]
    m3 = dict(covs=("t", "B"), gp=False, size="full")
    jobs += [dict(m3, key="M3_tightB", train=allst, prior_sd={"B": 0.25}),
             dict(m3, key="M3_wideB", train=allst, prior_sd={"B": 1.0}),
             dict(m3, key="M3_t4", train=allst, re="t4"),
             dict(m3, key="M3_noSecondary", train=[s for s in allst if s not in ("Agouropoulos", "Oliveira")]),
             dict(m3, key="M3_noTurska", train=[s for s in allst if s != "Turska-Szybka"]),
             dict(m3, key="M3_noGhasemi", train=[s for s in allst if s != "Ghasemi"])]
    return jobs


if __name__ == "__main__":
    jobs = build_jobs()
    jobs.sort(key=lambda j: (j["size"] != "full", j["key"]))
    todo = [j for j in jobs if not os.path.exists(os.path.join(OUT, j["key"] + ".pkl"))]
    print(len(jobs), "jobs,", len(todo), "to run", flush=True)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as p:
        for i, k in enumerate(p.imap_unordered(run_job, todo), 1):
            if i % 10 == 0 or i == len(todo):
                print(i, "/", len(todo), k, flush=True)
