"""figs 1-5 of the paper"""
import os, sys, pickle
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import expit
from scipy.stats import gaussian_kde
import gibbs as G, predict as PR
from jobs import MODELS, OUT, data

#first command-line argument
FIG = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "Figs")
os.makedirs(FIG, exist_ok=True)
BLUE, ORANGE, RED, GREY, INK, MUTED = "#257de0", "#f47230", "#d4462f", "#8a8a8a", "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6",
                     "grid.linewidth": 0.6, "legend.frameon": False, "pdf.fonttype": 42})
rng = np.random.default_rng(2026)
df = data()
load = lambda k: pickle.load(open(os.path.join(OUT, k + ".pkl"), "rb"))
qs = lambda x, p: np.quantile(x, p, axis=0)


def arm_y_se(d):
    y = np.log(d.mT / d.mC)
    se = np.sqrt(d.sT ** 2 / (d.nT * d.mT ** 2) + d.sC ** 2 / (d.nC * d.mC ** 2))
    return y.values, se.values


#figure 1
def fig_historical():
    o = load("hist13_normal")
    f = o["fit"]
    hd = df[df.study.isin(o["job"]["train"])].reset_index(drop=True)
    th = G.flat(f["theta"])
    b0 = G.flat(f["beta"])[:, 0]
    order = list(hd.study)
    fig, ax = plt.subplots(figsize=(7.5, 6.2))
    yk = np.arange(len(order))[::-1] + 2
    for j, s in enumerate(order):
        r = hd.iloc[j]
        yy = yk[j]
        if r.kind == "arm":
            y, se = arm_y_se(hd.iloc[[j]])
            lo, hi = 1 - np.exp(y + 1.96 * se), 1 - np.exp(y - 1.96 * se)
            ax.plot([lo[0], hi[0]], [yy + 0.15] * 2, color=BLUE, lw=2)
            ax.plot(1 - np.exp(y[0]), yy + 0.15, "s", color=BLUE, ms=7)
        else:
            lo, hi = r.pf - 1.96 * r.pf_se, r.pf + 1.96 * r.pf_se
            if r.pf <= 1:
                ax.plot([lo, min(hi, 1.0)], [yy + 0.15] * 2, color=ORANGE, lw=2)
                ax.plot(r.pf, yy + 0.15, "s", color=ORANGE, ms=7)
            else:
                ax.annotate("", xy=(1.0, yy + 0.15), xytext=(max(lo, -1.0), yy + 0.15),
                            arrowprops=dict(arrowstyle="->", color=ORANGE, lw=2))
                ax.text(1.0, yy + 0.45, "reported 1.88", ha="right", fontsize=8, color=MUTED)
        pf = 1 - np.exp(th[:, j])
        l, m, h = np.quantile(pf, [.025, .5, .975])
        ax.plot([l, h], [yy - 0.15] * 2, color=INK, lw=1.4)
        ax.plot(m, yy - 0.15, "o", mfc="white", mec=INK, ms=7, mew=1.4)
    def diamond(c, lo, hi, yy, col):
        ax.fill([lo, c, hi, c], [yy, yy + 0.3, yy, yy - 0.3], color=col, lw=0)
    diamond(0.397, 0.180, 0.556, 1.0, GREY)
    pp = 1 - np.exp(b0)
    l, m, h = np.quantile(pp, [.025, .5, .975])
    diamond(m, l, h, 0.0, INK)
    names = [s.replace("Modeer", "Modéer").replace("Skold", "Sköld") for s in order]
    ax.set_yticks(list(yk) + [1.0, 0.0])
    ax.set_yticklabels(names + ["REML–HK, 9 trials", "Bridged posterior, 13 trials"])
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.set_xlim(-1.0, 1.0)
    ax.set_xlabel("Prevented fraction")
    ax.grid(axis="y", visible=False)
    h1 = plt.Line2D([], [], color=BLUE, marker="s", lw=2, label="Arm-level trial (reported)")
    h2 = plt.Line2D([], [], color=ORANGE, marker="s", lw=2, label="Cochrane PF only (reported)")
    h3 = plt.Line2D([], [], color=INK, marker="o", mfc="white", lw=1.4, label="Posterior, scale-bridging model")
    ax.legend(handles=[h1, h2, h3], loc="upper center", bbox_to_anchor=(0.4, -0.09), ncol=2, fontsize=8.5)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "historical13_bridged_forest.pdf"))
    plt.close(fig)


# figure 2
def fig_temporal():
    f1, f3 = load("full_M1")["fit"], load("full_M3")["fit"]
    dat = G.prepare(df, ("t",))
    th = G.flat(f1["theta"])
    # sampling variances at posterior medians of the completed components
    sT2, sC2 = dat["sT2"].copy(), dat["sC2"].copy()
    sT2[dat["miss"]] = np.median(G.flat(f1["sT"]), axis=0) ** 2
    sC2[dat["miss"]] = np.median(G.flat(f1["sC"]), axis=0) ** 2
    rho = np.zeros(dat["ia"].size)
    rho[dat["clus"]] = np.median(G.flat(f1["rho"]), axis=0)
    V = G.arm_variance(dat, sT2, sC2, rho)
    fig, ax = plt.subplots(figsize=(9, 5))
    tt = np.linspace(-2.6, 2.6, 200)
    b1 = G.flat(f1["beta"])
    mu = b1[:, :1] + b1[:, 1:2] * tt[None, :]
    l, m, h = qs(mu, [.025, .5, .975])
    ax.fill_between(2000 + 10 * tt, l, h, color=BLUE, alpha=0.15, lw=0)
    ax.plot(2000 + 10 * tt, m, color=BLUE, lw=2, label="M1 linear time (median, 95% band)")
    b3 = G.flat(f3["beta"])
    for B, ls, lab in ((0, "--", "M3, ordinary-care control"), (1, "--", "M3, organized-prevention control")):
        mm = np.median(b3[:, :1] + b3[:, 1:2] * tt[None, :] + b3[:, 2:3] * B, axis=0)
        ax.plot(2000 + 10 * tt, mm, ls, color=RED if B else INK, lw=1.6, label=lab)
    for k, r in df.iterrows():
        col = RED if r.B == 1 else INK
        x = r.year + (0.25 if (df.year == r.year).sum() > 1 and k % 2 else 0)
        if r.kind == "arm":
            j = list(dat["ia"]).index(k)
            y, se = dat["y"][j], np.sqrt(V[j])
            completed = (j in dat["miss"]) or (j in dat["clus"])
            ax.plot([x, x], [y - 1.96 * se, y + 1.96 * se], color=col, lw=1.2)
            ax.plot(x, y, "o", ms=7, mec=col, mfc="white" if completed else col, mew=1.4)
        else:
            lo, md, hi = np.quantile(th[:, k], [.025, .5, .975])
            ax.plot([x, x], [lo, hi], color=col, lw=1.2, ls=":")
            ax.plot(x, md, "s", ms=7, color=col)
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.set_xlabel("Publication year")
    ax.set_ylabel("Log ratio of mean caries outcomes")
    ax.set_xlim(1972, 2028)
    ax.set_ylim(-2.7, 1.9)
    sec = ax.secondary_yaxis("right", functions=(lambda y: 1 - np.exp(y), lambda p: np.log(np.clip(1 - p, 1e-6, None))))
    sec.set_ylabel("Prevented fraction")
    sec.set_ticks([0.8, 0.6, 0.4, 0.2, 0, -0.5, -1, -2])
    ax.legend(loc="upper left", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "temporal_full25.pdf"))
    plt.close(fig)


# figure 3
def fig_decomposition():
    b = G.flat(load("full_M3")["fit"]["beta"])
    cp = G.flat(G.fit_comparator(df.t.values, df.B.values))
    n = min(len(b), len(cp))
    b, cp = b[rng.permutation(len(b))[:n]], cp[rng.permutation(len(cp))[:n]]
    pi = lambda t: expit(cp[:, 0] + cp[:, 1] * t)
    drift = b[:, 1] * 2.0
    comp = b[:, 2] * (pi(2.5) - pi(0.5))
    tot = drift + comp
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.2))
    xs = np.linspace(-0.4, 0.8, 400)
    for x, col, lab in ((tot, INK, "Total change"), (drift, BLUE, "Residual drift"), (comp, RED, "Comparator-associated")):
        a1.plot(xs, gaussian_kde(x)(xs), color=col, lw=2, label=lab)
    a1.axvline(0, color=MUTED, lw=0.8)
    a1.set_xlabel("Change in log ratio, 2005 to 2025")
    a1.set_ylabel("Posterior density")
    a1.legend(fontsize=8.5)
    tt = np.linspace(-2.6, 2.6, 200)
    P = expit(cp[:, :1] + cp[:, 1:2] * tt[None, :])
    l, m, h = qs(P, [.025, .5, .975])
    a2.fill_between(2000 + 10 * tt, l, h, color=RED, alpha=0.15, lw=0)
    a2.plot(2000 + 10 * tt, m, color=RED, lw=2)
    for r in df.itertuples():
        a2.plot([r.year, r.year], [r.B - 0.03 if r.B else 0, r.B + 0.03 if not r.B else 1.0],
                color=INK, lw=1)
    a2.set_ylim(-0.05, 1.05)
    a2.set_xlabel("Publication year")
    a2.set_ylabel("Pr(organized-prevention control)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "decomposition.pdf"))
    plt.close(fig)


# figure 4
def fig_chrono():
    later = df[df.year > 2012].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(9, 4.8))
    offs = {"M0": -0.22, "M1": 0.0, "M3": 0.22}
    cols = {"M0": GREY, "M1": BLUE, "M3": RED}
    labs = {"M0": "M0 constant", "M1": "M1 linear time", "M3": "M3 time and prevention"}
    for mk in ("M0", "M1", "M3"):
        o = load(f"chrono_{mk}_2012")
        for i, r in later.iterrows():
            q = o["pred"][r.study]
            x = i + offs[mk]
            ax.plot([x, x], [q[0], q[6]], color=cols[mk], lw=1)
            ax.plot([x, x], [q[1], q[5]], color=cols[mk], lw=3.2)
            ax.plot(x, q[3], "o", color=cols[mk], ms=4.5)
        ax.plot([], [], color=cols[mk], lw=3.2, label=labs[mk])
    yobs = np.log(later.mT / later.mC)
    ax.plot(range(len(later)), yobs, "*", color=INK, ms=11, label="Observed", zorder=5)
    ax.axhline(0, color=MUTED, lw=0.8)
    names = [f"{s} {y}" for s, y in zip(later.study, later.year)]
    ax.set_xticks(range(len(later)))
    ax.set_xticklabels(names, rotation=40, ha="right", fontsize=8.5)
    ax.set_ylabel("Log ratio")
    ax.grid(axis="x", visible=False)
    ax.legend(fontsize=8.5, ncol=4, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "chrono_validation.pdf"))
    plt.close(fig)


# figure 5
def model_pred(mk, Bstar, n=20000):
    covs, gp = MODELS[mk]
    dat = G.prepare(df, covs, gp)
    dr = PR.draws_for_prediction(load(f"full_{mk}")["fit"], n=n, seed=5)
    vals = {"t": 2.6, "B": Bstar, "E": 1.0}
    x = np.r_[1.0, [vals[c] for c in covs]]
    m = PR.latent_mean(dr, dat, x, 2.6, rng)
    return m + np.sqrt(PR.re_var(dr, rng)) * rng.standard_normal(m.size)


def fig_prediction():
    L = np.array([[load(f"loo_{mk}_{s}")["lpd"][s] for mk in MODELS] for s in df.study])
    w = PR.stack_weights(L)
    fig, ax = plt.subplots(figsize=(7, 4.2))
    xs = np.linspace(-1.0, 1.0, 400)
    for B, col, lab in ((0, BLUE, "Ordinary-care control"), (1, RED, "Organized-prevention control")):
        d = np.concatenate([rng.choice(model_pred(mk, B), int(round(w[k] * 40000)))
                            for k, mk in enumerate(MODELS) if w[k] > 0])
        pf = 1 - np.exp(d)
        ax.plot(xs, gaussian_kde(pf)(xs), color=col, lw=2, label=f"{lab} (median {100*np.median(pf):.0f}%)")
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.axvline(0.2, color=MUTED, lw=0.8, ls="--")
    ax.set_xlabel("Prevented fraction in a new trial, 2026")
    ax.set_ylabel("Predictive density")
    ax.legend(fontsize=8.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "stacked_prediction_2026.pdf"))
    plt.close(fig)


if __name__ == "__main__":
    fig_historical(); fig_temporal(); fig_decomposition(); fig_chrono(); fig_prediction()
    print("done")
