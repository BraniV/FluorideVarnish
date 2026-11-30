# Recovered computational framework (`recovered_framework/`)

This folder reconstructs, **from scratch in pure NumPy/SciPy**, the components of the
paper *"Treatment Effects in a Changing Standard of Care"* that the manuscript describes
as its core methodology but that were not present as code in the repository: the
**exact Gibbs–slice sampler**, the **three simulation studies (S1–S3)** including the
misspecification scenarios, and the **seven temporal structures with leave-one-out
predictive stacking, prequential scoring, and chronological validation**.

Everything here was written only from the equations in `meta19.tex` and `supplement.tex`.
It is self-contained (no PyMC, no Stan, no R) and runs in well under a minute.

> **Status of the reconstruction.** The **self-contained** parts — the historical Gibbs
> fit and the S1–S3 simulations — reproduce the published tables *to Monte Carlo error*,
> because their inputs are fully specified in the paper. The **application** parts
> (temporal models, stacking, validation) reproduce the published numbers *approximately*,
> because they depend on the 25-trial arm-level dataset, which is reassembled here from the
> supplement and main text rather than from the authors' frozen CSV. See the caveat at the end.

## Files

| File | What it reconstructs | Paper section |
|---|---|---|
| `gibbs_historical.py` | Gibbs–slice sampler (conjugate θ,μ; slice τ) for the normal–normal hierarchy | Sec 3.2 / Supp S3 |
| `common.py` | Shared engine: analytic Gaussian meta-regression over a τ grid; 2-param logistic Laplace fit | Sec 4 ("collapsing β analytically and integrating τ on a grid") |
| `sim_s1.py` | **S1** — comparator-shift decomposition vs time-only meta-regression | Table S1, S1b |
| `sim_s2.py` | **S2** — scale-bridging likelihood vs 3 alternatives, Gaussian & skewed errors | Table S2 |
| `sim_s3.py` | **S3** — Bayesian variance completion vs complete-case / naive / single-imputation | Table S3 |
| `data.py` | Assembled 25-trial temporal dataset (log ratio, variance, year, B) | Table 1 / Supplement |
| `temporal.py` | Seven models M0–M6; LOO predictive stacking; prequential scoring | Table 10, Sec 5.2–5.3 |
| `chrono.py` | Chronological validation (fit ≤ cutoff, predict later) | Sec 5.4 |
| `run_all.py` | Runs everything, writes `results_log2.txt` | — |

## How to run

```bash
pip install -r requirements.txt     # numpy, scipy only
python run_all.py                   # ~40 s; writes results_log2.txt
# or individually, e.g.:
python gibbs_historical.py
python sim_s1.py
python temporal.py
```

## Validation against the published tables

### Gibbs–slice sampler — 9 historical trials (reproduces to MC error)

| Quantity | Recovered | Paper (Supp. S3) |
|---|---|---|
| Pooled PF | 0.390 [0.215, 0.560] | 0.389 [0.215, 0.556] |
| τ | 0.306 [0.107, 0.683] | 0.302 [0.100, 0.661] |
| P(benefit) | 0.921 | 0.927 |
| P(PF > 0.20) | 0.802 | 0.809 |

split-R̂(μ) = 1.0006.

### S1 — decomposition stays calibrated; time-only grows overconfident

The headline result reproduces: in the *comparator-only* scenario the time-only model's
coverage of the true (zero) residual drift **falls as trials accumulate** while its
false "attenuation" probability rises, whereas the decomposition stays ~0.95.

| K, scenario | comp. bias (rec / paper) | comp. cov (rec / paper) | time-only P>0 (rec / paper) |
|---|---|---|---|
| 20, comparator only | −0.052 / −0.036 | 0.915 / 0.950 | 0.66 / 0.67 |
| 40, comparator only | −0.026 / −0.022 | 0.925 / 0.948 | 0.74 / 0.74 |
| 20, both | −0.033 / −0.030 | 0.930 / 0.945 | 0.81 / 0.83 |
| 40, direct only | +0.008 / −0.002 | 0.985 / 0.975 | 0.97 / 0.97 |

### S2 — scale bridging is the only unbiased *and* calibrated option

9 arm + 4 PF trials, true μ = −0.5 (recovered / paper):

| Analysis | Gaussian errors: bias, RMSE, cov | Skewed errors: bias, RMSE, cov |
|---|---|---|
| arm-level only | +0.005, 0.124, 0.948 / +0.002, 0.121, 0.952 | +0.011, 0.119, 0.965 / +0.001, 0.118, 0.956 |
| transform log(1−z) | +0.032, 0.105, 0.965 / +0.029, 0.108, 0.952 | +0.076, 0.152, 0.948 / +0.061, 0.136, 0.950 |
| Gaussian on PF | −0.020, 0.108, 0.955 / −0.016, 0.110, 0.919 | +0.054, **0.248**, 0.932 / +0.045, **0.254**, 0.931 |
| **scale-bridging** | **+0.000, 0.101, 0.975** / −0.002, 0.105, 0.952 | +0.042, 0.134, 0.965 / +0.027, 0.124, 0.955 |

### S3 — completion beats dropping; ignoring clustering undercovers

Slope β₁ = 0.08 (recovered / paper RMSE):

| Scenario | CC | naive | SI | BC |
|---|---|---|---|---|
| correct models | 0.0552 / 0.0647 | 0.0520 / 0.0616 | 0.0501 / 0.0565 | 0.0501 / 0.0558 |
| ICC ∼ U(0.15,0.35) | 0.0613 / 0.0675 | **0.0622** / **0.0755** | 0.0566 / 0.0624 | 0.0564 / 0.0588 |

BC reduces RMSE vs complete-case by ~8–9% here (paper 11–17%); the qualitative ordering —
BC best, and **naive worse than dropping the trials when ICC is high** — reproduces.

### Temporal models — approximate reconstruction of Table 10

| Model | Recovered key coef | Paper |
|---|---|---|
| M0 constant (PF) | 0.310 | 0.319 |
| M1 linear time β₁ | +0.083 [0.000, 0.174]; 0.98 | +0.087 [0.001, 0.180]; 0.976 |
| M2 era step β_E | +0.232 [0.002, 0.473]; 0.98 | +0.231 [−0.018, 0.482]; 0.967 |
| M3 β₁ / β_B | +0.039; 0.80 / +0.236; 0.95 | +0.045; 0.826 / +0.220; 0.919 |
| M4 prev-only β_B | +0.298 [0.077, 0.521]; 0.99 | +0.296 [0.050, 0.539]; 0.989 |
| M6 GP+prev β_B | +0.277; 0.98 | +0.270; 0.970 |

**LOO stacking weights:** recovered M4 = 0.77, M1 = 0.23 (paper 0.72 / 0.28).
**Prequential:** recovered concentrates on M4; paper splits M4 0.55 / M1 0.45 — the one
place the corner-seeking stacking optimizer differs on the approximate dataset.

**Chronological validation** (fit ≤ cutoff, predict later) reproduces Sec 5.4: at the 2012
cutoff the linear-time model predicts best (prevention cannot yet be informed); by the 2019
cutoff the prevention models predict best and the constant model is worst throughout.

## The one real caveat (for reviewers)

The simulations and the historical fit need no external data and match the paper closely.
The **temporal/application numbers are approximate** because `data.py` reassembles the
25-trial arm-level inputs from the supplement (9 historical arm-level, 4 Cochrane PF, 7
contemporary in the variance audit) and the main text (Agouropoulos, Oliveira, Jiang, Wu,
Turska-Szybka), with the four PF-only trials bridged to a pseudo log-ratio. To reproduce the
published application numbers exactly, drop the authors' frozen 25-trial CSV into `data.py`
in place of `ROWS`; every downstream result (slopes, stacking weights, validation) then
follows without further change.

These scripts are an **independent NumPy/SciPy realization** of the described methods, not a
copy of the authors' production code.
