# `decomposition_extension/` — PyMC sensitivity analyses

This folder holds the PyMC implementation of the comparator-shift decomposition
and the dentition / small-study robustness analyses reported in the paper. It is
separate from the main NumPy/SciPy Gibbs–slice sampler and is used to cross-check
the M1 and M3 estimates and to produce the sensitivity tables.

## Core models (PyMC 5)

- **`model.py`** — the main builder: hierarchical log-ratio meta-regression with
  the scale-bridging PF likelihood (`z ~ N(1 − e^θ, s²)`), Taylor-law SD completion
  for missing SDs (`w_miss` / `eT_miss` / `eC_miss`), logit-normal ICC priors
  (Wang at logit 0.20, generic at logit 0.05), and the rounding-variance term. The
  comparator model enters as a `pm.Potential` softplus log-likelihood — exactly
  equations (4), (6), (8)–(13) of the paper.
- **`model_ext.py`** — the extended builder: soft/uncertain comparator coding
  (marginalizes an uncertain `B` via `logaddexp`) and the error-aware, annualized
  control-burden comparator.
- **`repro.py`** — refits M1 (`t`) and M3 (`t, B`); this is the "reproduces the M1
  and M3 estimates of Table 10" check.
- **`extend.py`** — produces the dentition + small-study decomposition (Table 12),
  looping over M3, +D (Zeng coded 0 / 0.5 / 1), t₄ random effects, +SE, +D+SE.
- **`check_Bcoding.py`, `check_tagliaferro.py`, `check_priors.py`,
  `check_burden.py`, `check_gugwad.py`, `check_assurance.py`, `ss_check.py`** — the
  Section 5.7 comparator-coding and robustness checks.
- **`run_all.py`** — runs the lot; outputs are committed in `results_log.txt`,
  `sensitivity_tables.txt`, and `extended_results.json`.

## Reproducibility check

The committed outputs match Table 12 of the paper to the digit. `sensitivity_tables.txt` has:

- M3 `t+B`: comparator `0.126 [−0.048, 0.352]; P = 0.93`, share `0.59`
- `t+B+D`: comparator `0.115 [−0.089, 0.373]; P = 0.89`, dentition `0.011; P = 0.58`,
  shares `0.54 / 0.07 / 0.39`

— identical to the corresponding Table 12 rows. And `results_log.txt` shows M3
`b_t 0.045`, `b_B 0.221`, confirming the Table 10 M1/M3 reproduction.

## Note on the manuscript reference

The paper's reproducibility paragraph names the folder
`sensitivity_dentition_smallstudy`, but the actual folder is
`decomposition_extension`. Anyone following the paper will not find that path.
Either rename this folder in the repository or correct the manuscript.

## Running it

```bash
pip install -r requirements.txt   # pymc>=5.10, arviz, numpy, scipy, pandas
python run_all.py                 # regenerates results_log.txt, sensitivity_tables.txt, extended_results.json
```

Random seed is fixed (`RNG = 20261109` in `model.py`).
