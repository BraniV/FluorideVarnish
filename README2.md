# Main framework: Gibbs–slice sampler, stacking, validation and simulations S1–S3

This folder implements, in NumPy/SciPy, the methods of Sections 3–5 of
*Treatment Effects in a Changing Standard of Care*. It was rebuilt from the
manuscript after the original scripts were lost. It uses the same 25-trial dataset
(`fv_data.py`, identical to `decomposition_extension/data.py`) and the same
Taylor-law fit (`taylor_post.npz`, the posterior stored in
`decomposition_extension/taylor.pkl`).

## Files

| File | Contents | Paper |
|---|---|---|
| `gibbs.py` | Gibbs–slice sampler: scale-bridging likelihood, Taylor-law completion of missing SDs, logit-normal ICC priors, rounding variance, normal or t4 random effects, Gaussian-process drift; random-walk Metropolis for the comparator model | Sections 3.2–3.5, Supplement S11 |
| `predict.py` | Held-out predictive densities (unknown variance components drawn from their priors), stacking weights | Section 3.6 |
| `jobs.py` | Every model fit: seven temporal models, leave-one-out, prequential and chronological refits, within-era LOO, historical 13-trial fits, Table 13 sensitivity fits | Section 5 |
| `analyze.py` | Assembles Tables 9, 10, 11 and 13, the decomposition, chronological validation, the 2026 prediction and the assurance | Section 5 |
| `figures.py` | Figures 1-5 of the paper, written to `Figs/` | Section 5 |
| `sims.py` | Simulations S1, S2 and S3 (grid-collapsed estimation as described in Section 4) | Section 4, Tables 4–7, S25 |
| `results/` | `application.json`, `s1.json`, `s2.json`, `s3.json` | |

## Running

```bash
pip install numpy scipy pandas matplotlib
python jobs.py 2          # all model fits, 2 processes (about 1.5 h on 2 cores); cached in results/
python analyze.py         # writes results/application.json
python sims.py s1         # about 7 min
python sims.py s2         # about 4 min
python sims.py s3         # about 4 min
python figures.py        # Figures 1-5 into Figs/ (or: python figures.py <output folder>)
```

Main fits use four chains of 8000 iterations with 2000 discarded (Section 3.6).
Held-out refits (leave-one-out, prequential, chronological) use four chains of 3000
with 1000 discarded. Seeds are fixed.

## Choices the manuscript does not specify

- Taylor-law parameters enter at their posterior means (as in the PyMC code).
- Prequential scoring: each trial from the tenth onward is predicted from all trials
  published in earlier years; trials published in the same year are predicted together.
- S1: true intercept -0.5, tau = 0.25; the "both" scenario uses beta1 = 0.05 and
  beta_B = 0.2, which give the truths in Table 4.
- S2, 6+7 setting: Koch, Modeer and Clark are moved to PF-only with their Cochrane SEs.
- S3: ten historical years from U(1975, 2013) and six contemporary from U(2013, 2025);
  control means and sample sizes resampled from the 14 earlier trials (n capped at 600);
  cluster trials have 160 children per arm in clusters of 80; intercept -0.5, tau = 0.25;
  Bayesian completion mixes over 300 joint draws of the unknown ICCs and SDs.

## Comparison with the manuscript

See `COMPARISON.md`.
