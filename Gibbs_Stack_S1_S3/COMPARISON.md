# Rebuilt code versus the manuscript as it stood before the update

The manuscript (meta19.tex, supplement14.tex) has since been updated to the values in the "Code" columns. The Braun row of Table 13 could not be rerun because Braun's data are not in the repository.

"Paper" is the value in meta19.tex; "Code" is this folder's output.

## Application (Section 5): reproduces to Monte Carlo error

### Table 9, all 13 historical trials (scale bridging)

| | Paper | Code |
|---|---|---|
| Normal RE: pooled PF | 0.401 [0.264, 0.536] | 0.402 [0.264, 0.538] |
| tau | 0.282 | 0.286 |
| New trial PF | 0.398 [-0.169, 0.706] | 0.400 [-0.167, 0.711] |
| P(benefit) | 0.945 | 0.946 |
| t4 RE: pooled PF | 0.401 [0.270, 0.525] | 0.402 [0.273, 0.526] |
| tau | 0.317 | 0.319 |
| New trial PF | 0.400 [-0.256, 0.727] | 0.402 [-0.226, 0.727] |
| P(benefit) | 0.942 | 0.945 |
| PF-only posteriors (Holm, Borutta, Hardman, Gugwad) | 0.52, 0.33, 0.33, 0.45 [0.08, 0.74] | 0.52, 0.33, 0.33, 0.45 [0.08, 0.75] |
| Without Gugwad | 39.2% | 39.2% |

### Table 10

| Model | Paper coefficient | Code coefficient | LOO score P / C | w P / C | w_BB P / C | Preq score P / C | w_P P / C |
|---|---|---|---|---|---|---|---|
| M0 | PF 0.319 [0.222, 0.412] | 0.319 [0.222, 0.412] | -13.70 / -13.75 | 0.00 / 0.00 | 0.08 / 0.06 | -10.20 / -10.16 | 0.00 / 0.00 |
| M1 | 0.087 [0.001, 0.180]; 0.976 | 0.088 [-0.001, 0.182]; 0.974 | -12.61 / -12.65 | 0.28 / 0.27 | 0.23 / 0.25 | -8.99 / -8.92 | **0.45 / 0.57** |
| M2 | 0.231 [-0.018, 0.482]; 0.967 | 0.236 [-0.019, 0.492]; 0.965 | -12.91 / -12.90 | 0.00 / 0.00 | 0.04 / 0.04 | **not computed / -10.06** | **not computed / 0.00** |
| M3 beta1 | 0.045 [-0.050, 0.153]; 0.826 | 0.044 [-0.050, 0.153]; 0.823 | -12.29 / -12.37 | 0.00 / 0.00 | 0.04 / 0.06 | -9.07 / -9.20 | 0.00 / 0.00 |
| M3 beta_B | 0.220 [-0.100, 0.516]; 0.919 | 0.223 [-0.091, 0.517]; 0.925 | | | | | |
| M4 | 0.296 [0.050, 0.539]; 0.989 | 0.298 [0.046, 0.543]; 0.989 | -11.64 / -11.65 | 0.72 / 0.73 | 0.61 / 0.58 | -8.91 / -9.00 | **0.55 / 0.43** |
| M5 | | | -13.53 / -13.57 | 0.00 / 0.00 | 0.00 / 0.00 | -9.67 / -9.52 | 0.00 / 0.00 |
| M6 | 0.270 [-0.015, 0.547]; 0.970 | 0.254 [-0.036, 0.543]; 0.959 | -12.45 / -12.88 | 0.00 / 0.00 | 0.00 / 0.00 | -9.26 / -9.31 | 0.00 / 0.00 |

tau: identical to two decimals for all models. Including M2 does not change the
prequential weights (M2 gets zero weight).

### Decomposition (Section 5.3)

| | Paper | Code |
|---|---|---|
| Pr(B=1) 2005 / 2025 | 0.16 [0.03, 0.41] / 0.81 [0.48, 0.96] | 0.15 [0.03, 0.40] / 0.81 [0.50, 0.96] |
| Total change | 0.223 [0.031, 0.444]; 0.987 | 0.225 [0.031, 0.452]; 0.988 |
| Residual drift | 0.090 [-0.100, 0.306]; 0.826 | 0.089 [-0.099, 0.306]; 0.823 |
| Comparator-associated | 0.125 [-0.059, 0.358]; 0.919 | 0.129 [-0.054, 0.360]; 0.925 |
| Share / P(comp > drift) | 0.59 / 0.59 | 0.60 / 0.60 |
| PF: ordinary 2005, ordinary 2025, organized 2025 | 37.0%, 31.1%, 14.3% | 37.1%, 31.2%, 13.9% |
| Without Turska-Szybka | 0.134 | 0.135 |

### Table 13

| | Paper beta1 / beta_B / share | Code beta1 / beta_B / share |
|---|---|---|
| Primary | 0.045 / 0.220 / 0.59 | 0.044 / 0.223 / 0.60 |
| beta_B ~ N(0, 0.25^2) | 0.054 / 0.175 / 0.49 | 0.053 / 0.178 / 0.49 |
| beta_B ~ N(0, 1) | 0.043 / 0.237 / 0.62 | 0.043 / 0.236 / 0.62 |
| t4 RE | 0.041 / 0.235 / 0.63 | 0.043 / 0.231 / 0.62 |
| Without secondary-source trials | 0.047 / 0.208 / 0.57 | 0.046 / 0.211 / 0.57 |
| Without Turska-Szybka | 0.048 / 0.247 / 0.59 | 0.048 / 0.247 / 0.59 |
| Adding Braun | 0.083 / 0.113 / 0.29 | not rerun (Braun's data are not in the repository) |
| M1 slope, t4 RE | 0.086 | 0.087 |

### Section 5.2 variance components

ICC posterior medians: paper 0.19 / 0.07 / 0.04 (Wang, Ghasemi, Agouropoulos); code 0.19 / 0.07 / 0.04.
Turska-Szybka completed SDs: paper 2.9 (1.1-7.0) and 3.4 (1.4-8.5); code 2.9 (1.2-6.8) and 3.5 (1.5-8.2).

### Chronological validation (Section 5.4)

| | Paper | Code |
|---|---|---|
| 2012 cutoff: M1 / M5 / M0 | -5.74 / -6.57 / -7.03 | -5.65 / -6.35 / -7.03 |
| 2012 cutoff: prevention models | -7.08 to -7.23 | -6.89 to -7.25 |
| 2012 cutoff: M2 (not in paper) | | -8.84 |
| 50% intervals containing later results: M0 / others | 5 / 6 or 7 | 5 / 6 or 7 (M2: 8) |
| 2019 cutoff: M4, M6, M3 / M1 / M0 | -1.93 to -2.20 / -2.27 / -3.40 | -1.92 to -2.18 / -2.20 / -3.41 |
| Within-era LOO weights, 2012 | all on M0 | all on M0 |
| Within-era LOO weights, 2019: M4 / M1 | 0.77 / 0.23 | 0.76 / 0.24 |

### Prediction and assurance (Sections 5.5-5.6)

| | Paper | Code |
|---|---|---|
| Ordinary care, LOO weights | 34.2% [-15.8, 59.5]; P 0.94; P(>20%) 0.79 | 34.4% [-15.7, 59.2]; 0.93; 0.78 |
| Organized prevention, LOO weights | 17% [-33.6, 50.1]; 0.81; 0.43 | 17.0% [-34.4, 50.0]; 0.80; 0.43 |
| Prequential weights, medians | 31.4% and 17.7% | **28.9% and 18.0%** |
| Table 11 | as published | identical except organized prevention: assurance at n=400 0.44 (paper 0.45), power at n=800 0.66 (paper 0.67) |
| n for 80% power | 260 / 1110 | 260 / 1110 |
| Assurance at those n | 0.68 / 0.60 | 0.67 / 0.60 |
| Trial powered for PF 40% | 190; 0.60 / 0.31 | 190; 0.60 / 0.31 |

## Simulations (Section 4): same conclusions, several numbers differ

The manuscript does not fully specify the simulation designs (see README), so these
are not expected to match to Monte Carlo error.

### S1 (Table 4), selected rows

| | Paper | Code |
|---|---|---|
| K=20 comparator only: comp bias / cover | -0.036 / 0.950 | -0.054 / 0.928 |
| K=20 comparator only: time-only cover / P>0 | 0.923 / 0.67 | 0.937 / 0.65 |
| K=40 comparator only: time-only cover / P>0 | 0.856 / 0.74 | 0.865 / 0.71 |
| Decomposition coverage range, all scenarios | 0.945 to 0.987 | 0.928 to 0.991 |

### S1b (Table 5), comparator component coverage

| | Paper | Code |
|---|---|---|
| Tight priors (0.25, 1) | 0.87 to 0.91 | 0.80 to 0.93 |
| Primary (0.5, 2.5) | 0.945 to 0.953 | 0.928 to 0.960 (same replications as Table 4) |
| Oracle pi | 0.958 to 0.971 | 0.950 to 0.967 |
| 15% misclassification | 0.34 to 0.65 | 0.35 to 0.62 |

### S2 (Table 6), 9+4 trials, Gaussian errors

| | Paper bias / RMSE / cover | Code bias / RMSE / cover |
|---|---|---|
| Arm-level only | +0.002 / 0.121 / 0.952 | +0.008 / 0.119 / 0.942 |
| log(1-z) | +0.029 / 0.108 / 0.952 | +0.034 / 0.109 / 0.941 |
| Gaussian on PF scale | -0.016 / 0.110 / **0.919** | -0.013 / 0.108 / **0.948** |
| Scale bridging | -0.002 / 0.105 / 0.952 | -0.006 / 0.104 / 0.948 |

Skewed errors: scale-bridging bias +0.022 to +0.026 (paper +0.027 to +0.043),
coverage 0.953 to 0.958 (paper 0.955 to 0.959). PF-scale pooling RMSE 0.229 to 0.246
(paper 0.254 to 0.288).

### S3 (Table 7)

| Scenario | Paper RMSE CC / naive / SI / BC | Code RMSE CC / naive / SI / BC | BC gain P / C |
|---|---|---|---|
| Correct | 0.0647 / 0.0616 / 0.0565 / 0.0558 | 0.0640 / 0.0624 / 0.0583 / 0.0575 | 14% / 10% |
| NB SDs | 0.0651 / 0.0592 / 0.0549 / 0.0543 | 0.0643 / 0.0628 / 0.0583 / 0.0579 | 17% / 10% |
| Contemporary x3 | 0.0715 / 0.0735 / 0.0638 / 0.0610 | 0.0701 / 0.0717 / 0.0644 / 0.0624 | 15% / 11% |
| ICC U(0.15, 0.35) | 0.0675 / 0.0755 / 0.0624 / 0.0588 | 0.0636 / 0.0741 / 0.0617 / 0.0592 | 13% / 7% |
| Both | 0.0659 / 0.0729 / 0.0614 / 0.0586 | 0.0635 / 0.0699 / 0.0581 / 0.0569 | 11% / 10% |

Interval width, correct models: BC narrower than CC by 20% (paper) and 13% (code).
Naive coverage under correct models: 0.930 (paper), 0.958 (code).
