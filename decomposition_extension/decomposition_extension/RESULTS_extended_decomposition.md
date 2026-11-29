# Extended decomposition: comparator, dentition, small-study effects

25 trials, data from github.com/BraniV/FluorideVarnish plus manuscript text. PyMC/NUTS,
4 chains x 3000 draws; R-hat <= 1.002 for all coefficients; 0 to 5 divergences per fit.
Priors as in the manuscript: slope N(0, 0.25^2), beta_B and beta_D N(0, 0.5^2),
small-study coefficient N(0, 1), tau ~ Half-N(0, 0.5^2), comparator/composition
logits N(0, 2.5^2). Decomposition over 2005 to 2025 (t0 = 0.5, t1 = 2.5).

## Reproduction check

| Quantity | Manuscript | This code |
|---|---|---|
| Taylor law c1, sigma_w, sigma_e | 0.91, 0.82, 0.40 | 0.91, 0.82, 0.40 |
| M1 slope | 0.087 [0.001, 0.180], P = 0.976 | 0.088 [0.000, 0.179], P = 0.975 |
| M3 beta_1 | 0.045 [-0.050, 0.153], P = 0.826 | 0.044 [-0.050, 0.150], P = 0.82 |
| M3 beta_B | 0.220 [-0.100, 0.516], P = 0.919 | 0.222 [-0.082, 0.512], P = 0.93 |
| Comparator component | 0.125 [-0.059, 0.358], P = 0.919 | 0.126 [-0.048, 0.352], P = 0.93 |
| Total change | 0.223 [0.031, 0.444] | 0.220 [0.031, 0.442] |

## Cross-tabulation (B by dentition by era)

| Era | Dentition | B = 0 | B = 1 |
|---|---|---|---|
| Historical (to 2012) | permanent | 12 | 1 (Tagliaferro) |
| Contemporary | permanent | 2 (Wang, Jayasinghe) | 2 (Wu, Ghasemi) |
| Contemporary | mixed | 0 | 1 (Zeng) |
| Contemporary | primary | 2 (Oliveira, Latifi) | 5 |

Primary dentition occurs only in contemporary trials, so beta_D is identified only
within the contemporary set (11 trials) and is necessarily imprecise.

## Decomposition, 2005 to 2025 (log-ratio units; median [95% CrI]; P(>0))

| Model | Residual drift | Comparator (B) | Dentition (D) | Small-study coef. | Total | Share B / D / drift |
|---|---|---|---|---|---|---|
| M3: t + B (manuscript) | 0.089 [-0.100, 0.300]; 0.82 | 0.126 [-0.048, 0.352]; 0.93 | | | 0.220 [0.031, 0.442] | 0.59 / - / 0.41 |
| t + B + D | 0.087 [-0.117, 0.314]; 0.80 | 0.115 [-0.089, 0.373]; 0.89 | 0.011 [-0.147, 0.205]; 0.58 | | 0.226 [0.019, 0.465] | 0.54 / 0.07 / 0.39 |
| t + B + D, Zeng coded primary | 0.084; 0.79 | 0.110; 0.87 | 0.024; 0.64 | | 0.233 | 0.50 / 0.13 / 0.37 |
| t + B + D, Zeng coded permanent | 0.096; 0.82 | 0.123; 0.91 | 0.001; 0.51 | | 0.228 | 0.56 / 0.01 / 0.43 |
| t + B + D, t4 random effects | 0.079; 0.77 | 0.124; 0.91 | 0.012; 0.59 | | 0.227 | 0.57 / 0.08 / 0.35 |
| t + B + SE | 0.089; 0.83 | 0.124 [-0.047, 0.357]; 0.93 | | -0.90 [-1.84, -0.03] | 0.220 | 0.59 / - / 0.41 |
| t + B + D + SE | 0.079; 0.79 | 0.115 [-0.075, 0.355]; 0.90 | 0.018; 0.62 | -0.91 [-1.86, -0.04] | 0.224 | 0.54 / 0.10 / 0.36 |
| t + B + SE, without Gugwad | 0.090; 0.83 | 0.116 [-0.048, 0.347]; 0.93 | | -0.77 [-1.77, 0.28] | | |
| t + B + SE, arm-level trials only | 0.050; 0.68 | 0.124 [-0.027, 0.352]; 0.95 | | -0.85 [-1.85, 0.21] | | |
| t + D (no comparator) | 0.144 [-0.059, 0.351]; 0.92 | | 0.039 [-0.100, 0.246]; 0.75 | | 0.190 | - / 0.26 / 0.74 |

Composition trends: Pr(B = 1) rises 0.16 to 0.81 and Pr(primary dentition) 0.17 to 0.64
between 2005 and 2025. "Share" is the ratio of posterior means.

## Reading

1. Adjusting for dentition leaves the comparator component essentially unchanged
   (0.115 vs 0.126; P 0.89 vs 0.93). The dentition component is near zero (share 0.01
   to 0.13 depending on how Zeng is coded). With dentition alone and no comparator, D
   absorbs little and most of the change goes back to drift. So the dentition objection
   can be answered with data, not just argued.
2. Small-study effects are present: less precise trials show larger benefits (coefficient
   about -0.9 per unit SE; P(<0) = 0.98, or 0.93 to 0.94 without Gugwad or without the PF
   trials). They do not change the slope, the comparator coefficient or the decomposition.
   Caveat: for a log ratio of means the SE and the estimate share the arm means, so part
   of this association can be mechanical; the plug-in SE for completed and cluster trials
   is also approximate.
3. Trial quality (allocation concealment, blinding, placebo versus no-treatment control)
   is not yet coded. It needs the Cochrane 2013 risk-of-bias tables for the historical
   trials and the original reports or the USPSTF/Sousa RoB tables for the contemporary
   ones. Once a Q indicator exists, it drops into the same code as one more covariate.

## Files

data.py (dataset, B and D coding), model.py (model), repro.py (reproduction),
extend.py (extended decomposition), ss_check.py (small-study sensitivity),
extended_results.json (full output).

---

# Part 2: Four further checks (Gugwad, assurance, comparator coding, control burden)

Scripts: check_gugwad.py, check_assurance.py, check_Bcoding.py, check_burden.py.
Follow-up lengths and control types of the 13 historical trials are from the Cochrane 2013
Characteristics of included studies tables (Marinho et al.), now stored in data.py.

## 1. Gugwad (reported PF = 1.88)

| Analysis | Pooled PF | tau | Predictive PF for a new trial |
|---|---|---|---|
| 13 historical trials (manuscript: 0.401 [0.264, 0.536]) | 0.398 [0.255, 0.535] | 0.281 | 0.399 [-0.167, 0.707]; P>0 = 0.95 |
| 12 trials, without Gugwad | 0.392 [0.250, 0.525] | 0.284 | 0.393 [-0.186, 0.701]; P>0 = 0.94 |

Temporal models without Gugwad (24 trials): M1 slope 0.088 [0.002, 0.181], P = 0.98;
M3 beta_B 0.208, comparator component 0.116 [-0.059, 0.342], P = 0.91.
Reading: Gugwad has no influence on any conclusion; it can be reported as a one-line sensitivity.

## 2. Assurance (Table 8)

The code reproduces Table 8. The manuscript's assurance values already count only a
significant *benefit* as success (one-sided success with a two-sided 5% test), so the
numbers are right; the text should say so explicitly. New quantities:

| | Ordinary care | Organized prevention |
|---|---|---|
| Predictive median PF (LOO stacking) | 34.2% | 17.1% |
| Ceiling of assurance, P(PF > 0) | 0.94 | 0.81 |
| n/arm for 80% power at the predictive median | 260 | 1100 |
| n/arm for 80% power at the historical PF of 40% | 190 | 190 |
| Assurance of that 190/arm trial | 0.60 | 0.31 |
| Assurance at 1600/arm | 0.88 | 0.65 |
| Assurance at 800/arm, control mean uncertain (1 to 4 dmfs) | 0.83 | 0.56 |

Reading: a trial designed on the historical 40% (190 children per arm) has only a 60%
chance of success against ordinary care and 31% against organized prevention. Against
organized prevention no sample size can push assurance above 0.81. Uncertainty in the
control mean changes assurance by at most 0.01. Prequential weights give the same picture
(medians 31.2% and 17.8%; 190/arm trial assurance 0.53 and 0.32).

## 3. Uncertainty in the comparator code B

| Analysis | beta_B | Comparator component | P > 0 | Share |
|---|---|---|---|---|
| Hard codes (validation; manuscript 0.220 / 0.125) | 0.219 | 0.124 [-0.053, 0.353] | 0.92 | 0.57 |
| Tagliaferro, Turska-Szybka, Ghasemi uncertain (P(B=1) = 0.5) | 0.271 | 0.132 [-0.019, 0.366] | 0.96 | 0.63 |
| Leave one B = 1 trial out (range over 9 trials) | 0.171 to 0.243 | 0.090 to 0.142 | 0.86 to 0.94 | 0.52 to 0.63 |

Most influential: McMahon (component 0.090 without it) and Tagliaferro (0.142 without it).
Note: Cochrane 2013 lists Tagliaferro's control as "no treatment", while the manuscript codes
B = 1 for it. Worth checking against the original report; the result holds either way.
The ambiguous set is in data.py (AMBIGUOUS_B) and can be edited.

## 4. Continuous comparator: annualized control-arm burden

Latent log control mean per year of follow-up, error-aware (enters both arm means), with
its own calendar-time model.

| Model | beta_C (per SD burden) | Burden trend per decade | Burden component | B component | Drift | Shares burden / B / drift |
|---|---|---|---|---|---|---|
| t + burden | -0.093 [-0.242, 0.061]; P<0 = 0.89 | x0.90 [0.64, 1.25] | 0.010 [-0.049, 0.114] | | 0.165 | 0.10 / - / 0.90 |
| t + B + burden | -0.088 [-0.232, 0.060]; P<0 = 0.89 | x0.90 | 0.011 [-0.044, 0.110] | 0.111 [-0.065, 0.325]; P = 0.91 | 0.092 | 0.08 / 0.51 / 0.41 |

Reading: trials with a higher control burden show larger benefits, as expected, but the
annualized control burden does not decline clearly over calendar time across these trials
(the shift to primary-dentition dmfs outcomes and different indices adds noise), so it
explains little of the change. The organized-prevention component is unchanged with burden
in the model. This supports the manuscript's choice of B as the comparator variable.
