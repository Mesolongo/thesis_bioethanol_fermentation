---
title: "Sensitivity Analyses"
subtitle: "Bioethanol Fermentation Kinetic Model --- follow-up analyses requested at supervisor review"
author: ""
date: "2026-08-26"
geometry: margin=2.5cm
fontsize: 10pt
mainfont: "Latin Modern Roman"
colorlinks: true
header-includes:
  - \usepackage{longtable}
  - \usepackage{array}
  - \renewcommand{\arraystretch}{1.25}
---

## Purpose

Four analyses came out of reviewing the batch-mode S0-threshold result with my supervisor (Dr. Nihal). Three were asked for directly; the fourth I added because the same reasoning applied to a caveat I had already flagged in Section 2.1 of the assumptions log.

1. **Time-to-ceiling (Section 1).** Final titer is tied across T and pH once S0 clears the threshold, but that doesn't mean T and pH are irrelevant - they still control how *fast* the model gets there. Time-to-target is a second, independent performance criterion, and it's the one worth optimising if the process objective is throughput rather than final concentration.
2. **Pmax sensitivity (Section 2).** Pmax = 73.55 g/L comes from one study; the wider literature range is 90--100 g/L. Whether the S0-threshold story survives at the higher range is a fair question to check directly rather than assume.
3. **alpha, beta, ms sensitivity (Section 3).** None of these three have a literature value. A one-at-a-time sweep shows how much each actually moves the result, which is the honest way to present unfitted parameters instead of quietly treating them as fixed.
4. **45 \textdegree{}C extrapolation robustness (Section 4).** The CCD's upper temperature bound sits past the range the death kinetics were actually measured over, so I checked whether any reported conclusion depends on it.

Every number below is produced by the same `batch_odes` engine as the rest of the project and is reproducible from the code cells at the end of `04_batch_ccd.ipynb`. Baseline for Sections 1--3 unless stated otherwise: S0 = 173.5 g/L, X0 = 2.5 g/L, which is well above the S0 threshold, so every run reaches the ceiling and the only question is how long it takes.

Sections 1--4 here correspond to Sections 5.2--5.5 of `assumptions_and_placeholders.md`, which keeps the same results alongside the parameter log they belong to.

## Section 1 --- Time-to-ceiling: batch mode's real T and pH sensitivity

*Response measured.* Time (h) for P to first cross 99.9% of Pmax, via an event-terminated `solve_ivp` run. I used 99.9% rather than exact equality because the Levenspiel term's derivative vanishes at P = Pmax, which makes convergence to the exact boundary slow; 99.9% is close enough to call "at the ceiling" for any practical purpose.

**1.1 Temperature** (pH = 5.0, S0 = 173.5 g/L, X0 = 2.5 g/L)

| T (\textdegree{}C) | 25 | 28 | 30 | 33 | 36 | 38 | 39 | 40 | 41 | 42 | 43 | 44 |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| time to ceiling (h) | 32.58 | 28.64 | 26.39 | 23.54 | 21.35 | 20.31 | 19.94 | 19.70 | **19.62** | 19.77 | 20.25 | 21.31 |

This is a real interior optimum, not a flat region. Time drops from 32.58 h at 25 \textdegree{}C to a minimum of 19.62 h at T = 41 \textdegree{}C, then rises again to 21.31 h by 44 \textdegree{}C as cell death starts cutting into biomass fast enough to slow production back down. The 25 \textdegree{}C and 41 \textdegree{}C ends differ by 66% in time-to-ceiling despite giving *identical* final titer. The turnover sits close to the top of the tested range and is consistent with the framework's own note that abrupt death onset begins "around 38--40 \textdegree{}C."

**1.2 pH** (T = 30 \textdegree{}C, S0 = 173.5 g/L, X0 = 2.5 g/L)

| pH | 4.0 | 4.5 | 5.0 | 5.5 | 6.0 |
|:--|:--|:--|:--|:--|:--|
| time to ceiling (h) | 29.50 | 27.13 | **26.39** | 27.13 | 29.50 |

Symmetric around pH_opt_growth = 5.0, which is exactly what a Gaussian growth factor centred there should produce. The effect is much smaller than temperature's: 3.1 h across the whole pH range, against 13.0 h across the T range.

**1.3 What I take from this**

There are two honest ways to describe batch mode's temperature behaviour, and they answer different questions. If the question is "what is the highest achievable titer," the answer is the S0-threshold result - T and pH don't matter once S0 clears ~150 g/L. If the question is "what temperature gets me there fastest," the answer is close to 41 \textdegree{}C, and that is a genuine, mechanistically grounded optimum rather than an artefact of a flat response surface. Both belong in the write-up, clearly labelled as answering different objectives.

## Section 2 --- Pmax sensitivity (73.55 vs 90 vs 100 g/L)

**2.1 Final titer across temperature**

P(48h) at S0 = 173.5 g/L, pH = 5.0, X0 = 2.5 g/L:

| Pmax (g/L) | 25 \textdegree{}C | 30 \textdegree{}C | 35 \textdegree{}C | 40 \textdegree{}C | 44 \textdegree{}C | spread across T |
|:--|:--|:--|:--|:--|:--|:--|
| 73.55 | 73.550 | 73.550 | 73.550 | 73.550 | 73.550 | 0.000 g/L (0.00%) |
| 90.0 | 89.785 | 89.868 | 89.931 | 89.972 | 89.906 | 0.186 g/L (0.21%) |
| 100.0 | 96.601 | 96.634 | 96.695 | 96.777 | 96.855 | 0.254 g/L (0.25%) |

At Pmax = 73.55 the temperature spread is exactly zero, a complete tie. At 90 and 100 a small T-dependence reappears, but it is a side effect of 48 h no longer sufficing to fully saturate at the higher ceiling - the same time-to-ceiling effect from Section 1 showing up indirectly in a fixed-time snapshot, not a new mechanism. Note also that at Pmax = 100 the model does not actually reach the ceiling within 48 h at all (96.6--96.9 g/L).

**2.2 The S0 threshold itself**

Bisection for the S0 at which P(48h) first comes within 1e-3 g/L of Pmax, at T = 30 \textdegree{}C, pH = 5.0, X0 = 2.5 g/L:

| Pmax (g/L) | 73.55 | 90.0 | 100.0 |
|:--|:--|:--|:--|
| S0 threshold (g/L) | 150.3 | 181.9 | 200.9 |

**2.3 What I take from this**

The conclusions do change under the higher literature range, though not into a sharp temperature optimum. The substantive shift is in the S0 threshold, which moves from about 150 g/L to about 182 g/L at Pmax = 90 and about 201 g/L at Pmax = 100 - past the top edge of the CCD's own tested S0 range (100--200 g/L). Under the higher Pmax, most of the design box would no longer reach the ceiling within 48 h, and batch mode would read as a straightforwardly substrate-limited system across nearly the whole tested range rather than one that saturates partway through it.

That is a real, structural difference in how the result should be described, and it is driven entirely by which Pmax value is treated as correct. Per the decision recorded in Section 11 of the assumptions log, I keep Pmax = 73.55 g/L as the base case, because it is the value directly supported by the study used for the rest of the batch-mode parameterisation - and I report this sensitivity as a finding in its own right rather than switching ceilings to obtain a tidier temperature result.

## Section 3 --- alpha, beta, ms sensitivity

None of these three have a literature value (Sections 2.3--2.5 of the assumptions log). Each is swept one at a time across its plausible range: the framework's own stated range for alpha (2--5) and ms (0.02--0.04), and an order-of-magnitude band around the placeholder for beta, since the framework gives no numeric range for it at all. Baseline S0 = 173.5 g/L, T = 30 \textdegree{}C, pH = 5.0, X0 = 2.5 g/L.

| Parameter | Value | Time to ceiling (h) | P(48h) (g/L) |
|:--|:--|:--|:--|
| alpha | 2.0 (placeholder) | 26.39 | 73.5500 |
| alpha | 3.5 | 22.66 | 73.5501 |
| alpha | 5.0 | 20.89 | 73.5500 |
| beta | 0.01 | 27.98 | 73.5500 |
| beta | 0.05 (placeholder) | 26.39 | 73.5500 |
| beta | 0.1 | 25.37 | 73.5511 |
| ms | 0.02 | 26.13 | 73.5500 |
| ms | 0.03 (placeholder) | 26.39 | 73.5500 |
| ms | 0.04 | 26.73 | 73.5500 |

**3.1 What I take from this**

Final titer at 48 h barely moves for any of the three - all stay within 0.002 g/L of 73.55. That follows from the same mechanism as Section 2: at S0 = 173.5 g/L the system is well past the threshold, and both ethanol-production routes are gated by the Levenspiel factor that caps everything at Pmax regardless of how hard alpha or beta push production. These three parameters don't change *how much* ethanol batch mode can make in this regime; they change *how fast* it gets there, which is why the effect appears in the time-to-ceiling column instead.

alpha is the one that matters for timing. Raising it from 2.0 to 5.0 cuts time-to-ceiling from 26.4 h to 20.9 h, about a 21% reduction - the largest single-parameter effect found in any of these checks. beta has a smaller effect (28.0 h down to 25.4 h across an order of magnitude), and ms has almost none (26.1--26.7 h across its full stated range), consistent with ms only draining substrate for maintenance rather than feeding either ethanol-production route directly.

Practical consequence: alpha, beta, and ms stay labelled as assumptions rather than calibrated parameters, per my supervisor's guidance. But this sweep also says where the uncertainty actually bites - these three are a bigger risk to any productivity-based claim (time-to-ceiling, Section 1) than to the Pmax-saturation claim that carries batch mode's headline result. If time-course data becomes available, alpha is the one to fit first, and it should be fitted jointly with Yps rather than on its own.

## Section 4 --- Does the 45 \textdegree{}C extrapolation change any conclusion?

Phisalaphong et al. 2006 - the source of Ea_death and, indirectly, kd0 - measured experimentally only from 30--42 \textdegree{}C, so kd(45 \textdegree{}C) is an Arrhenius extrapolation past the fitted range rather than a validated number. The thesis's own literature review separately notes that temperatures above 40 \textdegree{}C cause protein denaturation in *S. cerevisiae*, so real cells plausibly don't survive well up there either. To check whether that extrapolated corner is load-bearing, I re-ran the entire batch CCD pipeline (`build_ccd` $\rightarrow$ `evaluate_design` $\rightarrow$ RSM fit $\rightarrow$ `find_optimum`) with T bounded to the literature-matched 25--42 \textdegree{}C, everything else identical.

| | Full range (25--45 \textdegree{}C) | Tightened (25--42 \textdegree{}C) |
|:--|:--|:--|
| R-squared / adj. R-squared | 0.986 / 0.971 | 0.984 / 0.968 |
| Significant terms | S0, S0\textsuperscript{2}, T:S0, pH:S0, pH:X0, X0 | S0, S0\textsuperscript{2}, T:S0 |
| RSM argmax | T=25.0 \textdegree{}C, pH=4.00, S0=173.5, X0=2.50 | T=25.0 \textdegree{}C, pH=4.00, S0=173.4, X0=2.50 |
| RSM-predicted P\_final | 76.15 g/L | 76.16 g/L |
| Verified against the simulator | 73.55 g/L (exact Pmax) | 73.55 g/L (exact Pmax) |
| S0 threshold (T=30 \textdegree{}C, pH=5.0, X0=2.5) | 150 g/L | 150 g/L |
| Time-to-ceiling optimum | T=41 \textdegree{}C, 19.62 h | T=41 \textdegree{}C, 19.62 h |

**4.1 What I take from this**

Every headline number is unchanged. The RSM still picks the same T = 25 \textdegree{}C / pH = 4.00 corner as its nominal argmax - still an arbitrary pick from the flat-tie region, not a real preference for 25 \textdegree{}C - and the simulator still verifies it at exactly 73.5500 g/L either way. The S0 threshold and the time-to-ceiling optimum are identical to three significant figures, and T = 41 \textdegree{}C sits inside the literature-validated box on its own, so the productivity result doesn't depend on the extrapolation either.

The only thing that moves is which of the smaller interaction terms clear p < 0.05: dropping the 43--45 \textdegree{}C region costs `pH:S0`, `pH:X0`, and the `X0` main effect their significance. That is consistent with those being secondary effects rather than anything the S0-dominated headline story rests on.

I therefore keep the 25--45 \textdegree{}C box as the reported design - it is what the results in Sections 1--3 and in the assumptions log were computed on - with this section standing as the explicit check that the biologically dubious corner isn't secretly doing the work.

## Section 5 --- Summary

| Analysis | Effect on final titer | Effect on time-to-ceiling | Does it change a reported conclusion? |
|:--|:--|:--|:--|
| Temperature, 25--44 \textdegree{}C (Section 1) | none (exact tie at Pmax) | large: 32.6 h $\rightarrow$ 19.6 h, optimum at 41 \textdegree{}C | No - it adds a second criterion rather than revising the first |
| pH, 4.0--6.0 (Section 1) | none (exact tie at Pmax) | small: 26.4--29.5 h, optimum at 5.0 | No |
| Pmax, 73.55 $\rightarrow$ 90--100 g/L (Section 2) | ceiling rises; T-spread appears (0.21--0.25%) | not evaluated | **Yes** - S0 threshold moves 150 $\rightarrow$ 182--201 g/L, past the tested S0 range |
| alpha, 2--5 (Section 3) | none (within 0.002 g/L) | 26.4 h $\rightarrow$ 20.9 h (-21%) | No, but it is the dominant uncertainty for any productivity claim |
| beta, 0.01--0.1 (Section 3) | none (within 0.002 g/L) | 28.0 h $\rightarrow$ 25.4 h | No |
| ms, 0.02--0.04 (Section 3) | none | 26.1 h $\rightarrow$ 26.7 h | No |
| T upper bound, 45 $\rightarrow$ 42 \textdegree{}C (Section 4) | none | none | No - only three secondary interaction terms lose significance |

The single most consequential uncertainty in the batch model is Pmax, because it sets where the S0 threshold falls and therefore whether the tested design box is mostly saturated or mostly substrate-limited. Everything else either leaves the reported titer untouched or acts only on how quickly that titer is reached.
