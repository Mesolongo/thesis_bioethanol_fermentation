---
title: "Sensitivity Analyses"
subtitle: "Bioethanol Fermentation Kinetic Model --- follow-up analyses requested at supervisor review (revised December 2026)"
author: ""
date: "2026-08-26, revised 2026-12-07"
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

This document collects the batch-mode sensitivity analyses. It was rewritten in December 2026 after the model was corrected so that ethanol formation is consistent with sugar consumption (alpha = Yps/Yxs = 1.507; the non-growth route consumes sugar at Yps; see `assumptions_and_placeholders.md`, Revision section). The earlier version's numbers (time to 99.9% of Pmax from 19.62 h at 41 \textdegree{}C, an S0 threshold of 150 g/L, alpha swept over 2--5 g/g) came from the uncorrected model and are superseded.

Every number below is reproducible from `notebooks/04_batch_ccd.ipynb` (Sections 5 and 7). The design range is 30--42 \textdegree{}C (the range over which the temperature parameters were measured). Unless stated otherwise: pH 5.0, S0 = 200 g/L, X0 = 2.5 g/L.

## Section 1 --- Time to a target titre (replaces time to ceiling)

With the corrected yield, the ceiling Pmax = 73.55 g/L needs about 171 g/L of sugar even without maintenance, and most runs below S0 = 200 g/L are sugar-limited, so 99.9% of Pmax is often not reached at all. The criterion is therefore the time to a defined target titre, **70 g/L (about 95% of Pmax)**, together with the residual sugar.

| T (\textdegree{}C) | Time to 70 g/L (h) | Slower than fastest (h) | Sugar left at 48 h (g/L) | Biomass at 48 h (g/L) |
|:--|:--|:--|:--|:--|
| 30 | 21.25 | +6.67 | 0.0 | 39.7 |
| 34 | 18.13 | +3.54 | 0.0 | 33.3 |
| 36 | 16.88 | +2.29 | 0.0 | 27.8 |
| 38 | 15.86 | +1.27 | 0.0 | 20.8 |
| 40 | 15.07 | +0.48 | 0.0 | 13.3 |
| 41 | 14.79 | +0.20 | 1.1 | 9.8 |
| 41.5 | 14.68 | +0.09 | 2.8 | 8.2 |
| 42 | 14.59 | 0 (fastest of this sweep) | 4.5 | 6.7 |

42 \textdegree{}C is the fastest point of this particular sweep and lies on the upper bound of the range; 41--41.5 \textdegree{}C are within 0.2 h of it. Above about 40 \textdegree{}C cell death reduces the biomass faster than it is replaced, and the culture no longer finishes its sugar: 40 \textdegree{}C reaches the target 0.5 h later with all the sugar used. Beyond 42 \textdegree{}C (extrapolated) the time reaches its minimum near 43 \textdegree{}C (14.50 h) with 1--4 g/L of biomass left, which is not a viable region for ordinary *S. cerevisiae*.

Over the full grid (T 30--42 \textdegree{}C, pH 4--7, S0 150--200 g/L, X0 0.5--2.5 g/L), 2064 of 5005 combinations reach 70 g/L within 48 h, none with S0 below 180 g/L. The 14 fastest (within 5% of 14.59 h) all have X0 = 2.5 g/L, T = 40--42 \textdegree{}C, pH 4.5--5.5 and S0 = 190--200 g/L.

## Section 2 --- Pmax sensitivity (73.55 vs 90 vs 100 g/L)

| Pmax (g/L) | Titre at 48 h, S0 = 200 (30 / 36 / 42 \textdegree{}C) | S0 needed for 95% of Pmax in 48 h (36 \textdegree{}C) |
|:--|:--|:--|
| 73.55 | 73.31 / 73.51 / 73.55 | 178 g/L |
| 90 | 79.32 / 80.32 / 81.18 | 216 g/L |
| 100 | 80.31 / 81.26 / 82.07 | 240 g/L |

At the higher ceilings the titre at S0 = 200 g/L is limited by sugar, not by the ceiling, and the sugar needed to approach the ceiling lies outside the 100--200 g/L design range. The sugar requirement of the batch result depends directly on the assumed Pmax.

## Section 3 --- Yps (and alpha), beta, ms

36 \textdegree{}C, pH 5.0, S0 = 200 g/L, X0 = 2.5 g/L. alpha now follows Yps (alpha = Yps/Yxs), so the growth-associated coefficient is varied through the ethanol yield, always below 0.511 g/g.

| Parameter | Value | alpha | Titre at 48 h (g/L) | Time to 70 g/L (h) | Yield on sugar consumed (g/g) |
|:--|:--|:--|:--|:--|:--|
| Yps | 0.40 | 1.399 | 72.05 | 18.13 | 0.360 |
| Yps | 0.431 | 1.507 | 73.51 | 16.88 | 0.368 |
| Yps | 0.47 | 1.643 | 73.55 | 16.19 | 0.375 |
| beta | 0.01 | 1.507 | 73.41 | 17.29 | 0.367 |
| beta | 0.10 | 1.507 | 73.55 | 16.44 | 0.368 |
| ms | 0.02 | 1.507 | 73.55 | 16.77 | 0.370 |
| ms | 0.04 | 1.507 | 73.19 | 17.03 | 0.366 |

Within these ranges the titre changes by at most 1.5 g/L and the time to target by at most 1.9 h; Yps has the largest effect. None of them changes the temperature ranking of Section 1.

## Section 4 --- Temperature range (25--45 vs 30--42 \textdegree{}C)

| | 30--42 \textdegree{}C (main) | 25--45 \textdegree{}C (sensitivity) |
|:--|:--|:--|
| In-sample R$^2$ | 0.9998 | 0.9950 |
| RSM candidate | 42.0 \textdegree{}C, pH 5.18, S0 = 200, X0 = 2.5 | 43.4 \textdegree{}C, pH 4.84, S0 = 200, X0 = 2.5 |
| Predicted / simulated | 74.12 / 73.55 g/L | 74.19 / 73.54 g/L |
| Direct simulator search | 41.2 \textdegree{}C, pH 5.0: 73.548 g/L | 41.2 \textdegree{}C, pH 5.0: 73.548 g/L |

With the wider range the surrogate's candidate moves into the extrapolated, non-viable region (43.4 \textdegree{}C) while the simulator's own optimum does not move. The 43 \textdegree{}C candidate is therefore a product of the quadratic extrapolating across the wider box. The same comparison for fed-batch and continuous mode (notebooks 05 and 06) leaves their direct-search optima unchanged.

## Section 5 --- Summary

- The batch titre is set by S0 (and the assumed Pmax); temperature, pH and X0 set the speed. Results are reported as the set of combinations reaching 70 g/L, ranked by time to target and residual sugar.
- The fastest temperature within the validated range is at its upper edge (40--42 \textdegree{}C), but above 40 \textdegree{}C the time saved (at most 0.5 h) is paid for in unconverted sugar and a collapsing culture.
- Pmax changes the sugar requirement strongly; Yps, beta and ms change the speed modestly and the titre little.
- Restricting the temperature range to 30--42 \textdegree{}C removes a non-viable surrogate candidate without changing the simulator's optimum.
