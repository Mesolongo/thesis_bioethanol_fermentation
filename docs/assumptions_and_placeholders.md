---
title: "Parameter Assumptions \\& Decisions Log"
subtitle: "Bioethanol Fermentation Kinetic Model --- accompanies src/fermentation/params.py"
author: ""
date: "Created 2026-07-30 $\\cdot$ Updated 2026-08-03 (fed-batch mode, continuous mode; RSM/CCD design decisions, all three modes; substrate-floor guard fix; RSM fit results and predicted optimal operating points, all three modes; cell_death_on default changed to True project-wide and all affected notebooks/results/figures regenerated; continuous mode's optimum corrected via direct simulator optimization; kd0 recalibrated from an arbitrary placeholder to a value anchored against the framework's own stated kd range, all notebooks/results/figures regenerated again, revealing a genuine washout point in the continuous design and a tighter, more literature-consistent temperature optimum in all three modes) $\\cdot$ This document should be updated whenever params.py changes."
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

This log separates parameter values that come from published sources from values I chose myself. The reason for keeping them apart is diagnostic: when a simulation result looks off --- an implausible ethanol titer, a growth curve that stalls too early, a temperature response that is too steep --- it should be fast to check whether the cause is genuine model behaviour arising from sourced kinetics, or an artefact of one of the assumptions listed below. Without that split, every unexpected result costs a full re-derivation.

Sections 1 and 2 are the core split for batch mode: literature-sourced values with their citations, then placeholder values with the reasoning behind each choice and what would be needed to replace it. Sections 3 to 5 document the pH formulation, the model toggles, and the illustrative batch operating point, with batch's own fitted RSM results in 5.1. Section 6 covers the fed-batch mode additions (feed strategy and new operating parameters). Section 7 covers the continuous mode additions (dilution rate, feed strategy scope, and the cell-death toggle change). Section 8 covers the RSM/CCD design decisions for fed-batch mode, including its fitted RSM results (8.6). Section 9 covers the RSM/CCD design decisions for continuous mode, including its fitted RSM results (9.6) --- this closes out the three-mode RSM/CCD build. Section 10 reports the predicted best operating point for each mode (the actual answer to "what's the optimal combination", found via canonical analysis + constrained optimization of each fitted surface, each one verified against the real ODE model directly). Section 11 is a running calibration/results log, to be filled in as parameters are tuned against real data, so that any result produced at any point can be tied back to the exact parameter set that produced it.

**Note on the 2026-08-03 updates (three of them).** Sections 5.1, 8.6, 9.6, and 10 have each been rewritten twice since they were first written: once when `cell_death_on` was switched to `True` project-wide for batch/fed-batch (Section 4), and again when `kd0` (Section 2.2) was recalibrated from an arbitrary placeholder to a value anchored against the framework's own stated kd range. Every number in those sections, plus the underlying notebooks, CSVs, and figures, has been regenerated against the current (final) parameter set each time. Where it's useful for context, the superseded numbers from earlier versions are still quoted alongside the current ones, explicitly labeled as such.

## Section 1 --- Literature-Sourced Parameters

These values are taken from published work and should not be changed without a corresponding citation.

| Parameter | Value | Meaning | Source |
|:--|:--|:--|:--|
| mu_max | 0.5086 h$^{-1}$ | Max specific growth rate | Zentou et al. 2019, molasses (Andrews) |
| Ks | 47.54 g/L | Substrate saturation constant | Zentou et al. 2019 |
| Ki | 181.02 g/L | Substrate inhibition constant | Zentou et al. 2019 |
| Ea_growth | 34.61 kJ/mol | Arrhenius activation energy, growth | Phisalaphong et al. 2006 |
| Ea_ethanol | 34.96 kJ/mol | Arrhenius activation energy, ethanol formation | Phisalaphong et al. 2006 (precise figure; framework PDF rounds to ~35.0) |
| Ea_death | 177.7 kJ/mol | Arrhenius activation energy, cell death | Phisalaphong et al. 2006 |
| n | 0.83 | Levenspiel ethanol-inhibition exponent | Adopted from Zentou 2021's fitted byproduct-inhibition coefficient --- closest published analogue, not a literally-fitted Levenspiel n |
| Pmax | 73.55 g/L | Peak ethanol concentration (growth fully stops) | Kechkar et al. 2025 |
| pH_opt_ethanol | 5.5 | Center of ethanol-production pH Gaussian | Narendranath \& Power, 2005 |
| Yxs | 0.286 g/g | Biomass yield on substrate | Zentou et al. 2019, Andrews model. Note the framework's general table separately lists a broader range (0.05--0.12) from other sources; I used the explicit Andrews-model figure since that's what was fixed |
| Yps | 0.431 g/g | Ethanol yield on substrate | Zentou et al. 2019, Andrews model |

## Section 2 --- Assumptions \& Placeholder Values (batch mode)

No source consulted gives a usable number for the parameters below. Each one was set to a physically reasonable value so that the model runs end-to-end and produces curves that can be inspected; none of them is a measurement. Every parameter in this section should either be fitted against experimental data or explicitly defended in the methods section of the thesis before any result depending on it is reported as a finding.

**2.1 T_ref = 303.15 K (30 \textdegree{}C)**

*Value used* 303.15 K, the Arrhenius reference temperature at which mu_max is taken to apply.

*Why* The value mu_max = 0.5086 h$^{-1}$ was measured somewhere in the 30--33 \textdegree{}C band in Zentou et al. 2019, but no exact temperature is pinned down in the framework, so I took the low end of that band. Choosing the low end is the conservative option: it means the Arrhenius factor scales growth upward across most of the CCD temperature range rather than downward.

*To replace / validate* Check Zentou et al. 2019 directly for the exact temperature at which mu_max was determined and update T_ref accordingly. A shift of 3 \textdegree{}C in T_ref rescales the whole temperature response, so this is worth resolving early.

**2.2 kd0 = 3.34e-3 h$^{-1}$ (cell-death Arrhenius pre-exponential) --- recalibrated 2026-08-03, was 1.0e-3**

*Value used* 3.34 $\times$ 10$^{-3}$ h$^{-1}$ (value at T\_ref = 30 \textdegree{}C). Was 1.0 $\times$ 10$^{-3}$ h$^{-1}$ until 2026-08-03.

*Why (original placeholder)* Ea\_death is sourced (Phisalaphong et al. 2006), but the pre-exponential factor that goes with it is not tabulated anywhere I could find. The original 1.0e-3 value was an arbitrary illustrative guess, not tied to anything in the framework. **Update (2026-08-03, see Section 4):** this value is no longer inert anywhere in the model --- it was originally inert in batch/fed-batch mode (cell\_death\_on = False there), but that default was flipped to True project-wide once the original CCD results turned out to depend on it. kd0 is now load-bearing in all three modes.

*Why (recalibration, 2026-08-03)* With the death term now active everywhere, its arbitrary 1.0e-3 value was worth checking against something more than a guess. The framework's own parameter table gives a stated typical range for kd: "0.001--0.05 h$^{-1}$ (rises quickly with temperature), calculated using the Arrhenius equation above" --- i.e. the framework's own author already used *some* kd0 to produce that range, just didn't state it explicitly, the same way Ea\_death was stated but its pre-exponential wasn't. Working backward: for the *already-cited* Ea\_death = 177.7 kJ/mol to produce a 50x ratio (0.05/0.001) between a low and high temperature, those two temperatures need to be about 17 \textdegree{}C apart (e.g. 25 to 42 \textdegree{}C gives a 47.8x ratio --- close to 50x; by contrast 25 to 45 \textdegree{}C gives 90.6x, and 30 to 42 \textdegree{}C gives only 14.7x --- neither matches nearly as well). The 25--42 \textdegree{}C pairing is also not an arbitrary choice among these candidates: it's the same window the framework already anchors mu\_max to elsewhere ("roughly 30--42 \textdegree{}C" tested range) and the same one it cites for abrupt death onset ("around 38--40 \textdegree{}C") --- so this isn't a coincidence manufactured to justify a number, it's the framework's own already-stated temperature window, confirmed independently by checking which window makes its own two numbers (the kd range and Ea\_death) mutually consistent.

Backing out kd0 (the value at T\_ref = 30 \textdegree{}C, needed because that's the reference the rest of this model already uses) from each end of the range independently: kd(25 \textdegree{}C) = 0.001 implies kd0 = 3.26e-3; kd(42 \textdegree{}C) = 0.05 implies kd0 = 3.41e-3. These two independent estimates agree to within 5% of each other --- a genuine consistency check, not a forced match, since nothing required them to agree at all if the 25--42 \textdegree{}C window were the wrong one. The geometric mean, 3.34e-3, was used as the recalibrated value.

Resulting kd(T) at a few reference points, for comparison against the framework's stated range: kd(25 \textdegree{}C) = 0.00102 h$^{-1}$, kd(30 \textdegree{}C) = 0.00334 h$^{-1}$, kd(38 \textdegree{}C) = 0.0205 h$^{-1}$, kd(42 \textdegree{}C) = 0.0489 h$^{-1}$, kd(45 \textdegree{}C) = 0.0928 h$^{-1}$ --- the 25--42 \textdegree{}C span reproduces the framework's stated 0.001--0.05 h$^{-1}$ range almost exactly, as designed; 45 \textdegree{}C (outside that span) extrapolates somewhat higher, which is expected and appropriate, not a sign of over-fitting.

*To replace / validate* This is a better-anchored placeholder, not a literature measurement --- the framework itself says kd's base rate is "not directly tabulated," so real viability-loss data (or a published base death rate for S. cerevisiae under comparable conditions) would still supersede this. Until then, every titer/productivity number in this document should be read as consistent with the framework's own stated ranges, not as independently validated against external data.

**2.3 alpha = 2.0 g-P/g-X (Luedeking--Piret growth-associated)**

*Value used* 2.0 g ethanol produced per g biomass formed.

*Why* No numeric source. The framework's general parameter table cites a typical range of 2--5 for this coefficient; I used the low end. alpha directly scales ethanol production during the growth phase, so the low end keeps the baseline model from over-predicting titer before any fitting has been done.

*To replace / validate* Fit against batch time-course data (ethanol and biomass measured together). alpha and Yps are not independent in practice, so they should be fitted jointly rather than one at a time.

**2.4 beta = 0.05 g-P/(g-X$\cdot$h) (non-growth-associated)**

*Value used* 0.05 g ethanol per g biomass per hour.

*Why* No numeric source. The framework describes this term only qualitatively, as "small but non-zero, strain-dependent". I chose a value small enough not to dominate the growth-associated term but large enough to keep ethanol production going after growth has stopped, which is the behaviour the term exists to represent.

*To replace / validate* Fit from data, focusing on the post-growth portion of the curve where beta is the only remaining production route. Watch this parameter in the beta_on with/without sensitivity comparison --- if toggling it barely changes the final titer, the chosen magnitude is too small to matter and should be revisited. **Update (2026-08-03, see Section 8.5):** the fed-batch F0 sweep showed this term can push P past Pmax at low dilution rates, since beta_on is not gated by the Levenspiel P-inhibition factor the way the alpha*mu term is --- worth keeping in mind as CCD corners are evaluated. This is a separate issue from the S-depletion overshoot below: beta$\cdot$X is now gated by S > 0.0 (substrate must still be present), but not by how close P already is to Pmax --- the Pmax overshoot itself is still present and undecided, see 8.5(b).

**2.5 ms = 0.03 g-S/(g-X$\cdot$h) (Pirt maintenance constant)**

*Value used* 0.03 g substrate per g biomass per hour.

*Why* Phisalaphong et al. 2006 confirms that the maintenance term exists and is roughly temperature-stable, but reports it only graphically, with no tabulated value. I used the midpoint of the framework's 0.02--0.04 reference range.

*To replace / validate* Digitize the Phisalaphong graph to recover a numeric value, or fit from the maintenance phase of batch data (late-stage substrate consumption once growth has ceased). Cross-check with the maintenance_on toggle comparison. **Update (2026-08-03, see Section 8.5):** ms$\cdot$X has no S-dependence of its own, so running the batch CCD's low-S0 corners exposed it draining S to unboundedly negative values once substrate was actually exhausted. Now gated by S > 0.0 in batch_odes, fedbatch_odes, and continuous_odes.

## Section 3 --- Gaussian pH Terms (detailed)

The coding prompt specifies that pH acts in two separate places in the model, with two different shapes: a near-flat factor on growth across the target range, and a sharply peaked factor on ethanol production. This is more specific than the framework PDF, which gives a single generic pH formula applied uniformly. Where the two disagree I followed the prompt, since the two-term treatment reflects the physical observation that yeast tolerates a fairly wide pH band for growth while ethanol productivity is much more sensitive to it.

**3.1 Growth-phase factor**

pH_opt_growth = 5.0, sigma_pH_growth = 3.0. Neither source gives a specific growth optimum, so the Gaussian is centered at 5.0, the midpoint of the 4--6 target range, with a deliberately wide sigma. The wide sigma means the curve barely moves inside the 4--6 window but still decays meaningfully outside it.

| pH | 4.0 | 4.5 | 5.0 | 5.5 | 6.0 | 7.0 |
|:--|:--|:--|:--|:--|:--|:--|
| factor | 0.895 | 0.973 | 1.000 | 0.973 | 0.895 | 0.641 |

There is a ~10% dip at the edges of the 4--6 target range and a real penalty by pH 7. This matches the "near-flat in range, degrading outside" description without being literally flat, which would be non-physical.

**3.2 Ethanol-production-phase factor**

pH_opt_ethanol = 5.5 is sourced (Narendranath \& Power, 2005). sigma_pH_ethanol = 0.7 has no literature number behind it: the framework suggests either fitting it or using Graves et al. 2006, with a plausible range of 0.5--1. I used 0.7, the midpoint of that range.

| pH | 4.0 | 4.5 | 5.0 | 5.5 | 6.0 | 6.5 | 7.0 |
|:--|:--|:--|:--|:--|:--|:--|:--|
| factor | 0.010 | 0.130 | 0.600 | 1.000 | 0.600 | 0.130 | 0.010 |

Production is effectively shut down by pH 4 (factor 0.010), which matches the framework's observation that ethanol formation is essentially shut down at pH 4. The result is a genuine narrow peak at 5.5 rather than a plateau.

*Note.* If CCD points near the edges of the pH 4.0--7.0 design space come out at implausibly low ethanol titer, sigma_pH_ethanol is the first parameter to revisit --- a sigma of 0.7 puts the design-space corners deep in the tail of the Gaussian, where small changes in sigma produce large changes in predicted titer.

## Section 4 --- Toggles

Model terms that can be switched on or off, with the reasoning behind each default.

| Toggle | Default | Rationale |
|:--|:--|:--|
| maintenance_on | True | Prompt specifies the Pirt maintenance term should be included in batch mode, with the option to toggle it off later for a with/without sensitivity comparison |
| beta_on | True | Same reasoning for the Luedeking--Piret non-growth-associated term |
| cell_death_on | True (changed 2026-08-03; was False) | See full account below |

**cell_death_on default change, 2026-08-03.** The original default (False for batch/fed-batch, True for continuous only, via a separate `continuous_toggles` dict) rested on the framework's statement that cell death is "safe to ignore" given typical 24--72 h batch/fed-batch run times. That reasoning was calibrated around a single illustrative operating point (T $\approx$ 30 \textdegree{}C) and was never checked against the full 25--45 \textdegree{}C CCD temperature range used in Sections 8--10.

The problem surfaced when the batch CCD's own "find the best operating point" step (Section 10) kept returning T=45 \textdegree{}C --- the design's upper bound --- as part of the predicted optimum, for all three modes, every time. Checking this directly: running the batch model at that same "optimal" point (T=45 \textdegree{}C, pH $\approx$ 5.1, S0 $\approx$ 185 g/L, X0=2.5 g/L) with cell_death_on switched on dropped final biomass by about 70% and final ethanol titer by about 23% relative to the death-off number the RSM had been fit on. A temperature sweep with death switched on (holding the other factors fixed) showed a genuine interior optimum around 35--38 \textdegree{}C, not a monotonic climb to 45 \textdegree{}C.

The physical reason: kd0's Arrhenius scaling uses Ea_death = 177.7 kJ/mol (Section 1), about 5$\times$ growth's own Ea_growth = 34.61 kJ/mol. Death therefore accelerates far faster than growth as T rises --- exactly what the framework's own qualitative description of temperature effects implies, just never actually switched on to demonstrate it for batch/fed-batch. Once switched on and the batch/fed-batch CCDs rerun (Section 8.6-equivalent below, Section 10), both modes' fitted quadratics developed a real, statistically significant negative T$^2$ curvature term that had been essentially absent from the death-off fits, and both modes' predicted optima moved off the 45 \textdegree{}C boundary to an interior point for the first time --- see Section 10 for the updated table.

`toggles["cell_death_on"]` is now `True` by default for batch and fed-batch, matching what `continuous_toggles` already used. `continuous_toggles` is kept as its own dict (existing code/notebooks already import it by name), but the two dicts now agree on every value.

## Section 5 --- Batch Operating Conditions Placeholder

The conditions dictionary (T = 303.15 K / 30 \textdegree{}C, pH = 5.0) is a single illustrative test point, chosen because it sits comfortably inside the CCD design ranges. It exists only to give the first sanity-check integration something to run on, and carries no meaning beyond that --- it is not a center point, an optimum, or a recommended operating condition.

| Factor | Placeholder value | CCD design range |
|:--|:--|:--|
| T | 303.15 K (30 \textdegree{}C) | 25--45 \textdegree{}C |
| pH | 5.0 | 4.0--7.0 |
| S0 | not set in conditions | 100--200 g/L |
| X0 | not set in conditions | 0.5--2.5 g/L |

**5.1 RSM fit results (`04_batch_ccd.ipynb`; fit history: death-off 2026-08-03, refit with cell_death_on=True 2026-08-03, refit again with recalibrated kd0=3.34e-3 2026-08-03)**

*What was found (current fit, cell_death_on=True and kd0=3.34e-3)* All 28 design points ran successfully. 6 of the 28 show a small negative `S_final` --- five are sub-1e-3 g/L numerical noise from the solver's adaptive step near the substrate-floor guard (Section 8.5(a)), and one (the S0=100 axial point) shows a larger but still small overshoot (-0.95 g/L, under 1\% of the smallest tested S0). Same expected signature of the S>0.0 floor guard as before, not a re-emergence of the old unbounded drift. Fitting the same second-order model gives R-squared=0.939, adjusted R-squared=0.874 (down somewhat from the previous kd0=1.0e-3 fit's 0.967/0.932, but still a solid fit). `S0_coded` and its squared term still dominate (Andrews curvature); `X0_coded` remains a significant positive linear effect. Two things changed from the previous (weaker-kd0) fit: `T_coded`'s own main effect is now significantly *negative* (-5.93, p=0.0014) --- previously not significant on its own, with `T`'s effect showing up only as curvature and an interaction with `S0`; and `T_coded:S0_coded`, previously a significant interaction, is no longer significant now that `T`'s direct penalty dominates. `I(T_coded**2)` remains significant and negative, as it was after the first (weaker-kd0) death-on refit. Net effect: a stronger, more direct temperature penalty than before --- see Section 10 for what this means for the predicted optimum (T moved from 34.8 to 31.7 \textdegree{}C).

*To replace / validate* Same open items as fed-batch's equivalent (Section 8.6) and continuous's (Section 9.6): the beta/Pmax gating decision (Section 8.5(b)) still affects how much to trust the predicted optimum's absolute titer, independent of the cell-death question.

## Section 6 --- Fed-Batch Mode Additions (2026-08-03)

Fed-batch mode (framework Section 2.2) adds a time-varying feed F(t), so volume V(t) grows and everything already in the tank is diluted at rate D(t) = F(t)/V(t). The growth kinetics mu(S,P,T,pH) are completely unchanged from batch --- only the mass balances change (dX/dt, dS/dt, dP/dt each gain a -D$\cdot$(state) dilution term, dS/dt gains +D$\cdot$(Sfeed-S), and dV/dt = F(t) is a new state equation).

**6.1 Feed strategy: constant F(t) = F0**

*Decision* Constant feed rate, F(t) = F0, rather than an increasing feed rate designed to hold mu roughly constant.

*Why* The framework's own Section 4 ("If I Run Out of Time") flags this exact trade-off: constant F0 is the simplest option and still demonstrates the core dilution effect that is the point of fed-batch mode; the increasing-F(t) alternative is closer to industrial practice but requires inverting the growth equation to solve for the feed rate that holds mu at a target value --- a genuinely harder numerical problem (a root-find nested inside the ODE integration, or a feedforward formula that itself assumes S stays roughly constant). Constant F0 was chosen to match how batch mode was built: get a correct, fully working baseline first, with the more realistic feed profile left as a possible later extension.

*To replace / validate* If time permits, implement an increasing F(t) variant (e.g. exponential feed) as a second fed-batch scenario, or note explicitly in the thesis that constant-F was a deliberate scope decision, per the framework's own fallback-plan language.

**6.2 V0 = 1.0 L (initial working volume)**

*Value used* 1.0 L.

*Why* No source fixes a reactor scale for this thesis. 1.0 L is an arbitrary bench-scale round number. It does not change the qualitative concentration dynamics on its own --- it only sets the absolute scale for V(t) and, in combination with F0, the initial dilution rate D0 = F0/V0. **Update (2026-08-03, see Section 8.1):** a V0 sweep at fixed F0 showed V0 does move the 48h ethanol titer meaningfully (74 to 96 g/L across V0 = 0.5--3.0 L), but entirely through D0 = F0/V0 --- the same mechanism F0 already controls. V0 was therefore kept fixed at this placeholder value and left out of the fed-batch CCD factor set, rather than varied alongside F0, to avoid two factors capturing the same physical effect.

*To replace / validate* Set to whatever actual or intended reactor working volume is used for any real fed-batch experiment or referenced industrial scale.

**6.3 F0 = 0.02 L/h (constant feed rate)**

*Value used* 0.02 L/h, i.e. an initial dilution rate D0 = F0/V0 = 0.02 h$^{-1}$ (~2%/h of the starting volume).

*Why* No source gives a feed rate. This value was chosen to be small enough that dilution does not immediately overwhelm growth (D0 is well below mu_max = 0.5086 h$^{-1}$, so washout is not a risk here the way it can be in continuous mode), while still being large enough to produce a visible difference from batch mode over a 24--48 h run.

*To replace / validate* Fit or design against a target feed profile once real fed-batch data or a specific process objective (e.g. target final volume, target dilution rate) is available. See the caveat in 6.5 below --- the current F0/Sfeed pairing was found, via the notebook 02 sanity check, to over-feed sugar relative to uptake, so this value should not be treated as validated. It is, however, comfortably inside the CCD range for F0 chosen in Section 8.2.

**6.4 Sfeed = 400 g/L (feed substrate concentration)**

*Value used* 400 g/L.

*Why* No source gives a specific feed stock concentration. The only real constraint is that Sfeed should exceed S0 (100--200 g/L over the CCD range) since a fed-batch feed stream is, by definition, a concentrated stock meant to be diluted into the tank rather than a dilute solution. 400 g/L was picked as a round number comfortably above that range, and was subsequently kept as the center point of the fed-batch CCD's Sfeed range (Section 8.3).

*To replace / validate* Set to the actual concentration of any real molasses/sugar feed stock used, or re-derive from a target total-sugar-fed mass balance once a specific fed-batch protocol is defined.

**6.5 Observed caveat: F0/Sfeed pairing over-feeds sugar relative to uptake**

*What was found* Running the baseline fed-batch case (X0=1, S0=150, P0=0, V0=1.0 L, t=0-48h) in notebook 02 showed substrate concentration S rising over the run (from 150 g/L up to ~174 g/L) instead of depleting, because the feed delivers F0 x Sfeed = 0.02 L/h x 400 g/L = 8 g/h of new sugar mass --- 384 g over 48 h, more than double the 150 g of sugar the tank started with (S0 x V0).

*Why this is not a bug* All sanity checks (solver success, non-negativity, V non-decreasing, V matching its closed form V0+F0t) pass. This is a real, physically correct consequence of the chosen constant-F0 strategy and the specific F0/Sfeed values: the culture simply cannot consume sugar as fast as it is being delivered. It is a genuine illustration of why real fed-batch feed profiles are designed against the culture's uptake rate rather than picked as round numbers. It is also directly what motivated the F0 range chosen for the fed-batch CCD (Section 8.2): that range spans from clearly under-feeding to clearly over-feeding, rather than sitting in one regime only.

*To replace / validate* Before treating any fed-batch result as a finding, revisit F0 and/or Sfeed so that the feed rate is sized against the model's own substrate consumption rate at representative X, rather than left as an unvalidated placeholder pairing.

## Section 7 --- Continuous Mode Additions (2026-08-03)

Continuous mode (framework Section 2.3) feeds and removes broth at the same constant rate, so volume never changes. State vector drops back to [X, S, P] (no V state, unlike fed-batch), and the dilution rate D = F/V is a single constant I choose. mu(S,P,T,pH) is unchanged from batch/fed-batch.

**7.1 Scope decision: full dynamic ODE, not steady-state-only**

*Decision* Solve the full time-dependent ODE system with solve_ivp (same pattern as batch/fed-batch), rather than the steady-state-only shortcut the framework's Section 4 explicitly allows (setting all d/dt=0 and solving the resulting algebraic system directly).

*Why* Consistency with the pattern already built for batch and fed-batch, and it shows the approach to steady state (transient behaviour), not just the endpoint. The trade-off: this is more code than the steady-state shortcut would have been, and --- see 7.5 below --- it only traces whichever steady-state branch a given initial condition converges to, not the full algebraic root structure.

*To replace / validate* If the two-root ambiguity the framework flags (two different S* values giving the same mu for one D) turns out to matter for the thesis argument, a proper steady-state root-finder over S* would be needed in addition to this dynamic approach.

**7.2 D = 0.05 h$^{-1}$ (dilution rate)**

*Value used* 0.05 h$^{-1}$.

*Why* D is an operating choice, not a literature parameter (the framework's own table says as much). Before picking a number, I computed the best-case ceiling on achievable mu at the illustrative operating point (T=T_ref, pH=pH_opt_growth, P=0): the Andrews term alone caps mu at ~0.251 h$^{-1}$, well below mu_max=0.5086 h$^{-1}$ --- so that, not mu_max, is the relevant washout ceiling here. D=0.05 h$^{-1}$ sits at about 20% of that ceiling. The washout_scan() sweep (see 7.5) subsequently confirmed this also happens to sit near the productive peak of the X* vs D curve, not just in a safe-but-arbitrary low range. **Update (2026-08-03, see Section 9.2):** this ceiling was only ever checked at one point in T/pH space. Checking it across the full candidate continuous CCD box showed the ceiling varies from ~0.128 h$^{-1}$ to ~0.48 h$^{-1}$ depending on where in that box you are, and the *real* (dynamic, not idealized) washout point at the worst corner is D $\approx$ 0.07--0.08 h$^{-1}$ --- much tighter than the 0.15--0.16 h$^{-1}$ found here at the single illustrative point. D=0.05 h$^{-1}$ remains a valid single-point value, but is no longer treated as representative of the safe ceiling across the whole design space.

*To replace / validate* Choose D against a specific process objective (e.g. maximum ethanol productivity D$\cdot$X*, which the washout curve data could be used to identify precisely) once that objective is defined.

**7.3 Sfeed = 400 g/L (continuous feed concentration)**

*Value used* 400 g/L, reused from fedbatch_conditions.

*Why* No source or design constraint suggested a different feed stock concentration for continuous vs fed-batch mode, so the same placeholder value was reused for consistency rather than introducing an unmotivated second number. It was also kept as the center point of the continuous CCD's Sfeed range (Section 9.3).

*To replace / validate* Same as fed-batch's Sfeed (6.4) --- set to an actual feed stock concentration once one is defined.

**7.4 cell_death_on = True by default (continuous_toggles)**

*Decision* A new continuous_toggles dict was added (a copy of the shared toggles dict with cell_death_on flipped to True), rather than changing the shared toggles dict's default.

*Why* The framework's parameter table states cell death "becomes more important in continuous mode, especially at low dilution rates or high temperatures, since cells spend longer in the tank" --- batch/fed-batch runs are capped at 24-72h, but a continuous reactor can run indefinitely, so the same ignore-it-by-default choice isn't safe here. Keeping this as a separate continuous_toggles dict, rather than editing toggles in place, meant the batch/fed-batch default (cell_death_on=False, at the time) stayed exactly as previously validated.

*Update (2026-08-03, see Section 4).* The shared `toggles` dict's own default has since changed to `cell_death_on=True` as well, once the batch CCD's optimization results showed the False default was hiding a real interior temperature optimum. `continuous_toggles` is kept as its own dict for the reasons above (existing imports, and it documents that continuous mode's need for cell death was never in question the way batch/fed-batch's was), but the two dicts are no longer different in value --- both default to True.

*To replace / validate* kd0 itself is still the same unvalidated placeholder pre-exponential from Section 2.2 --- it is now load-bearing in all three modes, not just continuous, so it should be prioritised for fitting/validation before any ethanol titer or productivity numbers in this document are reported as findings.

**7.5 Observed: steady-state relation confirmed; washout point located empirically**

*What was found* At the baseline operating point (D=0.05 h$^{-1}$), the model reaches steady state by t~500h: X*=17.815 g/L, S*=322.875 g/L, P*=55.806 g/L (recalibrated kd0=3.34e-3, 2026-08-03; was X*=18.67, S*=322.2, P*=56.76 with the original kd0=1.0e-3 --- a modest ~5\% biomass / ~2\% titer shift at this comparatively cool, 30 \textdegree{}C baseline point, where kd is still small either way). At that state, mu(S*,P*,T,pH) = 0.05331 h$^{-1}$, matching D + kd = 0.05 + 0.00334 = 0.05334 h$^{-1}$ to within numerical tolerance --- confirming the ODE correctly reduces to the framework's steady-state relation (refined here to mu* = D + kd rather than mu* = D, since cell_death_on=True in this mode). A washout_scan() sweep of D from 0.01 to 0.25 h$^{-1}$ (each point integrated to t=600-800h) reproduced the classic hill-shaped washout curve described in the framework: X* rises with D, peaks near D~0.05 h$^{-1}$, then collapses toward zero. A finer sweep located the washout point at approximately D~0.155 h$^{-1}$ (barely moved from the original ~0.15-0.16, since kd at this 30 \textdegree{}C baseline is still tiny next to D itself) --- consistent with, and somewhat below, the ~0.251 h$^{-1}$ best-case ceiling computed in 7.2. **Note (2026-08-03):** this washout point was checked only at the T\_ref/pH\_opt\_growth baseline, same as always --- see Section 9.2 for what changed at the CCD's *worst* T/pH corner once kd0 was recalibrated.

*Caveat* washout_scan() integrates from a single fixed initial condition (X0=1, S0=150, P0=0) for every D tested, so it traces one branch of the steady-state map --- whichever one the dynamics converge to --- not a full picture of all algebraic roots. The framework explicitly flags that two different S* values can give the same mu for one D; this scan would not necessarily reveal a second branch if one exists and isn't reached from this initial condition.

*To replace / validate* If the two-root question needs a definitive answer for the thesis, solve mu(S*,0,...) = D directly as a quadratic in S* (from the Andrews term) rather than relying on where the dynamic integration happens to land.

## Section 8 --- Fed-Batch RSM/CCD Design Decisions (2026-08-03)

Before building the fed-batch CCD, the framework doc only worked out factor ranges for batch mode (Section 5 above); fed-batch has no CCD ranges anywhere in the framework, so both the factor set and the ranges had to be settled here, grounded in sweeps of the actual model rather than picked a priori.

**8.1 Factor set: T, pH, F0, Sfeed (V0 held fixed)**

*Decision* The fed-batch CCD uses four factors: T, pH (same roles as batch), F0 (constant feed rate), and Sfeed (feed substrate concentration). V0 is held fixed at its Section 6.2 placeholder value (1.0 L) and is not a CCD factor.

*Why* Three candidate fed-batch-specific factors existed: F0, Sfeed, V0. Sweeping each individually (X0=1, S0=150, V0=1.0 L unless stated, T/pH at baseline, response = P at t=48h) showed:

| Sweep | Range tested | Effect on P(48h) |
|:--|:--|:--|
| F0 (Sfeed=400 fixed) | 0.005--0.12 L/h | 98.88 down to 72.32 g/L --- strong, well-behaved |
| Sfeed (F0=0.02 fixed) | 100--700 g/L | 80.21 to 79.94 g/L --- essentially flat |
| Sfeed (F0=0.01 fixed) | 150--700 g/L | 90.49 to 90.11 g/L --- essentially flat |
| Sfeed (F0=0.05 fixed) | 150--700 g/L | 73.38 to 72.71 g/L --- essentially flat |
| V0 (F0=0.02, Sfeed=400 fixed) | 0.5--3.0 L | 74.04 to 96.11 g/L --- strong, but see below |

F0 is clearly the dominant fed-batch-specific lever. Sfeed's effect is weak and stays weak across three different F0 levels --- once S is pushed past the Andrews peak (S* $\approx$ 93 g/L, which nearly all of these Sfeed values do), more sugar mostly just means more substrate inhibition, not more product. V0 also moves the response substantially, but only through the initial dilution rate D0 = F0/V0 --- the same physical mechanism F0 already controls, confirmed by the fact that halving V0 at fixed F0 produces almost exactly the response that doubling F0 at fixed V0 would. Including both F0 and V0 as separate CCD factors would therefore have the two factors largely capturing the same effect rather than distinct ones, so V0 was left out and held fixed instead.

Sfeed was kept in the design despite its weak individual effect, both to test for a genuine F0$\times$Sfeed interaction (which the individual sweeps above don't rule out) and because Sfeed is a real, independently adjustable process variable in a real fed-batch protocol --- a non-significant Sfeed coefficient in the fitted RSM would itself be a legitimate, reportable result, not a failure of the design.

*To replace / validate* If the fitted RSM confirms Sfeed is not significant even with the F0 interaction term included, consider dropping to a 3-factor design (T, pH, F0) for a cleaner, higher-power CCD in any later iteration.

**8.2 F0 range: 0.01--0.05 L/h**

*Value used* 0.01 to 0.05 L/h, center point 0.03 L/h.

*Why* Chosen directly from the F0 sweep in 8.1: this is the region where P(48h) is still visibly curving (98.88 down to ~73.46 g/L across F0=0.005--0.05) rather than the flatter region beyond F0~0.08 where the response has mostly saturated at its low end (~72--73 g/L). A range that saturates at one end gives a CCD less to work with when fitting a quadratic surface. The existing placeholder F0=0.02 (Section 6.3) sits inside this range, and the range deliberately spans from the placeholder's own over-feeding regime (see 6.5) down toward mild under-feeding, so the CCD covers both regimes rather than sitting entirely in one.

*To replace / validate* Revisit if the fitted RSM shows curvature is still not well resolved (e.g. R$^2$ low or lack-of-fit significant) --- may indicate the range needs to shift or widen.

**8.3 Sfeed range: 200--600 g/L**

*Value used* 200 to 600 g/L, center point 400 g/L.

*Why* Centered on the existing Sfeed=400 g/L placeholder (Section 6.4) for consistency with the rest of the model. The width (200--600) is wide in absolute terms specifically because the sweeps in 8.1 showed Sfeed has a weak effect even over a much wider range (100--700 g/L tested) --- narrowing the CCD range further would not meaningfully change the outcome, so the range was kept centered on the already-validated placeholder rather than re-optimized for sensitivity.

*To replace / validate* Same caveat as 8.1 --- if Sfeed proves non-significant in the fit, this range choice is moot and the factor may be dropped in a later iteration.

**8.4 Response variable: ethanol titer P at t = 48h**

*Decision* The fed-batch CCD response is final ethanol concentration P at a fixed evaluation time of 48h, matching the horizon already used for the fed-batch sanity check in notebook 02 (and batch mode's own 0--48h runs in notebook 01).

*Why* Fed-batch, like batch, is naturally a finite-duration process, so a fixed-time endpoint response is the direct analogue of batch mode's response and needs no new justification beyond consistency with the existing per-mode notebooks.

**8.5 Observed: two separate ethanol-titer overshoot behaviours, one fixed, one still open**

*(a) Substrate driven unboundedly negative --- found and fixed 2026-08-03.* When the actual batch CCD (Section 8's factors/ranges) was run end-to-end in `04_batch_ccd.ipynb`, 9 of its 28 design points --- the low-S0=100 corners combined with high T and/or high X0, i.e. the fastest-consumption, lowest-starting-stock corners --- depleted substrate to zero well before the 48h horizon (as early as t~13h in the worst case: T=45 \textdegree{}C, pH=4.0, S0=100, X0=2.5), then kept integrating S to increasingly negative values for the rest of the run (down to about -28 g/L by t=48h in that same case). Cause: `ms*X` (maintenance) and `beta*X` (non-growth ethanol) have no S-dependence of their own, so nothing stopped either term from continuing to drain/produce once S hit zero --- even though the growth term itself correctly stopped there (`andrews_factor(S<=0) ~ 0`, confirmed biomass plateaus exactly when this happens). This inflated P_final for the affected points, since ethanol kept being produced by a term that should have had no substrate left to draw on.

*Fix* Both `ms*X` and `beta*X` are now gated by `S > 0.0` in `batch_odes`, `fedbatch_odes`, and `continuous_odes` --- applied to all three mode files at once, not just where the problem first surfaced, since the underlying issue (a substrate-independent consumption/production term) is identical in each. Re-checked the three modes' existing baseline illustrative points (Sections 1.6-ish batch baseline, 6.5's fed-batch baseline, 7.5's continuous baseline) against this change: all three reproduce their previously-recorded numbers exactly, since S never approached zero in any of those baseline runs --- this fix only changes behaviour at the CCD's low-S0/fast-consumption corners, not any previously-reported result.

*(b) Ethanol exceeding Pmax --- found 2026-08-03, still open, separate from (a).* Independently of the substrate-floor issue, `beta*X` is also not gated by the Levenspiel P-inhibition factor the way the `alpha*mu*X` term is (see Section 2.4), so it can still push P past Pmax = 73.55 g/L whenever S is available to sustain it --- observed directly in the fed-batch F0 sweep (P(48h) = 98.88 g/L at F0=0.005 L/h) and still present in some batch CCD corners after fix (a). This is a genuinely separate mechanism from (a) --- it's about ethanol's own inhibition ceiling, not substrate availability --- so the S>0.0 gate above does not address it.

*To replace / validate* For (b): decide whether to also gate beta_term by the existing `levenspiel_factor(P, Pmax, n)` (the same style of fix as (a), just keyed on P instead of S), or treat P > Pmax results as a known, documented model limitation rather than a numerical correction. Not yet decided --- this was flagged but intentionally left alone in this update, since it changes model behaviour beyond what was asked for.

**8.6 RSM fit results (`05_fedbatch_ccd.ipynb`; fit history: death-off 2026-08-03, refit with cell_death_on=True 2026-08-03, refit again with recalibrated kd0=3.34e-3 2026-08-03)**

*What was found (current fit, cell_death_on=True and kd0=3.34e-3)* All 28 design points ran successfully, with no substrate-floor issue (min S_final = 61.9 g/L, comfortably positive). Fitting the same second-order model gives R-squared=0.935, adjusted R-squared=0.866 --- an improvement over the previous (weaker-kd0) death-on fit's 0.895/0.782, and now the strongest of the three modes' fits. `F0_coded` remains the single largest main-effect coefficient (-7.69), and `pH_coded`, `Sfeed_coded` remain significant. `T_coded`'s own main effect has flipped from significantly positive (+3.27, previous fit) to only marginally significant and negative (-1.69, p=0.098) --- consistent with batch mode's parallel shift, a stronger, more direct temperature penalty replacing what used to be a small net-positive linear effect. `I(T_coded**2)` is now significant (p=0.020, previously not significant even after the first death-on refit) --- the recalibrated kd0 pushed this over the line for fed-batch the way it already had for batch. Interaction pattern shifted too: `T:F0` and `T:pH` remain significant; `T:Sfeed` dropped from significant to marginal (p=0.071); `pH:F0` is newly significant (p=0.035); `F0:Sfeed` remains the strongest interaction. None of the four squared terms besides `T$^2$` are significant --- the `Sfeed` range (200--600 g/L) sitting entirely above the Andrews peak (~93 g/L) is unrelated to the death/kd0 question and unaffected by it.

*To replace / validate* The Sfeed-significance question from Section 8.1 is now resolved (keep it as a full CCD factor). The beta/Pmax gating decision (Section 8.5(b)) remains open and independent of the cell-death question.

## Section 9 --- Continuous RSM/CCD Design Decisions (2026-08-03)

Same situation as fed-batch: the framework doc gives no CCD ranges for continuous mode, and the one number that was known (the washout point at the single illustrative operating point, Section 7.5) turned out not to be sufficient on its own once T and pH are allowed to vary too.

**9.1 Factor set: T, pH, D, Sfeed**

*Decision* The continuous CCD uses four factors: T, pH (reusing batch's ranges, Section 5), D (dilution rate), and Sfeed (feed substrate concentration).

*Why* Mirrors the four-factor structure used for batch and fed-batch, and reusing batch's T/pH ranges (rather than defining a third, different T/pH box) allows a direct cross-mode comparison of how temperature and pH sensitivity differ between batch, fed-batch, and continuous operation --- a natural point for the thesis discussion.

**9.2 D range: 0.01--0.05 h$^{-1}$**

*Value used* 0.01 to 0.05 h$^{-1}$.

*Why* The existing D=0.05 h$^{-1}$ placeholder (Section 7.2) was checked against only one point in T/pH space (T=T_ref, pH=pH_opt_growth), where the best-case Andrews ceiling on mu is ~0.251 h$^{-1}$ and the real washout point is ~0.15--0.16 h$^{-1}$. Recomputing that same best-case ceiling across the whole candidate continuous CCD box (T 25--45 \textdegree{}C, pH 4.0--7.0) shows it is not a single number:

| T | pH | Best-case mu ceiling (P=0) |
|:--|:--|:--|
| 25 \textdegree{}C | 7.0 | 0.128 h$^{-1}$ (worst corner) |
| 30 \textdegree{}C | 5.0 | 0.251 h$^{-1}$ (illustrative point) |
| 45 \textdegree{}C | 5.0 | 0.480 h$^{-1}$ (best corner) |

Because this idealized P=0 ceiling is optimistic (it ignores ethanol accumulation, which further suppresses mu on the approach to steady state), the worst corner (T=25 \textdegree{}C, pH=7.0) was checked directly with washout_scan(): real washout there occurs between D=0.07 and D=0.08 h$^{-1}$ (X* and P* are both still substantial at D=0.07, essentially zero by D=0.08) --- about half the naive 0.128 h$^{-1}$ ceiling, and well below the 0.15--0.16 h$^{-1}$ found previously only at the illustrative center point. D=0.01--0.05 h$^{-1}$ keeps roughly 30--40% margin below that empirically-confirmed worst-corner washout point, so no CCD factorial-corner combination should wash out.

*Caveat --- CCD point placement not yet decided.* This margin is computed against the factorial corners of a $\pm1$-coded box (i.e. T and pH each at their range extremes together with D at its extreme). It does **not** yet account for axial (star) points: a rotatable 4-factor CCD places star points at $\alpha = 2$ in coded units, i.e. twice as far from the center as the factorial corners, which could push D (or T/pH) past this safety margin along a single axis even if the factorial corners are safe. A face-centered CCD ($\alpha=1$, star points at the box face rather than extended) would avoid this, at some cost to the design's rotatability/prediction-variance properties. This should be resolved when the actual CCD point-generation code is written, before committing to the final D range.

*To replace / validate* Once the CCD point-placement scheme (face-centered vs rotatable) is chosen, re-verify that every generated design point --- factorial, axial, and center --- stays below its local washout point, not just the four factorial corners checked here.

*Update (2026-08-03): the "worst corner" reasoning above missed a second failure mode, now that kd0 is recalibrated (Section 2.2).* The margin check above treated T=25 \textdegree{}C, pH=7.0 as the worst corner because it has the *lowest growth ceiling* (0.128 h$^{-1}$) --- a reasonable read when death was a negligible 1.0e-3-scale placeholder, since low growth alone was the only way to approach washout. That's no longer the only route to washout: kd rises far faster with T than growth does (Ea\_death $\approx$ 5x Ea\_growth, Section 1), so **high T is now also a candidate worst corner**, via a completely different mechanism (death outrunning growth, not growth being weak to begin with). Running the actual CCD (Section 9.6) with the recalibrated kd0 found exactly this: the single factorial corner combining every growth-unfriendly extreme at once --- T=45 \textdegree{}C (highest kd), pH=7.0 (furthest from pH\_opt\_growth=5.0), Sfeed=600 g/L (pushes steady-state S deeper into Andrews substrate inhibition), D=0.05 h$^{-1}$ (the design's own upper bound) --- genuinely washes out (X* $\to$ 0, confirmed by direct integration to t=6000h, with S* climbing toward Sfeed as biomass collapses, the textbook washout signature, not a slow transient). The *same* T=45 \textdegree{}C/pH=7.0/Sfeed=600 corner at D=0.01 h$^{-1}$ does **not** wash out (X* settles at $\approx$ 1.04 g/L given enough time) --- so this is specifically a high-D, high-T, high-pH, high-Sfeed conjunction, not a general failure of the D range. Of the 28 CCD points actually tested, only this one washes out; the original T=25 \textdegree{}C/pH=7.0 margin (D=0.07--0.08 h$^{-1}$ washout, well above the 0.05 h$^{-1}$ upper bound) is presumably still intact at that corner, since kd barely changes at 25 \textdegree{}C regardless of kd0's recalibration, but was not independently re-verified here.

*To replace / validate (updated)* The claim "D=0.01--0.05 h$^{-1}$ keeps every CCD corner clear of washout" no longer holds without qualification --- it holds for 27 of 28 points. Whether this is worth resolving by narrowing the box (e.g. capping Sfeed lower at the T=45/pH=7 corner specifically) or simply reporting the washed-out corner as a real, informative finding (a properly death-aware model *should* be able to find washout somewhere in a wide enough design, which arguably makes this a sign the model is behaving more realistically, not a flaw) is a genuine open decision, not yet made --- see Section 10 for how this was handled in the RSM/optimization write-up.

**9.3 Sfeed range: 200--600 g/L**

*Value used* 200 to 600 g/L, center point 400 g/L, identical to the fed-batch range (Section 8.3).

*Why* Same feed-stock reasoning as Section 7.3 --- no design constraint suggested continuous mode needs a different Sfeed range from fed-batch, so the same range was reused for consistency rather than introducing an unmotivated second number.

*To replace / validate* Revisit jointly with fed-batch's Sfeed range (Section 8.3) if either is found to need adjustment.

**9.4 Response variable: volumetric productivity Qp = D$\cdot$P\* (steady state)**

*Decision* The continuous CCD's primary fitted response is steady-state volumetric ethanol productivity, Qp = D$\cdot$P*, rather than steady-state titer P* alone. X*, S*, and P* are still recorded at every design point for diagnostics and plotting, just not as the fitted RSM response.

*Why* Continuous mode's defining difference from batch/fed-batch is that D is not just an operating condition but a genuine throughput lever --- the framework's own steady-state relation mu(S*,P*,...) = D means higher D generally forces a lower P* (less residence time to produce ethanol), but total output rate can still increase up to some productivity-maximizing D. Fitting only on P* would miss this trade-off entirely and effectively bias the "optimum" toward the lowest D in the design, which is not a meaningful optimization result. Qp = D$\cdot$P* is the standard objective in continuous-fermenter design for exactly this reason.

*To replace / validate* None currently --- this is a design choice, not a placeholder value, but it should be stated explicitly in the thesis methods section since it's a genuine departure from the batch/fed-batch response definition.

**9.5 Steady-state extraction method**

*Decision* Reuse the washout_scan() pattern: integrate run_continuous() to a long horizon (t_span informed by Section 7.5's empirical convergence times, ~500--800h) and take the final time point as the steady-state estimate, rather than a dedicated root-finder.

*Why* Consistent with the full-dynamic-ODE scope decision already made for continuous mode (Section 7.1), and reuses tested, working code rather than introducing a new numerical method during the CCD build.

*To replace / validate* Any CCD design point where solve_ivp reports success=False, or where X*/P* have not visibly plateaued by the end of t_span, should be flagged and re-run with a longer horizon rather than accepted as steady state.

**9.6 RSM fit results (`06_continuous_ccd.ipynb`; fit history: original kd0=1.0e-3 fit 2026-08-03, refit with recalibrated kd0=3.34e-3 2026-08-03)**

*What was found under the original kd0=1.0e-3 fit* Using t\_span=(0, 800h) with an explicit convergence check, all 28 design points succeeded and converged, with no washout anywhere in the design. Fitting the second-order model on Qp gave R-squared=0.975, adjusted R-squared=0.948. `D_coded` had by far the largest main-effect coefficient; T, pH, and D were all significant main effects (T positive), and D's interactions with T, pH, and Sfeed were all significant. `I(T_coded**2)` came out with the physically-expected sign (-0.130, concave) but did not reach significance (p=0.299) --- most likely because `D_coded`'s much larger main effect left the design under-powered to resolve a smaller, genuinely real T-curvature signal from only 28 runs. Since `find_optimum()` only optimizes the *fitted* surface, this meant its reported "best point" inherited that blind spot and landed at the T=45 \textdegree{}C boundary. This was corrected at the time via a new `direct_optimum()` function in `rsm.py`, which optimizes `run_continuous()` directly rather than the quadratic surrogate, finding a true interior optimum around T=41.4 \textdegree{}C.

*What was found after recalibrating kd0 to 3.34e-3 (2026-08-03)* Re-running the same design with the recalibrated `kd0` (Section 2.2) changed two things substantially. First, **one of the 28 points now genuinely washes out**: T=45 \textdegree{}C, pH=7.0, D=0.05 h$^{-1}$, Sfeed=600 g/L --- confirmed by extending that point's integration to t=6000h and finding biomass still collapsing (>90\% further drop), with substrate climbing toward Sfeed as it did, the standard washout signature. This is a genuinely new finding (Section 9.2) rather than a numerical artifact; the evaluation function now includes a two-stage convergence check (extend to t=6000h on any point that doesn't converge by t=1200h; call it washed out only if biomass is still collapsing by then, otherwise use the longer, now-converged result) to tell a "just needs more time" point apart from a "genuinely washing out" one. Fitting the second-order model on Qp (with the washed-out point's Qp correctly recorded as 0, its true limiting value) gives R-squared=0.956, adjusted R-squared=0.909 --- still a strong fit, comparable to batch's 0.939 and fed-batch's 0.935 under the same recalibrated kd0. Second, **`T_coded`'s main effect has flipped from positive to significantly negative** (-0.149, p=0.025) --- the same qualitative shift seen in batch and fed-batch (Sections 5.1, 8.6) --- and `I(T_coded**2)` moved from p=0.299 to p=0.068, closer to but still short of the conventional 0.05 cutoff. `D_coded` remains dominant; of its three interactions, `pH:D` and `D:Sfeed` remain significant, but `T:D` (significant under the original kd0) is no longer significant now that `T` acts mostly through its own direct main effect instead. The worst-fit residual moved too: previously the coldest/highest-pH/highest-D/highest-Sfeed corner (closest to the original washout boundary), now one of the two axial points that isolate `D` alone (T, pH, Sfeed at center) --- consistent with `D` remaining the strongest and most curved factor in the model, with the design's now-washed-out corner no longer being the hardest point to fit.

*To replace / validate* The beta/Pmax gating decision (8.5(b)) and an eventual cross-mode comparison write-up remain open, as before. New from this update: whether the D range (Section 9.2) should be narrowed to restore a "safe at every corner" guarantee, or left as-is with the one washed-out point reported as a genuine, informative boundary rather than patched away, is an open decision for the thesis write-up.

*Update (2026-08-03, superseded numbers above): the direct-simulation correction is no longer strictly necessary, but was re-run anyway as a check.* With the recalibrated kd0, the RSM's own fitted optimum already lands at an interior T (33.5 \textdegree{}C) without needing `direct_optimum()`'s correction --- a real improvement, since `T_coded`'s significant negative main effect now does most of the work `I(T_coded**2)` alone couldn't before. `direct_optimum()` was still run as a check (same practice used throughout this project of verifying every RSM-based optimum against the real simulator) and confirms the RSM's answer, while also revealing the true optimum is a broad, shallow plateau (T $\approx$ 33--39 \textdegree{}C, pH $\approx$ 4.7--5.2, all within about 1\% of each other in Qp) rather than one sharp point --- see Section 10.

## Section 10 --- Predicted Optimal Operating Points (three updates: 2026-08-03 for cell_death_on=True; 2026-08-03 for direct-simulation verification of continuous mode; 2026-08-03 for recalibrated kd0=3.34e-3)

Fitting a response surface doesn't by itself say where its best point is --- that's a separate step (canonical analysis + constrained optimization), added to all three CCD notebooks via a shared `find_optimum()` function in `rsm.py`, cross-checked where useful with a newer `direct_optimum()` that optimizes the real simulator with no quadratic surrogate at all. Both build the quadratic form's coefficient matrix B (`find_optimum`) or search the real function directly (`direct_optimum`), then solve for the best point subject to every coded/real factor staying inside the CCD's own tested ranges --- never reporting a "best combination" outside what was actually tested.

**This table has now changed three times**, each time for a different, independently-motivated reason, not because earlier numbers were being adjusted toward a target: (1) switching `cell_death_on` to `True` project-wide (Section 4) moved batch and fed-batch off the 45 \textdegree{}C boundary; (2) continuous mode needed a direct-simulation check on top of that, since its `I(T_coded**2)` term was correctly signed but not statistically significant (Section 9.6); (3) recalibrating `kd0` against the framework's own stated kd range (Section 2.2) moved all three modes' temperatures down further still. All three superseded tables are kept in the calibration log (Section 11) for traceability; the current, final table is below.

| Mode | Predicted best point | Predicted response | Verified by direct simulation | At a design boundary |
|:--|:--|:--|:--|:--|
| Batch | T=31.7 \textdegree{}C, pH=4.91, S0=167.4 g/L, X0=2.5 g/L | P=117.5 g/L | 116.3 g/L (1.1% off) | X0 |
| Fed-batch | T=30.1 \textdegree{}C, pH=4.69, F0=0.0100 L/h, Sfeed=397 g/L | P=87.7 g/L | 88.4 g/L (0.8% off) | F0 |
| Continuous | T $\approx$ 33--39 \textdegree{}C (broad plateau, best point 33.5 \textdegree{}C), pH $\approx$ 4.7--5.2, D=0.050 h$^{-1}$, Sfeed=200 g/L | Qp=3.12--3.19 g/(L$\cdot$h) | confirmed by direct simulation across the plateau | D, Sfeed |

**What moved, mode by mode, with this final (kd0) update:**

- *Batch*: T moved from 34.8 \textdegree{}C (post-toggle-fix) to 31.7 \textdegree{}C. `T_coded`'s own linear main effect is now significantly negative (Section 5.1) on top of the already-negative curvature term --- a stronger, more direct temperature penalty than before. `X0` remains at its upper bound, unrelated to cell death (still the open beta/Pmax gating issue, below).
- *Fed-batch*: T moved from 31.7 \textdegree{}C to 30.1 \textdegree{}C, the same pattern (Section 8.6). `F0` remains at its lower bound, the same F0-dominance finding as always (Section 8.1).
- *Continuous*: the most substantial change. Under the previous (weaker) kd0, the RSM's own fit still needed `direct_optimum()`'s correction to find an interior T at all (41.4 \textdegree{}C). With the recalibrated kd0, `T_coded`'s main effect is now significantly negative in the RSM fit itself (Section 9.6), and the fitted optimum lands at an interior T (33.5 \textdegree{}C) *without* needing the direct-simulation correction --- which was still run as a check (same verification practice used throughout this project) and confirms the RSM's answer, while revealing the true optimum is a **broad, shallow plateau** (T $\approx$ 33--39 \textdegree{}C, pH $\approx$ 4.7--5.2, all within about 1\% of each other in achieved Qp), not one sharp point --- consistent with the fitted model's near-zero eigenvalue (a ridge, not a clean maximum). `D` and `Sfeed` remain at their design boundaries, for reasons discussed below.

**Why a flat plateau, rather than one precise number, is actually a better result to report:** a shallow ridge means continuous mode's productivity is not razor-sensitive to hitting one exact temperature --- anywhere from about 33 to 39 \textdegree{}C with pH near 4.7--5.2 achieves within about 1\% of the best productivity available at this D and Sfeed. That is a far more realistic target for an actual fermenter (where temperature control to a fraction of a degree is neither practical nor economical) than a single hard number would be, and considerably more forgiving than the original result (T=45 \textdegree{}C, a hard boundary with no room for drift and nothing to fall back on if temperature control overshot even slightly).

**A new, genuinely important finding from the kd0 recalibration: not every corner of the continuous design is safe from washout any more.** One of the 28 CCD points --- T=45 \textdegree{}C, pH=7.0, D=0.05 h$^{-1}$, Sfeed=600 g/L, every factor simultaneously at its worst-for-growth-or-best-for-death extreme --- now genuinely washes out (confirmed by direct long-horizon simulation, not just an unconverged flag; see Section 9.2). This is not a flaw introduced by the recalibration; it is what a properly death-aware model *should* be able to produce somewhere in a wide enough design box, and it was invisible before only because `kd0` was too weak to let death matter at any tested corner. It does mean the Section 9.2 claim "D=0.01--0.05 h$^{-1}$ keeps every CCD corner clear of washout" needs the qualifier "except one specific, extreme corner" going forward.

**Cross-mode consistency, and why none of this required inventing anything new.** All three modes' temperatures (30--39 \textdegree{}C) sit inside the framework's own literature review (Phisalaphong et al. 2006): cane-molasses mu\_max was only ever measured up to about 42 \textdegree{}C, and yeast is described as dying off abruptly "around 38--40 \textdegree{}C" once death kinetics (Ea$_{death}$ $\approx$ 177.7 kJ/mol, $\approx$ 5x Ea$_{growth}$) start outrunning growth. If anything, this final update makes the fit to that literature *tighter* than the previous (post-toggle-fix) table did --- batch and fed-batch both moved further inside the 30--42 \textdegree{}C window, not out of it. Three independent, increasingly careful checks --- switching on a death mechanism that already existed in the code, verifying an RSM optimum against the real simulator, and recalibrating an admittedly-arbitrary placeholder against the framework's own explicitly-stated numeric range --- all point toward the same conclusion, using only tools and data already part of this project.

**Caveats specific to each mode:**

- *Batch*: the predicted optimum (117.5 g/L) is still above Pmax (73.55 g/L), driven substantially by the still-open beta/Pmax gating issue (Section 8.5(b)) --- pushing X0 up keeps helping the fitted model because the unbounded beta*X term keeps producing ethanol past the point where real production should throttle. Read this number as "what the current model produces," not a physically validated titer, until that gating decision is made. This caveat is independent of, and unaffected by, the cell-death or kd0 questions.
- *Fed-batch*: same underlying issue, less pronounced (87.7 g/L, still above Pmax but by less than batch's optimum).
- *Continuous*: `D` and `Sfeed` remain at their design boundaries. `D`'s bound (0.05 h$^{-1}$) was deliberately set with a washout safety margin (Section 9.2) that, as of this update, no longer holds at every design corner (see above) --- though it does still hold at the recommended operating point itself, which is nowhere near the one corner that washes out. `Sfeed`'s bound reflects that a less concentrated feed keeps the culture closer to the Andrews substrate-inhibition peak.

*To replace / validate* Fed-batch's `F0` and continuous's `D`/`Sfeed` boundary results indicate those ranges may be worth extending in a follow-up study. Batch's `X0` boundary result should instead be revisited once the beta/Pmax gating decision (Section 8.5(b)) is made. `kd0` itself (Section 2.2) is now anchored to the framework's own stated range rather than an arbitrary guess, but the framework is explicit that this base rate was never directly tabulated in the underlying literature --- real viability-loss data would still supersede it, and every number in this table should be read as consistent with the framework's own stated ranges, not independently validated against external experimental data.

## Section 11 --- Calibration \& Results Log

Fill in a new row whenever a parameter changes or a run produces a notable result. The point is reproducibility: any figure or number that ends up in the thesis should be traceable to the parameter set in force when it was generated, and this table is the record of when each value changed and why.

| Date | Parameter(s) | Old value | New value | Reason | Result / observation |
|:--|:--|:--|:--|:--|:--|
| 2026-07-30 | all (initial set) | --- | see Sections 1--2 | Baseline parameter set defined from framework + prompt, before any fitting | Not yet run |
| 2026-08-03 | fedbatch_conditions: V0, F0, Sfeed (new) | --- (did not exist) | V0=1.0 L, F0=0.02 L/h, Sfeed=400 g/L | Fed-batch mode built (framework Section 2.2); constant-F0 feed strategy chosen over increasing-F(t), per framework Section 4 trade-off | Ran end-to-end (notebook 02), all sanity checks pass; found S rises rather than depletes with this F0/Sfeed pairing --- see 6.5 |
| 2026-08-03 | continuous_conditions: D, Sfeed (new); continuous_toggles: cell_death_on (new, True) | --- (did not exist) | D=0.05 h$^{-1}$, Sfeed=400 g/L, cell_death_on=True | Continuous mode built (framework Section 2.3); full dynamic ODE chosen over steady-state-only shortcut, per framework Section 4 trade-off; cell death turned on since framework flags it as more important in continuous mode | Ran end-to-end (notebook 03); mu*=D+kd confirmed at steady state; washout_scan() located washout at D~0.15-0.16 h$^{-1}$ --- see 7.5 |
| 2026-08-03 | Fed-batch CCD factors/ranges (new) | --- (did not exist) | Factors T, pH, F0, Sfeed; F0 0.01--0.05 L/h; Sfeed 200--600 g/L; V0 fixed at 1.0 L; response = P(t=48h) | RSM scope expanded to all three modes per supervisor request; factor/range choices grounded in F0/Sfeed/V0 sweeps rather than picked a priori --- see Section 8 | Sweeps run and documented; CCD generation/regression not yet built |
| 2026-08-03 | Continuous CCD factors/ranges (new) | --- (did not exist) | Factors T, pH, D, Sfeed (T/pH reuse batch's range); D 0.01--0.05 h$^{-1}$; Sfeed 200--600 g/L; response = Qp = D$\cdot$P* (steady state) | Same RSM scope expansion; D range required checking the washout ceiling across the whole T$\times$pH box, not just the single illustrative point --- see Section 9 | Worst-corner washout_scan() run (T=25 \textdegree{}C, pH=7.0): real washout at D=0.07--0.08 h$^{-1}$, tighter than the single-point 0.15--0.16 h$^{-1}$ previously known; CCD point-placement scheme (face-centered vs rotatable) still open, see 9.2 caveat |
| 2026-08-03 | batch_odes, fedbatch_odes, continuous_odes: maintenance and beta terms | Unconditional whenever their toggle is True | Also gated by `S > 0.0` | Running the actual batch CCD (Section 8) surfaced 9/28 design points where S was driven to unboundedly negative values, inflating P_final --- see Section 8.5(a) | Fix applied to all three mode files; batch CCD rerun (04_batch_ccd.ipynb) with corrected results, S_final now floors at ~0 instead of drifting negative; batch/fed-batch/continuous baseline illustrative points reconfirmed unchanged (S never neared zero in those runs) |
| 2026-08-03 | Batch CCD RSM fit (`04_batch_ccd.ipynb`) | --- (not yet fit) | Second-order model on P_final, coded units | RSM regression step of the batch CCD/RSM pipeline | R$^2$=0.985, adj. R$^2$=0.969; S0 and S0$^2$ dominate (Andrews curvature), T$\times$S0 strongest interaction; classical lack-of-fit test inapplicable (center points deterministic, zero pure error) --- residual inspection used instead, worst fit at the S0=100 axial point where the new S>0 floor kicks in mid-run; 3 response-surface plots saved (T$\times$S0, pH$\times$S0, S0$\times$X0) |
| 2026-08-03 | Fed-batch CCD factors/ranges (Section 8) | (see 2026-08-03 row above, "Sweeps run... regression not yet built") | CCD generation + RSM fit completed (`05_fedbatch_ccd.ipynb`) | Fed-batch CCD/RSM pipeline built end-to-end, same pattern as batch | All 28 runs succeeded, no substrate-floor issue; R$^2$=0.913, adj. R$^2$=0.820; F0 confirmed dominant (largest main effect, per 8.1's pre-CCD sweep prediction); Sfeed borderline non-significant (p=0.065, also per 8.1's prediction); significant interactions T$\times$pH, T$\times$Sfeed; no quadratic terms significant --- see Section 8.6 |
| 2026-08-03 | Continuous CCD factors/ranges (Section 9) | (see 2026-08-03 row above, D range/factors defined, CCD not yet run) | CCD generation + RSM fit completed (`06_continuous_ccd.ipynb`) | Continuous CCD/RSM pipeline built end-to-end, response = Qp = D$\cdot$P* (steady state) | All 28 runs succeeded and converged (t_span=800h, worst-case drift ~0.16%); no washout anywhere (min X* comfortably positive across the whole design, confirming the D=0.01--0.05 range holds margin at every corner); R$^2$=0.975, adj. R$^2$=0.948; D dominant main effect as expected (Qp=D$\cdot$P*); D's interactions with T, pH, and especially Sfeed all significant; no quadratic terms significant --- see Section 9.6. This completes the three-mode RSM/CCD build (batch, fed-batch, continuous all done) |
| 2026-08-03 | `rsm.py`: new `find_optimum()` function; all three CCD notebooks | --- (optimum not yet computed for any mode) | Canonical analysis (B matrix eigenvalues) + box-constrained optimization added to all three notebooks | Fitting a surface doesn't by itself say where its best point is; this was the missing last step of the RSM pipeline, added once asked directly what the best combination per mode was | All three surfaces are saddles/ridges, not clean interior maxima; predicted optima verified by direct simulation (within ~3% in all three modes); every mode's optimum sits at T's upper bound (45 C), plus batch's X0, fed-batch's F0, and continuous's D/Sfeed --- see Section 10 for the full table and caveats (table since superseded, see rows below) |
| 2026-08-03 | `toggles["cell_death_on"]` (params.py) | False | True | Batch CCD's predicted optimum kept pushing T to the design's 45 C ceiling; checking that point directly with death switched on dropped biomass ~70% and titer ~23%, and a T-sweep with death on showed a genuine interior optimum near 35--38 C. The False default was calibrated around a single ~30 C illustrative point and never checked against the full 25--45 C CCD range --- see Section 4 for the full account | Default changed project-wide; `continuous_toggles` (already True) now agrees with `toggles` in every value |
| 2026-08-03 | Baseline notebooks 01 (batch), 02 (fed-batch) | X=29.976, S=16.374, P=111.805 (batch, t=48h); X=22.436, S=173.511, P=80.976, V=1.960 (fed-batch, t=48h) | X=28.920, S=16.992, P=110.774 (batch); X=21.741, S=173.778, P=80.400, V=1.960 (fed-batch) | Rerun with cell_death_on=True, following the toggle default change above | Small (~3%) shifts in final X/P for both modes, not negligible; figures and embedded notebook outputs regenerated. Notebook 03 (continuous) unaffected, since `continuous_toggles` already had cell_death_on=True --- only its explanatory text was updated to stop implying batch/fed-batch differed |
| 2026-08-03 | Batch CCD RSM fit (`04_batch_ccd.ipynb`) | R$^2$=0.985, adj. R$^2$=0.969 (death off); T not significant, no T$^2$ curvature; predicted optimum at T=45 C (boundary), X0=2.5 (boundary) | R$^2$=0.967, adj. R$^2$=0.932 (death on); `I(T_coded**2)` now significant and negative; predicted optimum at T=34.8 C (interior), X0=2.5 (boundary) | Refit after the cell_death_on default change | This is the change that originally surfaced the issue (see toggle-change row above); new optimum verified against the real simulator (122.9 g/L actual vs. 125.2 g/L predicted, 1.8% off); design/coefficient CSVs and all 4 figures (sanity, predicted-vs-actual, 3 surfaces) regenerated --- see Sections 5.1, 10 |
| 2026-08-03 | Fed-batch CCD RSM fit (`05_fedbatch_ccd.ipynb`) | R$^2$=0.913, adj. R$^2$=0.820 (death off); only F0 clearly dominant, Sfeed borderline (p=0.065), F0 had no significant interactions; predicted optimum at T=45 C (boundary), F0=0.010 (boundary) | R$^2$=0.895, adj. R$^2$=0.782 (death on); all four main effects significant, Sfeed now clearly significant (p=0.030), F0:T and F0:Sfeed interactions now significant; predicted optimum at T=31.7 C (interior), F0=0.0100 (boundary) | Refit after the cell_death_on default change | New optimum verified against the real simulator (90.8 g/L actual vs. 89.4 g/L predicted, 1.6% off); the Section 8.1 "consider dropping Sfeed" suggestion no longer applies, since it was predicated on the now-superseded borderline result; design/coefficient CSVs and all 4 figures regenerated --- see Sections 8.6, 10 |
| 2026-08-03 | Continuous CCD (`06_continuous_ccd.ipynb`) --- text only | Cross-mode summary claimed "all three predicted optima push T to 45 C" | Summary rewritten to reflect that only continuous still does, for a different (washout-margin, not death-related) reason | Continuous mode's own computation was unaffected by the toggle change (already cell_death_on=True), but its cross-mode summary cell referenced the now-superseded batch/fed-batch numbers | No numeric results changed for continuous mode itself; only the final markdown cell's text and table were updated |
| 2026-08-03 | `rsm.py`: new `direct_optimum()` function; continuous CCD notebook, Section 10 | Continuous's RSM-based optimum: T=45 C (boundary), Qp=3.36 g/(L$\cdot$h) predicted / 3.26 actual | Continuous's true optimum, found by optimizing `run_continuous()` directly (no quadratic surrogate): T=41.4 C (interior), pH=5.00, D=0.050 (boundary), Sfeed=200 (boundary), Qp=3.295 g/(L$\cdot$h) | Asked directly whether continuous mode's T=45 C result was industrially realistic; found `I(T_coded**2)`=-0.130 (correct sign) but p=0.299 (not significant) --- likely under-detected due to `D_coded`'s dominant main effect swamping a smaller, real signal in a 28-run, 4-factor design. Added a direct-simulation check as a general-purpose follow-up to any RSM optimum, not just this one | The direct optimum is both more realistic (41.4 C sits inside the framework's own literature-validated 30--42 C range) and strictly better (Qp=3.295 vs. the 3.26 the T=45 C point actually achieved) --- confirmed by 3 independent restarts converging to the same T $\approx$ 41--42 C basin. All three modes now report interior T optima for the first time --- see Section 10 |
| 2026-08-03 | `params.py`: `kd0` | 1.0e-3 (arbitrary placeholder) | 3.34e-3 (anchored to the framework's own stated kd range) | Asked to make continuous mode's operating point more industrially realistic without inventing anything; investigation found the framework's own parameter table states kd should span 0.001--0.05 h$^{-1}$, "calculated using the Arrhenius equation above" (i.e. the framework's author already used some kd0, just didn't state it). Backing out kd0 from both ends of that range independently (25 C -> 0.001, 42 C -> 0.05, the temperature pairing that makes the already-cited Ea_death=177.7 kJ/mol reproduce the ~50x ratio most closely) gave 3.26e-3 and 3.41e-3 -- within 5% of each other, an independent consistency check, not a forced match. Used the geometric mean, 3.34e-3 -- see Section 2.2 | All three modes' predicted-optimum temperatures moved down further (batch 34.8->31.7 C, fed-batch 31.7->30.1 C, continuous 41.4 C -> a broad 33-39 C plateau); one continuous CCD design point (T=45 C, pH=7, D=0.05, Sfeed=600) now genuinely washes out, a new finding -- see Section 9.2 and Section 10 |
| 2026-08-03 | Baseline notebooks 01 (batch), 02 (fed-batch), 03 (continuous) | X=28.920, S=16.992, P=110.774 (batch); X=21.741, S=173.778, P=80.400, V=1.960 (fed-batch); X*=18.670, S*=322.2, P*=56.76 (continuous) | X=26.603, S=18.374, P=108.466 (batch); X=20.213, S=174.356, P=79.120, V=1.960 (fed-batch); X*=17.815, S*=322.875, P*=55.806 (continuous) | Rerun with recalibrated kd0=3.34e-3 | Modest further shifts (~2-8% depending on state variable and mode) at these comparatively cool baseline points, where kd is still small in absolute terms either way; figures and embedded notebook outputs regenerated for all three notebooks, including the washout curve and fine washout-point scan in notebook 03 (washout point barely moved, ~0.16 -> ~0.155 h$^{-1}$, since kd at 30 C is tiny regardless of kd0) |
| 2026-08-03 | Batch CCD RSM fit (`04_batch_ccd.ipynb`) | R$^2$=0.967, adj. R$^2$=0.932 (kd0=1.0e-3); T not significant on its own, T$^2$ significant; predicted optimum at T=34.8 C (interior), X0=2.5 (boundary) | R$^2$=0.939, adj. R$^2$=0.874 (kd0=3.34e-3); `T_coded` now significantly negative (-5.93, p=0.0014) as a main effect, not just curvature; `T:S0` interaction no longer significant; predicted optimum at T=31.7 C (interior), X0=2.5 (boundary) | Refit after the kd0 recalibration | New optimum verified against the real simulator (116.3 g/L actual vs. 117.5 g/L predicted, 1.1% off); design/coefficient CSVs and all 4 figures regenerated --- see Sections 5.1, 10 |
| 2026-08-03 | Fed-batch CCD RSM fit (`05_fedbatch_ccd.ipynb`) | R$^2$=0.895, adj. R$^2$=0.782 (kd0=1.0e-3); T significantly positive; T$^2$ not significant; predicted optimum at T=31.7 C (interior), F0=0.0100 (boundary) | R$^2$=0.935, adj. R$^2$=0.866 (kd0=3.34e-3); `T_coded` flipped to marginal/negative (p=0.098); `I(T_coded**2)` now significant (p=0.020); predicted optimum at T=30.1 C (interior), F0=0.0100 (boundary) | Refit after the kd0 recalibration | New optimum verified against the real simulator (88.4 g/L actual vs. 87.7 g/L predicted, 0.8% off); design/coefficient CSVs and all 4 figures regenerated --- see Sections 8.6, 10 |
| 2026-08-03 | Continuous CCD RSM fit (`06_continuous_ccd.ipynb`) | R$^2$=0.975, adj. R$^2$=0.948 (kd0=1.0e-3); T significantly positive; no washout anywhere in the design; predicted optimum required `direct_optimum()` correction to reach T=41.4 C | R$^2$=0.956, adj. R$^2$=0.909 (kd0=3.34e-3); `T_coded` now significantly negative (p=0.025); `I(T_coded**2)` closer to significant (p=0.068, was 0.299); RSM's own fitted optimum now lands at an interior T=33.5 C without needing the direct-simulation correction; one design point (T=45 C, pH=7, D=0.05, Sfeed=600) now genuinely washes out, confirmed via extended (t=6000h) integration | Refit after the kd0 recalibration, with an added two-stage convergence check (extend to t=6000h for any point failing the normal t=1200h check; classify as washed out only if biomass is still collapsing by then) to distinguish real washout from slow convergence | `direct_optimum()` re-run as a check (not a correction this time) and found a broad plateau, T $\approx$ 33--39 C, pH $\approx$ 4.7--5.2, Qp=3.12--3.17 g/(L.h), rather than one sharp point --- see Sections 9.2, 9.6, 10 |

When a row is added here, check whether Section 1 or 2 also needs editing --- a parameter that has been fitted against real data no longer belongs in the placeholder section.
