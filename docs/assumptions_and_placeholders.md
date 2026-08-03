---
title: "Parameter Assumptions \\& Decisions Log"
subtitle: "Bioethanol Fermentation Kinetic Model --- accompanies src/fermentation/params.py"
author: ""
date: "Created 2026-07-30 $\\cdot$ Updated 2026-08-03 (fed-batch mode, continuous mode; RSM/CCD design decisions, all three modes; substrate-floor guard fix; RSM fit results, all three modes) $\\cdot$ This document should be updated whenever params.py changes."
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

Sections 1 and 2 are the core split for batch mode: literature-sourced values with their citations, then placeholder values with the reasoning behind each choice and what would be needed to replace it. Sections 3 to 5 document the pH formulation, the model toggles, and the illustrative batch operating point. Section 6 covers the fed-batch mode additions (feed strategy and new operating parameters). Section 7 covers the continuous mode additions (dilution rate, feed strategy scope, and the cell-death toggle change). Section 8 covers the RSM/CCD design decisions for fed-batch mode, including its fitted RSM results (8.6). Section 9 covers the RSM/CCD design decisions for continuous mode, including its fitted RSM results (9.6) --- this closes out the three-mode RSM/CCD build. Section 10 is a running calibration/results log, to be filled in as parameters are tuned against real data, so that any result produced at any point can be tied back to the exact parameter set that produced it.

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

**2.2 kd0 = 1.0e-3 h$^{-1}$ (cell-death Arrhenius pre-exponential)**

*Value used* 1.0 $\times$ 10$^{-3}$ h$^{-1}$.

*Why* Ea_death is sourced (Phisalaphong et al. 2006), but the pre-exponential factor that goes with it is not tabulated anywhere I could find. The value is currently inert in batch mode, since cell_death_on = False there and the framework states that cell death is safe to ignore over batch runs of 24--72 h. It is no longer inert in continuous mode --- see Section 7.4.

*To replace / validate* Fit against viability-loss data if cell death is switched on for high-temperature CCD points, or find a published base death rate for S. cerevisiae under comparable conditions. Until then, any run with the death term enabled should be treated as qualitative.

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
| cell_death_on | False | Framework says cell death is safe to ignore given typical 24--72 h batch run times; the term is left in the code but inactive, so it can be switched on for high-temperature CCD points |

## Section 5 --- Batch Operating Conditions Placeholder

The conditions dictionary (T = 303.15 K / 30 \textdegree{}C, pH = 5.0) is a single illustrative test point, chosen because it sits comfortably inside the CCD design ranges. It exists only to give the first sanity-check integration something to run on, and carries no meaning beyond that --- it is not a center point, an optimum, or a recommended operating condition.

| Factor | Placeholder value | CCD design range |
|:--|:--|:--|
| T | 303.15 K (30 \textdegree{}C) | 25--45 \textdegree{}C |
| pH | 5.0 | 4.0--7.0 |
| S0 | not set in conditions | 100--200 g/L |
| X0 | not set in conditions | 0.5--2.5 g/L |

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

*Why* The framework's parameter table states cell death "becomes more important in continuous mode, especially at low dilution rates or high temperatures, since cells spend longer in the tank" --- batch/fed-batch runs are capped at 24-72h, but a continuous reactor can run indefinitely, so the same ignore-it-by-default choice isn't safe here. Keeping this as a separate continuous_toggles dict, rather than editing toggles in place, means the batch/fed-batch default (cell_death_on=False) stays exactly as previously validated.

*To replace / validate* kd0 itself is still the same unvalidated placeholder pre-exponential from Section 2.2 --- turning the term on in continuous mode makes that placeholder load-bearing for the first time, so it should be prioritised for fitting/validation before continuous-mode ethanol titer numbers are reported as findings.

**7.5 Observed: steady-state relation confirmed; washout point located empirically**

*What was found* At the baseline operating point (D=0.05 h$^{-1}$), the model reaches steady state by t~500h: X*=18.67 g/L, S*=322.2 g/L, P*=56.76 g/L. At that state, mu(S*,P*,T,pH) = 0.05099 h$^{-1}$, matching D + kd = 0.05 + 0.001 = 0.05100 h$^{-1}$ to within numerical tolerance --- confirming the ODE correctly reduces to the framework's steady-state relation (refined here to mu* = D + kd rather than mu* = D, since cell_death_on=True in this mode). A washout_scan() sweep of D from 0.01 to 0.25 h$^{-1}$ (each point integrated to t=600-800h) reproduced the classic hill-shaped washout curve described in the framework: X* rises with D, peaks near D~0.04-0.05 h$^{-1}$, then collapses toward zero. A finer sweep located the washout point at approximately D~0.15-0.16 h$^{-1}$ --- consistent with, and somewhat below, the ~0.251 h$^{-1}$ best-case ceiling computed in 7.2.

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

**8.6 RSM fit results (`05_fedbatch_ccd.ipynb`, 2026-08-03)**

*What was found* All 28 design points ran successfully, with no substrate-floor issue (min S_final comfortably positive across the whole design --- the continuous feed keeps substrate supplied, unlike batch's low-S0 corners). Fitting the same second-order model used for batch (Section 8.4's response, coded units) gave R-squared=0.913, adjusted R-squared=0.820 --- a solid but visibly weaker fit than batch's 0.985. `F0_coded` came out with the single largest main-effect coefficient in the model, strongly significant, confirming the F0-dominance finding from the pre-CCD sweeps in 8.1. `Sfeed_coded` came out at p=0.065 --- right at the edge of the conventional 0.05 cutoff, neither clearly significant nor clearly not, which is consistent with (though slightly stronger than) the "essentially flat" effect the 8.1 sweeps found. `T_coded`, `pH_coded`, `T_coded:pH_coded`, and `T_coded:Sfeed_coded` were also significant; none of the four quadratic terms were, consistent with the Sfeed range (200--600 g/L) sitting entirely above the Andrews peak (~93 g/L) rather than spanning it the way batch's S0 range did.

*To replace / validate* The Sfeed borderline-significance result (8.1's predicted outcome, now observed) is a genuine open decision: drop Sfeed to a 3-factor fed-batch design in a later iteration, or keep it and report the p=0.065 result as-is. Not decided here --- flagged for whenever the fed-batch CCD is revisited.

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

**9.6 RSM fit results (`06_continuous_ccd.ipynb`, 2026-08-03)**

*What was found* Using t_span=(0, 800h) with an explicit convergence check (final state vs. state at 90% of the horizon, flagged if the relative change exceeds 1%), all 28 design points succeeded and converged (worst case ~0.16% drift, effectively flat). No washout anywhere in the design --- the lowest X* across all 28 points stayed comfortably positive, confirming the D range chosen in 9.2 keeps real margin at every design corner, not just the one originally checked. Fitting the second-order model on Qp gave R-squared=0.975, adjusted R-squared=0.948 --- close to batch's fit quality (0.985) and stronger than fed-batch's (0.913). D_coded has by far the largest main-effect coefficient, as expected since Qp=D$\cdot$P* bakes D into the response twice over; T, pH, and D are all significant main effects, and D's interactions with T, pH, and (most strongly) Sfeed are all significant. None of the four quadratic terms reached significance, nor did T$\times$pH or T$\times$Sfeed --- curvature and interaction in this design concentrate almost entirely around D. As with batch mode, the classical lack-of-fit F-test is inapplicable (center points deterministic, zero pure error); the worst residual fell at the coldest/highest-pH/highest-D/highest-Sfeed corner --- the corner closest to the washout boundary the D range was built to avoid, mirroring how batch's worst residual fell exactly at its own substrate-depletion transition.

*To replace / validate* None currently --- this closes out the three-mode RSM/CCD build the supervisor asked for. Remaining open items are cross-cutting rather than continuous-specific: the beta/Pmax gating decision (8.5(b)), the fed-batch Sfeed borderline-significance decision (8.6), and an eventual cross-mode comparison discussion for the thesis (batch dominated by S0 curvature, fed-batch by F0 as a simple dilution dial, continuous by D interacting with everything).

## Section 10 --- Calibration \& Results Log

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

When a row is added here, check whether Section 1 or 2 also needs editing --- a parameter that has been fitted against real data no longer belongs in the placeholder section.
