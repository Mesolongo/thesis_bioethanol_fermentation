---
title: "Parameter Assumptions \\& Decisions Log"
subtitle: "Bioethanol Fermentation Kinetic Model --- accompanies src/fermentation/params.py"
author: ""
date: "2026-08-10, revised 2026-12-07"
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

This log keeps parameter values that come from published sources separate from values I chose myself. The point is diagnostic. When a simulation result looks off - an implausible ethanol titer, a growth curve that stalls too early, a temperature response that's too steep - I want to be able to check quickly whether that's genuine model behaviour coming from sourced kinetics, or just an artefact of one of the assumptions below. Without that split, every strange result means re-deriving the whole thing from scratch to figure out where it came from.

Sections 1 and 2 are the core split for batch mode: literature-sourced values with their citations, then placeholder values with the reasoning behind each choice and what it would take to replace it. Sections 3 to 5 cover the pH formulation, the model toggles, and batch mode's own CCD/RSM results (5.1). Section 6 covers what fed-batch mode adds. Section 7 covers what continuous mode adds. Section 8 covers fed-batch's RSM/CCD design and results (8.6), and Section 9 does the same for continuous mode (9.6). Section 10 pulls together the predicted best operating point for each mode. Section 11 lists what's still open - what's still a placeholder, and what it would take to replace each one with real data.

The four sensitivity analyses requested at supervisor review are reproduced in full in `docs/sensitivity_analyses.md`, which collects them in one place; Sections 5.2--5.5 below carry the same results inline, alongside the parameter entries they bear on.

## Revision --- December 2026 (supersedes the numerical results in Sections 5, 8, 9 and 10)

Five major revision points from supervisor review (Dr. Nihal) changed the model and the analysis. Where this section disagrees with a number further down, this section and notebooks 01--07 are current; Sections 5--9 below are kept as the record of the earlier analysis, and Section 10 has been replaced.

**1. Ethanol yield made consistent with sugar consumption.** The earlier growth-associated yield, alpha $\times$ Yxs = 2.0 $\times$ 0.286 = 0.572 g/g, exceeded the stoichiometric glucose-to-ethanol maximum of 0.511 g/g, and the non-growth-associated term beta$\times$X produced ethanol without consuming sugar (at S0 = 100 g/L the batch model gave 59.15 g/L, at least 0.592 g/g; the continuous baseline gave 0.561 g/g). Now (`kinetics.reaction_rates()`): alpha = Yps/Yxs = 0.431/0.286 = 1.507 g-P/g-X (derived, no longer a placeholder), and the non-growth route consumes beta$\times$f\_P$\times$X/Yps of sugar. Every gram of ethanol therefore consumes 1/Yps g of sugar, and ethanol per gram of sugar *consumed* (the sugar basis used throughout) is at most Yps = 0.431 g/g, lower when maintenance is active. A yield check is reported for every run of every mode (notebook 07, `results/tables/yield_check_all_modes.csv`): 0.28--0.41 g/g, all below 0.431.

**2. Smooth substrate gate.** Once the non-growth route consumes sugar, the hard on/off switch at S = 0 made the solver chatter (fed-batch runs at low feed rate stalled for minutes). Maintenance and non-growth ethanol are now multiplied by S/(S + K\_gate) with K\_gate = 0.1 g/L, a numerical device, not a kinetic parameter; results away from sugar exhaustion are unchanged.

**3. Temperature range 30--42 \textdegree{}C.** All three CCDs now span 30--42 \textdegree{}C, the range over which the temperature parameters (Ea\_growth, Ea\_death; Phisalaphong et al. 2006) were measured and at every point of which *S. cerevisiae* was fermented in that study. With the corrected model, the 25--45 \textdegree{}C design placed the batch RSM candidate at 43.4 \textdegree{}C, a temperature lethal to ordinary *S. cerevisiae*, while the direct simulator search stayed at 41.2 \textdegree{}C. The rule (no extrapolation of the temperature kinetics in either direction) was set from the data range, and the 25--45 \textdegree{}C designs are rerun in notebooks 04--06 as sensitivity analyses and reported in full.

**4. Results as ranges and within bounds; efficiency defined; surrogate validated out of sample.** Batch: combinations reaching a 70 g/L target (about 95% of Pmax) are reported with time to target and residual sugar. Fed-batch: ethanol mass at harvest, yield on sugar consumed and residual sugar are reported with the titre, and the optimum is searched for each. Continuous: the best productivity is reported as the best found within the stated bounds, with the productivity/washout map and the margin to washout. The quadratic surrogates are checked against the simulator at new settings, and factor effects are read from coefficient sizes, response plots and sensitivity analyses, not p-values (identical centre runs, zero pure error).

## Section 1 --- Literature-Sourced Parameters

These values come from published work and shouldn't be changed without a citation to back it up.

| Parameter | Value | Meaning | Source |
|:--|:--|:--|:--|
| mu_max | 0.5086 h$^{-1}$ | Max specific growth rate | Zentou et al. 2019, molasses (Andrews) |
| Ks | 47.54 g/L | Substrate saturation constant | Zentou et al. 2019 |
| Ki | 181.02 g/L | Substrate inhibition constant | Zentou et al. 2019 |
| Ea_growth | 34.61 kJ/mol | Arrhenius activation energy, growth | Phisalaphong et al. 2006 |
| Ea_ethanol | 34.96 kJ/mol | Arrhenius activation energy, ethanol formation | Phisalaphong et al. 2006 (precise figure; framework PDF rounds to ~35.0) |
| Ea_death | 177.7 kJ/mol | Arrhenius activation energy, cell death | Phisalaphong et al. 2006 |
| n | 0.83 | Levenspiel ethanol-inhibition exponent | Adopted from Zentou 2021's fitted byproduct-inhibition coefficient, the closest published analogue available (not a literally-fitted Levenspiel n) |
| Pmax | 73.55 g/L | Peak ethanol concentration (growth fully stops) | Kechkar et al. 2025, one study's observed peak. The framework's own literature review separately gives a broader "typical for strains" range of 90--100 g/L, so 73.55 g/L is a conservative pick, but it's the most specific, directly-measured citation I found. Silva et al. 2024 (*Biotechnology and Bioengineering*) model this ceiling as a function of temperature and S0 rather than a fixed number, finding it highest around T=28--32 \textdegree{}C and S0~200 g/L and decreasing as T rises further - a more recent alternative worth reviewing before treating Pmax as fixed (see Section 11) |
| pH_opt_ethanol | 5.5 | Center of ethanol-production pH Gaussian | Narendranath \& Power, 2005 |
| Yxs | 0.286 g/g | Biomass yield on substrate | Zentou et al. 2019, Andrews model (the framework's general table separately lists a broader range, 0.05--0.12, from other sources, but I used the explicit Andrews-model figure since that's what was actually fitted) |
| Yps | 0.431 g/g | Ethanol yield on substrate | Zentou et al. 2019, Andrews model |

## Section 2 --- Assumptions \& Placeholder Values (batch mode)

None of the parameters below have a usable literature number. Each one is set to a physically reasonable value so the model runs end-to-end and produces curves worth looking at, but none of them is a measurement. Every parameter in this section needs either fitting against real data or an explicit defence in the thesis methods section before any result that depends on it gets reported as a finding.

**2.1 T_ref = 303.15 K (30 \textdegree{}C)**

*Value used* 303.15 K - the Arrhenius reference temperature mu_max is taken to apply at.

*Why* I confirmed this directly against Zentou et al. 2019 (Zentou, Abidin et al., *Biomolecules* 9(8):308): "The fermentation temperature was kept at 30 \textdegree{}C using a water jacket" for the batch runs that mu_max, Ks, and Ki (Section 1) were fitted from. So T_ref = 30 \textdegree{}C isn't really an assumption on my part; it's just the source's own fixed experimental temperature.

*Consistency with the broader literature.* This also lines up with the wider consensus for standard (non-thermotolerant) *S. cerevisiae* ethanol fermentation, which puts the optimum somewhere in the high-20s to low-30s \textdegree{}C. Several molasses/sugarcane studies report 30 \textdegree{}C as optimal - one RSM study lands on S0=200 g/L, pH 5.0, T=30 \textdegree{}C, 72h as its optimized conditions, and a corn-substrate kinetic study found that fermentation kept at 30 \textdegree{}C beat 33, 35, 38, and 42 \textdegree{}C. Silva et al. 2024 (*Biotechnology and Bioengineering*), who model the ethanol ceiling itself as a function of T and S0, find the highest achievable ceiling at T=28--32 \textdegree{}C and S0~200 g/L, decreasing as T climbs past that band. 25 \textdegree{}C sits just below this consensus range. The CCD box (25--45 \textdegree{}C) extends below it on purpose, to test whether the ceiling holds outside the narrower literature-typical window - not because 25 \textdegree{}C itself is expected to be favorable.

*Caveat: the 45 \textdegree{}C upper bound is a model extrapolation, not a validated one.* Phisalaphong et al. 2006 - the source of Ea\_death and (indirectly) kd0 - only measured experimentally from 30--42 \textdegree{}C. This thesis's own literature review states that temperatures above 40 \textdegree{}C cause protein denaturation in *S. cerevisiae*, consistent with real, severe viability loss in that upper region, not a modeling artefact. So kd(45 \textdegree{}C) (Section 2.2) is produced by extending the fitted Arrhenius relationship 3 \textdegree{}C past the range it was actually fit on, not by interpolating within measured data. The CCD's upper axial point should be read as a deliberate stress-boundary probe - included so the design can distinguish genuine ceiling-saturation from a model that simply wasn't pushed hard enough to show cell death dominating - rather than as a claim that 45 \textdegree{}C is itself a meaningful or survivable operating condition. Section 5.5 checks directly whether tightening the range to the literature-matched 25--42 \textdegree{}C box changes any reported conclusion.

**2.2 kd0 = 3.34e-3 h$^{-1}$ (cell-death Arrhenius pre-exponential)**

*Value used* 3.34 $\times$ 10$^{-3}$ h$^{-1}$ at T\_ref = 30 \textdegree{}C.

*Why* Ea\_death is sourced (Phisalaphong et al. 2006), but the pre-exponential factor that pairs with it isn't tabulated anywhere in the framework. The framework's own parameter table does state a typical range for kd though: "0.001--0.05 h$^{-1}$ (rises quickly with temperature), calculated using the Arrhenius equation above." That means the framework's author used *some* kd0 to get that range, just without writing it down, the same way Ea\_death was stated but its pre-exponential wasn't. Working backward: for Ea\_death = 177.7 kJ/mol to produce a 50x ratio (0.05/0.001) between a low and high temperature, those two temperatures need to sit about 17 \textdegree{}C apart. A 25--42 \textdegree{}C window gives a 47.8x ratio, the closest match among the plausible candidates (25--45 \textdegree{}C gives 90.6x, 30--42 \textdegree{}C gives 14.7x). That window isn't arbitrary either - it's the same one the framework already anchors mu\_max to (its "roughly 30--42 \textdegree{}C" tested range) and the same one it cites for abrupt death onset ("around 38--40 \textdegree{}C").

Backing out kd0 from each end of the range independently: kd(25 \textdegree{}C) = 0.001 implies kd0 = 3.26e-3, and kd(42 \textdegree{}C) = 0.05 implies kd0 = 3.41e-3. Those two independent estimates land within 5% of each other, which is a real consistency check, not a forced match. I used the geometric mean, 3.34e-3.

Resulting kd(T) at a few reference points: kd(25 \textdegree{}C) = 0.00102 h$^{-1}$, kd(30 \textdegree{}C) = 0.00334 h$^{-1}$, kd(38 \textdegree{}C) = 0.0205 h$^{-1}$, kd(42 \textdegree{}C) = 0.0489 h$^{-1}$, kd(45 \textdegree{}C) = 0.0928 h$^{-1}$.

*To replace / validate* This is a better-anchored placeholder than most, but it's still not a literature measurement - the framework itself says kd's base rate is "not directly tabulated." Real viability-loss data, or a published base death rate for S. cerevisiae under comparable conditions, would supersede this. Every titer/productivity number in this document should be read as consistent with the framework's own stated ranges, not as independently validated against outside data.

**2.3 alpha = Yps/Yxs = 1.507 g-P/g-X (Luedeking--Piret growth-associated) --- DERIVED (revised Dec 2026)**

*Value used* alpha = 0.431/0.286 = 1.507 g ethanol per g biomass formed.

*Why* Earlier this was an independent placeholder (2.0, the low end of the framework's 2--5 range). That made the growth-associated ethanol yield alpha $\times$ Yxs = 0.572 g/g, above the 0.511 g/g stoichiometric maximum. Since forming 1 g of biomass consumes 1/Yxs g of sugar in the model, setting alpha = Yps/Yxs makes the growth route convert sugar to ethanol at exactly the literature ethanol yield Yps = 0.431 g/g (Zentou et al. 2019, the same source and experiments as Yxs). alpha is therefore no longer a free parameter; `params.with_yield()` keeps it consistent when Yps or Yxs is varied in sensitivity runs.

*To replace / validate* Fit Yps and Yxs (and with them alpha) jointly from batch time-course data. Note that Yxs and Yps are apparent yields from molasses fermentations; no elemental (carbon) balance is imposed.

**2.4 beta = 0.05 g-P/(g-X$\times$h) (non-growth-associated)**

*Value used* 0.05 g ethanol per g biomass per hour.

*Why* Again, no numeric source - the framework only describes this term qualitatively, as "small but non-zero, strain-dependent." I picked a value small enough that it doesn't dominate the growth-associated term, but large enough to keep ethanol production going once growth has stopped, which is the whole point of the term. Since the December 2026 revision this route consumes sugar at beta$\times$f\_P$\times$X/Yps, i.e. at the same yield Yps as the growth route, instead of producing ethanol from nothing. In the ODEs, `beta*X` is switched off smoothly as sugar runs out (S/(S + K\_gate), K\_gate = 0.1 g/L) and throttled by the same Levenspiel P-inhibition factor, `levenspiel_factor(P, Pmax, n)`, that already throttles the growth-associated `alpha*mu*X` term to zero as P approaches Pmax. Physically, Pmax is the ethanol concentration at which the cell's overall metabolism shuts down, not just a growth-specific ceiling, so both production routes need to be capped together.

*To replace / validate* Fit from data, focusing on the post-growth part of the curve where beta is the only production route left. Keep an eye on this parameter in the beta_on with/without sensitivity comparison - if toggling it barely moves the final titer, the magnitude is too small to matter and needs revisiting.

**2.5 ms = 0.03 g-S/(g-X$\times$h) (Pirt maintenance constant)**

*Value used* 0.03 g substrate per g biomass per hour.

*Why* Phisalaphong et al. 2006 confirms this term exists and is roughly temperature-stable, but only shows it graphically - no tabulated value. I used the midpoint of the framework's 0.02--0.04 reference range. `ms*X` is switched off smoothly as sugar runs out (S/(S + K\_gate), K\_gate = 0.1 g/L) in the ODEs, since it has no substrate-dependence of its own and would otherwise keep draining S below zero after substrate is actually gone.

*To replace / validate* Digitize the Phisalaphong graph to get a real number, or fit from the maintenance phase of batch data (late-stage substrate consumption once growth has stopped). Cross-check against the maintenance_on toggle comparison.

## Section 3 --- Gaussian pH Terms (detailed)

The coding prompt specifies that pH acts in two separate places in the model, with two different shapes: a near-flat factor on growth across the target range, and a sharply peaked factor on ethanol production. That's more specific than the framework PDF, which gives a single generic pH formula applied uniformly. Where the two disagree I followed the prompt, since the two-term treatment matches the physical picture better - yeast tolerates a fairly wide pH band for growth, but ethanol productivity is a lot more sensitive to it.

**3.1 Growth-phase factor**

pH_opt_growth = 5.0, sigma_pH_growth = 3.0. Neither source gives a specific growth optimum, so I centered the Gaussian at 5.0 (the midpoint of the 4--6 target range) with a deliberately wide sigma. The wide sigma means the curve barely moves inside the 4--6 window but still decays meaningfully outside it.

| pH | 4.0 | 4.5 | 5.0 | 5.5 | 6.0 | 7.0 |
|:--|:--|:--|:--|:--|:--|:--|
| factor | 0.895 | 0.973 | 1.000 | 0.973 | 0.895 | 0.641 |

There's a roughly 10% dip at the edges of the 4--6 target range and a real penalty by pH 7. That matches the "near-flat in range, degrading outside" description without being literally flat, which wouldn't be physical anyway.

**3.2 Ethanol-production-phase factor**

pH_opt_ethanol = 5.5 is sourced (Narendranath \& Power, 2005). sigma_pH_ethanol = 0.7 isn't - the framework suggests either fitting it or using Graves et al. 2006, with a plausible range of 0.5--1, so I used the midpoint.

| pH | 4.0 | 4.5 | 5.0 | 5.5 | 6.0 | 6.5 | 7.0 |
|:--|:--|:--|:--|:--|:--|:--|:--|
| factor | 0.010 | 0.130 | 0.600 | 1.000 | 0.600 | 0.130 | 0.010 |

Production is effectively shut down by pH 4 (factor 0.010), which matches the framework's own observation that ethanol formation is essentially shut down at pH 4. The result is a genuine narrow peak at 5.5, not a plateau.

*Note.* If CCD points near the edges of the pH 4.0--7.0 design space come out at implausibly low ethanol titer, sigma_pH_ethanol is the first thing to revisit - a sigma of 0.7 puts the design-space corners deep in the tail of the Gaussian, where small changes in sigma produce large changes in predicted titer.

## Section 4 --- Toggles

Model terms that can be switched on or off, with the reasoning behind each default.

| Toggle | Default | Rationale |
|:--|:--|:--|
| maintenance_on | True | The prompt specifies the Pirt maintenance term should be included in batch mode, with the option to toggle it off later for a with/without sensitivity comparison |
| beta_on | True | Same reasoning for the Luedeking--Piret non-growth-associated term |
| cell_death_on | True (all three modes) | See below |

**cell_death_on = True.** kd0's Arrhenius scaling uses Ea_death = 177.7 kJ/mol (Section 1), about 5$\times$ growth's own Ea_growth = 34.61 kJ/mol, so death accelerates much faster than growth as T rises - which is exactly what the framework's qualitative description of temperature effects implies. That mechanism is what makes each mode's temperature response turn over at the top of the range rather than improving indefinitely, but it surfaces differently in each mode's fitted RSM, and the three shouldn't be described as if they behaved alike:

| Mode | T main effect | T$^2$ curvature | Where the optimum sits |
|:--|:--|:--|:--|
| Batch | not significant (p=0.925) | not significant (p=0.801) | Response is saturated at Pmax across most of the design box, so the fit resolves no T structure; direct simulation shows a flat tie from 25--43 \textdegree{}C, with titer falling only above ~44 \textdegree{}C (Sections 5.1--5.2) |
| Fed-batch | not significant (p=0.521) | significant, negative (-5.33, p=0.048) | Interior, T=33.1 \textdegree{}C (Section 8.6) |
| Continuous | significant, negative (-0.151, p=0.025) | negative, just short of significance (-0.311, p=0.071) | Interior, T=33.4 \textdegree{}C by RSM / 35.6 \textdegree{}C by direct simulation (Section 9.6) |

So fed-batch and continuous both show genuine temperature sensitivity with an interior optimum, while batch's fixed-48h response can't distinguish temperatures at all once substrate is sufficient. Batch's insensitivity is a property of the *response variable* rather than of the kinetics: time-to-ceiling, measured on the same model, does find a real interior optimum near T=41 \textdegree{}C (Section 5.2).

Continuous mode's own `continuous_toggles` dict is kept separate from the shared `toggles` dict, since existing code and notebooks import it by name, but the two agree on every value.

## Section 5 --- Batch Operating Conditions

The `conditions` dictionary (T = 303.15 K / 30 \textdegree{}C, pH = 5.0) is just a single illustrative test point, chosen because it sits comfortably inside the CCD design ranges. It exists only to give the first sanity-check integration something to run on. It's not a center point, an optimum, or a recommended operating condition.

| Factor | Placeholder value | CCD design range |
|:--|:--|:--|
| T | 303.15 K (30 \textdegree{}C) | 25--45 \textdegree{}C |
| pH | 5.0 | 4.0--7.0 |
| S0 | not set in conditions | 100--200 g/L |
| X0 | not set in conditions | 0.5--2.5 g/L |

**5.1 RSM/CCD results (`04_batch_ccd.ipynb`)**

The fitted second-order model gives R-squared = 0.986, adjusted R-squared = 0.971 (F = 65.89, p = 1.0e-09). `S0_coded` (coef 6.620, p < 0.001) and its squared term (coef -7.466, p < 0.001) dominate the fit (Andrews curvature). Neither `T_coded` (p = 0.925) nor `I(T_coded**2)` (p = 0.801) is significant: temperature enters this fit only through its `T:S0` interaction (p = 0.022). The remaining terms clearing p < 0.05 are `X0_coded` (p = 0.047), `pH_coded:S0_coded` (p = 0.034), and `pH_coded:X0_coded` (p = 0.039). This is consistent with the flat-response finding below - once S0 clears the threshold, T and pH have almost nothing left to act on within a fixed-48h response.

But the real, verified finding for batch mode is a substrate (S0) threshold, not a temperature or pH optimum. Direct simulation - not the RSM surrogate, which can carry regression noise - shows that once S0 is above about 150 g/L (checked at T=30 \textdegree{}C, pH=5.0, X0=2.5 g/L), the model reaches the ethanol ceiling, Pmax = 73.55 g/L, within 48h regardless of T, pH, or X0. Sweeping T from 25 to 44 \textdegree{}C and pH from 4.0 to 6.0 at S0=173.5 g/L gives exactly 73.5500 g/L every time, and varying X0 from 0.5 to 2.5 g/L at fixed S0 changes the outcome by less than 1e-10 g/L. Below the S0 threshold, batch mode is genuinely substrate-limited and titer scales with S0 (P=59.2 g/L at S0=100 g/L, climbing to the Pmax ceiling by S0~150 g/L). The only way to pull titer back down once S0 clears that threshold is pushing temperature above roughly 44--45 \textdegree{}C, where cell death starts destroying biomass faster than it can be replaced. This sweep is included as a code cell in `04_batch_ccd.ipynb`, so it's reproducible rather than just asserted here.

*Practical implication* Report batch mode's result as "reaches Pmax once S0 >= 150 g/L; T, pH, and X0 don't materially affect the outcome within the tested ranges, as long as T stays below ~44--45 \textdegree{}C." I'd avoid reporting a specific (T, pH) pair as "the batch optimum" - within the tested ranges, there isn't one; the response is tied across nearly the whole T/pH box once there's enough substrate.

*To replace / validate* It's worth reconsidering whether the CCD's own response (P at fixed t=48h) is the right one to keep using for batch mode, given how little of the design box it can distinguish once S0 is sufficient. A shorter evaluation horizon, or a "time-to-Pmax" response, would likely surface more real structure in T, pH, and X0 than the current design can.

**5.2 Time-to-ceiling: batch mode's real temperature and pH sensitivity**

Final titer being tied across T and pH doesn't mean T and pH don't matter - they still control how fast the model gets to the ceiling, just not how much ethanol is there once it arrives. Measuring time-to-99.9%-Pmax (rather than titer at a fixed 48h) at the same S0=173.5, X0=2.5 point used above turns up a real, interior optimum: time drops from 32.6h at T=25 \textdegree{}C down to a minimum of about 19.6h around T=41 \textdegree{}C, then climbs back to 21.3h by T=44 \textdegree{}C as cell death starts cutting into biomass fast enough to slow things back down. pH behaves the same way, symmetric around pH_opt_growth=5.0 (26.4h at the center, rising to 29.5h at both pH 4.0 and pH 6.0).

So there are two honest, separate answers to "what's the best temperature for batch mode," depending on the question being asked. For highest achievable titer, T and pH don't matter once S0 clears the threshold - that's Section 5.1's finding. For fastest time to reach that titer, T~41 \textdegree{}C is a genuine, mechanistically grounded optimum, close to the top of the tested range and consistent with the framework's own note that abrupt death onset starts "around 38-40 \textdegree{}C." Both are included in `04_batch_ccd.ipynb` as reproducible code cells.

**5.3 Pmax sensitivity: does the S0-threshold story hold at the literature's higher range (90--100 g/L)?**

Pmax=73.55 g/L is one study's measured peak; the framework's own broader "typical for strains" range is 90--100 g/L (Section 1). Re-running the same T-sweep and S0-threshold search with Pmax=90 and Pmax=100 instead of 73.55, at otherwise identical conditions, shows the conclusion does change, though not into a sharp temperature optimum. At Pmax=73.55, the T-spread in P(48h) across T=25--44 \textdegree{}C is exactly zero, a complete tie. At Pmax=90 and 100, a small T-dependence reappears in the raw titer numbers (about 0.21% and 0.25% spread respectively), but that's a side effect of 48h no longer being long enough to fully saturate at the higher ceiling - the same time-to-ceiling effect from Section 5.2 showing up indirectly in a fixed-time snapshot, not a new mechanism.

The bigger effect is on the S0 threshold itself: it moves from about 150 g/L at Pmax=73.55, to about 182 g/L at Pmax=90, to about 201 g/L at Pmax=100 - essentially at the top edge of the current CCD's tested S0 range (100--200 g/L). Under the higher literature Pmax, most of the design box would no longer reach the ceiling within 48h at all, and batch mode would look like a straightforwardly substrate-limited system across nearly the whole tested range, rather than a system that saturates partway through it. That is a real, structural difference in how the result should be described, driven entirely by which Pmax value is treated as correct - which is exactly the kind of sensitivity worth showing explicitly rather than assuming away.

**5.4 alpha, beta, ms sensitivity**

None of these three have a literature value (Sections 2.3--2.5). A one-at-a-time sweep across each one's plausible range (the framework's own stated range for alpha and ms; an order-of-magnitude band around the placeholder for beta, since the framework gives no numeric range for it at all), at the same S0=173.5 baseline, shows final titer at 48h barely moves for any of the three - all stay within 0.002 g/L of 73.55. That follows from the same mechanism as 5.3: at S0=173.5, the system is already well past the threshold, and both ethanol-production routes are gated by the Levenspiel factor that caps everything at Pmax regardless of how fast alpha or beta push production. These three parameters don't change how much ethanol batch mode can make in this regime, they change how fast it gets there - which shows up in time-to-ceiling instead.

alpha is the one that actually matters for timing: raising it from 2.0 to 5.0 (the top of the framework's stated range) cuts time-to-ceiling from 26.4h to 20.9h, about a 21% reduction, the largest single-parameter effect found in any of these sensitivity checks. beta has a smaller effect (28.0h at beta=0.01 down to 25.4h at beta=0.1), and ms has almost none (26.1--26.7h across its full stated range), consistent with ms only draining substrate for maintenance rather than feeding either ethanol-production route directly.

Practical takeaway: alpha, beta, and ms should stay labelled as assumptions, not calibrated parameters. Uncertainty in these three is a bigger risk to any productivity-based claim (time-to-ceiling, Section 5.2) than to the Pmax-saturation claim in Section 5.1.

**5.5 Robustness check: does the 45 \textdegree{}C extrapolation (Section 2.1 caveat) change any conclusion?**

Section 2.1 flags that the CCD's 45 \textdegree{}C upper bound sits past the 30--42 \textdegree{}C range Phisalaphong et al. 2006 actually measured, so kd(45 \textdegree{}C) is an Arrhenius extrapolation rather than a validated number. To check whether that extrapolation is load-bearing for any reported result, the full batch CCD (build\_ccd -> evaluate\_design -> RSM fit -> find\_optimum, identical pipeline to Section 5.1) was re-run with T bounded to the literature-matched 25--42 \textdegree{}C instead of 25--45 \textdegree{}C, everything else (pH 4.0--7.0, S0 100--200 g/L, X0 0.5--2.5 g/L, alpha=1, n\_center=4) unchanged.

| | Original (25--45 \textdegree{}C) | Tightened (25--42 \textdegree{}C) |
|:--|:--|:--|
| R-squared / adj. R-squared | 0.986 / 0.971 | 0.984 / 0.968 |
| Dominant significant terms | S0, S0\textsuperscript{2}, T:S0, pH:S0, pH:X0, X0 | S0, S0\textsuperscript{2}, T:S0 |
| RSM "optimum" (coded, box-constrained) | T=25.0 \textdegree{}C, pH=4.00, S0=173.5, X0=2.50 | T=25.0 \textdegree{}C, pH=4.00, S0=173.4, X0=2.50 |
| RSM-predicted P\_final at that point | 76.15 g/L | 76.16 g/L |
| Verified against real simulator | 73.55 g/L (exact Pmax) | 73.55 g/L (exact Pmax) |
| S0 threshold (T=30 \textdegree{}C, pH=5.0, X0=2.5) | 150 g/L | 150 g/L |
| Time-to-99.9%-Pmax optimum | T=41 \textdegree{}C, 19.62 h | T=41 \textdegree{}C, 19.62 h (41 \textdegree{}C is inside both boxes) |

Every headline number is unchanged. The RSM still picks the same T=25 \textdegree{}C / pH=4.00 corner as its nominal "optimum" - still the same arbitrary pick from the flat-tie region identified in Section 5.1, not a real preference for 25 \textdegree{}C - and the real simulator still verifies it at exactly 73.5500 g/L, i.e. Pmax, either way. The S0 threshold and the time-to-ceiling optimum (T~41 \textdegree{}C, comfortably inside the literature-validated 25--42 \textdegree{}C range on its own) are identical to three significant figures. Losing the 43--45 \textdegree{}C region only drops a few interaction terms (pH:S0, pH:X0, the X0 main effect) below the p<0.05 threshold, consistent with those being smaller, secondary effects rather than anything the S0-dominated headline story depends on.

*Practical implication.* The batch-mode conclusions reported in this document (Sections 5.1--5.4, 10) hold whether or not the CCD's biologically-implausible 45 \textdegree{}C corner is included. The 25--45 \textdegree{}C box is kept as the reported design (it is what Sections 5.1--5.4's numbers above were actually computed on), with this section as the explicit check that the extrapolated corner isn't secretly doing the work. Reproduced as code cells at the end of `04_batch_ccd.ipynb`.

## Section 6 --- Fed-Batch Mode Additions

Fed-batch mode (framework Section 2.2) adds a time-varying feed F(t), so volume V(t) grows and everything already in the tank gets diluted at rate D(t) = F(t)/V(t). The growth kinetics mu(S,P,T,pH) don't change from batch - only the mass balances do (dX/dt, dS/dt, dP/dt each gain a -D$\times$(state) dilution term, dS/dt gains +D$\times$(Sfeed-S), and dV/dt = F(t) is a new state equation).

**6.1 Feed strategy: constant F(t) = F0**

*Decision* Constant feed rate, F(t) = F0, rather than an increasing feed rate designed to hold mu roughly constant.

*Why* The framework's own Section 4 ("If I Run Out of Time") flags exactly this trade-off: constant F0 is the simpler option and still demonstrates the core dilution effect that's the whole point of fed-batch mode, while the increasing-F(t) alternative is closer to industrial practice but requires inverting the growth equation to solve for the feed rate that holds mu at a target value.

*To replace / validate* If time allows, implement an increasing F(t) variant (e.g. exponential feed) as a second fed-batch scenario, or note explicitly in the thesis that constant-F was a deliberate scope decision.

**6.2 V0 = 1.0 L (initial working volume)**

*Value used* 1.0 L - an arbitrary bench-scale round number. No source fixes a reactor scale for this thesis.

*Why held fixed, not a CCD factor* V0 acts on the response entirely through the initial dilution rate D0 = F0/V0 - the same mechanism F0 already controls. The check is exact rather than approximate: halving V0 at fixed F0 gives the identical 48h titer to doubling F0 at fixed V0 (V0=0.5 L / F0=0.02 L/h and V0=1.0 L / F0=0.04 L/h both give P=70.650 g/L; V0=2.0 / F0=0.02 and V0=1.0 / F0=0.01 both give 72.495 g/L). Including both F0 and V0 as separate CCD factors would therefore have them capturing one effect twice, so I held V0 fixed and left it out of the CCD. Its standalone effect is in any case small, because `beta*X` is Levenspiel-gated (Section 8.5): P(48h) moves only from 70.65 to 72.78 g/L across V0 = 0.5--3.0 L, since every point in that sweep is already close to the Pmax ceiling.

*To replace / validate* Set to whatever actual or intended reactor working volume gets used for any real fed-batch experiment or referenced industrial scale.

**6.3 F0 = 0.02 L/h (constant feed rate)**

*Value used* 0.02 L/h, giving an initial dilution rate D0 = F0/V0 = 0.02 h$^{-1}$ (~2%/h of the starting volume).

*Why* No source gives a feed rate. This value is small enough that dilution doesn't immediately overwhelm growth (D0 is well below mu_max = 0.5086 h$^{-1}$), but large enough to produce a visible difference from batch mode over a 24--48h run.

*To replace / validate* Fit or design against a target feed profile once real fed-batch data or a specific process objective is available. This placeholder pairing over-feeds sugar relative to uptake (see 6.5) and shouldn't be treated as validated, though it does sit comfortably inside the CCD range for F0 (Section 8.2).

**6.4 Sfeed = 400 g/L (feed substrate concentration)**

*Value used* 400 g/L.

*Why* No source gives a specific feed stock concentration. The only real constraint is that Sfeed should exceed S0 (100--200 g/L over the CCD range), since a fed-batch feed stream is by definition a concentrated stock meant to be diluted into the tank. 400 g/L is a round number comfortably above that range, and also happens to be the center point of the fed-batch CCD's Sfeed range (Section 8.3).

*To replace / validate* Set to the actual concentration of any real molasses/sugar feed stock used, or re-derive from a target total-sugar-fed mass balance once a specific fed-batch protocol is defined.

**6.5 Observed: the baseline F0/Sfeed pairing over-feeds sugar relative to uptake**

*What was found* Running the baseline fed-batch case (X0=1, S0=150, P0=0, V0=1.0 L, t=0--48h), substrate concentration S never depletes the way batch mode's does. It *rises* for the first ~8h, from 150 g/L to a peak of 169.3 g/L at t=8.4h, while biomass is still small and consumption is slow; it then falls back to 133.4 g/L by t=48h as the culture grows into its substrate supply. That final concentration is below S0, but it does not indicate the sugar was consumed: working volume nearly doubles over the run (V=1.960 L at 48h), so the *mass* of sugar in the tank still climbs from 150 g to 133.4 $\times$ 1.960 = 262 g. The feed delivers F0 $\times$ Sfeed = 0.02 L/h $\times$ 400 g/L = 8 g/h of new sugar, or 384 g over 48h - more than double the 150 g the tank started with (S0 $\times$ V0) - and the culture only consumes part of it. Concentration falls while total sugar accumulates purely because volume is growing faster than concentration is being drawn down.

*Why this isn't a bug* All the sanity checks pass: solver success, non-negativity, V non-decreasing, V matching its closed form V0+F0t. This is a real, physically correct consequence of the constant-F0 strategy and the specific F0/Sfeed values chosen - the culture simply can't consume sugar as fast as it's being delivered. It's a genuine illustration of why real fed-batch feed profiles get designed against the culture's uptake rate rather than picked as round numbers, and it directly motivated the F0 range I chose for the fed-batch CCD (Section 8.2), which spans from clearly under-feeding to clearly over-feeding.

*To replace / validate* Before treating any fed-batch result as a finding, revisit F0 and/or Sfeed so the feed rate is sized against the model's own substrate consumption rate at representative X, rather than left as an unvalidated placeholder pairing.

## Section 7 --- Continuous Mode Additions

Continuous mode (framework Section 2.3) feeds and removes broth at the same constant rate, so volume never changes. The state vector drops back to [X, S, P] (no V state, unlike fed-batch), and the dilution rate D = F/V is a single constant, chosen as an operating decision. mu(S,P,T,pH) is unchanged from batch/fed-batch.

**7.1 Scope decision: full dynamic ODE, not steady-state-only**

*Decision* Solve the full time-dependent ODE system with solve_ivp (same pattern already built for batch and fed-batch), rather than the steady-state-only shortcut the framework's Section 4 explicitly allows.

*Why* Mostly for consistency with the pattern already built for batch and fed-batch, and because it shows the approach to steady state, not just the endpoint. The trade-off is that this only traces whichever steady-state branch a given initial condition converges to, not the full algebraic root structure.

*To replace / validate* If the two-root ambiguity the framework flags (two different S* values giving the same mu for one D) turns out to matter for the thesis argument, a proper steady-state root-finder over S* would be needed alongside this dynamic approach.

**7.2 D = 0.05 h$^{-1}$ (dilution rate)**

*Value used* 0.05 h$^{-1}$.

*Why* D is an operating choice, not a literature parameter. At the illustrative operating point (T=T_ref, pH=pH_opt_growth, P=0), the Andrews term alone caps mu at ~0.251 h$^{-1}$, well below mu_max=0.5086 h$^{-1}$, so that's the relevant washout ceiling here, not mu_max. D=0.05 h$^{-1}$ sits at about 20% of that ceiling, and it also lands near the productive peak of the X* vs D curve (Section 7.5) - not just in a safe-but-arbitrary low range.

*To replace / validate* Choose D against a specific process objective (e.g. maximum ethanol productivity D$\times$X*) once that objective is defined.

**7.3 Sfeed = 400 g/L (continuous feed concentration)**

*Value used* 400 g/L, reused from fedbatch_conditions for consistency; also the center point of the continuous CCD's Sfeed range (Section 9.3).

*To replace / validate* Same as fed-batch's Sfeed (6.4) - set to an actual feed stock concentration once one is defined.

**7.4 cell_death_on = True**

*Why* The framework's parameter table states cell death "becomes more important in continuous mode, especially at low dilution rates or high temperatures, since cells spend longer in the tank." A continuous reactor can run indefinitely, unlike batch/fed-batch's capped 24--72h runs, so ignoring death here isn't a safe default. This matches the shared `toggles` dict's own default (Section 4).

*To replace / validate* kd0 (Section 2.2) is load-bearing in all three modes and should be prioritised for fitting/validation before any ethanol titer or productivity numbers in this document get reported as findings.

**7.5 Steady state and washout point**

*What was found* At the baseline operating point (D=0.05 h$^{-1}$), the model reaches steady state by t~500h: X*=23.337 g/L, S*=298.950 g/L, P*=56.670 g/L. At that state, mu(S*,P*,T,pH) = 0.05334 h$^{-1}$, exactly matching D + kd = 0.05 + 0.00334 = 0.05334 h$^{-1}$, which confirms the ODE correctly reduces to the steady-state relation mu* = D + kd (not the textbook mu* = D, since cell_death_on=True). A `washout_scan()` sweep of D from 0.01 to 0.25 h$^{-1}$ reproduces the classic hill-shaped washout curve: X* rises with D, peaks near D~0.05 h$^{-1}$, then collapses toward zero. The washout point at this baseline (T=T\_ref, pH=pH\_opt\_growth) lands at approximately D~0.155 h$^{-1}$, somewhat below the ~0.251 h$^{-1}$ best-case ceiling from 7.2, which is consistent with it.

*Caveat* `washout_scan()` integrates from a single fixed initial condition for every D tested, so it traces one branch of the steady-state map, not necessarily the full picture of all algebraic roots (the framework flags that two different S* values can give the same mu for one D).

*To replace / validate* If the two-root question needs a definitive answer, solve mu(S*,0,...) = D directly as a quadratic in S* (from the Andrews term) rather than relying on where the dynamic integration happens to land.

## Section 8 --- Fed-Batch RSM/CCD Design and Results

The framework doc only works out CCD factor ranges for batch mode. Fed-batch has none, so I settled both the factor set and the ranges here, grounded in sweeps of the actual model.

**8.1 Factor set: T, pH, F0, Sfeed (V0 held fixed)**

*Decision* Four factors: T, pH (same roles as batch), F0 (constant feed rate), Sfeed (feed substrate concentration). V0 is held fixed (Section 6.2) and isn't a CCD factor.

*Why* I swept each candidate factor individually (X0=1, S0=150, V0=1.0 L unless stated, T/pH at baseline, response = P at t=48h):

| Sweep | Range tested | Effect on P(48h) |
|:--|:--|:--|
| F0 (Sfeed=400 fixed) | 0.005--0.12 L/h | 72.93 down to 68.27 g/L - monotone, well-behaved, largest single-factor effect |
| Sfeed (F0=0.01 fixed) | 150--700 g/L | 71.02 up to 72.50 g/L (peak at ~400), back to 72.35 - shallow |
| Sfeed (F0=0.02 fixed) | 100--700 g/L | 65.25 up to 71.80 g/L (peak at ~300), back to 71.07 - shallow interior peak |
| Sfeed (F0=0.05 fixed) | 150--700 g/L | 68.82 up to 70.71 g/L (peak at ~300), down to 67.03 - shallow, steepest decline of the three |
| V0 (F0=0.02, Sfeed=400 fixed) | 0.5--3.0 L | 70.65 to 72.78 g/L - small, and redundant with F0 (Section 6.2) |

Every one of these sweeps is compressed into a few g/L below Pmax = 73.55 g/L, because `beta*X` is Levenspiel-gated (Section 8.5) and the baseline fed-batch case already runs close to the ceiling. The differences between factors are therefore differences in *shape*, not magnitude.

F0 is still the dominant fed-batch-specific lever: its effect is the largest of the three, and it is monotone across the whole range tested, so the design can resolve it cleanly. Sfeed's own effect is shallow and non-monotone, with an interior peak around 300--400 g/L - once S is pushed past the Andrews peak (S*~93 g/L, which every tested Sfeed value does), more sugar means more substrate inhibition rather than more product, so the curve turns over. Note also that Sfeed's shape depends on F0: nearly flat at F0=0.01--0.02, but declining by ~2 g/L across the CCD's own 200--600 g/L range at F0=0.05. That F0-dependence is precisely the F0$\times$Sfeed interaction the CCD later finds significant (p=0.003, Section 8.6), and it is the reason a one-at-a-time sweep understates Sfeed: keeping it as a full CCD factor is what makes the interaction visible at all.

**8.2 F0 range: 0.01--0.05 L/h**

Center point 0.03 L/h, chosen from the F0 sweep in 8.1: the region where P(48h) is still falling fastest per unit F0 (72.93 down to 70.25 g/L across F0=0.005--0.05, i.e. about -0.6 g/L per 0.01 L/h), rather than the flatter region beyond F0~0.08, where the same step costs only about -0.26 g/L. The existing placeholder F0=0.02 (Section 6.3) sits inside this range, spanning from over-feeding (Section 6.5) toward mild under-feeding.

**8.3 Sfeed range: 200--600 g/L**

Center point 400 g/L, centered on the existing Sfeed=400 g/L placeholder (Section 6.4). I kept it wide because 8.1's sweeps showed Sfeed has a weak effect even over a much wider tested range (100--700 g/L).

**8.4 Response variable: ethanol titer P at t = 48h**

Matches the horizon used for the fed-batch sanity check and batch mode's own 0--48h runs - the natural choice for a finite-duration process.

**8.5 Ethanol production capped at Pmax**

`beta*X` is gated by `S > 0.0` and by `levenspiel_factor(P, Pmax, n)`, the same factor already applied to the growth-associated term (see Section 2.4). Total ethanol production can't exceed Pmax = 73.55 g/L in any mode, by construction. The Levenspiel factor's exponent (n=0.83 < 1) makes its derivative diverge as P approaches Pmax, so `run_batch`/`run_fedbatch`/`run_continuous` use tightened solver tolerances (rtol=1e-6, atol=1e-9, versus scipy's looser defaults) to resolve this cleanly without spurious non-monotonic artifacts in P near the ceiling.

**8.6 RSM fit results (`05_fedbatch_ccd.ipynb`)**

All 28 design points ran successfully, with no substrate-floor issue (min S_final = 33.3 g/L) and a maximum observed `P_final` of 72.47 g/L, comfortably under Pmax throughout - fed-batch's own dilution term (`-D*P`) keeps titer below the ceiling across the whole design, unlike batch mode. The fitted second-order model gives R-squared=0.920, adjusted R-squared=0.833. `F0_coded` is the dominant main effect; `pH_coded` and `Sfeed_coded` are also significant (`T_coded` is not, p=0.52), `I(T_coded**2)` is significant, and `T:pH`, `pH:F0`, and `F0:Sfeed` are the significant interactions (`T:F0` falls just short at p=0.067).

*Predicted optimum* T=33.1 \textdegree{}C, pH=4.85, F0=0.0100 L/h (design lower bound), Sfeed=433.2 g/L; RSM-predicted P=77.2 g/L, mildly above Pmax, which is an extrapolation artifact of the quadratic surrogate near a design boundary (see Section 10). Verified directly against `run_fedbatch()`: 72.54 g/L, comfortably under Pmax.

*To replace / validate* F0's lower-bound result suggests the F0 range might be worth extending downward in a follow-up study.

## Section 9 --- Continuous RSM/CCD Design and Results

Same situation as fed-batch: the framework gives no CCD ranges for continuous mode.

**9.1 Factor set: T, pH, D, Sfeed**

Four factors, reusing batch's T/pH ranges (Section 5) so temperature and pH sensitivity can be compared directly across modes.

**9.2 D range: 0.01--0.05 h$^{-1}$**

*Why* The best-case (P=0) Andrews ceiling on mu varies a lot across the design box: 0.128 h$^{-1}$ at the worst corner (T=25 \textdegree{}C, pH=7.0) up to 0.480 h$^{-1}$ at the best (T=45 \textdegree{}C, pH=5.0). Checking the worst corner directly with `washout_scan()`, real washout occurs between D=0.07 and D=0.08 h$^{-1}$, about half the naive idealized ceiling. D=0.01--0.05 h$^{-1}$ keeps roughly 30--40% margin below that.

One CCD corner does genuinely wash out: T=45 \textdegree{}C, pH=7.0, D=0.05 h$^{-1}$, Sfeed=600 g/L, i.e. every factor simultaneously at its worst-for-growth-or-best-for-death extreme. I confirmed this with direct integration to t=6000h (biomass still collapsing, substrate climbing toward Sfeed - the standard washout signature), so it isn't a numerical artifact. The evaluation function used for the CCD includes a two-stage convergence check (extend to t=6000h for any point not converged by t=1200h, and only classify it as washed out if biomass is still collapsing by then) to tell this apart from a point that just needs more integration time. I've treated this as a genuine, informative finding rather than a flaw to patch away - a properly death-aware model should be able to produce washout somewhere in a wide enough design box. It just means the D range's safety margin holds at 27 of the 28 tested points, not all 28.

**9.3 Sfeed range: 200--600 g/L**

Center point 400 g/L, identical to the fed-batch range (Section 8.3), for consistency.

**9.4 Response variable: volumetric productivity Qp = D$\times$P\* (steady state)**

*Why* Continuous mode's defining trade-off (the framework's steady-state relation mu(S*,P*,...) = D) means higher D generally forces lower P*, but total output rate can still increase up to some productivity-maximizing D. Fitting on P* alone would miss that trade-off entirely and bias the "optimum" toward the lowest tested D. Qp = D$\times$P* is the standard continuous-fermenter design objective, so that's what I used.

**9.5 Steady-state extraction**

Reuses the `washout_scan()` pattern: integrate to a long horizon (t~500--800h, informed by Section 7.5) and take the final time point as the steady-state estimate.

**9.6 RSM fit results (`06_continuous_ccd.ipynb`)**

R-squared=0.955, adjusted R-squared=0.907 (with the washed-out point's Qp correctly recorded as 0). `D_coded` is the dominant main effect; `T_coded`'s main effect is significantly negative; `I(T_coded**2)` is close to but short of conventional significance (p=0.071); `pH:D` and `D:Sfeed` are the significant interactions.

*Predicted optimum* The RSM's own fitted optimum lands at an interior T without needing a direct-simulation correction (unlike batch mode): T=33.4 \textdegree{}C, pH=4.31, D=0.050 h$^{-1}$ (design upper bound), Sfeed=200 g/L (design lower bound); predicted Qp=3.20 g/(L$\times$h). Verified directly against `run_continuous()` at that same point: 3.13 g/(L$\times$h). Optimizing the real simulator directly (`direct_optimum()`, no surrogate) lands nearby at T=35.6 \textdegree{}C, pH=4.999, D=0.050 h$^{-1}$, Sfeed=209.9 g/L, Qp=3.173 g/(L$\times$h) - a ~2 \textdegree{}C difference in T that costs under 1.5% in Qp, which is the plateau described below rather than a disagreement between the two methods.

It's a genuinely broad, shallow plateau rather than one sharp point, which is why the two methods can differ by 2 \textdegree{}C without either being wrong. Direct simulation across T=30--40 \textdegree{}C at the optimal pH/D/Sfeed stays within about 2% of peak Qp (3.109--3.173 g/(L$\times$h)), and across the narrower T=33--39 \textdegree{}C band within about 1%. Worth stating plainly as a finding: continuous mode's productivity isn't razor-sensitive to hitting one exact temperature. Anywhere from about 30 to 40 \textdegree{}C gets within about 2% of the best available productivity at this D and Sfeed, which is a realistic target for an actual fermenter, where controlling temperature to a fraction of a degree is neither practical nor economical.

*To replace / validate* Whether the D range should be narrowed to restore a "safe at every corner" guarantee, or left as-is with the one washed-out point reported as an informative boundary, is a genuine open decision for the thesis write-up.

## Section 10 --- Predicted Optimal Operating Points (revised December 2026)

Yield-corrected model, temperature range 30--42 \textdegree{}C. All values are simulator results; the quadratic surrogates' own candidates are given for comparison in notebook 07 (`results/tables/surrogate_vs_direct_all_modes.csv`).

| Mode | Result | Simulated response |
|:--|:--|:--|
| Batch | A range, not a point: 2064 of 5005 tested combinations reach 70 g/L within 48 h, all with S0 $\geq$ 180 g/L. Fastest: T = 40--42 \textdegree{}C, X0 = 2.5 g/L, S0 = 190--200 g/L, pH 4.5--5.5 (14.6--15.3 h). In the fixed-condition sweep (pH 5, S0 = 200, X0 = 2.5), 42 \textdegree{}C is the fastest point (14.59 h), 41--41.5 \textdegree{}C within 0.2 h, 40 \textdegree{}C within 0.5 h; above 40 \textdegree{}C the dying culture leaves sugar unconverted (4.5 g/L at 42 \textdegree{}C) | Direct search 41.2 \textdegree{}C, pH 5.0, S0 = 200, X0 = 2.5: 73.55 g/L |
| Fed-batch | Depends on the objective. Max titre: 32.9 \textdegree{}C, pH 5.0, F0 = 0.01 L/h, Sfeed = 600 g/L. Max ethanol mass: F0 = 0.05 L/h, Sfeed = 342 g/L (241 g). Max mass with $\geq$ 95% sugar use: F0 = 0.05, Sfeed = 200 g/L (222 g at 65.2 g/L) | 72.54 g/L; 107 g ethanol; 92 g/L sugar left |
| Continuous | 35.6 \textdegree{}C, pH 5.0, D = 0.05 h$^{-1}$ (upper bound), Sfeed = 258 g/L: best found by direct search within the stated bounds. Washout at the candidate's conditions at D = 0.239 h$^{-1}$ (margin 0.189 h$^{-1}$). The bound is retained because washout falls to 0.0715 h$^{-1}$ at 30 \textdegree{}C, pH 7, Sfeed = 600 g/L | 3.17 g/(L$\times$h) |

## Section 11 --- Open Items

Everything in this section is a placeholder or a scope decision. The scope/design decisions below were reviewed with the supervisor (Dr. Nihal) and the resolution reached is recorded next to each one; the data-dependent placeholders are still genuinely open until real data is available.

**Needs real experimental or literature data to replace a placeholder:**

- `T_ref` (Section 2.1) - exact temperature at which mu_max was measured (Zentou et al. 2019).
- `kd0` (Section 2.2) - base cell-death rate; currently anchored to the framework's own stated kd range, not a direct measurement. Its value at the CCD's 45 \textdegree{}C upper bound is an Arrhenius extrapolation past Phisalaphong et al. 2006's actually-measured 30--42 \textdegree{}C range (Section 2.1 caveat); Section 5.5 confirms this extrapolation doesn't change any reported batch-mode conclusion.
- `beta`, `ms` (Sections 2.4--2.5), and `Yps`/`Yxs`, which now fix alpha (Section 2.3) - would ideally be fitted jointly from batch time-course data (biomass, substrate, ethanol measured together) rather than left as physically-reasonable placeholders. A one-at-a-time sensitivity sweep has now been run in place of fitting (Section 5.4): with the yield-corrected model, Yps (0.40--0.47), beta and ms change the S0 = 200 g/L batch titre by at most 1.5 g/L and the time to 70 g/L by at most 1.9 h (notebook 04, Section 7.2). Until time-course data is available, these stay labelled as assumptions, not calibrated parameters, per the supervisor's guidance.
- `sigma_pH_growth`, `sigma_pH_ethanol` (Section 3) - both currently set from the midpoint of a stated plausible range, not fitted.
- `V0`, `F0`, `Sfeed` (Sections 6.2--6.4, 7.2--7.3) - all operating-choice placeholders; would be set to an actual reactor scale and feed protocol once one is defined. The current F0/Sfeed pairing over-feeds sugar relative to uptake (Section 6.5) and shouldn't be read as a validated operating point.

**Scope/design decisions, resolved with the supervisor:**

- Pmax: keep `Pmax = 73.55 g/L` as the base case, since it's directly supported by the study used for the rest of the batch-mode parameterisation. Do not switch to the Silva et al. 2024 T/S0-dependent formulation solely to produce a cleaner temperature optimum - that would be a structural model change needing independent justification and its own data, not a parameter substitution. Instead, a sensitivity comparison against the literature's 90--100 g/L range has been run directly (Section 5.3): the S0 threshold shifts substantially (150 to ~182--201 g/L) under the higher range, which is reported as a finding in its own right. The Silva et al. formulation remains a possible future extension, not something adopted here.
- Batch mode's result is reported as an S0 threshold rather than a (T, pH) optimum (Section 5.1, Section 10), with the flat response explicitly interpreted as ceiling-limited behaviour rather than a problem to fix. Time-to-ceiling (Section 5.2) is reported alongside it as a second criterion, since final titer and time-to-target answer different questions and can move independently.
- Constant-F(t) feed strategy for fed-batch (Section 6.1) is accepted for this thesis's scope, stated explicitly as a modelling simplification. An exponential or dynamically-controlled feed is noted as a logical extension, not implemented here.
- Full dynamic ODE for continuous mode rather than the steady-state-only shortcut (Section 7.1) - kept as is.
- The one washed-out continuous CCD corner (Section 9.2) is reported as a genuine washout/infeasible operating region, not removed from the design or used to justify narrowing the D range after the fact.
