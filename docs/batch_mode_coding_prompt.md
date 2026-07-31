# Context

I'm an M.Sc. Bioengineering student working on a thesis: kinetic modeling of bioethanol fermentation by *Saccharomyces cerevisiae*, combining an Andrews substrate-inhibition model with Response Surface Methodology (RSM). My supervisor has approved the mathematical framework. I'm now starting the coding phase, beginning with **batch mode only** (fed-batch and continuous come later, as separate notebooks).

I'll be implementing this in Python using `scipy.integrate.solve_ivp` for the ODE system. I want to build this up step by step and understand each part — please don't just hand me a finished script; walk me through the structure and reasoning as we build it, and let me write/adjust the code myself where possible.

# Model structure

Three state variables: biomass (X), substrate (S), ethanol (P). The specific growth rate μ is built as a **multiplicative combination of four factors**:

μ = μmax × [Arrhenius temperature factor] × [Andrews substrate term] × [Levenspiel-type ethanol inhibition term] × [Gaussian pH factor]

Product formation follows a Luedeking-Piret structure (growth-associated + non-growth-associated terms). Substrate consumption includes a Pirt-style maintenance term. Both of these will be included in batch mode (not just fed-batch/continuous) with coefficients set up so I can toggle them off later for a with/without sensitivity comparison.

pH is applied in **two places**, not one: a near-flat factor on the growth term (since literature shows pH has little effect on *S. cerevisiae* growth rate within pH 4–6) and a peaked Gaussian on the ethanol-production term (since that's where the literature shows real pH sensitivity, centered at pH 5.5).

# Fixed parameters (already decided, with sources)

**Andrews substrate inhibition** (Zentou et al., 2019 — molasses, Andrews model fit):
- μmax = 0.5086 h⁻¹
- Ks = 47.54 g/L
- Ki = 181.02 g/L

**Arrhenius temperature dependence** (Phisalaphong et al., 2006):
- Ea (growth) = 34.61 kJ/mol
- Ea (ethanol production) = 34.96 kJ/mol
- Ea (cell death) = 177.7 kJ/mol
- Reference temperature ≈ 30–33°C (where μmax above was measured)

**Levenspiel-type ethanol inhibition** (Zentou et al., 2021; Kechkar et al., 2025):
- n (exponent) = 0.83 (adopted from Zentou's fitted byproduct-inhibition coefficient, Kz — closest published analogue for *S. cerevisiae*, not a literally-fitted Levenspiel n)
- Pmax = 73.55 g/L (Kechkar's peak ethanol concentration; 60 g/L from Zentou is a secondary anchor for sensitivity checks)

**Gaussian pH terms** (Narendranath & Power, 2005):
- Growth-phase factor: ≈flat (1) across pH 4–6, degrading outside that range (structural assumption, not fitted)
- Ethanol-production-phase factor: Gaussian peaked at pH 5.5, viable range pH 4–6

**Yield coefficients** (Zentou et al., 2019, Andrews model):
- Yx/s = 0.286
- Yp/s = 0.431

# Parameters still open (no literature-backed number yet)

- α, β (Luedeking-Piret growth-associated / non-growth-associated coefficients) — no source in my review gives numeric values; will need to be estimated later or treated as free parameters
- KCM (Pirt maintenance constant) — one source (Phisalaphong 2006) confirms it exists and is roughly temperature-stable for *S. cerevisiae* in batch, but only reports it graphically, not as a number
- These three should be left as clearly-labeled placeholder/free parameters in the code, not silently hardcoded as if sourced

# CCD design ranges (for later RSM phase, not needed yet for batch ODE)

Temperature 25–45°C, pH 4.0–7.0, S0 100–200 g/L, X0 0.5–2.5 g/L

# What I'd like help with right now

Starting with the batch-mode ODE system: help me define the state variables, write out the four-factor μ expression and the coupled dX/dt, dS/dt, dP/dt equations in Python, and set up `solve_ivp` to integrate them with the parameters above. Let's go one piece at a time rather than all at once.
