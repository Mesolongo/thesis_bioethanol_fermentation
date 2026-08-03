"""
Parameters for the S. cerevisiae bioethanol fermentation kinetic model.
See docs/Bioethanol_Fermentation_Kinetic_Framework-2.pdf for derivations
and citations, and docs/assumptions_and_placeholders.pdf for a full log
of every value below that is NOT a direct literature number.
"""

R = 8.314e-3  # kJ/(mol*K)  -- kJ units chosen to match Ea in kJ/mol

# ---------------------------------------------------------------------------
# FIXED PARAMETERS (literature-sourced -- see framework doc for citations)
# ---------------------------------------------------------------------------
params = {
    # Andrews substrate inhibition (Zentou et al., 2019 -- molasses)
    "mu_max": 0.5086,      # h^-1, at reference T (30-33 C)
    "Ks": 47.54,           # g/L
    "Ki": 181.02,          # g/L

    # Arrhenius temperature dependence (Phisalaphong et al., 2006)
    "Ea_growth": 34.61,    # kJ/mol
    "Ea_ethanol": 34.96,   # kJ/mol
    "Ea_death": 177.7,     # kJ/mol
    "T_ref": 303.15,       # K (~30 C, where mu_max above was measured)

    # Levenspiel ethanol inhibition (Zentou 2021 / Kechkar 2025)
    "n": 0.83,             # exponent
    "Pmax": 73.55,         # g/L

    # Gaussian pH terms (Narendranath & Power, 2005)
    "pH_opt_growth": 5.0,      # center, near-flat factor over pH 4-6
    "sigma_pH_growth": 3.0,    # large sigma -> near-flat in 4-6 range
    "pH_opt_ethanol": 5.5,     # center, peaked factor
    "sigma_pH_ethanol": 0.7,   # narrower -> real sensitivity

    # Yield coefficients (Zentou et al., 2019, Andrews model)
    "Yxs": 0.286,          # g biomass / g substrate
    "Yps": 0.431,          # g ethanol / g substrate

    # Cell death (Arrhenius-scaled; base rate not directly tabulated --
    # treat kd0 as a placeholder pre-exponential, see note below)
    "kd0": 1.0e-3,         # h^-1, PLACEHOLDER pre-exponential for death term

    # -----------------------------------------------------------------
    # OPEN / FREE PARAMETERS -- no literature-backed number yet.
    # Left as clearly-labeled placeholders per the framework doc.
    # -----------------------------------------------------------------
    "alpha": 2.0,   # PLACEHOLDER, g-P/g-X, Luedeking-Piret growth-associated
    "beta": 0.05,   # PLACEHOLDER, g-P/(g-X.h), non-growth-associated
    "ms": 0.03,     # PLACEHOLDER, g-S/(g-X.h), Pirt maintenance constant
}

# ---------------------------------------------------------------------------
# TOGGLES -- for later with/without sensitivity comparison
# ---------------------------------------------------------------------------
toggles = {
    "maintenance_on": True,     # Pirt term in dS/dt
    "beta_on": True,            # non-growth-associated term in dP/dt
    "cell_death_on": False,     # framework says safe to ignore in batch (24-72 h)
}

# ---------------------------------------------------------------------------
# OPERATING CONDITIONS -- these will later be your RSM factors
# (T, pH held constant within a batch run; that's the point of batch mode)
# ---------------------------------------------------------------------------
conditions = {
    "T": 303.15,   # K, e.g. 30 C -- CCD range is 25-45 C
    "pH": 5.0,     # CCD range is 4.0-7.0
}

# ---------------------------------------------------------------------------
# FED-BATCH OPERATING CONDITIONS -- PLACEHOLDER / illustrative choices, not
# literature values. See docs/assumptions_and_placeholders.pdf.
# Constant feed strategy: F(t) = F0 (framework Section 4's simplest option).
# ---------------------------------------------------------------------------
fedbatch_conditions = {
    "V0": 1.0,        # L, starting working volume -- arbitrary bench scale
    "F0": 0.02,        # L/h, constant feed rate -- gentle dilution (~2%/h of V0)
    "Sfeed": 400.0,    # g/L, sugar concentration in feed stock (concentrated,
                        # above the 100-200 g/L CCD range used for S0)
}

# ---------------------------------------------------------------------------
# CONTINUOUS-MODE OPERATING CONDITIONS -- PLACEHOLDER / illustrative choices,
# not literature values. See docs/assumptions_and_placeholders.pdf.
# D is an operating choice, not a fixed parameter -- must stay below the
# washout point. At T=T_ref, pH=pH_opt_growth, P=0 (best case), the Andrews
# term alone caps achievable mu at ~0.251 h^-1 -- well below mu_max=0.5086 --
# so that, not mu_max, is the practical washout ceiling at this operating
# point. D=0.05 h^-1 sits at ~20% of that ceiling, a comfortable margin.
# ---------------------------------------------------------------------------
continuous_conditions = {
    "D": 0.05,        # h^-1, dilution rate F/V -- must stay below washout
    "Sfeed": 400.0,    # g/L, reused from fedbatch_conditions for consistency
}

# ---------------------------------------------------------------------------
# CONTINUOUS-MODE TOGGLES -- copy of `toggles` with cell_death_on flipped to
# True. Unlike batch/fed-batch (24-72h runs, death safe to ignore per the
# framework), continuous reactors can run indefinitely, so residence time
# isn't capped -- the framework notes kd matters more here, especially at
# low D or high T. Kept as a separate dict so batch/fed-batch defaults
# (toggles, above) are untouched.
# ---------------------------------------------------------------------------
continuous_toggles = {**toggles, "cell_death_on": True}
