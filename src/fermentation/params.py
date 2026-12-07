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
    "mu_max": 0.5086,      # h^-1, at reference T (30 C, Zentou et al.'s own
                            # fixed experimental temperature)
    "Ks": 47.54,           # g/L
    "Ki": 181.02,          # g/L

    # Arrhenius temperature dependence (Phisalaphong et al., 2006)
    "Ea_growth": 34.61,    # kJ/mol
    "Ea_ethanol": 34.96,   # kJ/mol
    "Ea_death": 177.7,     # kJ/mol
    "T_ref": 303.15,       # K (30 C, where mu_max above was measured)

    # Levenspiel ethanol inhibition (Zentou 2021 / Kechkar 2025)
    "n": 0.83,             # exponent
    "Pmax": 73.55,         # g/L -- see docs/assumptions_and_placeholders.pdf
                            # Section 1 for the broader literature range and
                            # a more recent alternative (Silva et al. 2024)
                            # that treats this as T/S0-dependent rather than
                            # a single constant

    # Gaussian pH terms (Narendranath & Power, 2005)
    "pH_opt_growth": 5.0,      # center, near-flat factor over pH 4-6
    "sigma_pH_growth": 3.0,    # large sigma -> near-flat in 4-6 range
    "pH_opt_ethanol": 5.5,     # center, peaked factor
    "sigma_pH_ethanol": 0.7,   # narrower -> real sensitivity

    # Yield coefficients (Zentou et al., 2019, Andrews model). Sugar basis:
    # g per g of fermentable sugar CONSUMED (not per g initially supplied).
    "Yxs": 0.286,          # g biomass / g substrate
    "Yps": 0.431,          # g ethanol / g substrate -- now used: ties every
                            # gram of ethanol formed to 1/Yps g of sugar
                            # consumed (kinetics.reaction_rates), so the
                            # model's ethanol yield can never exceed 0.431 g/g
                            # (< 0.511 g/g stoichiometric maximum)

    # Cell death (Arrhenius-scaled). kd0 is anchored to the framework's own
    # stated typical range for kd (0.001-0.05 h^-1) via the already-cited
    # Ea_death=177.7 kJ/mol -- see docs/assumptions_and_placeholders.pdf
    # Section 2.2 for the full derivation and the resulting kd(T) values.
    "kd0": 3.34e-3,        # h^-1, at T_ref = 30 C

    # -----------------------------------------------------------------
    # OPEN / FREE PARAMETERS -- no literature-backed number yet.
    # Left as clearly-labeled placeholders per the framework doc.
    # -----------------------------------------------------------------
    "beta": 0.05,   # PLACEHOLDER, g-P/(g-X.h), non-growth-associated
    "ms": 0.03,     # PLACEHOLDER, g-S/(g-X.h), Pirt maintenance constant

    # NUMERICAL, not kinetic: half-saturation of the smooth gate S/(S+K_gate)
    # that switches maintenance and non-growth ethanol off as sugar runs
    # out (replaces a hard S > 0 switch that made the solver chatter).
    "K_gate": 0.1,  # g/L
}

# DERIVED, not free: Luedeking-Piret growth-associated coefficient, g-P/g-X.
# alpha = Yps/Yxs = 1.507 makes the growth route convert sugar to ethanol at
# exactly Yps. The earlier placeholder alpha = 2.0 gave alpha*Yxs = 0.572 g/g,
# above the 0.511 g/g stoichiometric maximum. Use with_yield() to change Yps
# (or Yxs) so alpha stays consistent.
params["alpha"] = params["Yps"] / params["Yxs"]


def with_yield(p, Yps=None, Yxs=None):
    """Copy of parameter dict p with Yps and/or Yxs changed and alpha
    re-derived as Yps/Yxs, so the yield constraint keeps holding."""
    q = dict(p)
    if Yps is not None:
        q["Yps"] = Yps
    if Yxs is not None:
        q["Yxs"] = Yxs
    q["alpha"] = q["Yps"] / q["Yxs"]
    return q

# ---------------------------------------------------------------------------
# TOGGLES -- for later with/without sensitivity comparison
# ---------------------------------------------------------------------------
# cell_death_on=True in every mode: Ea_death (177.7 kJ/mol) is ~5x growth's
# own Ea_growth (34.61 kJ/mol), so death accelerates far faster than growth
# as T rises. That's what makes the model turn over at high temperature
# rather than improving indefinitely. It shows up differently per mode:
# fed-batch gets a significant negative T^2 term and an interior optimum at
# T=33.1 C; continuous gets a significantly negative T main effect and an
# interior optimum near T=33-36 C; batch's fixed-48h response is saturated
# at Pmax across most of its design box, so neither T nor T^2 is significant
# there and temperature only bites above ~44 C. See
# docs/assumptions_and_placeholders.pdf Section 4.
toggles = {
    "maintenance_on": True,     # Pirt term in dS/dt
    "beta_on": True,            # non-growth-associated term in dP/dt
    "cell_death_on": True,
}

# ---------------------------------------------------------------------------
# OPERATING CONDITIONS -- these will later be my RSM factors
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
# CONTINUOUS-MODE TOGGLES -- kept as its own dict, separate from `toggles`
# above, even though both currently have cell_death_on=True. Existing code
# and notebooks import it by name, and keeping it separate documents that
# continuous mode's need for cell death was never in question the way
# batch/fed-batch's was -- continuous reactors run indefinitely, so
# residence time is never capped the way batch/fed-batch's 24-72h runs are.
# ---------------------------------------------------------------------------
continuous_toggles = {**toggles, "cell_death_on": True}
