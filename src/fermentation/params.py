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

    # Cell death (Arrhenius-scaled). kd0 recalibrated 2026-08-03 -- was an
    # arbitrary 1.0e-3 placeholder; now anchored to the framework's OWN
    # stated typical range for kd (0.001-0.05 h^-1, "calculated using the
    # Arrhenius equation above", i.e. the framework's author already used
    # some kd0 to produce that range, just didn't state it explicitly).
    # Checked which (T_low, T_high) pair makes kd(T_low)=0.001 and
    # kd(T_high)=0.05 self-consistent under the ALREADY-cited Ea_death =
    # 177.7 kJ/mol (unchanged): only T_low=25C, T_high=42C reproduces the
    # implied ~50x ratio closely (47.8x, vs. e.g. 25-45C giving 90.6x or
    # 30-42C giving 14.7x) -- and 25-42C also matches the framework's own
    # already-cited "roughly 30-42C" tested range for mu_max and "critical
    # temperature around 38-40C" for abrupt death, so this isn't a fitted
    # coincidence, it's the same window the framework already anchors
    # everything else to. Backing out kd0 (value at T_ref=30C) from each
    # anchor independently gives 3.26e-3 (from the 25C/0.001 anchor) and
    # 3.41e-3 (from the 42C/0.05 anchor) -- within 5% of each other, a
    # good independent consistency check, not a forced match. Used their
    # geometric mean. See docs/assumptions_and_placeholders.pdf Section
    # 2.2 for the full derivation and the resulting kd(T) values.
    "kd0": 3.34e-3,        # h^-1 (was 1.0e-3)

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
# cell_death_on default changed 2026-08-03: was False, on the framework's
# reasoning that death is "safe to ignore" over a 24-72h batch/fed-batch
# run. That reasoning was calibrated around the illustrative T~30C point,
# not checked against the full 25-45C CCD range -- the batch CCD's own
# "best operating point" search kept pushing T to its 45C upper bound,
# which turned out to be an artifact of death being switched off: turning
# it on at that same point dropped biomass ~70% and titer ~23% over 48h,
# and a temperature sweep with death on shows a real interior optimum
# around 35-38C, not a monotonic climb to 45C (Ea_death=177.7 kJ/mol is
# ~5x growth's own activation energy, so death accelerates far faster than
# growth does as T rises -- exactly what the framework's Section 1.4
# describes qualitatively, just not switched on to actually show it). See
# docs/assumptions_and_placeholders.pdf Section 4 for the full account.
toggles = {
    "maintenance_on": True,     # Pirt term in dS/dt
    "beta_on": True,            # non-growth-associated term in dP/dt
    "cell_death_on": True,      # was False; see comment above (2026-08-03)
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
# CONTINUOUS-MODE TOGGLES -- kept as its own dict, separate from `toggles`
# above, even though both now have cell_death_on=True. Originally this
# dict existed specifically to turn death on for continuous mode while
# batch/fed-batch defaulted to off; now that `toggles` itself defaults to
# True (2026-08-03, see comment above), continuous_toggles is redundant in
# value but kept for two reasons: existing code/notebooks already import
# it by name, and it documents that continuous mode's need for cell death
# was never in question the way batch/fed-batch's was -- continuous
# reactors run indefinitely, so residence time was never capped the way
# batch/fed-batch's 24-72h runs were assumed to be.
# ---------------------------------------------------------------------------
continuous_toggles = {**toggles, "cell_death_on": True}
