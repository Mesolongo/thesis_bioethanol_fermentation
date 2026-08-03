"""
Unit tests for src/fermentation/kinetics.py, batch.py, fedbatch.py, and
continuous.py.

Covers: each of mu()'s four component factors individually (bounds,
known peak/zero locations), mu() as their product, the growth/maintenance
mass-balance identity in a toggles-off simplified case, and -- the main
regression target -- that ethanol concentration P can never exceed Pmax
in any of the three modes now that beta_term is gated by
levenspiel_factor(P, Pmax, n) the same way alpha*mu*X already is (see
docs/assumptions_and_placeholders.md Section 8.5(b)). Also checks the
P_non_decreasing property that motivated tightening solve_ivp's default
tolerance (same section).
"""

import numpy as np
import pytest

from fermentation.kinetics import (
    andrews_factor,
    arrhenius_factor,
    gaussian_pH_growth,
    levenspiel_factor,
    mu,
)
from fermentation.params import params, toggles, conditions
from fermentation.batch import run_batch, batch_odes
from fermentation.fedbatch import run_fedbatch, fedbatch_odes
from fermentation.continuous import run_continuous, continuous_odes


# ---------------------------------------------------------------------------
# Individual mu() factors
# ---------------------------------------------------------------------------

def test_andrews_factor_peaks_at_sqrt_Ks_Ki():
    """Andrews substrate-inhibition term peaks at S* = sqrt(Ks*Ki)."""
    Ks, Ki = params["Ks"], params["Ki"]
    S_star = np.sqrt(Ks * Ki)

    f_star = andrews_factor(S_star, Ks, Ki)
    f_below = andrews_factor(S_star * 0.9, Ks, Ki)
    f_above = andrews_factor(S_star * 1.1, Ks, Ki)

    assert f_star > f_below
    assert f_star > f_above

    # Also check against a fine grid, not just two neighboring points.
    S_grid = np.linspace(0.1, 5 * S_star, 5000)
    f_grid = andrews_factor(S_grid, Ks, Ki)
    assert abs(S_grid[np.argmax(f_grid)] - S_star) < S_grid[1] - S_grid[0]


def test_andrews_factor_bounds_and_limits():
    Ks, Ki = params["Ks"], params["Ki"]
    S = np.linspace(0, 1000, 2000)
    f = andrews_factor(S, Ks, Ki)
    assert (f >= 0).all()
    # Never observed to exceed 1 for this functional form (S/(Ks+S+S^2/Ki)
    # with Ks, Ki > 0 always has denominator > numerator for S > 0).
    assert (f <= 1).all()
    assert andrews_factor(0.0, Ks, Ki) == 0.0
    assert andrews_factor(1e7, Ks, Ki) < 1e-3  # decays at high S


def test_levenspiel_factor_bounds_and_pmax_zero():
    Pmax, n = params["Pmax"], params["n"]

    assert levenspiel_factor(0.0, Pmax, n) == pytest.approx(1.0)
    assert levenspiel_factor(Pmax, Pmax, n) == pytest.approx(0.0, abs=1e-9)

    # Floored at 0 past Pmax -- must not be nan (guards against
    # (negative)**non-integer -> nan, see kinetics.py docstring).
    f_over = levenspiel_factor(Pmax * 1.5, Pmax, n)
    assert f_over == 0.0
    assert not np.isnan(f_over)

    # Monotonically decreasing on [0, Pmax].
    P_grid = np.linspace(0, Pmax, 500)
    f_grid = levenspiel_factor(P_grid, Pmax, n)
    assert (np.diff(f_grid) <= 1e-12).all()


def test_gaussian_pH_growth_peaks_at_pH_opt():
    pH_opt = params["pH_opt_growth"]
    sigma = params["sigma_pH_growth"]

    assert gaussian_pH_growth(pH_opt, pH_opt, sigma) == pytest.approx(1.0)
    # Symmetric around the optimum.
    left = gaussian_pH_growth(pH_opt - 0.5, pH_opt, sigma)
    right = gaussian_pH_growth(pH_opt + 0.5, pH_opt, sigma)
    assert left == pytest.approx(right)
    assert left < 1.0


def test_arrhenius_factor_equals_mu_max_at_T_ref():
    T_ref = params["T_ref"]
    mu_max = params["mu_max"]
    val = arrhenius_factor(T_ref, mu_max, params["Ea_growth"], T_ref)
    assert val == pytest.approx(mu_max)


def test_arrhenius_factor_increases_with_T_below_denaturation():
    # Arrhenius scaling alone (no death, no other factors) is monotonically
    # increasing in T -- any non-monotonicity in mu(T) comes from the other
    # three factors (particularly cell death, which isn't part of mu()).
    T_ref = params["T_ref"]
    mu_max = params["mu_max"]
    Ea = params["Ea_growth"]
    lo = arrhenius_factor(T_ref, mu_max, Ea, T_ref)
    hi = arrhenius_factor(T_ref + 10, mu_max, Ea, T_ref)
    assert hi > lo


def test_mu_is_product_of_its_four_factors():
    S, P, T, pH = 120.0, 30.0, 305.0, 5.2
    expected = (
        arrhenius_factor(T, params["mu_max"], params["Ea_growth"], params["T_ref"])
        * andrews_factor(S, params["Ks"], params["Ki"])
        * levenspiel_factor(P, params["Pmax"], params["n"])
        * gaussian_pH_growth(pH, params["pH_opt_growth"], params["sigma_pH_growth"])
    )
    assert mu(S, P, T, pH, params) == pytest.approx(expected)


def test_mu_nonnegative_on_random_grid():
    rng = np.random.default_rng(0)
    for _ in range(200):
        S = rng.uniform(0, 300)
        P = rng.uniform(0, params["Pmax"] * 1.2)  # include past-Pmax
        T = rng.uniform(280, 320)
        pH = rng.uniform(2, 9)
        val = mu(S, P, T, pH, params)
        assert val >= 0
        assert not np.isnan(val)


# ---------------------------------------------------------------------------
# Mass-balance identity (toggles off -- simplified case)
# ---------------------------------------------------------------------------

def test_batch_odes_mass_balance_with_toggles_off():
    """
    With maintenance and beta both off and cell death off, dS/dt should
    equal exactly -(1/Yxs) * dX/dt (the growth-only mass balance from the
    framework), since every other consumption/production route is
    switched off.
    """
    tog_off = {"maintenance_on": False, "beta_on": False, "cell_death_on": False}
    y = [5.0, 100.0, 20.0]
    dXdt, dSdt, dPdt = batch_odes(0.0, y, params, tog_off, conditions["T"], conditions["pH"])
    assert dSdt == pytest.approx(-(1.0 / params["Yxs"]) * dXdt)
    # dP/dt with beta off is purely the growth-associated term.
    growth_rate = mu(y[1], y[2], conditions["T"], conditions["pH"], params)
    assert dPdt == pytest.approx(params["alpha"] * growth_rate * y[0])


# ---------------------------------------------------------------------------
# beta/Pmax gating (the fix itself) -- regression tests
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("odes_fn,y,args", [
    (batch_odes, [10.0, 50.0, None], (params, toggles, conditions["T"], conditions["pH"])),
    (fedbatch_odes, [10.0, 50.0, None, 1.0],
     (params, toggles, conditions["T"], conditions["pH"], 0.02, 400.0)),
    (continuous_odes, [10.0, 50.0, None],
     (params, toggles, conditions["T"], conditions["pH"], 0.05, 400.0)),
])
def test_beta_term_vanishes_at_pmax(odes_fn, y, args):
    """
    At P = Pmax, levenspiel_factor is exactly 0, so BOTH the
    alpha*mu*X and the beta*X contributions to dP/dt should vanish --
    the specific regression this test protects: before the fix, beta*X
    kept producing ethanol past Pmax because it wasn't gated by the same
    factor as the growth-associated term.
    """
    y = list(y)
    y[2] = params["Pmax"]  # P = Pmax exactly
    result = odes_fn(0.0, y, *args)
    dPdt = result[2]
    # Only a dilution/outflow term (-D*P, fedbatch/continuous only) can
    # make this negative; it can never be driven further positive, i.e.
    # production itself is fully shut off at P = Pmax.
    assert dPdt <= 1e-9


def test_beta_term_gated_by_S_le_zero():
    tog_beta_only = {"maintenance_on": False, "beta_on": True, "cell_death_on": False}
    y = [10.0, 0.0, 30.0]  # S = 0
    dXdt, dSdt, dPdt = batch_odes(0.0, y, params, tog_beta_only, conditions["T"], conditions["pH"])
    # growth_rate is ~0 too (andrews_factor(S=0) = 0), so dPdt should be
    # exactly 0 here regardless of the Pmax gate.
    assert dPdt == pytest.approx(0.0)


# ---------------------------------------------------------------------------
# End-to-end: P can never exceed Pmax in any mode
# ---------------------------------------------------------------------------

def test_batch_P_never_exceeds_Pmax():
    # Aggressive conditions chosen to push P as high as possible: warm,
    # plenty of substrate and biomass, long horizon.
    sol = run_batch(y0=[2.5, 200.0, 0.0], t_span=(0, 96), T=308.15, pH=5.0)
    assert sol.success
    # Small headroom (not 1e-6) for floating-point/solver-step overshoot
    # right at the singular boundary (levenspiel_factor's derivative
    # diverges as P -> Pmax, n=0.83 < 1) -- observed overshoot is O(1e-5)
    # g/L even at the tightened tolerance (Section 8.5(b)), nowhere close
    # to a real violation of the Pmax ceiling.
    assert sol.y[2].max() <= params["Pmax"] + 1e-3


def test_batch_P_monotonically_non_decreasing():
    """
    dP/dt is analytically a sum of two non-negative terms (see
    docs/assumptions_and_placeholders.md Section 8.5(b)), so P must be
    non-decreasing along any trajectory. This is the property that
    motivated tightening solve_ivp's tolerance -- regression test for
    that fix, not just the gating fix.
    """
    sol = run_batch(y0=[1.0, 150.0, 0.0], t_span=(0, 48))
    assert sol.success
    diffs = np.diff(sol.y[2])
    assert diffs.min() >= -1e-6


def test_fedbatch_P_never_exceeds_Pmax():
    # Low F0 (long residence time) is the regime that most stressed the
    # pre-fix bug (Section 8.5(b) cites P(48h)=98.88 g/L at F0=0.005 L/h).
    sol = run_fedbatch(y0=[1.0, 150.0, 0.0, 1.0], t_span=(0, 96),
                        F0=0.005, Sfeed=600.0, T=308.15, pH=5.0)
    assert sol.success
    # Small headroom (not 1e-6) for floating-point/solver-step overshoot
    # right at the singular boundary (levenspiel_factor's derivative
    # diverges as P -> Pmax, n=0.83 < 1) -- observed overshoot is O(1e-5)
    # g/L even at the tightened tolerance (Section 8.5(b)), nowhere close
    # to a real violation of the Pmax ceiling.
    assert sol.y[2].max() <= params["Pmax"] + 1e-3


def test_continuous_P_never_exceeds_Pmax():
    sol = run_continuous(y0=[1.0, 150.0, 0.0], t_span=(0, 800),
                          D=0.01, Sfeed=600.0, T=308.15, pH=5.0)
    assert sol.success
    # Small headroom (not 1e-6) for floating-point/solver-step overshoot
    # right at the singular boundary (levenspiel_factor's derivative
    # diverges as P -> Pmax, n=0.83 < 1) -- observed overshoot is O(1e-5)
    # g/L even at the tightened tolerance (Section 8.5(b)), nowhere close
    # to a real violation of the Pmax ceiling.
    assert sol.y[2].max() <= params["Pmax"] + 1e-3


# ---------------------------------------------------------------------------
# Batch mode's T/pH "optimum" is a saturation artifact, not a real
# preference -- regression tests for the correction in
# docs/assumptions_and_placeholders.md Section 10 (2026-08-03), prompted by
# a question about whether T=25 C matches any literature-reported optimum
# (it doesn't, and a direct sweep shows it isn't a real optimum in this
# model either once S0 is high enough).
# ---------------------------------------------------------------------------

def test_batch_P_tied_across_T_once_S0_is_sufficient():
    """
    At S0=173.5, X0=2.5 g/L (the CCD's own reported "optimum" point), the
    real simulator gives an identical P_final for every T from 25 to at
    least 40 C -- confirming find_optimum()'s T=25 C pick is an arbitrary
    point in a flat region, not a genuine preference for cooler
    temperatures. Guards against this conclusion silently reverting if
    Pmax, alpha, or beta change in a way that re-introduces real
    T-sensitivity here without anyone noticing.
    """
    S0, X0, pH = 173.5, 2.5, 4.0
    P_values = []
    for T_C in [25, 30, 35, 40]:
        sol = run_batch(y0=[X0, S0, 0.0], t_span=(0, 48), T=T_C + 273.15, pH=pH)
        assert sol.success
        P_values.append(sol.y[2, -1])
    # All tied at Pmax, to well within the solver's own numerical noise.
    assert max(P_values) - min(P_values) < 1e-3
    assert all(P >= params["Pmax"] - 1e-2 for P in P_values)


def test_batch_S0_is_the_real_driver_not_T_or_X0():
    """
    Below the S0 threshold, batch mode is genuinely substrate-limited
    (P_final scales with S0); above it, P_final saturates at Pmax
    regardless of X0. This is the real, mechanistically grounded finding
    for batch mode -- see the S0 sweep in 04_batch_ccd.ipynb.
    """
    T, pH = 303.15, 5.0

    # Below threshold: P should be well under Pmax and increasing in S0.
    sol_low = run_batch(y0=[2.5, 100.0, 0.0], t_span=(0, 48), T=T, pH=pH)
    sol_mid = run_batch(y0=[2.5, 140.0, 0.0], t_span=(0, 48), T=T, pH=pH)
    assert sol_low.y[2, -1] < params["Pmax"] - 5
    assert sol_mid.y[2, -1] > sol_low.y[2, -1]

    # Above threshold: P saturates at Pmax regardless of X0.
    for X0 in [0.5, 1.5, 2.5]:
        sol_high = run_batch(y0=[X0, 200.0, 0.0], t_span=(0, 48), T=T, pH=pH)
        assert sol_high.y[2, -1] == pytest.approx(params["Pmax"], abs=1e-2)
