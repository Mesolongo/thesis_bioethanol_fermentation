"""
Unit tests for src/fermentation/kinetics.py, batch.py, fedbatch.py, and
continuous.py.

Four groups, in order:

1. Each of mu()'s four component factors on its own -- bounds, and the
   known location of each one's peak or zero.
2. mu() as the product of those four factors.
3. The ODE systems' structural properties: the growth-only mass-balance
   identity, and the S > 0 gate on the terms that have no substrate
   dependence of their own.
4. End-to-end invariants of an integrated run: ethanol never exceeds
   Pmax in any of the three modes, P is non-decreasing in batch, and
   batch's reported S0-threshold finding holds.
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
# 1. Individual mu() factors
# ---------------------------------------------------------------------------

def test_andrews_factor_peaks_at_sqrt_Ks_Ki():
    """Andrews substrate-inhibition term peaks at S* = sqrt(Ks*Ki)."""
    Ks, Ki = params["Ks"], params["Ki"]
    S_star = np.sqrt(Ks * Ki)

    assert andrews_factor(S_star, Ks, Ki) > andrews_factor(S_star * 0.9, Ks, Ki)
    assert andrews_factor(S_star, Ks, Ki) > andrews_factor(S_star * 1.1, Ks, Ki)

    # Also against a fine grid, not just two neighbouring points.
    S_grid = np.linspace(0.1, 5 * S_star, 5000)
    f_grid = andrews_factor(S_grid, Ks, Ki)
    assert abs(S_grid[np.argmax(f_grid)] - S_star) < S_grid[1] - S_grid[0]


def test_andrews_factor_bounds_and_limits():
    Ks, Ki = params["Ks"], params["Ki"]
    S = np.linspace(0, 1000, 2000)
    f = andrews_factor(S, Ks, Ki)
    assert (f >= 0).all()
    # S/(Ks + S + S^2/Ki) with Ks, Ki > 0 always has denominator >
    # numerator for S > 0, so the factor is bounded above by 1.
    assert (f <= 1).all()
    assert andrews_factor(0.0, Ks, Ki) == 0.0
    assert andrews_factor(1e7, Ks, Ki) < 1e-3  # decays at high S


def test_levenspiel_factor_bounds_and_pmax_zero():
    Pmax, n = params["Pmax"], params["n"]

    assert levenspiel_factor(0.0, Pmax, n) == pytest.approx(1.0)
    assert levenspiel_factor(Pmax, Pmax, n) == pytest.approx(0.0, abs=1e-9)

    # Floored at 0 past Pmax, so that (negative)**non-integer can't
    # produce nan and break the solver (see kinetics.py docstring).
    f_over = levenspiel_factor(Pmax * 1.5, Pmax, n)
    assert f_over == 0.0
    assert not np.isnan(f_over)

    # Monotonically decreasing on [0, Pmax].
    f_grid = levenspiel_factor(np.linspace(0, Pmax, 500), Pmax, n)
    assert (np.diff(f_grid) <= 1e-12).all()


def test_gaussian_pH_growth_peaks_at_pH_opt():
    pH_opt, sigma = params["pH_opt_growth"], params["sigma_pH_growth"]

    assert gaussian_pH_growth(pH_opt, pH_opt, sigma) == pytest.approx(1.0)
    left = gaussian_pH_growth(pH_opt - 0.5, pH_opt, sigma)
    right = gaussian_pH_growth(pH_opt + 0.5, pH_opt, sigma)
    assert left == pytest.approx(right)   # symmetric about the optimum
    assert left < 1.0


def test_arrhenius_factor_anchors_at_T_ref_and_rises_with_T():
    """
    Arrhenius scaling returns exactly mu_max at T_ref (that's the point
    of the T_ref-normalized form), and is monotonically increasing in T.
    Any turnover in the model's overall temperature response therefore
    comes from the other factors or from cell death, none of which are
    part of this term.
    """
    T_ref, mu_max, Ea = params["T_ref"], params["mu_max"], params["Ea_growth"]
    assert arrhenius_factor(T_ref, mu_max, Ea, T_ref) == pytest.approx(mu_max)

    T_grid = np.linspace(T_ref - 10, T_ref + 15, 200)
    vals = arrhenius_factor(T_grid, mu_max, Ea, T_ref)
    assert (np.diff(vals) > 0).all()


# ---------------------------------------------------------------------------
# 2. mu() as the product of its factors
# ---------------------------------------------------------------------------

def test_mu_is_product_of_its_four_factors():
    S, P, T, pH = 120.0, 30.0, 305.0, 5.2
    expected = (
        arrhenius_factor(T, params["mu_max"], params["Ea_growth"], params["T_ref"])
        * andrews_factor(S, params["Ks"], params["Ki"])
        * levenspiel_factor(P, params["Pmax"], params["n"])
        * gaussian_pH_growth(pH, params["pH_opt_growth"], params["sigma_pH_growth"])
    )
    assert mu(S, P, T, pH, params) == pytest.approx(expected)


def test_mu_nonnegative_and_finite_on_random_grid():
    """Fuzz the whole product, including P past Pmax, for nan/negatives."""
    rng = np.random.default_rng(0)
    for _ in range(200):
        val = mu(
            rng.uniform(0, 300),                    # S
            rng.uniform(0, params["Pmax"] * 1.2),   # P, including past Pmax
            rng.uniform(280, 320),                  # T
            rng.uniform(2, 9),                      # pH
            params,
        )
        assert val >= 0
        assert not np.isnan(val)


# ---------------------------------------------------------------------------
# 3. ODE structure: mass balance, and the S > 0 gate
# ---------------------------------------------------------------------------

def test_batch_odes_mass_balance_with_toggles_off():
    """
    With maintenance, beta, and cell death all off, dS/dt reduces to
    exactly -(1/Yxs) * dX/dt (the framework's growth-only mass balance),
    since every other consumption/production route is switched off.
    """
    tog_off = {"maintenance_on": False, "beta_on": False, "cell_death_on": False}
    y = [5.0, 100.0, 20.0]
    dXdt, dSdt, dPdt = batch_odes(0.0, y, params, tog_off, conditions["T"], conditions["pH"])

    assert dSdt == pytest.approx(-(1.0 / params["Yxs"]) * dXdt)
    growth_rate = mu(y[1], y[2], conditions["T"], conditions["pH"], params)
    assert dPdt == pytest.approx(params["alpha"] * growth_rate * y[0])


def test_maintenance_and_beta_terms_gated_at_zero_substrate():
    """
    ms*X (in dS/dt) and beta*X (in dP/dt) have no substrate dependence of
    their own, so both are gated on S > 0.0. At S = 0 with biomass still
    present, each must contribute exactly nothing: otherwise maintenance
    would drain S below zero, and beta would manufacture ethanol from
    sugar that isn't there. Ungated, this state would give
    dS/dt = -ms*X = -0.3 and dP/dt = beta*X*f_P > 0.
    """
    tog = {"maintenance_on": True, "beta_on": True, "cell_death_on": False}
    y = [10.0, 0.0, 30.0]   # X = 10, S = 0, P = 30
    dXdt, dSdt, dPdt = batch_odes(0.0, y, params, tog, conditions["T"], conditions["pH"])

    # Growth is independently ~0 here too (andrews_factor(S=0) = 0), so
    # with both gated terms off, each derivative is exactly zero.
    assert dSdt == pytest.approx(0.0)
    assert dPdt == pytest.approx(0.0)


@pytest.mark.parametrize("odes_fn,y,args", [
    (batch_odes, [10.0, 50.0, None], (params, toggles, conditions["T"], conditions["pH"])),
    (fedbatch_odes, [10.0, 50.0, None, 1.0],
     (params, toggles, conditions["T"], conditions["pH"], 0.02, 400.0)),
    (continuous_odes, [10.0, 50.0, None],
     (params, toggles, conditions["T"], conditions["pH"], 0.05, 400.0)),
])
def test_ethanol_production_vanishes_at_pmax(odes_fn, y, args):
    """
    At P = Pmax the Levenspiel factor is exactly 0, and it gates both the
    alpha*mu*X and the beta*X routes, so neither can produce ethanol.
    dP/dt can only be <= 0 there -- negative solely from a dilution or
    outflow term (-D*P), which batch mode doesn't have.
    """
    y = list(y)
    y[2] = params["Pmax"]
    dPdt = odes_fn(0.0, y, *args)[2]
    assert dPdt <= 1e-9


# ---------------------------------------------------------------------------
# 4. End-to-end invariants of an integrated run
# ---------------------------------------------------------------------------

# Headroom is 1e-3 rather than 1e-6 because levenspiel_factor's derivative
# diverges as P -> Pmax (n = 0.83 < 1), so the solver can overshoot the
# boundary by O(1e-5) g/L on a single step before correcting. That is
# numerical, not a real breach of the ceiling.
PMAX_HEADROOM = 1e-3


@pytest.mark.parametrize("mode,run", [
    # Each mode at the conditions that most stress the ceiling: warm, ample
    # substrate, long horizon, and (fed-batch/continuous) the slowest feed
    # rate, i.e. the longest residence time.
    ("batch", lambda: run_batch(
        y0=[2.5, 200.0, 0.0], t_span=(0, 96), T=308.15, pH=5.0)),
    ("fedbatch", lambda: run_fedbatch(
        y0=[1.0, 150.0, 0.0, 1.0], t_span=(0, 96), F0=0.005, Sfeed=600.0,
        T=308.15, pH=5.0)),
    ("continuous", lambda: run_continuous(
        y0=[1.0, 150.0, 0.0], t_span=(0, 800), D=0.01, Sfeed=600.0,
        T=308.15, pH=5.0)),
])
def test_P_never_exceeds_Pmax(mode, run):
    """Ethanol is capped at Pmax by construction, in every mode."""
    sol = run()
    assert sol.success
    assert sol.y[2].max() <= params["Pmax"] + PMAX_HEADROOM


def test_batch_P_monotonically_non_decreasing():
    """
    In batch mode dP/dt is a sum of two non-negative terms, with no
    dilution route to remove ethanol, so P must be non-decreasing along
    any trajectory.
    """
    sol = run_batch(y0=[1.0, 150.0, 0.0], t_span=(0, 48))
    assert sol.success
    assert np.diff(sol.y[2]).min() >= -1e-6


def test_batch_P_tied_across_T_once_S0_is_sufficient():
    """
    At S0 = 173.5 g/L, X0 = 2.5 g/L, the simulator returns an identical
    P_final for every T from 25 to 40 C: once substrate is sufficient,
    the run reaches Pmax within 48h regardless of temperature. This is
    why batch mode's result is reported as an S0 threshold rather than as
    a (T, pH) optimum.
    """
    P_values = []
    for T_C in [25, 30, 35, 40]:
        sol = run_batch(y0=[2.5, 173.5, 0.0], t_span=(0, 48), T=T_C + 273.15, pH=4.0)
        assert sol.success
        P_values.append(sol.y[2, -1])

    assert max(P_values) - min(P_values) < 1e-3
    assert all(P >= params["Pmax"] - 1e-2 for P in P_values)


def test_batch_S0_is_the_real_driver_not_X0():
    """
    Below the ~150 g/L threshold batch mode is substrate-limited and
    P_final scales with S0; above it, P_final saturates at Pmax
    regardless of X0.
    """
    T, pH = 303.15, 5.0

    sol_low = run_batch(y0=[2.5, 100.0, 0.0], t_span=(0, 48), T=T, pH=pH)
    sol_mid = run_batch(y0=[2.5, 140.0, 0.0], t_span=(0, 48), T=T, pH=pH)
    assert sol_low.y[2, -1] < params["Pmax"] - 5
    assert sol_mid.y[2, -1] > sol_low.y[2, -1]

    for X0 in [0.5, 1.5, 2.5]:
        sol_high = run_batch(y0=[X0, 200.0, 0.0], t_span=(0, 48), T=T, pH=pH)
        assert sol_high.y[2, -1] == pytest.approx(params["Pmax"], abs=1e-2)
