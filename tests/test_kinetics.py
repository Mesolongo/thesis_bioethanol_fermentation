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
   batch's reported sugar-limited / plateau behaviour holds.
5. Ethanol yield: every gram of ethanol consumes 1/Yps g of sugar, so
   the yield on sugar consumed stays at or below Yps = 0.431 g/g (below
   the 0.511 g/g stoichiometric maximum) in all three modes.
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


def test_batch_sugar_limited_below_the_plateau():
    """
    With ethanol tied to sugar consumed, a batch run cannot make more than
    Yps * S0 of ethanol. Below S0 ~ 185 g/L (30 C, pH 5, X0 = 2.5) the
    sugar runs out before Pmax is approached, so the 48 h titre rises with
    S0 and stays below Yps * S0.
    """
    T, pH = 303.15, 5.0
    P = {}
    for S0 in [100.0, 140.0, 180.0]:
        sol = run_batch(y0=[2.5, S0, 0.0], t_span=(0, 48), T=T, pH=pH)
        assert sol.success
        P[S0] = sol.y[2, -1]
        assert P[S0] <= params["Yps"] * S0 + 1e-6
        assert sol.y[1, -1] < 1e-3          # sugar exhausted by 48 h
    assert P[100.0] < P[140.0] < P[180.0] < params["Pmax"] - 3


def test_batch_plateau_is_flat_across_upper_temperatures():
    """
    At S0 = 200 g/L the 48 h titre is pressed against Pmax, and between
    38 and 44 C it varies by less than 0.03 g/L. This is why the batch
    optimum is reported as a range of conditions that reach a target
    titre, distinguished by time to target and residual sugar, not as a
    single temperature.
    """
    vals = []
    for T_C in [38, 40, 42, 44]:
        sol = run_batch(y0=[2.5, 200.0, 0.0], t_span=(0, 48), T=T_C + 273.15, pH=5.0,
                        t_eval=np.array([48.0]))
        vals.append(sol.y[2, -1])
    assert max(vals) - min(vals) < 0.03
    assert all(params["Pmax"] - 0.1 < v <= params["Pmax"] for v in vals)


# ---------------------------------------------------------------------------
# 5. Ethanol yield on sugar consumed (stoichiometric consistency)
# ---------------------------------------------------------------------------

def test_alpha_is_derived_and_below_stoichiometric_limit():
    from fermentation.kinetics import Y_PS_THEORETICAL
    assert Y_PS_THEORETICAL == pytest.approx(0.511, abs=1e-3)
    assert params["alpha"] == pytest.approx(params["Yps"] / params["Yxs"])
    assert params["alpha"] * params["Yxs"] <= Y_PS_THEORETICAL


def test_every_gram_of_ethanol_consumes_one_over_Yps_of_sugar():
    """
    With maintenance and death off, both production routes (growth and
    non-growth) must convert sugar to ethanol at exactly Yps:
    dP/dt = -Yps * dS/dt, at any state -- including after growth has
    stopped, where the beta route previously made ethanol from nothing.
    """
    tog = {"maintenance_on": False, "beta_on": True, "cell_death_on": False}
    for y in ([5.0, 100.0, 20.0], [30.0, 40.0, 60.0], [10.0, 1.0, 73.0]):
        _, dSdt, dPdt = batch_odes(0.0, y, params, tog, conditions["T"], conditions["pH"])
        assert dPdt == pytest.approx(-params["Yps"] * dSdt, rel=1e-9)


@pytest.mark.parametrize("S0", [100.0, 150.0, 200.0])
def test_batch_yield_on_sugar_consumed_at_most_Yps(S0):
    sol = run_batch(y0=[1.0, S0, 0.0], t_span=(0, 96))
    X, S, P = sol.y[:, -1]
    assert P / (S0 - S) <= params["Yps"] + 1e-6


def test_fedbatch_and_continuous_yield_at_most_Yps():
    from fermentation.analysis import fedbatch_metrics, continuous_metrics
    for F0, Sfeed in [(0.01, 200.0), (0.02, 400.0), (0.05, 600.0)]:
        m = fedbatch_metrics(303.15, 5.0, F0, Sfeed)
        assert m["yield_consumed"] <= params["Yps"] + 1e-6
    for D, Sfeed in [(0.01, 200.0), (0.05, 400.0), (0.10, 400.0)]:
        m = continuous_metrics(303.15, 5.0, D, Sfeed)
        assert not m["washed_out"]
        assert m["yield_consumed"] <= params["Yps"] + 1e-6
