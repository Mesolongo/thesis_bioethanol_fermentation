"""
Batch-mode ODE system (dX/dt, dS/dt, dP/dt) and solve_ivp wrapper.

Batch mode: nothing flows in or out, volume is constant (framework
Section 2.1). State vector y = [X, S, P]:
    X : biomass concentration (g/L)
    S : substrate concentration (g/L)
    P : ethanol concentration (g/L)
t in hours. T and pH are held constant for a given batch run (that's
what makes it "batch" rather than a controlled/fed process) and are
passed in as fixed arguments alongside the state vector.
"""

import numpy as np
from scipy.integrate import solve_ivp

from .kinetics import mu, arrhenius_factor, levenspiel_factor
from .params import params as default_params, toggles as default_toggles, conditions as default_conditions


def batch_odes(t, y, p, tog, T, pH):
    """
    Right-hand side of the batch-mode ODE system, for use with
    scipy.integrate.solve_ivp.

    Parameters
    ----------
    t : float, current time (h) -- unused directly (system is autonomous:
        nothing on the right-hand side depends explicitly on t, only on
        the current state y), but solve_ivp always passes it.
    y : array-like [X, S, P]
    p : dict, params.py's `params` dict
    tog : dict, params.py's `toggles` dict
    T : float, temperature (K), held constant this run
    pH : float, held constant this run

    Returns
    -------
    list [dXdt, dSdt, dPdt]
    """
    X, S, P = y

    growth_rate = mu(S, P, T, pH, p)

    # --- dX/dt: growth minus cell death -----------------------------
    # Cell death is Arrhenius-scaled exactly like growth (framework
    # doesn't give it a separate formula) -- so arrhenius_factor is
    # reused here with kd0/Ea_death instead of mu_max/Ea_growth.
    if tog["cell_death_on"]:
        k_d = arrhenius_factor(T, p["kd0"], p["Ea_death"], p["T_ref"])
    else:
        k_d = 0.0

    dXdt = growth_rate * X - k_d * X

    # --- dS/dt: substrate consumed for growth, minus maintenance -----
    # Framework Section 2.1: dS/dt = -(1/Yxs) * mu * X - ms * X
    # Maintenance term only applies when tog["maintenance_on"] is True,
    # AND only while there's still substrate to maintain cells with --
    # gated by S > 0.0. Without this, solve_ivp has no reason to stop
    # ms*X from draining S below zero once growth-driven consumption
    # (which does correctly go to ~0, via andrews_factor(S<=0)~0) has
    # exhausted it -- ms*X on its own has no S-dependence at all, so a
    # CCD point with a low S0 and fast consumption (high T, high X0)
    # can otherwise integrate S to an arbitrarily negative, unphysical
    # value over a 48h run. See docs/assumptions_and_placeholders.pdf
    # Section 2.4 note (added 2026-08-03) for how this was found.
    maintenance = p["ms"] * X if (tog["maintenance_on"] and S > 0.0) else 0.0
    dSdt = -(1.0 / p["Yxs"]) * growth_rate * X - maintenance

    # --- dP/dt: growth-associated + non-growth-associated ethanol ----
    # Framework Section 2.1: dP/dt = alpha * mu * X + beta * X
    # beta term (still producing ethanol after growth stops) only
    # applies when tog["beta_on"] is True, AND only while S > 0.0 --
    # same reasoning as the maintenance gate above: beta*X has no
    # substrate dependence of its own, so without this gate it keeps
    # manufacturing ethanol out of sugar that no longer exists once S
    # has been driven to (or past) zero.
    #
    # It is ALSO gated by the same Levenspiel P-inhibition factor that
    # already throttles the alpha*mu*X term to zero as P -> Pmax. Before
    # this fix, beta*X had no P-dependence of its own, so it kept
    # producing ethanol past Pmax whenever S was still available --
    # physically wrong, since Pmax represents the ethanol concentration
    # at which the cells' overall metabolism (not just growth) is fully
    # inhibited, not just a growth-specific ceiling. Flagged as an open
    # issue in docs/assumptions_and_placeholders.pdf Section 8.5(b);
    # this closes it out. f_P is recomputed here (cheap) rather than
    # threading it out of mu(), to keep mu()'s signature unchanged.
    f_P = levenspiel_factor(P, p["Pmax"], p["n"])
    beta_term = p["beta"] * X * f_P if (tog["beta_on"] and S > 0.0) else 0.0
    dPdt = p["alpha"] * growth_rate * X + beta_term

    return [dXdt, dSdt, dPdt]


def run_batch(y0, t_span, p=None, tog=None, T=None, pH=None, t_eval=None,
              method="RK45", rtol=1e-6, atol=1e-9):
    """
    Integrate the batch-mode ODE system with scipy.integrate.solve_ivp.

    Parameters
    ----------
    y0 : list [X0, S0, P0], initial conditions (g/L each)
    t_span : tuple (t0, tf), start/end time (h)
    p : dict, params.py's `params` dict (defaults to the module's own
        values if not given -- lets you override for sensitivity runs
        or later fitting without editing params.py)
    tog : dict, params.py's `toggles` dict (same default pattern)
    T : float, temperature (K) -- defaults to conditions["T"]
    pH : float -- defaults to conditions["pH"]
    t_eval : array-like of times to report the solution at. Defaults to
        300 evenly spaced points across t_span -- dense enough for a
        smooth plot without being wasteful.
    method : str, solve_ivp integration scheme. RK45 (default) is a
        good general-purpose choice for this system.
    rtol, atol : float, solver tolerances. Tightened from scipy's own
        defaults (1e-3, 1e-6) to 1e-6/1e-9 -- needed because
        levenspiel_factor(P, Pmax, n) with n=0.83 < 1 has a derivative
        that diverges as P -> Pmax (d/dP[(1-P/Pmax)^n] ~ (1-P/Pmax)^(n-1),
        n-1 = -0.17). Once beta_term was also gated by this factor (see
        the P-inhibition fix above), both dP/dt terms shrink toward zero
        together near Pmax, and at scipy's default tolerance RK45's dense
        -output interpolation produced a small (~0.003 g/L) spurious dip
        in P there -- a numerical artifact, not real dynamics (dP/dt is
        analytically a sum of two non-negative terms, so P is
        monotonically non-decreasing by construction). Verified this
        tolerance eliminates the dip (checked down to 1e-8/1e-10, no
        further improvement) without materially changing any other
        reported value. See docs/assumptions_and_placeholders.pdf
        Section 8.5(b) update.

    Returns
    -------
    scipy.integrate.OdeResult -- use .t (times), .y (states, shape
    (3, len(t)): row 0 = X, row 1 = S, row 2 = P), .success, .message.
    """
    if p is None:
        p = default_params
    if tog is None:
        tog = default_toggles
    if T is None:
        T = default_conditions["T"]
    if pH is None:
        pH = default_conditions["pH"]
    if t_eval is None:
        t_eval = np.linspace(t_span[0], t_span[1], 300)

    sol = solve_ivp(
        fun=batch_odes,
        t_span=t_span,
        y0=y0,
        args=(p, tog, T, pH),
        method=method,
        t_eval=t_eval,
        rtol=rtol,
        atol=atol,
    )
    return sol
