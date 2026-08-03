"""
Fed-batch ODE system (dX/dt, dS/dt, dP/dt, dV/dt). Comes after batch mode.

Fed-batch mode: fresh substrate solution is fed into the tank over time, so
volume V(t) grows and everything already in the tank is diluted, even though
nothing is removed (framework Section 2.2). State vector y = [X, S, P, V]:
    X : biomass concentration (g/L)
    S : substrate concentration (g/L)
    P : ethanol concentration (g/L)
    V : working volume (L) -- now a real state variable, since the dilution
        rate D(t) = F(t)/V(t) needs the *current* volume at every step

Feed strategy: constant F(t) = F0 (framework Section 4's simplest option --
this file doesn't attempt the "increasing F to hold mu constant" variant).
F0 and Sfeed (feed substrate concentration) are operating choices, not
kinetic parameters -- see fedbatch_conditions in params.py and
docs/assumptions_and_placeholders.pdf.

mu() itself is untouched: growth kinetics don't know or care whether the
tank volume is fixed or growing, so kinetics.py is imported as-is.
"""

import numpy as np
from scipy.integrate import solve_ivp

from .kinetics import mu, arrhenius_factor, levenspiel_factor
from .params import (
    params as default_params,
    toggles as default_toggles,
    conditions as default_conditions,
    fedbatch_conditions as default_fedbatch_conditions,
)


def feed_rate(t, F0):
    """
    Feed rate F(t) (L/h).

    Constant-feed strategy: F(t) = F0 regardless of t. Written as its own
    function (rather than just using F0 directly in fedbatch_odes) so that
    swapping in a time-varying feed strategy later -- e.g. increasing F(t)
    to hold mu roughly constant, the framework's more realistic option --
    only means changing this one function, not the ODE structure around it.

    Parameters
    ----------
    t : float, current time (h) -- unused for the constant strategy, kept
        so the function signature already matches a future time-varying F(t)
    F0 : float, constant feed rate (L/h)

    Returns
    -------
    float : feed rate at time t (L/h)
    """
    return F0


def fedbatch_odes(t, y, p, tog, T, pH, F0, Sfeed):
    """
    Right-hand side of the fed-batch ODE system, for use with
    scipy.integrate.solve_ivp.

    Parameters
    ----------
    t : float, current time (h) -- passed through to feed_rate()
    y : array-like [X, S, P, V]
    p : dict, params.py's `params` dict
    tog : dict, params.py's `toggles` dict (same maintenance/beta/death
        toggles as batch mode -- nothing new needed here)
    T : float, temperature (K), held constant this run
    pH : float, held constant this run
    F0 : float, constant feed rate (L/h)
    Sfeed : float, substrate concentration in the feed stream (g/L)

    Returns
    -------
    list [dXdt, dSdt, dPdt, dVdt]
    """
    X, S, P, V = y

    F = feed_rate(t, F0)
    D = F / V  # dilution rate (h^-1) -- recomputed each step from current V

    growth_rate = mu(S, P, T, pH, p)

    # --- dX/dt: growth minus cell death minus dilution ----------------
    if tog["cell_death_on"]:
        k_d = arrhenius_factor(T, p["kd0"], p["Ea_death"], p["T_ref"])
    else:
        k_d = 0.0

    dXdt = growth_rate * X - k_d * X - D * X

    # --- dS/dt: consumption for growth, minus maintenance, plus feed --
    # Framework Section 2.2: dS/dt = -(1/Yxs)*mu*X - ms*X + D*(Sfeed - S)
    # D*(Sfeed - S) is net: sugar arriving with the feed minus the sugar
    # already in the tank being diluted out at the same rate.
    # maintenance is gated by S > 0.0, same reasoning as batch.py: ms*X
    # has no substrate-dependence of its own, so without the gate it
    # would keep draining S even after it's been driven to zero (less
    # likely here than in batch mode, since the feed term normally
    # keeps S well-supplied, but not guaranteed at low F0/Sfeed).
    maintenance = p["ms"] * X if (tog["maintenance_on"] and S > 0.0) else 0.0
    dSdt = -(1.0 / p["Yxs"]) * growth_rate * X - maintenance + D * (Sfeed - S)

    # --- dP/dt: growth-associated + non-growth-associated, minus dilution
    # No ethanol enters with the feed (feed is sugar solution only), so
    # ethanol only ever gets diluted, never topped up -- hence -D*P with
    # no analogous "+D*(Pfeed - P)" term. beta_term gated by S > 0.0,
    # same reasoning as batch.py, AND by the Levenspiel P-inhibition
    # factor so it tapers to zero as P -> Pmax, same fix and same
    # reasoning as batch.py (see that file's comment; closes
    # docs/assumptions_and_placeholders.pdf Section 8.5(b)).
    f_P = levenspiel_factor(P, p["Pmax"], p["n"])
    beta_term = p["beta"] * X * f_P if (tog["beta_on"] and S > 0.0) else 0.0
    dPdt = p["alpha"] * growth_rate * X + beta_term - D * P

    # --- dV/dt: volume grows by exactly what's fed in ------------------
    # Framework's stated simplification: no evaporation, constant density.
    dVdt = F

    return [dXdt, dSdt, dPdt, dVdt]


def run_fedbatch(y0, t_span, p=None, tog=None, T=None, pH=None,
                  F0=None, Sfeed=None, t_eval=None, method="RK45",
                  rtol=1e-6, atol=1e-9):
    """
    Integrate the fed-batch ODE system with scipy.integrate.solve_ivp.

    Parameters
    ----------
    y0 : list [X0, S0, P0, V0], initial conditions (g/L, g/L, g/L, L)
    t_span : tuple (t0, tf), start/end time (h)
    p : dict, params.py's `params` dict (defaults to module's own values)
    tog : dict, params.py's `toggles` dict (same default pattern)
    T : float, temperature (K) -- defaults to conditions["T"]
    pH : float -- defaults to conditions["pH"]
    F0 : float, constant feed rate (L/h) -- defaults to
        fedbatch_conditions["F0"]
    Sfeed : float, feed substrate concentration (g/L) -- defaults to
        fedbatch_conditions["Sfeed"]
    t_eval : array-like of times to report the solution at. Defaults to
        300 evenly spaced points across t_span.
    method : str, solve_ivp integration scheme.
    rtol, atol : float, solver tolerances, tightened from scipy's
        defaults for the same reason as batch.py's run_batch -- see that
        function's docstring. beta_term here has the identical P ->
        Pmax singularity.

    Returns
    -------
    scipy.integrate.OdeResult -- use .t (times), .y (states, shape
    (4, len(t)): row 0 = X, row 1 = S, row 2 = P, row 3 = V), .success,
    .message.
    """
    if p is None:
        p = default_params
    if tog is None:
        tog = default_toggles
    if T is None:
        T = default_conditions["T"]
    if pH is None:
        pH = default_conditions["pH"]
    if F0 is None:
        F0 = default_fedbatch_conditions["F0"]
    if Sfeed is None:
        Sfeed = default_fedbatch_conditions["Sfeed"]
    if t_eval is None:
        t_eval = np.linspace(t_span[0], t_span[1], 300)

    sol = solve_ivp(
        fun=fedbatch_odes,
        t_span=t_span,
        y0=y0,
        args=(p, tog, T, pH, F0, Sfeed),
        method=method,
        t_eval=t_eval,
        rtol=rtol,
        atol=atol,
    )
    return sol
