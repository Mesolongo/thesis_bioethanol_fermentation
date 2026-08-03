"""
Continuous-mode ODE system + washout analysis. Comes after batch and
fed-batch modes.

Continuous mode: feed in and broth out at the same constant rate, so volume
never changes (framework Section 2.3). State vector y = [X, S, P] -- no V,
since it's held constant by definition. D = F/V is a single constant you
choose (an operating decision, not a fitted parameter), rather than a
function of state the way D(t) was in fed-batch.

mu() itself is untouched, same as fed-batch: growth kinetics don't know or
care how the tank is operated.

At steady state (d/dt = 0 for all three equations), the system reduces to
mu(S*, P*, ...) = D -- the defining idea of continuous fermentation: D is
chosen, and the reactor's own kinetics determine what S* and P* must be to
match it. This module builds the full time-dependent ODE (not a
steady-state-only solver) so the *approach* to that steady state, and
whether it's reached at all, is visible -- which is exactly what's needed
to see washout happen rather than just knowing it exists.
"""

import numpy as np
from scipy.integrate import solve_ivp

from .kinetics import mu, arrhenius_factor, levenspiel_factor
from .params import (
    params as default_params,
    continuous_toggles as default_toggles,
    conditions as default_conditions,
    continuous_conditions as default_continuous_conditions,
)


def continuous_odes(t, y, p, tog, T, pH, D, Sfeed):
    """
    Right-hand side of the continuous-mode ODE system, for use with
    scipy.integrate.solve_ivp.

    Parameters
    ----------
    t : float, current time (h) -- unused (system is autonomous: D and
        Sfeed are both constants here, unlike fed-batch's F(t))
    y : array-like [X, S, P]
    p : dict, params.py's `params` dict
    tog : dict, toggles -- defaults to `continuous_toggles`, which has
        cell_death_on=True unlike batch/fed-batch's default of False (see
        params.py and docs/assumptions_and_placeholders.pdf for why)
    T : float, temperature (K), held constant this run
    pH : float, held constant this run
    D : float, dilution rate F/V (h^-1) -- must stay below the washout
        point for a positive steady state to exist
    Sfeed : float, substrate concentration in the feed stream (g/L)

    Returns
    -------
    list [dXdt, dSdt, dPdt]
    """
    X, S, P = y

    growth_rate = mu(S, P, T, pH, p)

    if tog["cell_death_on"]:
        k_d = arrhenius_factor(T, p["kd0"], p["Ea_death"], p["T_ref"])
    else:
        k_d = 0.0

    # --- dX/dt: growth minus cell death minus washout ------------------
    dXdt = growth_rate * X - k_d * X - D * X

    # --- dS/dt: feed in/out (net) minus consumption for growth, minus
    # maintenance. Framework Section 2.3: dS/dt = D*(Sfeed - S) -
    # (1/Yxs)*mu*X - ms*X
    # maintenance gated by S > 0.0, same reasoning as batch.py/fedbatch.py.
    maintenance = p["ms"] * X if (tog["maintenance_on"] and S > 0.0) else 0.0
    dSdt = D * (Sfeed - S) - (1.0 / p["Yxs"]) * growth_rate * X - maintenance

    # --- dP/dt: growth-associated + non-growth-associated, minus outflow
    # No ethanol arrives with the feed, same reasoning as fed-batch.
    # beta_term gated by S > 0.0, same reasoning as batch.py/fedbatch.py,
    # AND by the Levenspiel P-inhibition factor so it tapers to zero as
    # P -> Pmax, same fix and reasoning as batch.py (closes
    # docs/assumptions_and_placeholders.pdf Section 8.5(b)).
    f_P = levenspiel_factor(P, p["Pmax"], p["n"])
    beta_term = p["beta"] * X * f_P if (tog["beta_on"] and S > 0.0) else 0.0
    dPdt = p["alpha"] * growth_rate * X + beta_term - D * P

    return [dXdt, dSdt, dPdt]


def run_continuous(y0, t_span, p=None, tog=None, T=None, pH=None,
                    D=None, Sfeed=None, t_eval=None, method="RK45",
                    rtol=1e-6, atol=1e-9):
    """
    Integrate the continuous-mode ODE system with scipy.integrate.solve_ivp.

    Parameters
    ----------
    y0 : list [X0, S0, P0], initial conditions (g/L each)
    t_span : tuple (t0, tf), start/end time (h). Continuous mode needs a
        longer horizon than batch/fed-batch to actually reach steady
        state -- a few hundred hours, not tens.
    p : dict, params.py's `params` dict (defaults to module's own values)
    tog : dict, toggles -- defaults to `continuous_toggles`
        (cell_death_on=True by default, unlike batch/fed-batch)
    T : float, temperature (K) -- defaults to conditions["T"]
    pH : float -- defaults to conditions["pH"]
    D : float, dilution rate (h^-1) -- defaults to
        continuous_conditions["D"]
    Sfeed : float, feed substrate concentration (g/L) -- defaults to
        continuous_conditions["Sfeed"]
    t_eval : array-like of times to report the solution at. Defaults to
        300 evenly spaced points across t_span.
    method : str, solve_ivp integration scheme.
    rtol, atol : float, solver tolerances, tightened from scipy's
        defaults for the same reason as batch.py's run_batch -- see that
        function's docstring. Less likely to bite here (continuous
        mode's -D*P outflow term generally keeps steady-state P below
        Pmax except at very low D), but applied for consistency since
        the same singular term is present.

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
    if D is None:
        D = default_continuous_conditions["D"]
    if Sfeed is None:
        Sfeed = default_continuous_conditions["Sfeed"]
    if t_eval is None:
        t_eval = np.linspace(t_span[0], t_span[1], 300)

    sol = solve_ivp(
        fun=continuous_odes,
        t_span=t_span,
        y0=y0,
        args=(p, tog, T, pH, D, Sfeed),
        method=method,
        t_eval=t_eval,
        rtol=rtol,
        atol=atol,
    )
    return sol


def washout_scan(D_values, y0, t_span=(0, 500), p=None, tog=None, T=None,
                  pH=None, Sfeed=None, method="RK45"):
    """
    Sweep dilution rate D and report the final (near-steady-state) X, S, P
    reached at each value, to locate the washout point empirically.

    Since this module solves the full dynamic ODE rather than a
    steady-state root-finder, "steady state" here means "integrated for
    long enough that the state has stopped changing" -- t_span defaults to
    500h, well beyond batch/fed-batch time horizons, specifically so this
    holds. Only the final state is kept (t_eval is not densely sampled)
    since intermediate points aren't needed for a washout curve.

    Parameters
    ----------
    D_values : array-like of dilution rates (h^-1) to test
    y0 : list [X0, S0, P0], initial conditions -- same for every D tested
    t_span : tuple (t0, tf) -- long enough to reach steady state
    p, tog, T, pH, Sfeed : same as run_continuous (tog defaults to
        continuous_toggles, i.e. cell_death_on=True)
    method : str, solve_ivp integration scheme

    Returns
    -------
    dict with keys "D", "X_final", "S_final", "P_final" (each a numpy
    array, same length as D_values) and "success" (bool array -- flags
    any D where the solver itself failed, as distinct from washout, which
    is a legitimate X_final ~ 0 result, not a solver failure)
    """
    D_values = np.asarray(D_values, dtype=float)
    X_final = np.empty_like(D_values)
    S_final = np.empty_like(D_values)
    P_final = np.empty_like(D_values)
    success = np.empty_like(D_values, dtype=bool)

    for i, D in enumerate(D_values):
        sol = run_continuous(y0, t_span, p=p, tog=tog, T=T, pH=pH, D=D,
                              Sfeed=Sfeed, t_eval=np.array([t_span[1]]),
                              method=method)
        success[i] = sol.success
        if sol.success:
            X_final[i] = sol.y[0, -1]
            S_final[i] = sol.y[1, -1]
            P_final[i] = sol.y[2, -1]
        else:
            X_final[i] = np.nan
            S_final[i] = np.nan
            P_final[i] = np.nan

    return {
        "D": D_values,
        "X_final": X_final,
        "S_final": S_final,
        "P_final": P_final,
        "success": success,
    }
