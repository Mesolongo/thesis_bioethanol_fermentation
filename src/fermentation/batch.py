"""
Batch-mode ODE system (dX/dt, dS/dt, dP/dt) and solve_ivp wrapper.

Batch mode: nothing flows in or out, volume is constant (framework
Section 2.1). State vector y = [X, S, P]:
    X : biomass concentration (g/L)
    S : substrate concentration (g/L)
    P : ethanol concentration (g/L)
t is in hours. T and pH are held constant within each run and are
passed as fixed arguments alongside the state vector. Cell death is
enabled by default.
"""

import numpy as np
from scipy.integrate import solve_ivp

from .kinetics import reaction_rates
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

    # Growth, death, sugar consumption and ethanol formation all come from
    # the shared kinetics.reaction_rates(), so batch, fed-batch and
    # continuous use identical rate terms. Sugar consumption there is
    # tied to ethanol formation through Yps (alpha = Yps/Yxs for the growth
    # route, beta*f_P/Yps for the non-growth route), so ethanol formed per
    # gram of sugar consumed cannot exceed Yps = 0.431 g/g. Maintenance and
    # the non-growth route are gated on S > 0, and both production routes
    # are throttled by the Levenspiel factor so P cannot exceed Pmax. See
    # docs/assumptions_and_placeholders.pdf Sections 2.3-2.5.
    r = reaction_rates(X, S, P, T, pH, p, tog)

    dXdt = r["r_X"]
    dSdt = -r["r_S"]
    dPdt = r["r_P"]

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
        values if not given -- lets me override for sensitivity runs
        or later fitting without editing params.py)
    tog : dict, params.py's `toggles` dict (same default pattern)
    T : float, temperature (K) -- defaults to conditions["T"]
    pH : float -- defaults to conditions["pH"]
    t_eval : array-like of times to report the solution at. Defaults to
        300 evenly spaced points across t_span -- dense enough for a
        smooth plot without being wasteful.
    method : str, solve_ivp integration scheme. RK45 (default) is a
        good general-purpose choice for this system.
    rtol, atol : float, solver tolerances, tightened from scipy's own
        defaults (1e-3, 1e-6) to 1e-6/1e-9. Needed because
        levenspiel_factor(P, Pmax, n) with n=0.83 < 1 has a derivative
        that diverges as P -> Pmax (d/dP[(1-P/Pmax)^n] ~ (1-P/Pmax)^(n-1),
        n-1 = -0.17); both dP/dt terms shrink toward zero together near
        Pmax, and this tolerance is needed to resolve that region cleanly
        without spurious non-monotonic artifacts in P (dP/dt is
        analytically a sum of two non-negative terms, so P is
        monotonically non-decreasing by construction). See
        docs/assumptions_and_placeholders.pdf Section 8.5.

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
