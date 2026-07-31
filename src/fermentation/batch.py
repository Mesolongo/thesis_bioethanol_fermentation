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

from .kinetics import mu, arrhenius_factor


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
    # Maintenance term only applies when tog["maintenance_on"] is True.
    maintenance = p["ms"] * X if tog["maintenance_on"] else 0.0
    dSdt = -(1.0 / p["Yxs"]) * growth_rate * X - maintenance

    # --- dP/dt: growth-associated + non-growth-associated ethanol ----
    # Framework Section 2.1: dP/dt = alpha * mu * X + beta * X
    # beta term (still producing ethanol after growth stops) only
    # applies when tog["beta_on"] is True.
    beta_term = p["beta"] * X if tog["beta_on"] else 0.0
    dPdt = p["alpha"] * growth_rate * X + beta_term

    return [dXdt, dSdt, dPdt]
