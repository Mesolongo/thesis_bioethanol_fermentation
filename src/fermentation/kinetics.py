"""
mu(S, P, T, pH): four-factor specific growth rate.

mu = arrhenius_factor(T) * andrews_factor(S) * levenspiel_factor(P) * gaussian_pH_growth(pH)

Each factor below is a "penalty" ranging 1 (no penalty) down to 0 (growth
blocked), except arrhenius_factor which carries mu_max's own T-dependence
and is dimensioned in h^-1 directly (see note in that function).
"""

import numpy as np

from .params import R


def arrhenius_factor(T, mu_max, Ea, T_ref):
    """
    Arrhenius temperature dependence, normalized to T_ref.

    mu_max(T) = mu_max(T_ref) * exp( -Ea/R * (1/T - 1/T_ref) )

    This is the same physics as A*exp(-Ea/RT), just re-parameterized so
    we don't have to separately fit the pre-exponential constant A --
    mu_max at T_ref is *already* our fitted value (0.5086 h^-1 from
    Zentou 2019), so we scale relative to it instead of solving for A.

    Parameters
    ----------
    T : float, current temperature (K)
    mu_max : float, mu_max measured at T_ref (h^-1)
    Ea : float, activation energy (kJ/mol)
    T_ref : float, reference temperature (K)

    Returns
    -------
    float : mu_max scaled to T (h^-1)
    """
    return mu_max * np.exp(-(Ea / R) * (1.0 / T - 1.0 / T_ref))


def andrews_factor(S, Ks, Ki):
    """
    Andrews substrate-inhibition term (dimensionless, in [0, 1]).

    Parameters
    ----------
    S : float, substrate concentration (g/L)
    Ks : float, substrate saturation constant (g/L)
    Ki : float, substrate inhibition constant (g/L)

    Returns
    -------
    float : dimensionless factor
    """
    return S/ (Ks + S + S**2 / Ki)


def levenspiel_factor(P, Pmax, n):
    """
    Levenspiel-type ethanol inhibition term (dimensionless, in [0, 1]).

    """
    return (1.0 - P / Pmax) ** n

def gaussian_pH_growth(pH, pH_opt, sigma):
    """
    Near-flat Gaussian pH factor for the growth term (dimensionless, in [0, 1]).

    """
    return np.exp(- ((pH - pH_opt) / sigma) ** 2 )


def mu(S, P, T, pH, p):
    """
    Specific growth rate: four-factor multiplicative combination.

    mu = arrhenius_factor(T) * andrews_factor(S) * levenspiel_factor(P) * gaussian_pH_growth(pH)

    arrhenius_factor already returns mu_max scaled to T (h^-1, not a
    dimensionless penalty), so it's the one factor that "carries" the
    units -- the other three are dimensionless multipliers in [0, 1].

    Parameters
    ----------
    S : float, substrate concentration (g/L)
    P : float, ethanol concentration (g/L)
    T : float, temperature (K)
    pH : float
    p : dict, the `params` dict from params.py (passed in explicitly
        rather than imported globally, so this function stays testable
        with different parameter sets later -- e.g. during fitting)
    
    Returns
    -------
    float : specific growth rate (h^-1)
    """
    mu_T = arrhenius_factor(T, p["mu_max"], p["Ea_growth"], p["T_ref"])
    f_S = andrews_factor(S, p["Ks"], p["Ki"])
    f_P = levenspiel_factor(P, p["Pmax"], p["n"])
    f_pH = gaussian_pH_growth(pH, p["pH_opt_growth"], p["sigma_pH_growth"])
    return mu_T * f_S * f_P * f_pH
