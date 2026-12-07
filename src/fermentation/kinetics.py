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
    I don't have to separately fit the pre-exponential constant A --
    mu_max at T_ref is *already* my fitted value (0.5086 h^-1 from
    Zentou 2019), so I scale relative to it instead of solving for A.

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

    f(P) = max(0, 1 - P/Pmax) ** n

    Guarded with max(0, ...): if the ODE solver ever overshoots P past
    Pmax mid-integration (it can, since solve_ivp takes trial steps that
    aren't always physically bounded), (1 - P/Pmax) would go negative,
    and raising a negative number to a non-integer power (n=0.83) is
    undefined for real numbers -- Python returns nan, which then breaks
    the solver. Flooring at 0 instead means "growth is fully blocked,"
    which is the physically correct interpretation of P >= Pmax anyway.
    """
    return np.maximum(0.0, 1.0 - P / Pmax) ** n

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


# Stoichiometric (Gay-Lussac) maximum ethanol yield on hexose:
# C6H12O6 -> 2 C2H5OH + 2 CO2, i.e. 2 * 46.07 / 180.16 = 0.511 g/g.
Y_PS_THEORETICAL = 2 * 46.069 / 180.156


def reaction_rates(X, S, P, T, pH, p, tog):
    """
    Volumetric reaction rates shared by the batch, fed-batch and continuous
    models, so the three modes cannot drift apart. Returns rates only --
    each reactor module adds its own feed/dilution terms on top.

    Substrate is tied to ethanol formation by the ethanol yield Yps
    (sugar basis: g ethanol per g of fermentable sugar consumed, as
    reported by Zentou et al. 2019):

      growth route      : forming 1 g of biomass consumes 1/Yxs g sugar and
                          yields alpha g ethanol, with alpha = Yps/Yxs, so
                          this route converts sugar to ethanol at Yps.
      non-growth route  : beta*f_P*X g ethanol/(L.h), which consumes
                          beta*f_P*X / Yps g sugar/(L.h) -- the same yield.
      maintenance       : ms*X g sugar/(L.h), producing no ethanol.

    Ethanol formed per gram of sugar consumed is therefore Yps at most
    (0.431 g/g), and lower whenever maintenance is active -- always below
    the 0.511 g/g stoichiometric limit. (The previous formulation used an
    independent alpha = 2.0, i.e. alpha*Yxs = 0.572 g/g, and let the beta
    route make ethanol without consuming sugar.)

    The maintenance and non-growth terms have no substrate dependence of
    their own, so both are switched off as sugar runs out, through a
    smooth gate S/(S + K_gate) with K_gate = 0.1 g/L (params.py). A hard
    on/off switch at S = 0 made the solver chatter once the non-growth
    route started consuming sugar (fed-batch runs at low feed rate
    stalled for minutes); the smooth gate is ~1 whenever S >> 0.1 g/L, so
    results away from sugar exhaustion are unchanged. Both production
    routes are throttled by the Levenspiel factor, so P cannot exceed Pmax.

    Returns
    -------
    dict with
        mu   : specific growth rate (1/h)
        kd   : specific death rate (1/h)
        r_X  : net biomass formation, (mu - kd) * X       g/(L.h)
        r_S  : total sugar consumption (positive number)  g/(L.h)
        r_P  : total ethanol formation                    g/(L.h)
    """
    growth_rate = mu(S, P, T, pH, p)
    k_d = (arrhenius_factor(T, p["kd0"], p["Ea_death"], p["T_ref"])
           if tog["cell_death_on"] else 0.0)

    S_pos = max(S, 0.0)
    gate = S_pos / (S_pos + p["K_gate"])
    f_P = levenspiel_factor(P, p["Pmax"], p["n"])

    r_P_growth = p["alpha"] * growth_rate * X
    r_P_ng = p["beta"] * f_P * X * gate if tog["beta_on"] else 0.0
    r_maint = p["ms"] * X * gate if tog["maintenance_on"] else 0.0

    r_S = growth_rate * X / p["Yxs"] + r_P_ng / p["Yps"] + r_maint
    r_P = r_P_growth + r_P_ng

    return {
        "mu": growth_rate,
        "kd": k_d,
        "r_X": (growth_rate - k_d) * X,
        "r_S": r_S,
        "r_P": r_P,
    }
