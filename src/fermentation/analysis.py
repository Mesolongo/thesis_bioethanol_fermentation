"""
Performance metrics, yield checks and surrogate-validation helpers used by
the CCD notebooks (04-06) and the revision analyses (07).

Everything here is built on the same three simulators (run_batch,
run_fedbatch, run_continuous); nothing in this module changes the model.

Common metrics and their bases
------------------------------
All three modes are reported on the same explicit bases, so they can be
compared directly:

  titre            g/L      ethanol concentration in the broth at harvest
                            (batch / fed-batch: at t_end; continuous: outlet
                            at steady state)
  ethanol_mass     g        ethanol in the vessel at harvest (P * V). For
                            continuous mode: ethanol leaving in the outlet
                            over a window of t_end hours per litre of
                            working volume (D * P* * V * t_end).
  sugar_supplied   g        sugar charged + fed (batch: S0*V0; fed-batch:
                            S0*V0 + F0*Sfeed*t_end; continuous: D*Sfeed*V*t_end)
  sugar_consumed   g        sugar_supplied minus sugar left in the vessel
                            (or leaving unconverted in the outlet)
  yield_consumed   g/g      ethanol_mass / sugar_consumed  -- the yield check;
                            must stay <= Yps = 0.431 < 0.511
  yield_supplied   g/g      ethanol_mass / sugar_supplied
  residual_sugar   g/L      S at harvest (continuous: S*)
  sugar_conversion  -       sugar_consumed / sugar_supplied
  productivity     g/(L.h)  ethanol_mass / (V_harvest * t_end); continuous:
                            D * P*. Volume basis is the final (harvest)
                            working volume and the time basis is the
                            fermentation time only (no turnaround time).
"""

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import root

from .kinetics import Y_PS_THEORETICAL, mu as mu_func, arrhenius_factor
from .params import params as default_params, toggles as default_toggles
from .params import continuous_toggles as default_cont_toggles
from .batch import run_batch, batch_odes
from .fedbatch import run_fedbatch, fedbatch_odes
from .continuous import run_continuous, continuous_odes


T_END = 48.0  # h, harvest time for batch and fed-batch (Section 3.7.4)


# ---------------------------------------------------------------------------
# Batch
# ---------------------------------------------------------------------------

def batch_metrics(T, pH, S0, X0, t_end=T_END, target=None, p=None, tog=None):
    """
    Simulate one batch run (V = 1 L) and return the common metrics.

    T in K. If `target` (g/L) is given, also returns the time at which P
    first reaches it (time_to_target, NaN if not reached by t_end) and the
    residual sugar at that moment.
    """
    p = default_params if p is None else p
    tog = default_toggles if tog is None else tog
    events = None
    if target is not None:
        def hit(t, y, *args):
            return y[2] - target
        hit.terminal = False
        hit.direction = 1
        events = hit

    sol = solve_ivp(batch_odes, (0.0, t_end), [X0, S0, 0.0],
                    args=(p, tog, T, pH), method="RK45",
                    rtol=1e-6, atol=1e-9, t_eval=[t_end],
                    events=events, dense_output=target is not None)
    X, S, P = sol.y[:, -1]
    consumed = S0 - S
    out = {
        "success": bool(sol.success),
        "titre": P, "X_final": X, "residual_sugar": S,
        "ethanol_mass": P * 1.0,
        "sugar_supplied": S0 * 1.0,
        "sugar_consumed": consumed,
        "yield_consumed": P / consumed if consumed > 1e-9 else np.nan,
        "yield_supplied": P / S0,
        "sugar_conversion": consumed / S0,
        "productivity": P / t_end,
    }
    if target is not None:
        te = sol.t_events[0]
        if te.size:
            t_hit = float(te[0])
            out["time_to_target"] = t_hit
            out["sugar_at_target"] = float(sol.sol(t_hit)[1])
            out["productivity_at_target"] = target / t_hit
        else:
            out["time_to_target"] = np.nan
            out["sugar_at_target"] = np.nan
            out["productivity_at_target"] = np.nan
    return out


# ---------------------------------------------------------------------------
# Fed-batch
# ---------------------------------------------------------------------------

def fedbatch_metrics(T, pH, F0, Sfeed, X0=1.0, S0=150.0, V0=1.0,
                     t_end=T_END, p=None, tog=None):
    """Simulate one constant-feed fed-batch run and return the common
    metrics, including ethanol mass at harvest (P*V). T in K."""
    sol = run_fedbatch([X0, S0, 0.0, V0], (0.0, t_end), p=p, tog=tog,
                       T=T, pH=pH, F0=F0, Sfeed=Sfeed,
                       t_eval=np.array([t_end]))
    X, S, P, V = sol.y[:, -1]
    supplied = S0 * V0 + F0 * Sfeed * t_end
    consumed = supplied - S * V
    mass = P * V
    return {
        "success": bool(sol.success),
        "titre": P, "X_final": X, "residual_sugar": S, "V_final": V,
        "ethanol_mass": mass,
        "residual_sugar_mass": S * V,
        "sugar_supplied": supplied,
        "sugar_consumed": consumed,
        "yield_consumed": mass / consumed if consumed > 1e-9 else np.nan,
        "yield_supplied": mass / supplied,
        "sugar_conversion": consumed / supplied,
        "productivity": mass / (V * t_end),
    }


# ---------------------------------------------------------------------------
# Continuous: steady state, washout boundary
# ---------------------------------------------------------------------------

WASHOUT_X = 1e-2   # g/L: steady-state biomass below this is reported as washout


def _cont_rhs(y, p, tog, T, pH, D, Sfeed):
    return np.array(continuous_odes(0.0, y, p, tog, T, pH, D, Sfeed))


def continuous_steady_state(T, pH, D, Sfeed, y0=(1.0, 150.0, 0.0), p=None,
                            tog=None, t_first=1200.0, t_max=6000.0,
                            conv_tol=1e-2):
    """
    Steady state reached from the standard start-up (X0 = 1, S0 = 150,
    P0 = 0), as in Section 3.7.4: integrate to 1200 h, extend to 6000 h if
    X or P still change by >= 1% over the last tenth, then polish the
    final state with a Newton root solve of the right-hand side (so P* is
    exact to solver tolerance, not a slowly-converging transient).

    Returns a dict with X, S, P, Qp, washed_out, converged, and
    max_eig (largest real part of the Jacobian eigenvalues at the
    reported state; negative = locally stable).
    """
    p = default_params if p is None else p
    tog = default_cont_toggles if tog is None else tog

    def integrate(t1):
        return run_continuous(list(y0), (0.0, t1), p=p, tog=tog, T=T, pH=pH,
                              D=D, Sfeed=Sfeed, t_eval=np.linspace(0, t1, 201))

    sol = integrate(t_first)
    if not sol.success:
        return {"X": np.nan, "S": np.nan, "P": np.nan, "Qp": np.nan,
                "washed_out": False, "converged": False, "success": False,
                "max_eig": np.nan}

    def rel_change(s):
        i90 = int(0.9 * (len(s.t) - 1))
        Xf, Pf = s.y[0, -1], s.y[2, -1]
        return max(abs(Xf - s.y[0, i90]) / max(Xf, 1e-6),
                   abs(Pf - s.y[2, i90]) / max(Pf, 1e-6))

    if rel_change(sol) >= conv_tol or sol.y[0, -1] < WASHOUT_X:
        sol = integrate(t_max)

    yf = sol.y[:, -1].copy()
    washed_out = yf[0] < WASHOUT_X
    if washed_out:
        y_ss = np.array([0.0, Sfeed, 0.0])
    else:
        r = root(_cont_rhs, yf, args=(p, tog, T, pH, D, Sfeed), method="hybr",
                 options={"xtol": 1e-12})
        y_ss = r.x if (r.success and r.x[0] > 0 and r.x[1] > 0
                       and np.allclose(r.x, yf, rtol=5e-2, atol=1e-2)) else yf

    J = _jacobian(lambda y: _cont_rhs(y, p, tog, T, pH, D, Sfeed), y_ss)
    max_eig = float(np.max(np.linalg.eigvals(J).real))
    converged = washed_out or rel_change(sol) < conv_tol

    X, S, P = y_ss
    return {"X": X, "S": S, "P": P, "Qp": D * P, "washed_out": bool(washed_out),
            "converged": bool(converged), "success": True, "max_eig": max_eig}


def _jacobian(f, y, h=1e-6):
    y = np.asarray(y, dtype=float)
    f0 = f(y)
    J = np.empty((len(f0), len(y)))
    for j in range(len(y)):
        dy = np.zeros_like(y)
        dy[j] = h * max(1.0, abs(y[j]))
        J[:, j] = (f(y + dy) - f(y - dy)) / (2 * dy[j])
    return J


def continuous_metrics(T, pH, D, Sfeed, V=1.0, window=T_END, p=None, tog=None):
    """Steady-state continuous metrics on the common bases (see module
    docstring). Ethanol mass and sugar are per `window` hours of operation
    of a vessel of working volume V."""
    ss = continuous_steady_state(T, pH, D, Sfeed, p=p, tog=tog)
    S_out = ss["S"]
    supplied = D * Sfeed * V * window
    consumed = D * (Sfeed - S_out) * V * window
    mass = D * ss["P"] * V * window
    return {
        **ss,
        "titre": ss["P"], "residual_sugar": S_out,
        "ethanol_mass": mass,
        "sugar_supplied": supplied,
        "sugar_consumed": consumed,
        "yield_consumed": mass / consumed if consumed > 1e-9 else np.nan,
        "yield_supplied": mass / supplied,
        "sugar_conversion": consumed / supplied,
        "productivity": ss["Qp"],
    }


def washout_dilution_rate(T, pH, Sfeed, D_lo=0.005, D_hi=0.5, tol=1e-4,
                          p=None, tog=None):
    """
    Smallest dilution rate at which the culture washes out from the
    standard start-up, found by bisection on continuous_steady_state.
    Also returns D_unstable = mu(Sfeed, P=0) - kd: above it the washed-out
    state is itself stable, so a disturbance can wash the culture out even
    if a productive steady state also exists (Andrews kinetics allow both).
    """
    p = default_params if p is None else p
    tog = default_cont_toggles if tog is None else tog

    def washes(D):
        return continuous_steady_state(T, pH, D, Sfeed, p=p, tog=tog)["washed_out"]

    if washes(D_lo):
        D_wash = D_lo
    elif not washes(D_hi):
        D_wash = np.inf
    else:
        lo, hi = D_lo, D_hi
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            lo, hi = (lo, mid) if washes(mid) else (mid, hi)
        D_wash = hi

    kd = arrhenius_factor(T, p["kd0"], p["Ea_death"], p["T_ref"]) if tog["cell_death_on"] else 0.0
    D_unstable = mu_func(Sfeed, 0.0, T, pH, p) - kd
    return {"D_washout": D_wash, "D_unstable": D_unstable}


# ---------------------------------------------------------------------------
# Yield check
# ---------------------------------------------------------------------------

def yield_check_table(rows):
    """
    Given a list of (label, metrics-dict) pairs, return a DataFrame with
    the sugar balance and yield check for each, flagging any that exceed
    the model's Yps or the 0.511 g/g stoichiometric maximum.
    """
    recs = []
    for label, m in rows:
        recs.append({
            "case": label,
            "ethanol_g": m["ethanol_mass"],
            "sugar_supplied_g": m["sugar_supplied"],
            "sugar_consumed_g": m["sugar_consumed"],
            "Y_P/S_consumed": m["yield_consumed"],
            "Y_P/S_supplied": m["yield_supplied"],
            "below_0.511": bool(m["yield_consumed"] <= Y_PS_THEORETICAL + 1e-9),
        })
    return pd.DataFrame(recs)


# ---------------------------------------------------------------------------
# Surrogate validation
# ---------------------------------------------------------------------------

def coded(df, factor_ranges):
    """Add <factor>_coded columns to a real-unit DataFrame."""
    out = df.copy()
    for f, (lo, hi) in factor_ranges.items():
        out[f"{f}_coded"] = (out[f] - (lo + hi) / 2.0) / ((hi - lo) / 2.0)
    return out


def lhs_points(factor_ranges, n, seed):
    """Latin hypercube sample of n points inside the factor box (real units)."""
    from scipy.stats import qmc
    names = list(factor_ranges)
    lo = np.array([factor_ranges[f][0] for f in names])
    hi = np.array([factor_ranges[f][1] for f in names])
    u = qmc.LatinHypercube(d=len(names), seed=seed).random(n)
    return pd.DataFrame(qmc.scale(u, lo, hi), columns=names)


def error_summary(y_true, y_pred):
    """Out-of-sample error statistics of a surrogate against the simulator."""
    y_true = np.asarray(y_true, float)
    y_pred = np.asarray(y_pred, float)
    e = y_pred - y_true
    ss_res = np.sum(e ** 2)
    ss_tot = np.sum((y_true - y_true.mean()) ** 2)
    return {
        "n": len(e),
        "RMSE": float(np.sqrt(np.mean(e ** 2))),
        "MAE": float(np.mean(np.abs(e))),
        "max_abs_error": float(np.max(np.abs(e))),
        "mean_error (bias)": float(np.mean(e)),
        "R2_pred": float(1 - ss_res / ss_tot) if ss_tot > 0 else np.nan,
    }


def loo_distinct(df, formula, response, key_cols):
    """
    Leave-one-distinct-setting-out cross-validation for a CCD fit: all
    replicate runs at a setting are dropped together (the four identical
    centre runs count as one setting), the quadratic is refitted, and the
    held-out setting is predicted. Returns per-setting predictions.
    """
    from statsmodels.formula.api import ols
    groups = df.groupby(key_cols, sort=False).ngroup()
    preds = []
    for g in np.unique(groups):
        test = df[groups == g]
        train = df[groups != g]
        m = ols(formula, data=train).fit()
        preds.append({**{k: test[k].iloc[0] for k in key_cols},
                      "actual": test[response].iloc[0],
                      "predicted": float(m.predict(test.iloc[[0]]).iloc[0])})
    return pd.DataFrame(preds)
