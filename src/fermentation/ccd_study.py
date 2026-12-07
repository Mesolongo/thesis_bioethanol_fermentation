"""
One CCD/RSM study per fermentation mode, run identically for all three
modes (notebooks 04-06) and for both temperature ranges (the 30-42 C main
design and the 25-45 C sensitivity design).

Steps
-----
1. run_design      face-centred CCD (28 runs, 25 distinct settings) through
                   the simulator, recording the response and the common
                   metrics of analysis.py for every run
2. fit_quadratic   15-term second-order OLS surrogate in coded units
3. rsm_candidate   bounded maximisation of the surrogate, then the
                   simulator at that point
4. direct_search   bounded maximisation of the simulator itself
5. validate        out-of-sample error of the surrogate at new simulator
                   settings (random Latin hypercube + targeted points), and
                   leave-one-distinct-setting-out cross-validation

Temperature range
-----------------
The main design uses 30-42 C: the range over which the temperature
parameters of the model (Ea_growth, Ea_death; Phisalaphong et al. 2006)
were measured, and at every point of which S. cerevisiae was fermented in
that study. Outside it the Arrhenius terms are extrapolated; the earlier
25-45 C design is kept as a sensitivity analysis (RANGE_25_45).
"""

import numpy as np
import pandas as pd
from statsmodels.formula.api import ols

from .rsm import build_ccd, evaluate_design, find_optimum, direct_optimum
from .analysis import (batch_metrics, fedbatch_metrics, continuous_metrics,
                       lhs_points, coded, error_summary, loo_distinct)

K = 273.15

T_MAIN = (30 + K, 42 + K)          # validated range of the T-dependent parameters
T_SENS = (25 + K, 45 + K)          # earlier design, kept as sensitivity analysis

BATCH_TARGET = 70.0                # g/L, ~95% of Pmax (Section 4.3)

MODES = {
    "batch": {
        "factors": {"pH": (4.0, 7.0), "S0": (100.0, 200.0), "X0": (0.5, 2.5)},
        "response": "titre", "label": "ethanol at 48 h (g/L)",
    },
    "fedbatch": {
        "factors": {"pH": (4.0, 7.0), "F0": (0.01, 0.05), "Sfeed": (200.0, 600.0)},
        "response": "titre", "label": "ethanol at 48 h (g/L)",
    },
    "continuous": {
        "factors": {"pH": (4.0, 7.0), "D": (0.01, 0.05), "Sfeed": (200.0, 600.0)},
        "response": "Qp", "label": "productivity D*P* (g/(L.h))",
    },
}


def factor_ranges(mode, T_range=T_MAIN):
    return {"T": T_range, **MODES[mode]["factors"]}


def evaluate(mode, x):
    """Common metrics at one real-unit point x = dict(T, pH, f3, f4)."""
    if mode == "batch":
        return batch_metrics(x["T"], x["pH"], x["S0"], x["X0"], target=BATCH_TARGET)
    if mode == "fedbatch":
        return fedbatch_metrics(x["T"], x["pH"], x["F0"], x["Sfeed"])
    return continuous_metrics(x["T"], x["pH"], x["D"], x["Sfeed"])


def response_value(mode, m):
    if mode == "continuous" and (m["washed_out"] or not m["success"]):
        return 0.0
    return m[MODES[mode]["response"]]


def formula(mode, response="y"):
    f = list(factor_ranges(mode))
    c = [f"{n}_coded" for n in f]
    terms = c + [f"I({n}**2)" for n in c]
    terms += [f"{c[i]}:{c[j]}" for i in range(4) for j in range(i + 1, 4)]
    return f"{response} ~ " + " + ".join(terms)


# ---------------------------------------------------------------------------

def run_design(mode, T_range=T_MAIN):
    fr = factor_ranges(mode, T_range)
    design = build_ccd(fr, alpha=1.0, n_center=4)

    def ev(row):
        m = evaluate(mode, row)
        return {**{k: v for k, v in m.items()}, "y": response_value(mode, m)}

    res = evaluate_design(design, ev)
    res["T_C"] = res["T"] - K
    return res


def fit_quadratic(mode, results):
    return ols(formula(mode), data=results).fit()


def coefficient_table(model):
    t = pd.DataFrame({"coef": model.params, "abs_coef": model.params.abs()})
    t = t.drop(index="Intercept").sort_values("abs_coef", ascending=False)
    t.index = [i.replace("_coded", "").replace("I(", "").replace(" ** 2)", "^2")
               .replace("**2)", "^2") for i in t.index]
    return t[["coef"]]


def decode(fr, xc):
    out = {}
    for (name, (lo, hi)), v in zip(fr.items(), xc):
        out[name] = (lo + hi) / 2.0 + v * (hi - lo) / 2.0
    return out


def rsm_candidate(mode, model, T_range=T_MAIN):
    fr = factor_ranges(mode, T_range)
    opt = find_optimum(model, list(fr))
    x = decode(fr, opt["x_opt"])
    m = evaluate(mode, x)
    return {"x": x, "predicted": float(opt["y_opt"]), "simulated": response_value(mode, m),
            "metrics": m, "eigenvalues": opt["eigenvalues"], "at_bound": opt["at_bound"]}


def direct_search(mode, T_range=T_MAIN, objective=None, n_restarts=10, seed=1):
    """Bounded multi-start L-BFGS-B on the simulator itself. `objective`
    selects which metric to maximise (default: the mode's CCD response)."""
    fr = factor_ranges(mode, T_range)
    names = list(fr)
    key = objective or MODES[mode]["response"]

    def f(xv):
        m = evaluate(mode, dict(zip(names, xv)))
        if mode == "continuous" and (m["washed_out"] or not m["success"]):
            return -1e3
        return m[key]

    kw = {"eps": 2e-3, "maxiter": 90} if mode == "continuous" else {"eps": 1e-4}
    r = direct_optimum(f, fr, n_restarts=n_restarts, seed=seed, minimize_kwargs=kw)
    x = dict(zip(names, r["x_opt"]))
    return {"x": x, "value": float(r["y_opt"]), "metrics": evaluate(mode, x),
            "at_bound": r["at_bound"],
            "restarts": [(float(y), dict(zip(names, xx))) for y, xx in r["all_results"]]}


# ---------------------------------------------------------------------------
# Out-of-sample validation
# ---------------------------------------------------------------------------

def simulate_points(mode, pts):
    """Simulator response at each row of a real-unit DataFrame."""
    out = pts.copy()
    out["actual"] = [response_value(mode, evaluate(mode, r)) for _, r in pts.iterrows()]
    return out


def predict(mode, model, pts, T_range=T_MAIN):
    return model.predict(coded(pts, factor_ranges(mode, T_range))).values


def targeted_points(mode, cand, T_range=T_MAIN, n=30, seed=11):
    """
    Test points concentrated where the surrogate matters most:
      batch      : near the plateau (S0 175-200 g/L, all other factors free)
      fedbatch   : a +-15% (coded) box around the RSM candidate
      continuous : the high-D, high-T, high-pH, concentrated-feed corner,
                   i.e. towards the washout boundary inside the design box
    """
    fr = factor_ranges(mode, T_range)
    if mode == "batch":
        sub = dict(fr, S0=(175.0, 200.0))
    elif mode == "fedbatch":
        sub = {}
        for name, (lo, hi) in fr.items():
            half = 0.15 * (hi - lo)
            c = cand["x"][name]
            sub[name] = (max(lo, c - half), min(hi, c + half))
    else:
        sub = {"T": (T_range[1] - 4.0, T_range[1]), "pH": (6.0, 7.0),
               "D": (0.04, 0.05), "Sfeed": (450.0, 600.0)}
    return lhs_points(sub, n, seed)


def validate(mode, model, cand, T_range=T_MAIN, n_random=60, seed=7):
    fr = factor_ranges(mode, T_range)
    rand = simulate_points(mode, lhs_points(fr, n_random, seed))
    rand["predicted"] = predict(mode, model, rand, T_range)
    rand["set"] = "random (LHS)"
    targ = simulate_points(mode, targeted_points(mode, cand, T_range))
    targ["predicted"] = predict(mode, model, targ, T_range)
    targ["set"] = {"batch": "near plateau", "fedbatch": "near fed-batch optimum",
                   "continuous": "towards washout corner"}[mode]
    pts = pd.concat([rand, targ], ignore_index=True)

    summary = pd.DataFrame({name: error_summary(g["actual"], g["predicted"])
                            for name, g in pts.groupby("set", sort=False)}).T
    return pts, summary


def in_sample_vs_cv(mode, results, model):
    """In-sample RMSE vs leave-one-distinct-setting-out RMSE (centre
    replicates are identical, so they are held out together)."""
    keys = list(factor_ranges(mode))
    loo = loo_distinct(results, formula(mode), "y", keys)
    distinct = results.drop_duplicates(subset=keys)
    return {
        "runs": len(results),
        "distinct settings": len(distinct),
        "R2 (in-sample)": model.rsquared,
        "adj. R2": model.rsquared_adj,
        "RMSE in-sample": float(np.sqrt(np.mean(model.resid ** 2))),
        "RMSE leave-one-setting-out": error_summary(loo["actual"], loo["predicted"])["RMSE"],
        "R2_pred leave-one-setting-out": error_summary(loo["actual"], loo["predicted"])["R2_pred"],
    }


def main_effects(mode, T_range=T_MAIN, n=13, centre=None):
    """Simulator response along each factor with the others held at the
    design centre (or at `centre`, a real-unit dict) -- response plots of
    the simulator itself, not of the surrogate."""
    fr = factor_ranges(mode, T_range)
    base = centre or {k: (lo + hi) / 2 for k, (lo, hi) in fr.items()}
    rows = []
    for name, (lo, hi) in fr.items():
        for v in np.linspace(lo, hi, n):
            x = dict(base, **{name: v})
            rows.append({"factor": name, "value": v - K if name == "T" else v,
                         "coded": (v - (lo + hi) / 2) / ((hi - lo) / 2),
                         "response": response_value(mode, evaluate(mode, x))})
    return pd.DataFrame(rows)
