"""
Shared RSM / Central Composite Design (CCD) machinery, used by all three
per-mode CCD notebooks (04_batch_ccd.ipynb, 05_fedbatch_ccd.ipynb,
06_continuous_ccd.ipynb). See docs/assumptions_and_placeholders.pdf
Sections 8-9 for how each mode's factor set and ranges were chosen.

A CCD design has three point types, all defined first in *coded* units
(-1 to +1, the same scale regardless of what the factor actually is or
what units it's measured in) and then decoded back to each factor's real
range:

  - factorial points: every combination of each factor at its -1/+1
    (low/high) coded extreme. 2^k points for k factors -- this is what
    estimates the main effects and two-factor interactions.
  - axial (star) points: one factor at +-alpha with every other factor
    at its center (0), for every factor. 2k points -- these are what
    let the regression estimate curvature (quadratic terms) in each
    factor individually, which the factorial points alone can't do.
  - center points: all factors at 0 (their range midpoint), repeated
    n_center times -- these estimate pure error (how much the response
    varies for a genuinely identical run) and give the model something
    to check lack-of-fit against.

alpha is the one number in this whole scheme that has more than one
"correct" answer depending on what property you want:
  - alpha = 1 ("face-centered"): axial points sit exactly on the faces
    of the same box the factorial points define -- nothing in the
    design ever goes outside the ranges you specified.
  - alpha = (2^k)**0.25 ("rotatable"): for k=4 factors this is exactly
    2.0 -- axial points sit twice as far from the center as the
    factorial corners, which gives the design uniform prediction
    variance in every direction from the center, a nice statistical
    property when you're choosing a design to minimize how many
    expensive physical runs you need.

This project uses alpha=1 (face-centered) for all three modes, not just
continuous. The reason isn't really about rotatability -- these are
cheap ODE-solver runs, not lab experiments, so the efficiency argument
for a rotatable design matters less here. It's about physical validity:
continuous mode's D range was sized against an empirically-checked
washout point (assumptions doc Section 9.2) that assumes design points
stay inside the stated T/pH/D box. A rotatable design's alpha=2 axial
points would double each factor's distance from center -- e.g. pushing
D to 2x its coded range, straight through the washout boundary the
range was built to respect. Keeping all three modes on the same
alpha=1 convention also means one CCD construction routine works
identically everywhere, and the batch/fed-batch ranges (already chosen
as literal, not-to-be-exceeded bounds -- e.g. S0 100-200 g/L) are
respected the same way.
"""

import itertools

import numpy as np
import pandas as pd


def build_ccd(factor_ranges, alpha=1.0, n_center=4):
    """
    Build a Central Composite Design in real engineering units.

    Parameters
    ----------
    factor_ranges : dict, {factor_name: (low, high)} -- defines the
        coded -1/+1 box for each factor, in that factor's real units
        (e.g. {"T": (298.15, 318.15), "pH": (4.0, 7.0), ...}). Dict
        order sets column order in the output.
    alpha : float, axial (star) point distance in coded units.
        Defaults to 1.0 (face-centered -- see module docstring for why
        this project uses that instead of a rotatable alpha).
    n_center : int, number of center-point replicates. Center points
        are the only repeated runs in a CCD, so this is what lets you
        estimate pure error / test lack-of-fit later.

    Returns
    -------
    pandas.DataFrame, one row per design point, columns:
        run : 1-indexed run number
        point_type : "factorial", "axial", or "center"
        <factor> : real-unit value for each factor in factor_ranges
        <factor>_coded : the -1..+1 (or +-alpha) coded value that
            produced each real-unit column, kept alongside for
            transparency when debugging the decode step
    """
    factor_names = list(factor_ranges.keys())
    k = len(factor_names)

    coded_rows = []
    point_types = []

    # --- factorial points: 2^k corners ---------------------------------
    for combo in itertools.product([-1.0, 1.0], repeat=k):
        coded_rows.append(combo)
        point_types.append("factorial")

    # --- axial (star) points: 2k points, one factor at +-alpha at a time
    for i in range(k):
        for sign in (-1.0, 1.0):
            row = [0.0] * k
            row[i] = sign * alpha
            coded_rows.append(row)
            point_types.append("axial")

    # --- center points: all factors at 0, repeated n_center times ------
    for _ in range(n_center):
        coded_rows.append([0.0] * k)
        point_types.append("center")

    coded = np.array(coded_rows)

    # --- decode: coded -1..+1 -> real units, per factor -----------------
    # real = center + coded * half_range, where center=(low+high)/2 and
    # half_range=(high-low)/2 -- so coded=-1 -> low, coded=0 -> midpoint,
    # coded=+1 -> high, exactly matching how the coded box was defined.
    data = {"point_type": point_types}
    for j, name in enumerate(factor_names):
        low, high = factor_ranges[name]
        center = (low + high) / 2.0
        half_range = (high - low) / 2.0
        data[name] = center + coded[:, j] * half_range
        data[f"{name}_coded"] = coded[:, j]

    df = pd.DataFrame(data)
    df.insert(0, "run", np.arange(1, len(df) + 1))
    return df


def evaluate_design(df, eval_fn, response_names=None):
    """
    Run every design point in a CCD through a model and collect the
    response(s), one row of `df` at a time.

    This is deliberately mode-agnostic: it doesn't know what run_batch,
    run_fedbatch, or run_continuous look like, or what "the response"
    means for a given mode (final-time titer vs steady-state
    productivity). All of that mode-specific logic lives in `eval_fn`,
    which each notebook defines for itself -- this function only
    handles the shared "loop over design points, call eval_fn, collect
    results into new columns" part, so that loop only has to be
    written (and debugged) once.

    Parameters
    ----------
    df : pandas.DataFrame, a design matrix from build_ccd() (or any
        DataFrame with one row per experimental run).
    eval_fn : callable, eval_fn(row) -> dict. `row` is one row of df
        (a pandas.Series, so row["T"], row["pH"], etc. pull out that
        run's factor values). The dict it returns maps response name
        -> value for that one run, e.g. {"P_final": 82.1, "X_final":
        21.3, "success": True}. Called once per row, in row order.
    response_names : list of str, optional. If given, only these keys
        from eval_fn's returned dict become columns, in this order.
        If omitted (the usual case), every key returned by the first
        call to eval_fn is used, in the order that dict defines them.

    Returns
    -------
    pandas.DataFrame -- a copy of df with one new column per response,
    same row order as the input.
    """
    results = [eval_fn(row) for _, row in df.iterrows()]

    if response_names is None:
        response_names = list(results[0].keys())

    out = df.copy()
    for name in response_names:
        out[name] = [r[name] for r in results]
    return out


def find_optimum(model, factor_names, n_restarts=60, seed=0):
    """
    Canonical analysis + box-constrained optimization of a fitted
    second-order RSM model -- the standard last step of a CCD/RSM study
    (fit the surface, then actually find its best point), used by all
    three CCD notebooks once their regression is fit.

    Every model of the standard form this project uses (linear + squared
    + pairwise-interaction terms on <factor>_coded columns) can be written
    as a single quadratic form:

        y = b0 + b^T x + x^T B x

    where b is the vector of linear coefficients and B is symmetric,
    built from the squared terms (diagonal) and interaction terms
    (off-diagonal -- split evenly between B[i,j] and B[j,i], since x^T B x
    counts each off-diagonal pair twice, once as B[i,j]*x_i*x_j and once
    as B[j,i]*x_j*x_i).

    B's eigenvalues classify the surface's *unconstrained* stationary
    point (all negative -> a true maximum, all positive -> a minimum,
    mixed signs -> a saddle / rising ridge -- no interior optimum at all
    in some direction). That stationary point, x* = -0.5 * B^-1 b, can
    also land far outside the design's tested -1..+1 coded box regardless
    of its classification, in which case it says nothing trustworthy
    about the actual, physically-tested region.

    Because of both of those caveats, this function always also solves
    the *constrained* problem: maximize the fitted response subject to
    every coded factor staying in [-1, 1] -- i.e. never reporting a "best
    combination" outside the ranges the CCD actually tested. Multiple
    random restarts are used because on a saddle-shaped surface, the
    constrained maximum often sits on a box edge or corner rather than in
    the interior, which a single local optimizer run from one starting
    point isn't guaranteed to find.

    Parameters
    ----------
    model : a fitted statsmodels RegressionResults, from ols() on a
        formula using "<factor>_coded" names exactly as build_ccd()
        produces them, with every linear, squared (I(x**2)), and pairwise
        interaction (x:y) term included for each factor in factor_names --
        i.e. the standard formula used in each of this project's three
        CCD notebooks.
    factor_names : list of str, factor names in the order you want them
        returned (e.g. ["T", "pH", "S0", "X0"]) -- must match the
        "<factor>_coded" columns the model was fit on.
    n_restarts : int, number of random starting points (in addition to
        the box center) for the constrained optimizer.
    seed : int, random seed for the restarts, for reproducibility.

    Returns
    -------
    dict with keys:
        eigenvalues : array, B's eigenvalues, for classifying the surface
        x_unconstrained : array, unconstrained stationary point (coded)
            -- informational only, may be far outside [-1, 1]
        x_opt : array, box-constrained optimum (coded), same order as
            factor_names
        y_opt : float, fitted response at x_opt
        at_bound : dict, {factor_name: bool} -- whether that factor's
            optimum sits (numerically) at +-1, i.e. right at the design's
            own tested edge rather than at an interior optimum
    """
    import numpy as np
    from scipy.optimize import minimize

    coded_names = [f"{f}_coded" for f in factor_names]
    k = len(factor_names)
    p = model.params

    b0 = p["Intercept"]
    b = np.array([p[name] for name in coded_names])

    B = np.zeros((k, k))
    for i, name in enumerate(coded_names):
        B[i, i] = p[f"I({name} ** 2)"]
    for i in range(k):
        for j in range(i + 1, k):
            term = f"{coded_names[i]}:{coded_names[j]}"
            if term not in p.index:
                term = f"{coded_names[j]}:{coded_names[i]}"
            B[i, j] = p[term] / 2.0
            B[j, i] = p[term] / 2.0

    eigenvalues = np.linalg.eigvalsh(B)

    if np.linalg.matrix_rank(B) == k:
        x_unconstrained = np.linalg.solve(2 * B, -b)
    else:
        x_unconstrained = np.full(k, np.nan)

    def neg_response(x):
        return -(b0 + b @ x + x @ B @ x)

    rng = np.random.default_rng(seed)
    starts = [np.zeros(k)] + [rng.uniform(-1, 1, k) for _ in range(n_restarts)]
    best = None
    for x0 in starts:
        res = minimize(neg_response, x0, method="L-BFGS-B", bounds=[(-1, 1)] * k)
        if best is None or res.fun < best.fun:
            best = res

    x_opt = best.x
    y_opt = -best.fun
    at_bound = {f: bool(np.isclose(abs(xc), 1.0, atol=1e-3)) for f, xc in zip(factor_names, x_opt)}

    return {
        "eigenvalues": eigenvalues,
        "x_unconstrained": x_unconstrained,
        "x_opt": x_opt,
        "y_opt": y_opt,
        "at_bound": at_bound,
    }


def direct_optimum(eval_fn, factor_ranges, n_restarts=15, seed=0, minimize_kwargs=None):
    """
    Box-constrained optimization run directly on the real simulator --
    no quadratic RSM surrogate involved at all.

    `find_optimum()` above optimizes the *fitted* quadratic model, which is
    only ever as good as that fit. This project's own methodology has been
    to verify every RSM-based "best point" against the real ODE simulator
    at that one point (every notebook does this already) -- but a single
    spot-check can't catch the case where the quadratic fit missed real
    curvature entirely (e.g. a squared term that came out not-significant
    in the regression even though the underlying response genuinely has
    that curvature -- easy to happen when one factor's effect, like
    continuous mode's D, dominates the design enough to make a smaller,
    real T^2 signal statistically hard to resolve from only 28 runs).

    This function sidesteps that risk by optimizing `eval_fn` itself --
    typically a thin wrapper around `run_batch`/`run_fedbatch`/
    `run_continuous` that returns the actual response for a real-unit
    point -- with `scipy.optimize.minimize` (L-BFGS-B), same box-constraint
    and multi-restart logic as `find_optimum()`, just with no surrogate
    model in between. It costs one real ODE integration per function
    evaluation instead of one cheap polynomial evaluation, so it's only
    practical when a single simulation is fast (continuous mode's ~800h
    integrations still only take a few milliseconds each here).

    Parameters
    ----------
    eval_fn : callable, eval_fn(x) -> float, where x is a 1D array of
        real-unit factor values in the same order as factor_ranges. Should
        return a large penalty value (not raise, not NaN) for any point
        where the underlying simulation fails or the response isn't
        physically meaningful (e.g. washout to X*=0 in continuous mode),
        so the optimizer routes around those points instead of crashing
        or being pulled toward a spurious "great" score.
    factor_ranges : dict, {factor_name: (low, high)} in real units --
        same convention as build_ccd(), and typically the exact same dict
        already used to build the CCD this is following up on.
    n_restarts : int, number of random starting points (in addition to
        the box center) for the optimizer.
    seed : int, random seed for the restarts.
    minimize_kwargs : dict or None, extra keyword arguments forwarded to
        scipy.optimize.minimize's `options` dict (e.g. {"eps": 1e-4} to
        widen the finite-difference step for a noisy/expensive eval_fn).

    Returns
    -------
    dict with keys:
        x_opt : array, best real-unit point found, same order as
            factor_ranges
        y_opt : float, eval_fn's value at x_opt
        at_bound : dict, {factor_name: bool} -- whether that factor's
            optimum sits (numerically) at its tested low/high edge
        all_results : list of (y, x) tuples, one per restart (including
            the center start), sorted best-first -- useful for checking
            whether the optimizer landed on one clear basin or several
            competing local optima of similar quality (the latter is a
            sign the response is genuinely flat/ridge-like near the
            optimum, not that the search failed).
    """
    from scipy.optimize import minimize

    names = list(factor_ranges.keys())
    k = len(names)
    lows = np.array([factor_ranges[n][0] for n in names])
    highs = np.array([factor_ranges[n][1] for n in names])
    bounds = list(zip(lows, highs))

    rng = np.random.default_rng(seed)
    starts = [(lows + highs) / 2.0] + [rng.uniform(lows, highs) for _ in range(n_restarts)]

    options = {"maxiter": 200}
    if minimize_kwargs:
        options.update(minimize_kwargs)

    def neg_eval_fn(x):
        return -eval_fn(x)

    all_results = []
    for x0 in starts:
        res = minimize(neg_eval_fn, x0, method="L-BFGS-B", bounds=bounds, options=options)
        all_results.append((-res.fun, res.x))

    all_results.sort(key=lambda r: -r[0])
    y_opt, x_opt = all_results[0]
    at_bound = {
        f: bool(np.isclose(xc, lo, atol=1e-3) or np.isclose(xc, hi, atol=1e-3))
        for f, xc, lo, hi in zip(names, x_opt, lows, highs)
    }

    return {
        "x_opt": x_opt,
        "y_opt": y_opt,
        "at_bound": at_bound,
        "all_results": all_results,
    }
