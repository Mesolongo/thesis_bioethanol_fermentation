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
