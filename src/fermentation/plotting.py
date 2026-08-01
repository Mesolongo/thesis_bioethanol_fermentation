"""
Shared plotting helpers and sanity checks, used across
batch/fed-batch/continuous notebooks.
"""

import numpy as np
import matplotlib.pyplot as plt


def plot_batch(sol, title="Batch fermentation", save_path=None):
    """
    Plot X, S, P vs time from a solve_ivp result (as returned by
    batch.run_batch).

    Uses three separate subplots rather than one shared axes, because
    X/S/P live on very different scales (S starts around 100-200 g/L,
    X starts around 1-2 g/L) -- on a single shared y-axis, X would be
    visually flattened to a near-invisible line near zero.

    Parameters
    ----------
    sol : scipy.integrate.OdeResult, from run_batch
    title : str, overall figure title
    save_path : str or None -- if given, also saves the figure there
        (e.g. "results/figures/batch_run1.png")

    Returns
    -------
    matplotlib.figure.Figure
    """
    t = sol.t
    X, S, P = sol.y  # sol.y has shape (3, n_times): row 0=X, row 1=S, row 2=P

    fig, axes = plt.subplots(1, 3, figsize=(13, 4))

    axes[0].plot(t, X, color="tab:green")
    axes[0].set_title("Biomass (X)")
    axes[0].set_xlabel("time (h)")
    axes[0].set_ylabel("g/L")

    axes[1].plot(t, S, color="tab:blue")
    axes[1].set_title("Substrate (S)")
    axes[1].set_xlabel("time (h)")
    axes[1].set_ylabel("g/L")

    axes[2].plot(t, P, color="tab:red")
    axes[2].set_title("Ethanol (P)")
    axes[2].set_xlabel("time (h)")
    axes[2].set_ylabel("g/L")

    for ax in axes:
        ax.grid(alpha=0.3)

    fig.suptitle(title)
    fig.tight_layout()

    if save_path is not None:
        fig.savefig(save_path, dpi=150, bbox_inches="tight")

    return fig


def sanity_check(sol, verbose=True):
    """
    Basic physical-plausibility checks on a batch_odes solve_ivp result.

    This doesn't prove the model is scientifically correct -- it only
    catches the most common ways a numerical integration silently goes
    wrong: the solver giving up partway, concentrations going negative
    (which is not physically meaningful for X/S/P), substrate somehow
    regenerating, or ethanol somehow being consumed (nothing in the
    batch model does either of those, so if it happens, something's
    broken upstream).

    A small tolerance (tol) is used throughout instead of comparing
    directly to zero, since floating-point integration can produce
    tiny (~1e-10) negative values or non-monotonic wiggles near zero
    that aren't meaningfully "wrong," just numerical noise.

    Parameters
    ----------
    sol : scipy.integrate.OdeResult, from run_batch
    verbose : bool, print PASS/FAIL for each check

    Returns
    -------
    dict : check name -> bool (True = passed)
    """
    X, S, P = sol.y
    tol = 1e-6

    results = {
        "solver_success": bool(sol.success),
        "X_non_negative": bool(np.all(X >= -tol)),
        "S_non_negative": bool(np.all(S >= -tol)),
        "P_non_negative": bool(np.all(P >= -tol)),
        "S_non_increasing": bool(np.all(np.diff(S) <= tol)),
        "P_non_decreasing": bool(np.all(np.diff(P) >= -tol)),
    }

    if verbose:
        for name, passed in results.items():
            mark = "PASS" if passed else "FAIL"
            print(f"[{mark}] {name}")

    return results
