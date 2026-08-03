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


def plot_fedbatch(sol, title="Fed-batch fermentation", save_path=None):
    """
    Plot X, S, P, V vs time from a solve_ivp result (as returned by
    fedbatch.run_fedbatch).

    Four subplots instead of batch's three, since V is now a real state
    variable (not fixed) and lives on its own scale (liters, growing
    slowly) distinct from the g/L concentrations.

    Parameters
    ----------
    sol : scipy.integrate.OdeResult, from run_fedbatch
    title : str, overall figure title
    save_path : str or None -- if given, also saves the figure there

    Returns
    -------
    matplotlib.figure.Figure
    """
    t = sol.t
    X, S, P, V = sol.y  # sol.y has shape (4, n_times)

    fig, axes = plt.subplots(1, 4, figsize=(17, 4))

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

    axes[3].plot(t, V, color="tab:purple")
    axes[3].set_title("Volume (V)")
    axes[3].set_xlabel("time (h)")
    axes[3].set_ylabel("L")

    for ax in axes:
        ax.grid(alpha=0.3)

    fig.suptitle(title)
    fig.tight_layout()

    if save_path is not None:
        fig.savefig(save_path, dpi=150, bbox_inches="tight")

    return fig


def sanity_check_fedbatch(sol, F0=None, V0=None, verbose=True):
    """
    Basic physical-plausibility checks on a fedbatch_odes solve_ivp result.

    Same spirit as sanity_check() for batch mode, plus fed-batch-specific
    checks: V must never decrease (nothing leaves the tank under constant
    positive feed) and, since dV/dt = F0 exactly (no evaporation, constant
    density -- the framework's stated simplification), V(t) has a closed
    form V0 + F0*t that the numerical solution should match closely. That
    comparison is a genuinely useful check here, not just a formality: if
    it drifted, it would mean something in fedbatch_odes is wrong, since
    dV/dt has no dependence on X/S/P at all.

    Note S_non_increasing and P_non_decreasing from the batch check are
    NOT reused here -- fed-batch's dilution term D*(Sfeed - S) can make S
    rise (if fresh feed arrives faster than it's consumed) and D*P can make
    ethanol concentration fall even though nothing is chemically consuming
    it. Both are expected, physically normal fed-batch behavior, not bugs.

    Parameters
    ----------
    sol : scipy.integrate.OdeResult, from run_fedbatch
    F0 : float or None -- constant feed rate (L/h), used for the V(t)
        closed-form check. If None, that check is skipped.
    V0 : float or None -- initial volume (L), used for the V(t) closed-form
        check. If None, taken from sol.y[3, 0] (the solved initial V).
    verbose : bool, print PASS/FAIL for each check

    Returns
    -------
    dict : check name -> bool (True = passed)
    """
    X, S, P, V = sol.y
    t = sol.t
    tol = 1e-6

    results = {
        "solver_success": bool(sol.success),
        "X_non_negative": bool(np.all(X >= -tol)),
        "S_non_negative": bool(np.all(S >= -tol)),
        "P_non_negative": bool(np.all(P >= -tol)),
        "V_non_negative": bool(np.all(V >= -tol)),
        "V_non_decreasing": bool(np.all(np.diff(V) >= -tol)),
    }

    if F0 is not None:
        if V0 is None:
            V0 = V[0]
        V_expected = V0 + F0 * t
        results["V_matches_closed_form"] = bool(
            np.allclose(V, V_expected, atol=1e-6, rtol=1e-6)
        )

    if verbose:
        for name, passed in results.items():
            mark = "PASS" if passed else "FAIL"
            print(f"[{mark}] {name}")

    return results


def plot_continuous(sol, title="Continuous fermentation", save_path=None):
    """
    Plot X, S, P vs time from a solve_ivp result (as returned by
    continuous.run_continuous).

    Three subplots, same as batch -- continuous mode has no V state
    (volume is held constant by definition), so there's nothing extra to
    plot beyond X, S, P.

    Parameters
    ----------
    sol : scipy.integrate.OdeResult, from run_continuous
    title : str, overall figure title
    save_path : str or None -- if given, also saves the figure there

    Returns
    -------
    matplotlib.figure.Figure
    """
    t = sol.t
    X, S, P = sol.y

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


def plot_washout_curve(washout_result, title="Washout curve", save_path=None):
    """
    Plot steady-state X*, S*, P* vs dilution rate D, from a
    continuous.washout_scan() result.

    This is the classic continuous-fermentation "washout curve": X* rises
    with D, peaks, then collapses to zero once D exceeds what the culture's
    own growth kinetics can sustain -- the washout point. Points where the
    solver itself failed (result["success"] is False) are excluded rather
    than plotted as NaN gaps, so the curve reads cleanly.

    Parameters
    ----------
    washout_result : dict, from continuous.washout_scan()
    title : str, overall figure title
    save_path : str or None -- if given, also saves the figure there

    Returns
    -------
    matplotlib.figure.Figure
    """
    D = washout_result["D"]
    ok = washout_result["success"]

    fig, axes = plt.subplots(1, 3, figsize=(13, 4))

    axes[0].plot(D[ok], washout_result["X_final"][ok], "o-", color="tab:green")
    axes[0].set_title("Steady-state biomass (X*)")
    axes[0].set_xlabel("D (h^-1)")
    axes[0].set_ylabel("g/L")

    axes[1].plot(D[ok], washout_result["S_final"][ok], "o-", color="tab:blue")
    axes[1].set_title("Steady-state substrate (S*)")
    axes[1].set_xlabel("D (h^-1)")
    axes[1].set_ylabel("g/L")

    axes[2].plot(D[ok], washout_result["P_final"][ok], "o-", color="tab:red")
    axes[2].set_title("Steady-state ethanol (P*)")
    axes[2].set_xlabel("D (h^-1)")
    axes[2].set_ylabel("g/L")

    for ax in axes:
        ax.grid(alpha=0.3)

    fig.suptitle(title)
    fig.tight_layout()

    if save_path is not None:
        fig.savefig(save_path, dpi=150, bbox_inches="tight")

    return fig


def sanity_check_continuous(sol, D=None, tol_frac=0.02, verbose=True):
    """
    Basic physical-plausibility checks on a continuous_odes solve_ivp
    result.

    Same non-negativity checks as batch/fed-batch, plus a
    continuous-specific one: if the run reached steady state (checked by
    looking at how much X changes over the last 10% of the time series),
    growth rate mu at the final state should equal D + kd (not just D --
    continuous_toggles defaults to cell_death_on=True, so the true balance
    at steady state is mu = D + kd, not the textbook mu = D that assumes
    no death term). If the run hasn't reached steady state within t_span,
    that check is skipped rather than reported as a failure, since it
    isn't a meaningful comparison yet.

    Parameters
    ----------
    sol : scipy.integrate.OdeResult, from run_continuous
    D : float or None -- dilution rate used for this run, needed for the
        steady-state check. If None, that check is skipped.
    tol_frac : float, how much X is allowed to change (as a fraction of
        its final value) over the last 10% of the run and still count as
        "reached steady state"
    verbose : bool, print PASS/FAIL for each check

    Returns
    -------
    dict : check name -> bool (True = passed)
    """
    from .kinetics import mu as mu_func, arrhenius_factor
    from .params import params as p, conditions as default_conditions

    X, S, P = sol.y
    t = sol.t
    tol = 1e-6

    results = {
        "solver_success": bool(sol.success),
        "X_non_negative": bool(np.all(X >= -tol)),
        "S_non_negative": bool(np.all(S >= -tol)),
        "P_non_negative": bool(np.all(P >= -tol)),
    }

    n_tail = max(2, len(t) // 10)
    X_tail = X[-n_tail:]
    reached_steady_state = bool(
        np.ptp(X_tail) <= tol_frac * max(abs(X_tail[-1]), tol)
    )
    results["reached_steady_state"] = reached_steady_state

    if D is not None and reached_steady_state:
        Xf, Sf, Pf = X[-1], S[-1], P[-1]
        T = default_conditions["T"]
        pH = default_conditions["pH"]
        mu_final = mu_func(Sf, Pf, T, pH, p)
        k_d = arrhenius_factor(T, p["kd0"], p["Ea_death"], p["T_ref"])
        results["mu_matches_D_plus_kd"] = bool(
            np.isclose(mu_final, D + k_d, atol=1e-3, rtol=1e-2)
        )

    if verbose:
        for name, passed in results.items():
            mark = "PASS" if passed else "FAIL"
            print(f"[{mark}] {name}")

    return results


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
