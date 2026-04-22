"""
rank_overlap — Statistical overlap analysis for ranked reaction lists.

Compare two ranked DataFrames (e.g. knockout candidates from original vs
mirror sweep) to test whether their top ranks overlap more than expected
by chance.  Uses hypergeometric statistics and bootstrap confidence bands.

Two complementary views:

1. **1D accumulation curve** — walk down both lists in lockstep, tracking
   observed overlap fraction vs hypergeometric expectation, with bootstrap
   confidence bands.

2. **2D RRHO heatmap** — for every (i, j) threshold pair, compute
   -log10(hypergeometric p-value) for overlap between top-i of list A
   and top-j of list B.  Based on Plaisier et al. 2010, NAR 38(17):e169.

Typical usage::

    ko   = fbautils.rank_knockout_candidates(sweep)
    ko_m = fbautils.rank_knockout_candidates(sweep_m)
    ko   = fbautils.drop_objective_reactions(ko, "BIOMASS", "EX_succ_e")
    ko_m = fbautils.drop_objective_reactions(ko_m, "BIOMASS", "EX_succ_e")

    # 1D accumulation curve
    curve_df, ax = fbautils.overlap_accumulation(ko, ko_m,
                       labels=("original", "mirror"))

    # 2D RRHO heatmap
    grid_df, ax = fbautils.rrho_heatmap(ko, ko_m, step=5,
                      labels=("original", "mirror"))

    # Save/load rankings to avoid re-running slow sweeps
    ko.to_csv("ko_original.csv")
    ko_loaded = pd.read_csv("ko_original.csv", index_col=0)
"""

from __future__ import annotations

from typing import Optional

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import hypergeom

try:
    from cobra import Model
except ImportError:
    Model = None  # type: ignore[assignment,misc]


__all__ = [
    "overlap_accumulation",
    "rrho_heatmap",
]


# ════════════════════════════════════════════════════════════════════════════
# Internal helpers
# ════════════════════════════════════════════════════════════════════════════


def _shared_universe(
    ranking_a: pd.DataFrame,
    ranking_b: pd.DataFrame,
    model=None,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Restrict both rankings to shared items and determine universe size.

    Parameters
    ----------
    ranking_a, ranking_b : pd.DataFrame
        Ranked DataFrames indexed by reaction/gene ID.
    model : cobra.Model, optional
        If provided, ``N = len(model.reactions)``.  Otherwise
        ``N = len(union of both indices)``.

    Returns
    -------
    ids_a : np.ndarray of str
        IDs from *ranking_a* in rank order, restricted to shared items.
    ids_b : np.ndarray of str
        IDs from *ranking_b* in rank order, restricted to shared items.
    N : int
        Universe size for the hypergeometric test.
    """
    shared = set(ranking_a.index) & set(ranking_b.index)
    if not shared:
        raise ValueError("Rankings share no common items.")

    ids_a = ranking_a.index[ranking_a.index.isin(shared)].values
    ids_b = ranking_b.index[ranking_b.index.isin(shared)].values

    if model is not None:
        N = len(model.reactions)
        if N < len(shared):
            import warnings
            warnings.warn(
                f"Model has {N} reactions but rankings share {len(shared)} "
                f"items — some ranked items are not in the model. "
                f"Using N = {len(shared)}."
            )
            N = len(shared)
    else:
        N = len(set(ranking_a.index) | set(ranking_b.index))

    return ids_a, ids_b, N


def _hypergeom_pvalue(k: int, n_a: int, n_b: int, N: int) -> float:
    """One-sided hypergeometric p-value: P(overlap >= k).

    Parameters
    ----------
    k : int
        Observed overlap count.
    n_a : int
        Size of set A (top-i from list A).
    n_b : int
        Size of set B (top-j from list B).
    N : int
        Universe size.
    """
    if k == 0:
        return 1.0
    return float(hypergeom.sf(k - 1, N, n_a, n_b))


# ════════════════════════════════════════════════════════════════════════════
# 1D overlap accumulation curve
# ════════════════════════════════════════════════════════════════════════════


def overlap_accumulation(
    ranking_a: pd.DataFrame,
    ranking_b: pd.DataFrame,
    *,
    model=None,
    n_bootstrap: int = 1000,
    ci: float = 0.95,
    seed: int | None = None,
    ax: plt.Axes | None = None,
    plot: bool = True,
    labels: tuple[str, str] = ("List A", "List B"),
    title: str | None = None,
) -> tuple[pd.DataFrame, plt.Axes | None]:
    """Overlap accumulation curve with hypergeometric null and bootstrap CI.

    Walk down both ranked lists in lockstep.  At each depth *k*, compute
    the fraction of the top-*k* items that appear in both lists, compared
    to the hypergeometric expectation and a bootstrap confidence band
    obtained by shuffling one list.

    Parameters
    ----------
    ranking_a, ranking_b : pd.DataFrame
        Ranked DataFrames (sorted descending by score), indexed by
        reaction or gene ID.
    model : cobra.Model, optional
        If provided, universe size N = number of model reactions.
        Otherwise N = size of the union of both indices.
    n_bootstrap : int
        Number of bootstrap permutations for the confidence band.
    ci : float
        Confidence level for the bootstrap band (default 0.95).
    seed : int, optional
        Random seed for reproducibility.
    ax : matplotlib Axes, optional
    plot : bool
        If False, skip plotting and return (DataFrame, None).
    labels : tuple of str
        Names for the two lists (used in plot title/legend).
    title : str, optional

    Returns
    -------
    curve_df : pd.DataFrame
        Columns: ``k``, ``overlap_count``, ``overlap_fraction``,
        ``expected_fraction``, ``pvalue``, ``ci_lower``, ``ci_upper``.
    ax : matplotlib Axes or None
    """
    ids_a, ids_b, N = _shared_universe(ranking_a, ranking_b, model)
    n = len(ids_a)

    # --- observed overlap, computed incrementally ---
    obs_counts = np.empty(n, dtype=int)
    set_a: set[str] = set()
    set_b: set[str] = set()
    count = 0
    for k in range(n):
        a_new = ids_a[k]
        b_new = ids_b[k]
        if a_new == b_new:
            count += 1
        else:
            if a_new in set_b:
                count += 1
            if b_new in set_a:
                count += 1
        set_a.add(a_new)
        set_b.add(b_new)
        obs_counts[k] = count

    ks = np.arange(1, n + 1)
    overlap_frac = obs_counts / ks
    expected_frac = ks / N

    pvalues = np.array([
        _hypergeom_pvalue(obs_counts[k], k + 1, k + 1, N)
        for k in range(n)
    ])

    # --- bootstrap confidence band ---
    rng = np.random.default_rng(seed)
    boot_fracs = np.empty((n_bootstrap, n))

    for b in range(n_bootstrap):
        shuffled_b = rng.permutation(ids_b)
        s_a: set[str] = set()
        s_b: set[str] = set()
        cnt = 0
        for k in range(n):
            a_new = ids_a[k]
            b_new = shuffled_b[k]
            if a_new == b_new:
                cnt += 1
            else:
                if a_new in s_b:
                    cnt += 1
                if b_new in s_a:
                    cnt += 1
            s_a.add(a_new)
            s_b.add(b_new)
            boot_fracs[b, k] = cnt / (k + 1)

    alpha = (1 - ci) / 2
    ci_lo = np.percentile(boot_fracs, alpha * 100, axis=0)
    ci_hi = np.percentile(boot_fracs, (1 - alpha) * 100, axis=0)

    curve_df = pd.DataFrame({
        "k": ks,
        "overlap_count": obs_counts,
        "overlap_fraction": overlap_frac,
        "expected_fraction": expected_frac,
        "pvalue": pvalues,
        "ci_lower": ci_lo,
        "ci_upper": ci_hi,
    })

    # --- plot ---
    ret_ax: plt.Axes | None = None
    if plot:
        if ax is None:
            _, ax = plt.subplots(figsize=(8, 5))
        ax.plot(ks, overlap_frac, "o-", markersize=3, label="Observed overlap",
                zorder=3)
        ax.plot(ks, expected_frac, "--", color="grey",
                label="Expected (random)", zorder=2)
        ax.fill_between(ks, ci_lo, ci_hi, alpha=0.2, color="grey",
                        label=f"Bootstrap {int(ci * 100)}% CI", zorder=1)
        ax.set_xlabel("Top-k threshold")
        ax.set_ylabel("Overlap fraction (overlap / k)")
        ax.set_title(title or f"Rank overlap: {labels[0]} vs {labels[1]}")
        ax.legend(fontsize=9)
        ret_ax = ax

    return curve_df, ret_ax


# ════════════════════════════════════════════════════════════════════════════
# 2D RRHO heatmap
# ════════════════════════════════════════════════════════════════════════════


def rrho_heatmap(
    ranking_a: pd.DataFrame,
    ranking_b: pd.DataFrame,
    *,
    model=None,
    step: int = 1,
    max_k: int | None = None,
    ax: plt.Axes | None = None,
    plot: bool = True,
    labels: tuple[str, str] = ("List A", "List B"),
    title: str | None = None,
    cmap: str = "YlOrRd",
) -> tuple[pd.DataFrame, plt.Axes | None]:
    """Rank-Rank Hypergeometric Overlap heatmap.

    For every pair of thresholds (i, j), compute the hypergeometric
    p-value for the overlap between the top-*i* of list A and top-*j*
    of list B.  Display as -log10(p-value).

    Parameters
    ----------
    ranking_a, ranking_b : pd.DataFrame
        Ranked DataFrames indexed by reaction/gene ID.
    model : cobra.Model, optional
        Universe size source (see :func:`overlap_accumulation`).
    step : int
        Step size for the threshold grid.  Use ``step=5`` or ``step=10``
        for lists longer than ~500 to keep computation fast.
    max_k : int, optional
        Maximum threshold to evaluate.  Defaults to the length of the
        shorter (shared) list.
    ax : matplotlib Axes, optional
    plot : bool
        If False, skip plotting and return (DataFrame, None).
    labels : tuple of str
    title : str, optional
    cmap : str
        Matplotlib colormap name.

    Returns
    -------
    grid_df : pd.DataFrame
        Index = threshold i (list A), columns = threshold j (list B),
        values = -log10(p-value).
    ax : matplotlib Axes or None
    """
    ids_a, ids_b, N = _shared_universe(ranking_a, ranking_b, model)
    n_a, n_b = len(ids_a), len(ids_b)

    if max_k is not None:
        n_a = min(n_a, max_k)
        n_b = min(n_b, max_k)

    steps_a = list(range(step, n_a + 1, step))
    steps_b = list(range(step, n_b + 1, step))

    if not steps_a or not steps_b:
        raise ValueError(
            f"Step size {step} is larger than list length(s) "
            f"({n_a}, {n_b}). Reduce step."
        )

    # build prefix sets incrementally
    step_set_a = set(steps_a)
    step_set_b = set(steps_b)

    prefix_a: dict[int, frozenset] = {}
    running: set[str] = set()
    for idx in range(n_a):
        running.add(ids_a[idx])
        if (idx + 1) in step_set_a:
            prefix_a[idx + 1] = frozenset(running)

    prefix_b: dict[int, frozenset] = {}
    running = set()
    for idx in range(n_b):
        running.add(ids_b[idx])
        if (idx + 1) in step_set_b:
            prefix_b[idx + 1] = frozenset(running)

    # compute grid
    grid = np.empty((len(steps_a), len(steps_b)))
    for ri, i in enumerate(steps_a):
        set_i = prefix_a[i]
        for rj, j in enumerate(steps_b):
            overlap = len(set_i & prefix_b[j])
            pval = _hypergeom_pvalue(overlap, i, j, N)
            grid[ri, rj] = -np.log10(max(pval, 1e-300))

    grid_df = pd.DataFrame(grid, index=steps_a, columns=steps_b)
    grid_df.index.name = f"top_i ({labels[0]})"
    grid_df.columns.name = f"top_j ({labels[1]})"

    # --- plot ---
    ret_ax: plt.Axes | None = None
    if plot:
        if ax is None:
            _, ax = plt.subplots(figsize=(7, 6))

        j_edges = np.array(steps_b + [steps_b[-1] + step]) - step / 2
        i_edges = np.array(steps_a + [steps_a[-1] + step]) - step / 2
        im = ax.pcolormesh(j_edges, i_edges, grid, cmap=cmap, shading="flat")
        plt.colorbar(im, ax=ax, label="$-\\log_{10}$(p-value)")
        ax.set_xlabel(f"Top-j threshold ({labels[1]})")
        ax.set_ylabel(f"Top-i threshold ({labels[0]})")
        ax.set_title(title or f"RRHO: {labels[0]} vs {labels[1]}")
        ret_ax = ax

    return grid_df, ret_ax
