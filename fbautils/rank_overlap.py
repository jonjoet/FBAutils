"""
rank_overlap — Statistical overlap analysis for ranked reaction lists.

Compare two ranked DataFrames (e.g. knockout candidates from original vs
mirror sweep) to test whether their top ranks overlap more than expected
by chance.  Uses hypergeometric statistics and permutation null bands.

Two complementary views:

1. **1D accumulation curve** — walk down both lists to the length of the
   longer list, tracking observed overlap fraction vs hypergeometric
   expectation, with a permutation null band.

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


try:
    import plotly.graph_objects as go
except ImportError:
    go = None  # type: ignore[assignment]


__all__ = [
    "overlap_accumulation",
    "rrho_heatmap",
    "plot_overlap_accumulation",
    "plot_rrho_heatmap",
]


# ════════════════════════════════════════════════════════════════════════════
# Internal helpers
# ════════════════════════════════════════════════════════════════════════════


def _prepare_lists(
    ranking_a: pd.DataFrame,
    ranking_b: pd.DataFrame,
    model=None,
) -> tuple[np.ndarray, np.ndarray, int, np.ndarray | None]:
    """Extract ID arrays and universe size.

    Parameters
    ----------
    ranking_a, ranking_b : pd.DataFrame
        Ranked DataFrames indexed by reaction/gene ID.
    model : cobra.Model, optional
        If provided, ``N = len(model.reactions)`` and universe IDs are
        returned for resampling.  Otherwise ``N = len(union of both
        indices)``.

    Returns
    -------
    ids_a, ids_b : np.ndarray of str
        IDs in rank order (full lists, not restricted to shared items).
    N : int
        Universe size for the hypergeometric test.
    universe_ids : np.ndarray of str or None
        All item IDs in the universe (only when *model* is provided).
    """
    ids_a = ranking_a.index.values
    ids_b = ranking_b.index.values

    if model is not None:
        N = len(model.reactions)
        universe_ids = np.array([r.id for r in model.reactions])
    else:
        N = len(set(ids_a) | set(ids_b))
        universe_ids = None

    return ids_a, ids_b, N, universe_ids


def _overlap_counts(
    ids_a: np.ndarray, ids_b: np.ndarray, n_max: int,
) -> np.ndarray:
    """Cumulative overlap counts walking both lists to depth *n_max*."""
    counts = np.empty(n_max, dtype=int)
    set_a: set[str] = set()
    set_b: set[str] = set()
    len_a, len_b = len(ids_a), len(ids_b)
    for k in range(n_max):
        if k < len_a:
            set_a.add(ids_a[k])
        if k < len_b:
            set_b.add(ids_b[k])
        counts[k] = len(set_a & set_b)
    return counts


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
    bootstrap_mode: str = "joint",
    ax: plt.Axes | None = None,
    plot: bool = True,
    labels: tuple[str, str] = ("List A", "List B"),
    title: str | None = None,
) -> tuple[pd.DataFrame, plt.Axes | None]:
    """Overlap accumulation curve with hypergeometric null and permutation null band.

    Walk down both ranked lists to the length of the longer list.  At each
    depth *k*, compute the overlap fraction between the top-*k* (or all)
    items of each list, compared to the hypergeometric expectation and a
    permutation null band.

    **Union mode** (no model): ``N = |A ∪ B|``.  Both lists are shuffled
    independently for the permutation null, testing whether the two
    rankings are independent.

    **Shared universe mode** (model provided): ``N = len(model.reactions)``.
    The permutation null resamples ``len(longer_list)`` items from the full
    universe, testing both selection and ranking overlap.  The shorter
    list is kept fixed.

    Parameters
    ----------
    ranking_a, ranking_b : pd.DataFrame
        Ranked DataFrames (sorted descending by score), indexed by
        reaction or gene ID.  May have different lengths.
    model : cobra.Model, optional
        If provided, universe size N = number of model reactions and
        the permutation null resamples from the full universe.
        Otherwise N = size of the union of both indices.
    n_bootstrap : int
        Number of permutations for the null band.
    ci : float
        Coverage of the null band (default 0.95).
    seed : int, optional
        Random seed for reproducibility.
    bootstrap_mode : {"joint", "per_k"}
        How the permutation null band is built.

        ``"joint"`` (default): draw *n_bootstrap* full permuted runs once
        and read off the overlap fraction at every *k* from the same runs.
        Fast — O(n_bootstrap × n_max) operations.

        ``"per_k"``: for each *k* independently, draw *n_bootstrap* fresh
        random samples of size *k* and record only the overlap fraction at
        that *k*.  The null distribution at each *k* is statistically
        independent of every other *k*.  Slower — O(n_bootstrap × n_max²)
        operations — but gives a purer per-depth null.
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
        ``expected_fraction``, ``pvalue``, ``null_lower``, ``null_upper``.
    ax : matplotlib Axes or None
    """
    if bootstrap_mode not in {"joint", "per_k"}:
        raise ValueError(f"bootstrap_mode must be 'joint' or 'per_k', got {bootstrap_mode!r}")
    ids_a, ids_b, N, universe_ids = _prepare_lists(ranking_a, ranking_b, model)
    len_a, len_b = len(ids_a), len(ids_b)
    n_max = max(len_a, len_b)

    # --- observed overlap ---
    obs_counts = _overlap_counts(ids_a, ids_b, n_max)

    ks = np.arange(1, n_max + 1)
    overlap_frac = obs_counts / ks

    na_at_k = np.minimum(ks, len_a)
    nb_at_k = np.minimum(ks, len_b)
    expected_frac = (na_at_k * nb_at_k) / (ks * N)

    pvalues = np.array([
        _hypergeom_pvalue(
            obs_counts[k], min(k + 1, len_a), min(k + 1, len_b), N,
        )
        for k in range(n_max)
    ])

    # --- permutation null band ---
    rng = np.random.default_rng(seed)
    alpha = (1 - ci) / 2

    if bootstrap_mode == "joint":
        boot_fracs = np.empty((n_bootstrap, n_max))
        if universe_ids is not None:
            # Model mode: fix shorter list, resample longer from universe
            if len_a <= len_b:
                ids_fixed, len_rand = ids_a, len_b
            else:
                ids_fixed, len_rand = ids_b, len_a
            for b in range(n_bootstrap):
                sampled = rng.choice(universe_ids, size=len_rand, replace=False)
                boot_counts = _overlap_counts(ids_fixed, sampled, n_max)
                boot_fracs[b] = boot_counts / ks
        else:
            # Union mode: shuffle both lists independently
            for b in range(n_bootstrap):
                shuf_a = rng.permutation(ids_a)
                shuf_b = rng.permutation(ids_b)
                boot_counts = _overlap_counts(shuf_a, shuf_b, n_max)
                boot_fracs[b] = boot_counts / ks
        null_lo = np.percentile(boot_fracs, alpha * 100, axis=0)
        null_hi = np.percentile(boot_fracs, (1 - alpha) * 100, axis=0)

    else:  # per_k: independent n_bootstrap samples for each k
        null_lo = np.empty(n_max)
        null_hi = np.empty(n_max)
        if universe_ids is not None:
            # Model mode: fixed list in original order; resample k items from universe
            ids_fixed = ids_a if len_a <= len_b else ids_b
            len_rand = len_b if len_a <= len_b else len_a
            for k_idx in range(n_max):
                k = k_idx + 1
                set_fixed = set(ids_fixed[:min(k, len(ids_fixed))])
                cap_rand = min(k, len_rand)
                fracs = np.empty(n_bootstrap)
                for b in range(n_bootstrap):
                    samp = set(rng.choice(universe_ids, size=cap_rand, replace=False))
                    fracs[b] = len(set_fixed & samp) / k
                null_lo[k_idx] = np.percentile(fracs, alpha * 100)
                null_hi[k_idx] = np.percentile(fracs, (1 - alpha) * 100)
        else:
            # Union mode: random subset of size k from each list independently
            for k_idx in range(n_max):
                k = k_idx + 1
                cap_a = min(k, len_a)
                cap_b = min(k, len_b)
                fracs = np.empty(n_bootstrap)
                for b in range(n_bootstrap):
                    samp_a = set(rng.choice(ids_a, size=cap_a, replace=False))
                    samp_b = set(rng.choice(ids_b, size=cap_b, replace=False))
                    fracs[b] = len(samp_a & samp_b) / k
                null_lo[k_idx] = np.percentile(fracs, alpha * 100)
                null_hi[k_idx] = np.percentile(fracs, (1 - alpha) * 100)

    curve_df = pd.DataFrame({
        "k": ks,
        "overlap_count": obs_counts,
        "overlap_fraction": overlap_frac,
        "expected_fraction": expected_frac,
        "pvalue": pvalues,
        "null_lower": null_lo,
        "null_upper": null_hi,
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
        ax.fill_between(ks, null_lo, null_hi, alpha=0.2, color="grey",
                        label=f"Permutation null ({int(ci * 100)}%)", zorder=1)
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
        Maximum threshold to evaluate.  Defaults to each list's own
        length.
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
    ids_a, ids_b, N, _ = _prepare_lists(ranking_a, ranking_b, model)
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


# ════════════════════════════════════════════════════════════════════════════
# Plotly versions
# ════════════════════════════════════════════════════════════════════════════


def plot_overlap_accumulation(
    curve_df: pd.DataFrame,
    *,
    ci: float = 0.95,
    labels: tuple[str, str] = ("List A", "List B"),
    title: str | None = None,
) -> "go.Figure":
    """Interactive Plotly version of the overlap accumulation curve.

    Parameters
    ----------
    curve_df : pd.DataFrame
        Output of :func:`overlap_accumulation` — must contain columns
        ``k``, ``overlap_fraction``, ``expected_fraction``, ``pvalue``,
        ``overlap_count``, ``null_lower``, ``null_upper``.
    ci : float
        Coverage of the null band (used only for the legend label).
    labels : tuple of str
    title : str, optional

    Returns
    -------
    plotly.graph_objects.Figure
    """
    if go is None:
        raise ImportError("Plotly is required for plot_overlap_accumulation.")

    ks = curve_df["k"]
    fig = go.Figure()

    # Permutation null band (lower bound, then upper with fill)
    null_group = "permutation_null"
    fig.add_trace(go.Scatter(
        x=ks, y=curve_df["null_lower"],
        mode="lines", line=dict(width=0),
        legendgroup=null_group,
        showlegend=False, hoverinfo="skip",
    ))
    fig.add_trace(go.Scatter(
        x=ks, y=curve_df["null_upper"],
        mode="lines", line=dict(width=0),
        fill="tonexty", fillcolor="rgba(128,128,128,0.2)",
        name=f"Permutation null ({int(ci * 100)}%)",
        legendgroup=null_group,
        hoverinfo="skip",
    ))

    # Expected (random) line
    fig.add_trace(go.Scatter(
        x=ks, y=curve_df["expected_fraction"],
        mode="lines", line=dict(dash="dash", color="grey"),
        name="Expected (random)",
        hoverinfo="skip",
    ))

    # Observed overlap
    hover = [
        f"k={k}<br>overlap={oc}/{k} = {of:.3f}"
        f"<br>expected={ef:.3f}<br>p={p:.2e}"
        for k, oc, of, ef, p in zip(
            ks, curve_df["overlap_count"], curve_df["overlap_fraction"],
            curve_df["expected_fraction"], curve_df["pvalue"],
        )
    ]
    fig.add_trace(go.Scatter(
        x=ks, y=curve_df["overlap_fraction"],
        mode="lines+markers",
        marker=dict(size=4),
        name="Observed overlap",
        hovertext=hover, hoverinfo="text",
    ))

    fig.update_layout(
        title=title or f"Rank overlap: {labels[0]} vs {labels[1]}",
        xaxis_title="Top-k threshold",
        yaxis_title="Overlap fraction (overlap / k)",
        width=900, height=500,
        margin=dict(l=60, r=20, t=60, b=50),
        legend=dict(x=0.02, y=0.98),
    )
    return fig


def plot_rrho_heatmap(
    grid_df: pd.DataFrame,
    *,
    labels: tuple[str, str] = ("List A", "List B"),
    title: str | None = None,
    colorscale: str = "YlOrRd",
) -> "go.Figure":
    """Interactive Plotly version of the RRHO heatmap.

    Parameters
    ----------
    grid_df : pd.DataFrame
        Output of :func:`rrho_heatmap` — index = top-i thresholds,
        columns = top-j thresholds, values = -log10(p-value).
    labels : tuple of str
    title : str, optional
    colorscale : str

    Returns
    -------
    plotly.graph_objects.Figure
    """
    if go is None:
        raise ImportError("Plotly is required for plot_rrho_heatmap.")

    fig = go.Figure(go.Heatmap(
        z=grid_df.values,
        x=[int(c) for c in grid_df.columns],
        y=[int(i) for i in grid_df.index],
        colorscale=colorscale,
        colorbar=dict(title="-log₁₀(p)"),
        hovertemplate=(
            f"top-i ({labels[0]}): %{{y}}<br>"
            f"top-j ({labels[1]}): %{{x}}<br>"
            "-log₁₀(p): %{z:.1f}<extra></extra>"
        ),
    ))

    fig.update_layout(
        title=title or f"RRHO: {labels[0]} vs {labels[1]}",
        xaxis_title=f"Top-j threshold ({labels[1]})",
        yaxis_title=f"Top-i threshold ({labels[0]})",
        width=700, height=600,
        margin=dict(l=60, r=20, t=60, b=50),
    )
    return fig
