"""
pareto_fva — FVA-based target identification along the growth-product frontier.

Two complementary sweeps explore the Pareto frontier between biomass and
product flux, running Flux Variability Analysis at each point to characterize
how the feasible flux space reshapes as the growth–product tradeoff shifts.

Original sweep (≈ FVSEOF, Park et al. 2012 BMC Syst Biol 6:106):
    Enforce increasing product lower bounds, maximize biomass, run FVA
    near-optimally for that growth.  Best for *overexpression* targets —
    reactions whose flux must rise as product is forced up.

Mirror sweep (novel):
    Enforce decreasing growth lower bounds, maximize product, run FVA
    near-optimally for that product.  Best for *knockout / attenuation*
    targets — reactions whose achievable flux collapses as growth is
    sacrificed for product.

See also:
    FSEOF  — Choi et al. 2010, Metab Eng 12(4):329-37
    FVSEOF — Park et al. 2012, BMC Syst Biol 6:106
    OptForce — Ranganathan et al. 2010, PLoS Comput Biol 6(4):e1000744

Typical usage::

    from pareto_fva import *

    sweep   = pareto_fva_sweep(model, BIOMASS, PRODUCT, n_points=12)
    sweep_m = pareto_fva_sweep_mirror(model, BIOMASS, PRODUCT, n_points=12,
                                      min_growth_frac=0.05)

    ko   = rank_knockout_candidates(sweep, metric="abs_max")
    ko_m = rank_knockout_candidates(sweep_m, metric="abs_max")
    oe   = rank_overexpression_candidates(sweep, method="q_slope")

    # Drop the objective reactions themselves (trivially top-ranked)
    ko   = drop_objective_reactions(ko, BIOMASS, PRODUCT)
    ko_m = drop_objective_reactions(ko_m, BIOMASS, PRODUCT)
    oe   = drop_objective_reactions(oe, BIOMASS, PRODUCT)

    comp = compare_rankings(ko, ko_m, top_n=15)
    plot_reaction_envelope(sweep, ko.index[:3].tolist())
    plot_flux_trajectory(sweep_m, ko_m.index[:3].tolist(), metric="abs_max")
    plot_flux_trajectory(sweep, oe.index[:3].tolist(), metric="abs_min")
"""

from __future__ import annotations

import warnings
from typing import Optional, Sequence

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import linregress

from cobra import Model
from cobra.flux_analysis import flux_variability_analysis

try:
    import plotly.graph_objects as go
except ImportError:
    go = None  # type: ignore[assignment]


# ════════════════════════════════════════════════════════════════════════════
# Sweep functions
# ════════════════════════════════════════════════════════════════════════════

def pareto_fva_sweep(
    model: Model,
    biomass_rxn: str,
    product_rxn: str,
    n_points: int = 12,
    fraction_of_optimum: float = 0.9,
    reaction_list: Optional[Sequence[str]] = None,
    loopless: Optional[bool] = None,
    processes: Optional[int] = None,
) -> pd.DataFrame:
    """Walk the growth–product Pareto frontier, running FVA at each point.

    At each step the product exchange lower bound is raised, biomass is
    maximised, and FVA is run within *fraction_of_optimum* of that growth.
    This is structurally equivalent to FVSEOF (Park et al. 2012) with a
    configurable near-optimality tolerance.

    Parameters
    ----------
    model : cobra.Model
    biomass_rxn, product_rxn : str
        Reaction IDs for the biomass objective and product exchange.
    n_points : int
        Number of product-enforcement levels (0 to ~max).
    fraction_of_optimum : float
        FVA tolerance for the inner (biomass) objective.  0.9 means
        "flux space consistent with ≥ 90 % of max growth at this
        product level".
    reaction_list : list of str, optional
        Restrict FVA to these reactions (much faster on large GEMs).
    loopless : bool, optional
        Passed through to ``flux_variability_analysis``.
    processes : int, optional
        Number of parallel processes for FVA.  Passed through to
        ``flux_variability_analysis``.

    Returns
    -------
    pd.DataFrame
        Long-format table with one row per (reaction, product_level).
        Columns include ``product_fraction``, ``growth_fraction``,
        ``frontier_position`` (0 = max growth / no product, 1 = max
        product / no growth), ``min_flux``, ``max_flux``, ``midpoint``,
        ``range``, ``abs_max``, ``abs_min``, ``activity``.
        ``abs_min`` is the minimum absolute flux the reaction must carry
        (zero when the FVA range crosses zero).
    """
    # Reference points: unconstrained max growth and max product
    with model:
        model.objective = biomass_rxn
        max_growth = model.slim_optimize()
    with model:
        model.objective = product_rxn
        max_prod = model.slim_optimize()

    if np.isnan(max_prod) or max_prod < 1e-9:
        raise ValueError(
            f"Max product flux for {product_rxn} is zero or infeasible."
        )

    product_levels = np.linspace(0, max_prod * 0.99, n_points)
    records: list[dict] = []

    for level in product_levels:
        with model:
            model.reactions.get_by_id(product_rxn).lower_bound = level
            model.objective = biomass_rxn
            growth = model.slim_optimize()

            if np.isnan(growth):
                continue

            fva = flux_variability_analysis(
                model,
                reaction_list=reaction_list,
                fraction_of_optimum=fraction_of_optimum,
                loopless=loopless,
                processes=processes,
            )
            for rxn_id, row in fva.iterrows():
                lo, hi = row["minimum"], row["maximum"]
                if np.isnan(lo) or np.isnan(hi):
                    continue
                mid = (lo + hi) / 2
                rng = hi - lo
                am = max(abs(lo), abs(hi))
                a_min = min(abs(lo), abs(hi)) if lo * hi > 0 else 0.0
                records.append({
                    "reaction": rxn_id,
                    "product_level": level,
                    "product_fraction": level / max_prod,
                    "growth_rate": growth,
                    "growth_fraction": growth / max_growth if max_growth > 0 else 0,
                    "frontier_position": level / max_prod,
                    "min_flux": lo,
                    "max_flux": hi,
                    "midpoint": mid,
                    "range": rng,
                    "abs_max": am,
                    "abs_min": a_min,
                    "activity": abs(mid) + rng / 2,
                })

    df = pd.DataFrame(records)
    if df.empty:
        warnings.warn("No feasible points found during sweep.")
    return df


def pareto_fva_sweep_mirror(
    model: Model,
    biomass_rxn: str,
    product_rxn: str,
    n_points: int = 12,
    fraction_of_optimum: float = 0.9,
    reaction_list: Optional[Sequence[str]] = None,
    loopless: Optional[bool] = None,
    min_growth_frac: float = 0.0,
    processes: Optional[int] = None,
) -> pd.DataFrame:
    """Mirror sweep: constrain growth, maximise product, run FVA.

    Sweeps biomass lower bound from max growth down toward zero.  At each
    step, product is maximised and FVA is run within *fraction_of_optimum*
    of that max product.  This explores how the *product-optimal* polytope
    reshapes as growth is progressively sacrificed.

    No published method (FSEOF, FVSEOF, OptForce) uses product as the
    FVA reference objective along a continuous growth sweep.  The key
    output is the ``abs_max`` trajectory: which reactions the network
    *cannot route through* as it shifts toward product.

    Parameters
    ----------
    model : cobra.Model
    biomass_rxn, product_rxn : str
    n_points : int
    fraction_of_optimum : float
        FVA tolerance for the inner (product) objective.
    reaction_list : list of str, optional
    loopless : bool, optional
    min_growth_frac : float
        Lowest growth fraction to include (default 0.0).  Set to e.g.
        0.05 to avoid the degenerate polytope at zero growth.
    processes : int, optional
        Number of parallel processes for FVA.  Passed through to
        ``flux_variability_analysis``.

    Returns
    -------
    pd.DataFrame
        Same schema as :func:`pareto_fva_sweep` but with
        ``frontier_position`` running from 0 (max growth) to 1 (no
        growth / max product).
    """
    with model:
        model.objective = biomass_rxn
        max_growth = model.slim_optimize()
    with model:
        model.objective = product_rxn
        max_prod_unconstrained = model.slim_optimize()

    if np.isnan(max_growth) or max_growth < 1e-9:
        raise ValueError("Max growth is zero or infeasible.")

    # Sweep from max growth down toward zero (or min_growth_frac)
    growth_fracs = np.linspace(1.0, min_growth_frac, n_points)
    growth_levels = growth_fracs * max_growth
    records: list[dict] = []

    for g_level, g_frac in zip(growth_levels, growth_fracs):
        with model:
            model.reactions.get_by_id(biomass_rxn).lower_bound = g_level
            model.objective = product_rxn
            max_prod = model.slim_optimize()

            if np.isnan(max_prod):
                continue

            fva = flux_variability_analysis(
                model,
                reaction_list=reaction_list,
                fraction_of_optimum=fraction_of_optimum,
                loopless=loopless,
                processes=processes,
            )
            for rxn_id, row in fva.iterrows():
                lo, hi = row["minimum"], row["maximum"]
                if np.isnan(lo) or np.isnan(hi):
                    continue
                mid = (lo + hi) / 2
                rng = hi - lo
                am = max(abs(lo), abs(hi))
                a_min = min(abs(lo), abs(hi)) if lo * hi > 0 else 0.0
                records.append({
                    "reaction": rxn_id,
                    "growth_level": g_level,
                    "growth_fraction": g_frac,
                    "product_flux": max_prod,
                    "product_fraction": (
                        max_prod / max_prod_unconstrained
                        if max_prod_unconstrained > 0 else 0
                    ),
                    # frontier_position: 0 = pure growth, 1 = pure product
                    "frontier_position": 1.0 - g_frac,
                    "min_flux": lo,
                    "max_flux": hi,
                    "midpoint": mid,
                    "range": rng,
                    "abs_max": am,
                    "abs_min": a_min,
                    "activity": abs(mid) + rng / 2,
                })

    df = pd.DataFrame(records)
    if df.empty:
        warnings.warn("No feasible points found during mirror sweep.")
    return df


# ════════════════════════════════════════════════════════════════════════════
# Scoring / ranking
# ════════════════════════════════════════════════════════════════════════════

def rank_knockout_candidates(
    sweep_df: pd.DataFrame,
    high_frac: float = 0.7,
    pin_tol: float = 1e-4,
    metric: str = "abs_max",
) -> pd.DataFrame:
    """Rank reactions by knockout / attenuation potential.

    A good knockout candidate is active somewhere along the frontier but
    collapses to near-zero at high product demand.  Works with output
    from either :func:`pareto_fva_sweep` or :func:`pareto_fva_sweep_mirror`.

    Parameters
    ----------
    sweep_df : pd.DataFrame
        Output of a sweep function.
    high_frac : float
        Frontier position above which a reaction is evaluated for
        "pinned" status.  Uses ``frontier_position`` if present,
        otherwise ``product_fraction``.
    pin_tol : float
        Threshold below which a reaction is considered pinned at zero.
    metric : str
        ``"abs_max"`` (recommended) or ``"activity"``.

    Returns
    -------
    pd.DataFrame
        Indexed by reaction, sorted by ``knockout_score`` descending.
        Includes ``peak_value``, ``peak_frontier_pos``,
        ``high_product_value``, ``pinned_at_high_product``,
        ``knockout_score``.
    """
    # Use frontier_position if available, fall back to product_fraction
    pos_col = (
        "frontier_position"
        if "frontier_position" in sweep_df.columns
        else "product_fraction"
    )

    grp = sweep_df.groupby("reaction")

    peak = grp[metric].max()

    # Locate the frontier position where peak occurs
    idx_at_peak = grp[metric].idxmax()
    peak_pos = sweep_df.loc[idx_at_peak, pos_col].values
    peak_pos_series = pd.Series(peak_pos, index=peak.index, name="peak_frontier_pos")

    # Activity in the high-product regime
    high = sweep_df[sweep_df[pos_col] >= high_frac]
    if high.empty:
        warnings.warn(
            f"No sweep points have {pos_col} >= {high_frac}. "
            f"Lower high_frac or increase n_points."
        )
        high_val = pd.Series(0.0, index=peak.index)
    else:
        high_val = high.groupby("reaction")[metric].max().reindex(peak.index, fill_value=0.0)

    out = pd.DataFrame({
        "peak_value": peak,
        "peak_frontier_pos": peak_pos_series,
        "high_product_value": high_val,
    })
    out["pinned_at_high_product"] = out["high_product_value"] < pin_tol
    out["knockout_score"] = out["peak_value"] - out["high_product_value"]
    return out.sort_values("knockout_score", ascending=False)


def rank_overexpression_candidates(
    sweep_df: pd.DataFrame,
    high_frac: float = 0.7,
    method: str = "q_slope",
) -> pd.DataFrame:
    """Rank reactions by overexpression potential.

    Identifies reactions whose flux magnitude increases as more product
    is demanded, with tight FVA range at high product (little routing
    slack).  Works with either sweep direction.

    Parameters
    ----------
    sweep_df : pd.DataFrame
        Output of a sweep function.
    high_frac : float
        Frontier position above which to evaluate tightness.
    method : str
        ``"fvseof"`` — exact reproduction of the Park et al. 2012 method.
        Filters for reactions with positive qslope (linear regression of
        Vavg on frontier_position), ranks by qslope magnitude, and
        uses smaller l_sol (FVA range) as a tiebreaker.
        ``"q_slope"`` — enhanced variant of FVSEOF.  Same Vavg regression,
        but combines slope, R², and tightness (1/range) into a single
        composite score: ``max(qslope, 0) × R² × (1 / range)``.
        ``"abs_min_slope"`` — linear regression of abs_min on frontier
        position.  Identifies reactions the network is *forced* to route
        through at high product demand (abs_min > 0 means the FVA range
        doesn't cross zero, so the reaction must carry flux).
        ``"correlation"`` — Pearson correlation of midpoint with
        frontier_position, weighted by magnitude and tightness.

    Returns
    -------
    pd.DataFrame
        Indexed by reaction, sorted by ``overexpress_score`` descending.
    """
    pos_col = (
        "frontier_position"
        if "frontier_position" in sweep_df.columns
        else "product_fraction"
    )

    if method == "fvseof":
        return _rank_oe_fvseof(sweep_df, pos_col, high_frac)
    elif method == "q_slope":
        return _rank_oe_qslope(sweep_df, pos_col, high_frac)
    elif method == "abs_min_slope":
        return _rank_oe_abs_min_slope(sweep_df, pos_col, high_frac)
    elif method == "correlation":
        return _rank_oe_correlation(sweep_df, pos_col, high_frac)
    else:
        raise ValueError(
            f"Unknown method {method!r}; use 'fvseof', 'q_slope', "
            f"'abs_min_slope', or 'correlation'."
        )


def _rank_oe_fvseof(
    sweep_df: pd.DataFrame,
    pos_col: str,
    high_frac: float,
) -> pd.DataFrame:
    """Exact reproduction of Park et al. 2012 FVSEOF scoring.

    Vavg = (FVA_max + FVA_min) / 2 (midpoint).
    l_sol = FVA_max - FVA_min (range / flux capacity).
    qslope = slope of linear regression of Vavg on enforced production rate.

    Candidates are filtered to positive qslope only, then ranked by
    qslope descending with smaller l_sol as a tiebreaker (reactions with
    tighter FVA ranges are preferred).
    """
    records = []
    for rxn_id, grp in sweep_df.groupby("reaction"):
        g = grp.sort_values(pos_col)
        x = g[pos_col].values
        y = g["midpoint"].values

        if len(x) < 3 or np.std(y) < 1e-9:
            records.append({
                "reaction": rxn_id, "q_slope": 0.0,
                "l_sol_at_high": np.inf, "overexpress_score": 0.0,
            })
            continue

        res = linregress(x, y)
        q_slope = res.slope

        high = g[g[pos_col] >= high_frac]
        l_sol_high = high["range"].mean() if len(high) > 0 else np.inf

        # Paper: only positive qslope reactions are candidates
        score = max(q_slope, 0.0)

        records.append({
            "reaction": rxn_id,
            "q_slope": q_slope,
            "l_sol_at_high": l_sol_high,
            "overexpress_score": score,
        })

    return (
        pd.DataFrame(records)
        .set_index("reaction")
        .sort_values(
            ["overexpress_score", "l_sol_at_high"],
            ascending=[False, True],
        )
    )


def _rank_oe_qslope(
    sweep_df: pd.DataFrame,
    pos_col: str,
    high_frac: float,
) -> pd.DataFrame:
    """Enhanced FVSEOF variant: Vavg regression with composite scoring.

    Same regression as the original paper (midpoint/Vavg on frontier
    position) but combines slope, R², and tightness into a single score:
    ``max(qslope, 0) × R² × (1 / range_at_high)``.
    """
    records = []
    for rxn_id, grp in sweep_df.groupby("reaction"):
        g = grp.sort_values(pos_col)
        x = g[pos_col].values
        y = g["midpoint"].values

        if len(x) < 3 or np.std(y) < 1e-9:
            records.append({
                "reaction": rxn_id, "q_slope": 0.0, "r_squared": 0.0,
                "midpoint_at_high": 0.0, "range_at_high": np.inf,
                "overexpress_score": 0.0,
            })
            continue

        res = linregress(x, y)
        q_slope = res.slope
        r_sq = res.rvalue ** 2

        high = g[g[pos_col] >= high_frac]
        midpoint_high = high["midpoint"].mean() if len(high) > 0 else 0.0
        range_high = high["range"].mean() if len(high) > 0 else np.inf

        # Tightness: prefer narrow FVA range at high product
        tightness = 1.0 / (range_high + 1e-6)

        # Only reward *positive* slope (flux increases with product)
        score = max(q_slope, 0.0) * r_sq * tightness

        records.append({
            "reaction": rxn_id,
            "q_slope": q_slope,
            "r_squared": r_sq,
            "midpoint_at_high": midpoint_high,
            "range_at_high": range_high,
            "overexpress_score": score,
        })

    return (
        pd.DataFrame(records)
        .set_index("reaction")
        .sort_values("overexpress_score", ascending=False)
    )


def _rank_oe_abs_min_slope(
    sweep_df: pd.DataFrame,
    pos_col: str,
    high_frac: float,
) -> pd.DataFrame:
    """Linear regression of abs_min on frontier position.

    abs_min is the minimum absolute flux a reaction must carry (zero when
    the FVA range crosses zero).  A positive slope means the reaction is
    increasingly *forced* to be active as product demand rises — a
    stronger signal for overexpression targets than abs_max, which only
    shows what the reaction *can* do.
    """
    records = []
    for rxn_id, grp in sweep_df.groupby("reaction"):
        g = grp.sort_values(pos_col)
        x = g[pos_col].values
        y = g["abs_min"].values

        if len(x) < 3 or np.std(y) < 1e-9:
            records.append({
                "reaction": rxn_id, "abs_min_slope": 0.0,
                "r_squared": 0.0, "abs_min_at_high": 0.0,
                "range_at_high": np.inf, "overexpress_score": 0.0,
            })
            continue

        res = linregress(x, y)
        slope = res.slope
        r_sq = res.rvalue ** 2

        high = g[g[pos_col] >= high_frac]
        abs_min_high = high["abs_min"].mean() if len(high) > 0 else 0.0
        range_high = high["range"].mean() if len(high) > 0 else np.inf

        tightness = 1.0 / (range_high + 1e-6)
        score = max(slope, 0.0) * r_sq * tightness

        records.append({
            "reaction": rxn_id,
            "abs_min_slope": slope,
            "r_squared": r_sq,
            "abs_min_at_high": abs_min_high,
            "range_at_high": range_high,
            "overexpress_score": score,
        })

    return (
        pd.DataFrame(records)
        .set_index("reaction")
        .sort_values("overexpress_score", ascending=False)
    )


def _rank_oe_correlation(
    sweep_df: pd.DataFrame,
    pos_col: str,
    high_frac: float,
    tol: float = 1e-6,
) -> pd.DataFrame:
    """Correlation-based: signed Pearson r of midpoint with frontier position.

    Unlike the original conversation code, this uses *signed* correlation
    so that reactions whose flux *decreases* with product are NOT scored
    as overexpression targets.
    """
    records = []
    for rxn_id, grp in sweep_df.groupby("reaction"):
        g = grp.sort_values(pos_col)

        if g["midpoint"].std() < tol:
            corr = 0.0
        else:
            corr = g["midpoint"].corr(g[pos_col])

        high = g[g[pos_col] >= high_frac]
        max_abs_mid = g["midpoint"].abs().max()
        mean_range_high = high["range"].mean() if len(high) > 0 else np.inf

        # Only reward positive correlation (flux increases with product).
        # Negative corr means flux *decreases* — that's a KO signal.
        score = (
            max(corr, 0.0)
            * max_abs_mid
            / (mean_range_high + tol)
        )

        records.append({
            "reaction": rxn_id,
            "midpoint_product_corr": corr,
            "max_abs_midpoint": max_abs_mid,
            "mean_range_high_product": mean_range_high,
            "overexpress_score": score,
        })

    return (
        pd.DataFrame(records)
        .set_index("reaction")
        .sort_values("overexpress_score", ascending=False)
    )


# ════════════════════════════════════════════════════════════════════════════
# Comparison
# ════════════════════════════════════════════════════════════════════════════

def compare_rankings(
    ranking_a: pd.DataFrame,
    ranking_b: pd.DataFrame,
    score_col: str = "knockout_score",
    top_n: int = 15,
    labels: tuple[str, str] = ("original", "mirror"),
) -> pd.DataFrame:
    """Cross-reference the top-N from two ranking tables.

    Parameters
    ----------
    ranking_a, ranking_b : pd.DataFrame
        Output of a ``rank_*`` function, indexed by reaction.
    score_col : str
        Column to use for ranking.
    top_n : int
    labels : tuple of str
        Names for the two rankings.

    Returns
    -------
    pd.DataFrame
        One row per reaction appearing in either top-N, with boolean
        membership and scores from both rankings.
    """
    top_a = set(ranking_a.nlargest(top_n, score_col).index)
    top_b = set(ranking_b.nlargest(top_n, score_col).index)
    union = sorted(top_a | top_b)

    rows = []
    for rxn in union:
        rows.append({
            "reaction": rxn,
            f"in_{labels[0]}_top{top_n}": rxn in top_a,
            f"in_{labels[1]}_top{top_n}": rxn in top_b,
            f"{labels[0]}_{score_col}": (
                ranking_a.loc[rxn, score_col] if rxn in ranking_a.index else np.nan
            ),
            f"{labels[1]}_{score_col}": (
                ranking_b.loc[rxn, score_col] if rxn in ranking_b.index else np.nan
            ),
            "in_both": rxn in top_a and rxn in top_b,
        })
    return pd.DataFrame(rows).set_index("reaction")


# ════════════════════════════════════════════════════════════════════════════
# Plotting
# ════════════════════════════════════════════════════════════════════════════

def plot_reaction_envelope(
    sweep_df: pd.DataFrame,
    reaction_ids: str | list[str],
    x_col: str | None = None,
    ax: plt.Axes | None = None,
    title: str | None = None,
) -> plt.Axes:
    """Plot FVA envelope(s) along the Pareto frontier.

    Shaded band between min and max flux, solid line at midpoint.

    Parameters
    ----------
    sweep_df : pd.DataFrame
        Output of either sweep function.
    reaction_ids : str or list of str
    x_col : str, optional
        Column for x-axis.  Defaults to ``frontier_position`` if
        present, otherwise ``product_fraction``.
    ax : matplotlib Axes, optional
    title : str, optional

    Returns
    -------
    matplotlib Axes
    """
    if isinstance(reaction_ids, str):
        reaction_ids = [reaction_ids]
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 5))
    if x_col is None:
        x_col = (
            "frontier_position"
            if "frontier_position" in sweep_df.columns
            else "product_fraction"
        )

    for rxn_id in reaction_ids:
        sub = sweep_df[sweep_df["reaction"] == rxn_id].sort_values(x_col)
        if sub.empty:
            warnings.warn(f"Reaction {rxn_id!r} not found in sweep data.")
            continue
        (line,) = ax.plot(sub[x_col], sub["midpoint"], "o-", label=rxn_id, markersize=4)
        ax.fill_between(
            sub[x_col], sub["min_flux"], sub["max_flux"],
            alpha=0.2, color=line.get_color(),
        )

    ax.axhline(0, color="k", linewidth=0.5)

    # Axis labels
    if x_col == "frontier_position":
        ax.set_xlabel("Frontier position (0 = max growth, 1 = max product)")
    elif x_col == "product_fraction":
        ax.set_xlabel("Product fraction (of theoretical max)")
    elif x_col == "growth_fraction":
        ax.set_xlabel("Growth fraction (of max)")
    else:
        ax.set_xlabel(x_col)

    ax.set_ylabel("Flux (mmol / gDW / hr)")
    ax.set_title(title or "FVA envelope along Pareto frontier")
    ax.legend(fontsize=9)
    return ax


def plot_flux_trajectory(
    sweep_df: pd.DataFrame,
    reaction_ids: str | list[str],
    metric: str = "abs_max",
    x_col: str | None = None,
    ax: plt.Axes | None = None,
    title: str | None = None,
) -> plt.Axes:
    """Plot a flux metric trajectory for selected reactions.

    Parameters
    ----------
    sweep_df : pd.DataFrame
    reaction_ids : str or list of str
    metric : str
        Column to plot on the y-axis.  ``"abs_max"`` (default) shows the
        peak achievable flux magnitude — useful for knockout candidates
        (mirror sweep).  ``"abs_min"`` shows the minimum flux the reaction
        *must* carry — useful for overexpression candidates (original
        sweep).
    x_col : str, optional
    ax : matplotlib Axes, optional
    title : str, optional

    Returns
    -------
    matplotlib Axes
    """
    if isinstance(reaction_ids, str):
        reaction_ids = [reaction_ids]
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 5))
    if x_col is None:
        x_col = (
            "frontier_position"
            if "frontier_position" in sweep_df.columns
            else "product_fraction"
        )

    y_labels = {
        "abs_max": "|Flux| max achievable (mmol / gDW / hr)",
        "abs_min": "|Flux| min required (mmol / gDW / hr)",
    }

    for rxn_id in reaction_ids:
        sub = sweep_df[sweep_df["reaction"] == rxn_id].sort_values(x_col)
        if sub.empty:
            continue
        ax.plot(sub[x_col], sub[metric], "o-", label=rxn_id, markersize=4)

    ax.axhline(0, color="k", linewidth=0.5)
    if x_col == "frontier_position":
        ax.set_xlabel("Frontier position (0 = max growth, 1 = max product)")
    else:
        ax.set_xlabel(x_col)
    ax.set_ylabel(y_labels.get(metric, metric))
    ax.set_title(title or f"{metric} trajectory along Pareto frontier")
    ax.legend(fontsize=9)
    return ax


def plot_abs_max_trajectory(
    sweep_df: pd.DataFrame,
    reaction_ids: str | list[str],
    x_col: str | None = None,
    ax: plt.Axes | None = None,
    title: str | None = None,
) -> plt.Axes:
    """Plot abs_max trajectory.  Wrapper for :func:`plot_flux_trajectory`."""
    return plot_flux_trajectory(
        sweep_df, reaction_ids, metric="abs_max", x_col=x_col, ax=ax, title=title,
    )


# ════════════════════════════════════════════════════════════════════════════
# MUST sets (OptForce-style classification)
# ════════════════════════════════════════════════════════════════════════════

def _resolve_position_col(df: pd.DataFrame, position_col: str | None) -> str:
    """Return the frontier-position column to use."""
    if position_col is not None:
        return position_col
    if "frontier_position" in df.columns:
        return "frontier_position"
    return "product_fraction"


def _classify_must_set(
    wt_min: float,
    wt_max: float,
    wt_abs_max: float,
    op_min: float,
    op_max: float,
    op_abs_max: float,
    pin_tol: float,
) -> tuple[str, float]:
    """Classify a single reaction into a MUST set and compute the gap.

    Returns ``(must_set, gap)`` where *gap* is the signed distance
    between the two FVA intervals (positive when the overproducing
    range lies above the wild-type range, negative when below, zero
    when the ranges overlap).
    """
    # Signed interval distance (works for all categories)
    if op_min > wt_max:
        gap = op_min - wt_max
    elif op_max < wt_min:
        gap = op_max - wt_min
    else:
        gap = 0.0

    # Classification (MUSTX checked first — overrides MUSTU/MUSTL)
    if op_abs_max < pin_tol and wt_abs_max > pin_tol:
        return "MUSTX", gap
    if op_min > wt_max:
        return "MUSTU", gap
    if op_max < wt_min:
        return "MUSTL", gap
    return "OVERLAP", gap


def extract_must_sets(
    sweep_df: pd.DataFrame,
    wt_threshold: float = 0.0,
    overprod_threshold: float = 1.0,
    pin_tol: float = 1e-4,
    position_col: str | None = None,
) -> pd.DataFrame:
    """Classify reactions into OptForce-style MUST sets.

    Compares FVA ranges at two points on the Pareto frontier — a
    "wild-type" reference and an "overproducing" regime — and labels
    each reaction as MUSTU (must increase), MUSTL (must decrease),
    MUSTX (must go to zero), or OVERLAP (ranges overlap).

    This approximates the MUST set analysis from OptForce (Ranganathan
    et al. 2010, PLoS Comput Biol 6(4):e1000744) using two points on
    an existing Pareto sweep rather than requiring separate FVA runs.

    Parameters
    ----------
    sweep_df : pd.DataFrame
        Output of :func:`pareto_fva_sweep` or
        :func:`pareto_fva_sweep_mirror`.
    wt_threshold : float
        Frontier position for the wild-type reference (default 0.0,
        i.e. pure growth).
    overprod_threshold : float
        Frontier position for the overproducing regime (default 1.0,
        i.e. pure product).
    pin_tol : float
        Threshold below which ``abs_max`` is considered zero for MUSTX
        classification.
    position_col : str, optional
        Column to use as frontier position.  Defaults to
        ``frontier_position`` if present, otherwise ``product_fraction``.

    Returns
    -------
    pd.DataFrame
        Indexed by reaction with columns ``wt_min``, ``wt_max``,
        ``overprod_min``, ``overprod_max``, ``must_set`` (categorical:
        MUSTU, MUSTL, MUSTX, OVERLAP), and ``gap`` (signed distance
        between ranges — positive for MUSTU, negative for MUSTL).
    """
    if sweep_df.empty:
        warnings.warn("Sweep DataFrame is empty; returning empty MUST sets.")
        return pd.DataFrame(
            columns=["wt_min", "wt_max", "overprod_min", "overprod_max",
                     "must_set", "gap"],
        )

    pos_col = _resolve_position_col(sweep_df, position_col)
    positions = sweep_df[pos_col].unique()

    wt_pos = positions[np.argmin(np.abs(positions - wt_threshold))]
    op_pos = positions[np.argmin(np.abs(positions - overprod_threshold))]

    if abs(wt_pos - wt_threshold) > 0.15:
        warnings.warn(
            f"Nearest sweep point to wt_threshold={wt_threshold} is at "
            f"{pos_col}={wt_pos:.3f} (distance {abs(wt_pos - wt_threshold):.3f}). "
            f"Consider increasing n_points in the sweep."
        )
    if abs(op_pos - overprod_threshold) > 0.15:
        warnings.warn(
            f"Nearest sweep point to overprod_threshold={overprod_threshold} is at "
            f"{pos_col}={op_pos:.3f} (distance {abs(op_pos - overprod_threshold):.3f}). "
            f"Consider increasing n_points in the sweep."
        )

    wt_data = sweep_df[sweep_df[pos_col] == wt_pos].set_index("reaction")
    op_data = sweep_df[sweep_df[pos_col] == op_pos].set_index("reaction")

    all_rxns = wt_data.index.union(op_data.index)
    records = []
    for rxn in all_rxns:
        if rxn in wt_data.index:
            wt_row = wt_data.loc[rxn]
            w_min, w_max, w_am = wt_row["min_flux"], wt_row["max_flux"], wt_row["abs_max"]
        else:
            w_min, w_max, w_am = 0.0, 0.0, 0.0

        if rxn in op_data.index:
            op_row = op_data.loc[rxn]
            o_min, o_max, o_am = op_row["min_flux"], op_row["max_flux"], op_row["abs_max"]
        else:
            o_min, o_max, o_am = 0.0, 0.0, 0.0

        must_set, gap = _classify_must_set(w_min, w_max, w_am, o_min, o_max, o_am, pin_tol)
        records.append({
            "reaction": rxn,
            "wt_min": w_min,
            "wt_max": w_max,
            "overprod_min": o_min,
            "overprod_max": o_max,
            "must_set": must_set,
            "gap": gap,
        })

    return pd.DataFrame(records).set_index("reaction")


def must_sets_along_frontier(
    sweep_df: pd.DataFrame,
    wt_threshold: float = 0.0,
    pin_tol: float = 1e-4,
    position_col: str | None = None,
) -> pd.DataFrame:
    """Classify reactions into MUST sets at every point along the frontier.

    Runs the same classification as :func:`extract_must_sets` at each
    unique frontier position in the sweep, always comparing against the
    wild-type reference point.  The result is a long-format DataFrame
    showing where along the frontier each reaction transitions between
    MUST categories — a continuous trajectory rather than the binary
    comparison of the original OptForce method.

    Parameters
    ----------
    sweep_df : pd.DataFrame
        Output of :func:`pareto_fva_sweep` or
        :func:`pareto_fva_sweep_mirror`.
    wt_threshold : float
        Frontier position for the wild-type reference (default 0.0).
    pin_tol : float
        Threshold below which ``abs_max`` is considered zero for MUSTX.
    position_col : str, optional
        Column to use as frontier position.  Defaults to
        ``frontier_position`` if present, otherwise ``product_fraction``.

    Returns
    -------
    pd.DataFrame
        Long-format with columns ``reaction``, ``frontier_position``,
        ``wt_min``, ``wt_max``, ``test_min``, ``test_max``,
        ``must_set``, ``gap``.
    """
    if sweep_df.empty:
        warnings.warn("Sweep DataFrame is empty; returning empty trajectory.")
        return pd.DataFrame(
            columns=["reaction", "frontier_position", "wt_min", "wt_max",
                     "test_min", "test_max", "must_set", "gap"],
        )

    pos_col = _resolve_position_col(sweep_df, position_col)
    positions = sorted(sweep_df[pos_col].unique())

    wt_pos = positions[np.argmin(np.abs(np.array(positions) - wt_threshold))]
    wt_data = sweep_df[sweep_df[pos_col] == wt_pos].set_index("reaction")

    records: list[dict] = []
    for fp in positions:
        test_data = sweep_df[sweep_df[pos_col] == fp].set_index("reaction")
        all_rxns = wt_data.index.union(test_data.index)

        for rxn in all_rxns:
            if rxn in wt_data.index:
                wt_row = wt_data.loc[rxn]
                w_min, w_max, w_am = wt_row["min_flux"], wt_row["max_flux"], wt_row["abs_max"]
            else:
                w_min, w_max, w_am = 0.0, 0.0, 0.0

            if rxn in test_data.index:
                t_row = test_data.loc[rxn]
                t_min, t_max, t_am = t_row["min_flux"], t_row["max_flux"], t_row["abs_max"]
            else:
                t_min, t_max, t_am = 0.0, 0.0, 0.0

            must_set, gap = _classify_must_set(w_min, w_max, w_am, t_min, t_max, t_am, pin_tol)
            records.append({
                "reaction": rxn,
                "frontier_position": fp,
                "wt_min": w_min,
                "wt_max": w_max,
                "test_min": t_min,
                "test_max": t_max,
                "must_set": must_set,
                "gap": gap,
            })

    return pd.DataFrame(records)


# ════════════════════════════════════════════════════════════════════════════
# Utilities
# ════════════════════════════════════════════════════════════════════════════

def drop_objective_reactions(
    ranking_df: pd.DataFrame,
    *reaction_ids: str,
) -> pd.DataFrame:
    """Remove objective reactions from a ranking table.

    The biomass and product reactions trivially dominate knockout and
    overexpression rankings (the product exchange always has the highest
    positive slope; the biomass reaction always has the highest negative
    slope).  Call this after ranking to focus on actionable targets.

    Parameters
    ----------
    ranking_df : pd.DataFrame
        Output of a ``rank_*`` function, indexed by reaction.
    *reaction_ids : str
        Reaction IDs to drop (typically biomass and product exchange).

    Returns
    -------
    pd.DataFrame
        Copy with the specified reactions removed.
    """
    to_drop = set(reaction_ids) & set(ranking_df.index)
    return ranking_df.drop(index=to_drop)


# ════════════════════════════════════════════════════════════════════════════
# Plotly plotting
# ════════════════════════════════════════════════════════════════════════════

def _default_x_col(sweep_df: pd.DataFrame, x_col: str | None) -> str:
    if x_col is not None:
        return x_col
    if "frontier_position" in sweep_df.columns:
        return "frontier_position"
    return "product_fraction"


def _x_axis_label(x_col: str) -> str:
    if x_col == "frontier_position":
        return "Frontier position (0 = max growth, 1 = max product)"
    if x_col == "product_fraction":
        return "Product fraction (of theoretical max)"
    if x_col == "growth_fraction":
        return "Growth fraction (of max)"
    return x_col


_PLOTLY_COLORS = [
    "rgba(55,128,191,1)",
    "rgba(219,64,82,1)",
    "rgba(50,171,96,1)",
    "rgba(255,144,14,1)",
    "rgba(128,0,128,1)",
    "rgba(0,128,128,1)",
    "rgba(219,148,35,1)",
    "rgba(128,128,128,1)",
]


def plot_reaction_envelope_plotly(
    sweep_df: pd.DataFrame,
    reaction_ids: str | list[str],
    x_col: str | None = None,
    title: str | None = None,
) -> "go.Figure":
    """Interactive Plotly version of :func:`plot_reaction_envelope`.

    Shaded band between min and max flux, solid line at midpoint.
    Hover text shows flux details.

    Parameters
    ----------
    sweep_df : pd.DataFrame
        Output of either sweep function.
    reaction_ids : str or list of str
    x_col : str, optional
    title : str, optional

    Returns
    -------
    plotly.graph_objects.Figure
    """
    if go is None:
        raise ImportError("Plotly is required for plot_reaction_envelope_plotly.")

    if isinstance(reaction_ids, str):
        reaction_ids = [reaction_ids]
    x_col = _default_x_col(sweep_df, x_col)

    fig = go.Figure()

    for idx, rxn_id in enumerate(reaction_ids):
        sub = sweep_df[sweep_df["reaction"] == rxn_id].sort_values(x_col)
        if sub.empty:
            warnings.warn(f"Reaction {rxn_id!r} not found in sweep data.")
            continue

        color = _PLOTLY_COLORS[idx % len(_PLOTLY_COLORS)]
        fill_color = color.replace(",1)", ",0.15)")

        hover = [
            f"<b>{rxn_id}</b><br>"
            f"{x_col}={x:.3f}<br>"
            f"midpoint={mid:.4f}<br>"
            f"min={mn:.4f}, max={mx:.4f}<br>"
            f"range={mx - mn:.4f}"
            for x, mid, mn, mx in zip(
                sub[x_col], sub["midpoint"], sub["min_flux"], sub["max_flux"],
            )
        ]

        # Upper bound (no fill yet)
        fig.add_trace(go.Scatter(
            x=sub[x_col], y=sub["max_flux"],
            mode="lines", line=dict(width=0),
            legendgroup=rxn_id,
            showlegend=False, hoverinfo="skip",
        ))
        # Lower bound with fill to upper
        fig.add_trace(go.Scatter(
            x=sub[x_col], y=sub["min_flux"],
            mode="lines", line=dict(width=0),
            fill="tonexty", fillcolor=fill_color,
            legendgroup=rxn_id,
            showlegend=False, hoverinfo="skip",
        ))
        # Midpoint line
        fig.add_trace(go.Scatter(
            x=sub[x_col], y=sub["midpoint"],
            mode="lines+markers",
            marker=dict(size=5), line=dict(color=color),
            name=rxn_id,
            legendgroup=rxn_id,
            hovertext=hover, hoverinfo="text",
        ))

    fig.add_hline(y=0, line=dict(color="black", width=0.5))
    fig.update_layout(
        title=title or "FVA envelope along Pareto frontier",
        xaxis_title=_x_axis_label(x_col),
        yaxis_title="Flux (mmol / gDW / hr)",
        width=900, height=500,
        margin=dict(l=60, r=20, t=60, b=50),
    )
    return fig


def plot_flux_trajectory_plotly(
    sweep_df: pd.DataFrame,
    reaction_ids: str | list[str],
    metric: str = "abs_max",
    x_col: str | None = None,
    title: str | None = None,
) -> "go.Figure":
    """Interactive Plotly version of :func:`plot_flux_trajectory`.

    Parameters
    ----------
    sweep_df : pd.DataFrame
    reaction_ids : str or list of str
    metric : str
        Column to plot (``"abs_max"`` or ``"abs_min"``).
    x_col : str, optional
    title : str, optional

    Returns
    -------
    plotly.graph_objects.Figure
    """
    if go is None:
        raise ImportError("Plotly is required for plot_flux_trajectory_plotly.")

    if isinstance(reaction_ids, str):
        reaction_ids = [reaction_ids]
    x_col = _default_x_col(sweep_df, x_col)

    y_labels = {
        "abs_max": "|Flux| max achievable (mmol / gDW / hr)",
        "abs_min": "|Flux| min required (mmol / gDW / hr)",
    }

    fig = go.Figure()

    for idx, rxn_id in enumerate(reaction_ids):
        sub = sweep_df[sweep_df["reaction"] == rxn_id].sort_values(x_col)
        if sub.empty:
            continue

        color = _PLOTLY_COLORS[idx % len(_PLOTLY_COLORS)]
        hover = [
            f"<b>{rxn_id}</b><br>"
            f"{x_col}={x:.3f}<br>"
            f"{metric}={val:.4f}"
            for x, val in zip(sub[x_col], sub[metric])
        ]

        fig.add_trace(go.Scatter(
            x=sub[x_col], y=sub[metric],
            mode="lines+markers",
            marker=dict(size=5), line=dict(color=color),
            name=rxn_id,
            hovertext=hover, hoverinfo="text",
        ))

    fig.add_hline(y=0, line=dict(color="black", width=0.5))
    fig.update_layout(
        title=title or f"{metric} trajectory along Pareto frontier",
        xaxis_title=_x_axis_label(x_col),
        yaxis_title=y_labels.get(metric, metric),
        width=900, height=500,
        margin=dict(l=60, r=20, t=60, b=50),
    )
    return fig


def plot_abs_max_trajectory_plotly(
    sweep_df: pd.DataFrame,
    reaction_ids: str | list[str],
    x_col: str | None = None,
    title: str | None = None,
) -> "go.Figure":
    """Plot abs_max trajectory.  Wrapper for :func:`plot_flux_trajectory_plotly`."""
    return plot_flux_trajectory_plotly(
        sweep_df, reaction_ids, metric="abs_max", x_col=x_col, title=title,
    )


__all__ = [
    "pareto_fva_sweep",
    "pareto_fva_sweep_mirror",
    "rank_knockout_candidates",
    "rank_overexpression_candidates",
    "compare_rankings",
    "extract_must_sets",
    "must_sets_along_frontier",
    "plot_reaction_envelope",
    "plot_flux_trajectory",
    "plot_abs_max_trajectory",
    "plot_reaction_envelope_plotly",
    "plot_flux_trajectory_plotly",
    "plot_abs_max_trajectory_plotly",
    "drop_objective_reactions",
]
