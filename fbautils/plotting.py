"""
plotting.py — Plotly visualizations for FBA flux analysis.

All functions take a pandas DataFrame (output of ``flux_analysis``
functions) and return a ``plotly.graph_objects.Figure``.  Call
``fig.show()`` in a notebook cell or let Jupyter auto-display by
returning the figure as the cell's last expression.

Usage:
    import fbautils

    df = fbautils.boundary_flows(model, solution, "BIOMASS")
    fig = fbautils.plot_boundary_sankey(df)
    fig.show()

    bp = fbautils.branch_point_flows(model, solution, "pyr_c")
    fbautils.plot_branch_waterfall(bp)
"""

import pandas as pd
import plotly.graph_objects as go

from .flux_analysis import ELEMENT_COLORS


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _has_elements(df):
    """Return True if the DataFrame contains element-level data."""
    return "element" in df.columns


def _flow_column(df):
    """Return the name of the flow value column."""
    if "atom_flow" in df.columns:
        return "atom_flow"
    return "flow"


# ---------------------------------------------------------------------------
# plot_boundary_sankey
# ---------------------------------------------------------------------------

def plot_boundary_sankey(df, elements=None, title="Boundary Element Flows"):
    """Sankey diagram of model boundary flows.

    Parameters:
        df:       DataFrame from ``boundary_flows(by_element=True)``.
        elements: Optional list of element symbols to display
                  (e.g. ``["C", "N"]``).
        title:    Figure title.

    Returns:
        plotly.graph_objects.Figure
    """
    sub = df[df["element"].isin(elements)] if elements else df
    agg = sub.groupby(
        ["metabolite", "direction", "element"],
    )["atom_flow"].sum().reset_index()

    uptake_mets = sorted(
        agg.loc[agg.direction == "uptake", "metabolite"].unique(),
    )
    # combine biomass / biomass (residual) / secretion on the output side
    output_mets = sorted(
        agg.loc[agg.direction != "uptake", "metabolite"].unique(),
    )
    nodes = uptake_mets + ["Metabolism"] + output_mets
    idx = {n: i for i, n in enumerate(nodes)}
    mid = idx["Metabolism"]

    sources, targets, values, colors, hover = [], [], [], [], []
    for _, r in agg.iterrows():
        if r.direction == "uptake":
            sources.append(idx[r.metabolite])
            targets.append(mid)
        else:
            sources.append(mid)
            targets.append(idx[r.metabolite])
        values.append(r.atom_flow)
        colors.append(
            ELEMENT_COLORS.get(r.element, "rgba(128,128,128,0.5)"),
        )
        hover.append(f"{r.element}: {r.atom_flow:.3f} mmol\u00b7atoms/gDW/hr")

    fig = go.Figure(go.Sankey(
        node=dict(label=nodes, pad=15, thickness=20),
        link=dict(
            source=sources, target=targets, value=values,
            color=colors, label=hover,
        ),
    ))
    fig.update_layout(title_text=title, font_size=12, width=1000, height=600)
    return fig


# ---------------------------------------------------------------------------
# plot_branch_waterfall
# ---------------------------------------------------------------------------

def plot_branch_waterfall(df, title=None):
    """Waterfall chart for a metabolite branch point.

    Producing reactions step up, consuming reactions step down, ending
    at a residual bar (should be ~0 at steady state).

    Parameters:
        df:    DataFrame from ``branch_point_flows``.  Works with
               both element-level and compound-level output.
        title: Figure title.  Defaults to ``"Branch Point Waterfall"``.

    Returns:
        plotly.graph_objects.Figure
    """
    element_mode = _has_elements(df)
    flow_col = _flow_column(df)

    # aggregate by reaction
    group_cols = ["reaction", "reaction_name", "direction"]
    agg = df.groupby(group_cols)[flow_col].sum().reset_index()

    producers = agg[agg.direction == "producing"].sort_values(
        flow_col, ascending=False,
    )
    consumers = agg[agg.direction == "consuming"].sort_values(
        flow_col, ascending=True,
    )
    ordered = pd.concat([producers, consumers], ignore_index=True)

    labels = []
    values = []
    measures = []
    hover_texts = []

    for _, r in ordered.iterrows():
        labels.append(r.reaction_name)
        values.append(r[flow_col])
        measures.append("relative")

        if element_mode:
            rxn_elems = df[df.reaction == r.reaction]
            parts = [
                f"{row.element}: {row.atom_flow:+.3f}"
                for _, row in rxn_elems.iterrows()
            ]
            hover_texts.append("<br>".join(parts))
        else:
            hover_texts.append(f"{r.reaction}: {r[flow_col]:+.3f}")

    # residual
    residual = ordered[flow_col].sum()
    labels.append("Residual")
    values.append(residual)
    measures.append("total")
    hover_texts.append(f"Balance: {residual:.4f}")

    title = title or "Branch Point Waterfall"
    if element_mode:
        active = sorted(df["element"].unique())
        title = f"{title} ({', '.join(active)})"

    fig = go.Figure(go.Waterfall(
        x=labels, y=values, measure=measures,
        connector={"line": {"color": "rgba(0,0,0,0.3)", "width": 1}},
        increasing={"marker": {"color": "rgba(55, 128, 191, 0.8)"}},
        decreasing={"marker": {"color": "rgba(219, 64, 82, 0.8)"}},
        totals={"marker": {"color": "rgba(128, 128, 128, 0.6)"}},
        text=[f"{v:+.2f}" for v in values],
        textposition="outside",
        hovertext=hover_texts,
        hoverinfo="text+name",
    ))
    fig.update_layout(
        title=title,
        yaxis_title="Atom flow (mmol\u00b7atoms/gDW/hr)" if element_mode
        else "Flow (mmol/gDW/hr)",
        xaxis_tickangle=-45,
        width=900, height=500,
        showlegend=False,
    )
    return fig


# ---------------------------------------------------------------------------
# plot_branch_diverging
# ---------------------------------------------------------------------------

def plot_branch_diverging(df, title=None):
    """Diverging horizontal bar chart for a metabolite branch point.

    Producing reactions extend right, consuming reactions extend left.
    When element-level data is present, bars are stacked by element.

    Parameters:
        df:    DataFrame from ``branch_point_flows``.
        title: Figure title.

    Returns:
        plotly.graph_objects.Figure
    """
    element_mode = _has_elements(df)
    flow_col = _flow_column(df)

    # reaction ordering by total flow
    rxn_totals = df.groupby("reaction_name")[flow_col].sum().sort_values()
    rxn_order = rxn_totals.index.tolist()

    fig = go.Figure()

    if element_mode:
        active_elements = sorted(
            df["element"].unique(),
            key=lambda e: df[df.element == e]["atom_flow"].abs().sum(),
            reverse=True,
        )
        for elem in active_elements:
            sub = df[df.element == elem]
            vals = []
            for rxn_name in rxn_order:
                match = sub[sub.reaction_name == rxn_name]
                vals.append(match[flow_col].sum() if len(match) > 0 else 0)

            fig.add_trace(go.Bar(
                y=rxn_order, x=vals, orientation="h", name=elem,
                marker_color=ELEMENT_COLORS.get(
                    elem, "rgba(128,128,128,0.5)",
                ),
                hovertemplate=(
                    "%{y}<br>" + elem + ": %{x:.3f}<extra></extra>"
                ),
            ))
    else:
        vals = [rxn_totals[name] for name in rxn_order]
        colors = [
            "rgba(55, 128, 191, 0.8)" if v > 0
            else "rgba(219, 64, 82, 0.8)"
            for v in vals
        ]
        fig.add_trace(go.Bar(
            y=rxn_order, x=vals, orientation="h",
            marker_color=colors,
            hovertemplate="%{y}: %{x:.3f}<extra></extra>",
        ))

    title = title or "Branch Point"

    fig.update_layout(
        barmode="relative",
        title=title,
        xaxis_title="Atom flow (mmol\u00b7atoms/gDW/hr)" if element_mode
        else "Flow (mmol/gDW/hr)",
        yaxis=dict(automargin=True),
        width=900, height=max(400, len(rxn_order) * 30 + 100),
        legend_title="Element" if element_mode else None,
        shapes=[dict(
            type="line", x0=0, x1=0,
            y0=-0.5, y1=len(rxn_order) - 0.5,
            line=dict(color="black", width=1.5),
        )],
    )
    return fig


# ---------------------------------------------------------------------------
# plot_branch_sankey
# ---------------------------------------------------------------------------

def plot_branch_sankey(df, title=None):
    """Sankey diagram for a single metabolite branch point.

    Producing reactions flow in from the left, consuming reactions
    flow out to the right.  Colored by element when element-level
    data is present.

    Parameters:
        df:    DataFrame from ``branch_point_flows``.
        title: Figure title.

    Returns:
        plotly.graph_objects.Figure
    """
    element_mode = _has_elements(df)
    flow_col = _flow_column(df)

    producers = df[df.direction == "producing"].copy()
    consumers = df[df.direction == "consuming"].copy()

    prod_rxns = sorted(producers["reaction_name"].unique())
    cons_rxns = sorted(consumers["reaction_name"].unique())

    # Use the first metabolite's reaction_name as the center label,
    # or fall back to a generic label.  For branch_point_flows output
    # there isn't a metabolite column, so we use the title or a default.
    met_label = title or "Metabolite"

    nodes = prod_rxns + [met_label] + cons_rxns
    idx = {n: i for i, n in enumerate(nodes)}
    mid = idx[met_label]

    sources, targets, values, colors, hover = [], [], [], [], []

    for _, r in producers.iterrows():
        sources.append(idx[r.reaction_name])
        targets.append(mid)
        val = r[flow_col]
        values.append(abs(val))
        if element_mode:
            colors.append(
                ELEMENT_COLORS.get(r.element, "rgba(128,128,128,0.5)"),
            )
            hover.append(f"{r.reaction}: {r.element} {val:.3f}")
        else:
            colors.append("rgba(55, 128, 191, 0.7)")
            hover.append(f"{r.reaction}: {val:.3f}")

    for _, r in consumers.iterrows():
        sources.append(mid)
        targets.append(idx[r.reaction_name])
        val = abs(r[flow_col])
        values.append(val)
        if element_mode:
            colors.append(
                ELEMENT_COLORS.get(r.element, "rgba(128,128,128,0.5)"),
            )
            hover.append(f"{r.reaction}: {r.element} {val:.3f}")
        else:
            colors.append("rgba(219, 64, 82, 0.7)")
            hover.append(f"{r.reaction}: {val:.3f}")

    title = title or "Branch Point"

    fig = go.Figure(go.Sankey(
        node=dict(label=nodes, pad=15, thickness=20),
        link=dict(
            source=sources, target=targets, value=values,
            color=colors, label=hover,
        ),
    ))
    fig.update_layout(title_text=title, font_size=12, width=1000, height=600)
    return fig
