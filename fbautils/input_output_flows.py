"""
input_output_flows.py — Analyze and visualize model boundary and branch-point flows.

Analysis functions require a model **and** a solution (from pFBA, FBA,
loopless, etc.) and return pandas DataFrames.  Each plotting function takes
the DataFrame produced by its companion analysis function and returns a
``plotly.graph_objects.Figure``.  Call ``fig.show()`` in a notebook cell or
let Jupyter auto-display by returning the figure as the cell's last expression.

Usage:
    import fbautils

    solution = pfba(model)

    # Mass-based boundary Sankey
    mf = fbautils.boundary_mass_flows(model, solution, "BIOMASS")
    fbautils.plot_boundary_sankey_mass(mf)

    # Element-level boundary Sankey (for tracing specific atoms)
    df = fbautils.boundary_flows(model, solution, "BIOMASS")
    fbautils.plot_boundary_sankey(df)

    bp = fbautils.branch_point_flows(model, solution, "pyr_c")
    fbautils.plot_branch_waterfall(bp)
"""

import warnings

import pandas as pd
import plotly.graph_objects as go


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

ELEMENT_COLORS = {
    "C": "rgba(55, 128, 191, 0.7)",
    "N": "rgba(50, 171, 96, 0.7)",
    "O": "rgba(219, 64, 82, 0.7)",
    "S": "rgba(255, 191, 0, 0.7)",
    "P": "rgba(148, 103, 189, 0.7)",
    "H": "rgba(180, 180, 180, 0.4)",
}
"""Element → RGBA color string, used by plotting functions."""


# ---------------------------------------------------------------------------
# reaction_fluxes
# ---------------------------------------------------------------------------

def reaction_fluxes(model, solution, reaction_ids):
    """Return a DataFrame of reaction details with solved flux values.

    Parameters:
        model:          A COBRApy Model.
        solution:       A COBRApy Solution (e.g. from ``pfba``).
        reaction_ids:   Iterable of reaction ID strings or Reaction objects.

    Returns:
        pandas.DataFrame with columns: id, name, reaction, lower_bound,
        upper_bound, flux.  Sorted by absolute flux descending.
    """
    rows = []
    for rxn in reaction_ids:
        rxn_obj = rxn if hasattr(rxn, "id") else model.reactions.get_by_id(rxn)
        rows.append({
            "id": rxn_obj.id,
            "name": rxn_obj.name,
            "reaction": rxn_obj.reaction,
            "lower_bound": rxn_obj.lower_bound,
            "upper_bound": rxn_obj.upper_bound,
            "flux": solution.fluxes.get(rxn_obj.id, 0.0),
        })
    df = pd.DataFrame(rows)
    if not df.empty:
        df = df.sort_values("flux", key=abs, ascending=False)
    return df


# ---------------------------------------------------------------------------
# boundary_flows
# ---------------------------------------------------------------------------

def boundary_flows(model, solution, biomass_rxn_id, *, by_element=True,
                   elements=None, biomass_residual=False, exclude_mets=None):
    """Compute all inputs and outputs of the model, including biomass.

    Parameters:
        model:            A COBRApy Model.
        solution:         A COBRApy Solution.
        biomass_rxn_id:   ID of the biomass reaction (required).
        by_element:       If True, decompose flows into per-element atom
                          flows.  If False, report per-compound flows.
        elements:         Optional list of element symbols to include
                          (e.g. ``["C", "N"]``).  Only used when
                          ``by_element=True``; ignored otherwise.
        biomass_residual: If True **and** ``by_element=True``, compute
                          biomass as the residual (uptake − secretion)
                          per element instead of from stoichiometry.
                          Use this when the biomass reaction contains
                          pseudo-metabolites without formulas.
                          Ignored when ``by_element=False``.
        exclude_mets:     Set of metabolite IDs to exclude from boundary
                          flows (e.g. ``{"h2o_e", "h_e"}``).

    Returns:
        pandas.DataFrame.

        When ``by_element=True``:
            Columns: metabolite, met_id, direction, element, atom_flow.
            ``direction`` is one of ``"uptake"``, ``"secretion"``,
            ``"biomass"``, or ``"biomass (residual)"``.

        When ``by_element=False``:
            Columns: metabolite, met_id, direction, flow.

    Raises:
        ValueError: If ``by_element=True`` and the biomass reaction
            contains metabolites without formulas, unless
            ``biomass_residual=True``.
    """
    exclude_mets = exclude_mets or set()
    biomass_rxn = model.reactions.get_by_id(biomass_rxn_id)

    if by_element:
        return _boundary_flows_element(
            model, solution, biomass_rxn, elements, biomass_residual,
            exclude_mets,
        )
    else:
        return _boundary_flows_compound(
            model, solution, biomass_rxn, exclude_mets,
        )


def _boundary_flows_element(model, solution, biomass_rxn, elements,
                            biomass_residual, exclude_mets):
    """Element-level boundary flows (internal)."""
    rows = []

    # --- boundary (exchange) reactions, excluding the biomass rxn ---
    for rxn in model.boundary:
        if rxn.id == biomass_rxn.id:
            continue
        flux = solution.fluxes[rxn.id]
        if abs(flux) < 1e-8:
            continue
        for met, coeff in rxn.metabolites.items():
            if met.id in exclude_mets or not met.elements:
                continue
            net = flux * coeff
            direction = "uptake" if net > 0 else "secretion"
            for elem, count in met.elements.items():
                if elements and elem not in elements:
                    continue
                rows.append({
                    "metabolite": met.name or met.id,
                    "met_id": met.id,
                    "direction": direction,
                    "element": elem,
                    "atom_flow": abs(net) * count,
                })

    # --- biomass ---
    if biomass_residual:
        rows.extend(
            _biomass_residual_rows(rows, elements),
        )
    else:
        rows.extend(
            _biomass_stoichiometry_rows(
                model, solution, biomass_rxn, elements,
            ),
        )

    return pd.DataFrame(rows)


def _biomass_stoichiometry_rows(model, solution, biomass_rxn, elements):
    """Decompose biomass drain from actual stoichiometry."""
    flux = solution.fluxes[biomass_rxn.id]
    rows = []
    for met, coeff in biomass_rxn.metabolites.items():
        if not met.elements:
            raise ValueError(
                f"Biomass metabolite {met.id!r} has no formula.  "
                f"Set biomass_residual=True to compute biomass as "
                f"the residual instead."
            )
        # negative coeff = consumed by biomass
        net_consumption = -flux * coeff
        if abs(net_consumption) < 1e-8:
            continue
        for elem, count in met.elements.items():
            if elements and elem not in elements:
                continue
            atom_flow = net_consumption * count
            if abs(atom_flow) < 1e-8:
                continue
            rows.append({
                "metabolite": met.name or met.id,
                "met_id": met.id,
                "direction": "biomass",
                "element": elem,
                "atom_flow": abs(atom_flow),
            })
    return rows


def _biomass_residual_rows(boundary_rows, elements):
    """Compute biomass as residual = uptake − secretion per element."""
    if not boundary_rows:
        return []
    df = pd.DataFrame(boundary_rows)
    pivot = df.groupby(["element", "direction"])["atom_flow"].sum().unstack(
        fill_value=0,
    )
    uptake = pivot.get("uptake", pd.Series(0, index=pivot.index))
    secretion = pivot.get("secretion", pd.Series(0, index=pivot.index))
    residual = uptake - secretion

    rows = []
    for elem, value in residual.items():
        if elements and elem not in elements:
            continue
        if abs(value) < 1e-8:
            continue
        rows.append({
            "metabolite": "Biomass (residual)",
            "met_id": "biomass_residual",
            "direction": "biomass (residual)",
            "element": elem,
            "atom_flow": abs(value),
        })
    return rows


def _boundary_flows_compound(model, solution, biomass_rxn, exclude_mets):
    """Compound-level boundary flows (internal)."""
    rows = []

    # --- boundary (exchange) reactions, excluding biomass ---
    for rxn in model.boundary:
        if rxn.id == biomass_rxn.id:
            continue
        flux = solution.fluxes[rxn.id]
        if abs(flux) < 1e-8:
            continue
        for met, coeff in rxn.metabolites.items():
            if met.id in exclude_mets:
                continue
            net = flux * coeff
            direction = "uptake" if net > 0 else "secretion"
            rows.append({
                "metabolite": met.name or met.id,
                "met_id": met.id,
                "direction": direction,
                "flow": abs(net),
            })

    # --- biomass consumed metabolites ---
    flux = solution.fluxes[biomass_rxn.id]
    for met, coeff in biomass_rxn.metabolites.items():
        net_consumption = -flux * coeff
        if abs(net_consumption) < 1e-8:
            continue
        rows.append({
            "metabolite": met.name or met.id,
            "met_id": met.id,
            "direction": "biomass",
            "flow": abs(net_consumption),
        })

    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# boundary_mass_flows
# ---------------------------------------------------------------------------

def boundary_mass_flows(model, solution, biomass_rxn_id, *, exclude_mets=None):
    """Compute boundary flows sized by mass (g/gDW/hr).

    Each row's mass flow is the compound molar flux (mmol/gDW/hr) multiplied
    by the metabolite's molecular weight (g/mmol), giving g/gDW/hr.
    Excluded or omitted metabolites can leave unequal uptake and output
    totals in the Sankey diagram.

    Biomass uses MW = 1 g/mmol by convention (1 mmol of "biomass" produces
    1 g of dry weight).  Metabolites without a valid ``formula_weight`` are
    silently dropped.

    Parameters:
        model:          A COBRApy Model.
        solution:       A COBRApy Solution.
        biomass_rxn_id: ID of the biomass reaction.
        exclude_mets:   Set of metabolite IDs to exclude
                        (e.g. ``{"h2o_e", "h_e"}``).

    Returns:
        pandas.DataFrame with columns ``metabolite``, ``direction``,
        ``molar_flow``, ``mass_flow``.
    """
    exclude_mets = exclude_mets or set()

    bf_comp = boundary_flows(
        model, solution, biomass_rxn_id,
        by_element=False, exclude_mets=exclude_mets,
    )

    needed_ids = set(bf_comp["met_id"])
    met_mw = {}
    for met_id in needed_ids:
        try:
            met = model.metabolites.get_by_id(met_id)
            mw = met.formula_weight
        except Exception:
            mw = None
        if mw and mw > 0:
            met_mw[met_id] = mw / 1000.0  # Da -> g/mmol

    rows = []
    for _, r in bf_comp.iterrows():
        if "biomass" in r.direction.lower():
            continue
        mw = met_mw.get(r.met_id)
        if mw is None:
            continue
        rows.append({
            "metabolite": r.metabolite,
            "direction": r.direction,
            "molar_flow": r.flow,
            "mass_flow": r.flow * mw,
        })

    biomass_flux = abs(solution.fluxes[biomass_rxn_id])
    rows.append({
        "metabolite": "Biomass",
        "direction": "biomass",
        "molar_flow": biomass_flux,
        "mass_flow": biomass_flux * 1.0,
    })

    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# branch_point_flows
# ---------------------------------------------------------------------------

def branch_point_flows(model, solution, met_id, *, by_element=True,
                       elements=None, threshold=1e-8):
    """Compute flux contributions at a single metabolite branch point.

    Parameters:
        model:      A COBRApy Model.
        solution:   A COBRApy Solution.
        met_id:     ID of the metabolite to analyze.
        by_element: If True, break flows into per-element atom flows.
                    If False, report per-reaction compound-level flows.
        elements:   Optional list of element symbols to include
                    (e.g. ``["C"]``).  Only used when ``by_element=True``.
        threshold:  Ignore fluxes below this magnitude.

    Returns:
        pandas.DataFrame with rows in ascending reaction ID order.
        Within each reaction, elements follow the order in ``met.elements``.

        When ``by_element=True``:
            Columns: reaction, reaction_name, direction, element,
            atom_flow.  ``atom_flow`` is signed: positive = producing,
            negative = consuming.

        When ``by_element=False``:
            Columns: reaction, reaction_name, direction, flow.
            ``flow`` is signed: positive = producing,
            negative = consuming.

    Raises:
        ValueError: If ``by_element=True`` and the metabolite has no
            formula.
    """
    met = model.metabolites.get_by_id(met_id)

    if by_element:
        if not met.elements:
            raise ValueError(f"{met_id} has no formula")
        return _branch_point_element(model, solution, met, elements, threshold)
    else:
        return _branch_point_compound(model, solution, met, threshold)


def _branch_point_element(model, solution, met, elements, threshold):
    """Element-level branch point flows (internal)."""
    rows = []
    for rxn in sorted(met.reactions, key=lambda r: r.id):
        flux = solution.fluxes[rxn.id]
        if abs(flux) < threshold:
            continue
        coeff = rxn.metabolites[met]
        net = flux * coeff  # positive = producing, negative = consuming

        for elem, count in met.elements.items():
            if elements and elem not in elements:
                continue
            ef = net * count
            if abs(ef) < threshold:
                continue
            rows.append({
                "reaction": rxn.id,
                "reaction_name": rxn.name or rxn.id,
                "direction": "producing" if ef > 0 else "consuming",
                "element": elem,
                "atom_flow": ef,
            })
    return pd.DataFrame(rows)


def _branch_point_compound(model, solution, met, threshold):
    """Compound-level branch point flows (internal)."""
    rows = []
    for rxn in sorted(met.reactions, key=lambda r: r.id):
        flux = solution.fluxes[rxn.id]
        if abs(flux) < threshold:
            continue
        coeff = rxn.metabolites[met]
        net = flux * coeff
        if abs(net) < threshold:
            continue
        rows.append({
            "reaction": rxn.id,
            "reaction_name": rxn.name or rxn.id,
            "direction": "producing" if net > 0 else "consuming",
            "flow": net,
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# element_balance_check
# ---------------------------------------------------------------------------

def element_balance_check(model, solution, biomass_rxn_id, *,
                          exclude_mets=None, biomass_residual=False):
    """Check element conservation across model boundaries.

    Parameters:
        model:            A COBRApy Model.
        solution:         A COBRApy Solution.
        biomass_rxn_id:   ID of the biomass reaction.
        exclude_mets:     Set of metabolite IDs to exclude.
        biomass_residual: Compute biomass as residual if True.

    Returns:
        pandas.DataFrame indexed by element with columns: uptake,
        secretion, biomass, error.  ``error`` should be near zero
        for a balanced model.
    """
    df = boundary_flows(
        model, solution, biomass_rxn_id,
        by_element=True, biomass_residual=biomass_residual,
        exclude_mets=exclude_mets,
    )
    if df.empty:
        return pd.DataFrame(columns=["uptake", "secretion", "biomass", "error"])

    # map direction labels to balance columns
    direction_map = {
        "uptake": "uptake",
        "secretion": "secretion",
        "biomass": "biomass",
        "biomass (residual)": "biomass",
    }
    df = df.copy()
    df["balance_col"] = df["direction"].map(direction_map)

    pivot = df.groupby(["element", "balance_col"])["atom_flow"].sum().unstack(
        fill_value=0,
    )
    for col in ("uptake", "secretion", "biomass"):
        if col not in pivot.columns:
            pivot[col] = 0.0

    pivot["error"] = pivot["uptake"] - pivot["secretion"] - pivot["biomass"]
    return pivot[["uptake", "secretion", "biomass", "error"]]


# ---------------------------------------------------------------------------
# Plotting helpers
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
        hover.append(f"{r.element}: {r.atom_flow:.3f} mmol·atoms/gDW/hr")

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
# plot_boundary_sankey_mass
# ---------------------------------------------------------------------------

def plot_boundary_sankey_mass(df, *, title="Boundary Mass Flows"):
    """Sankey diagram of boundary flows sized by mass (g/gDW/hr).

    Parameters:
        df:    DataFrame from ``boundary_mass_flows``.
        title: Figure title.

    Returns:
        plotly.graph_objects.Figure
    """
    uptake_mets = sorted(
        df.loc[df.direction == "uptake", "metabolite"].unique(),
    )
    output_mets = sorted(
        df.loc[df.direction != "uptake", "metabolite"].unique(),
    )

    def _label(met_name, mass, molar):
        return f"{met_name}  ({mass:.3g} g/gDW/hr, {molar:.3g} mmol/gDW/hr)"

    node_labels = []
    for m in uptake_mets:
        sub = df[df.metabolite == m]
        node_labels.append(_label(m, sub.mass_flow.sum(), sub.molar_flow.sum()))
    node_labels.append("Metabolism")
    for m in output_mets:
        sub = df[df.metabolite == m]
        node_labels.append(_label(m, sub.mass_flow.sum(), sub.molar_flow.sum()))

    raw_nodes = uptake_mets + ["Metabolism"] + output_mets
    idx = {n: i for i, n in enumerate(raw_nodes)}
    mid = idx["Metabolism"]

    sources, targets, values, link_labels = [], [], [], []
    for _, r in df.iterrows():
        if r.direction == "uptake":
            sources.append(idx[r.metabolite])
            targets.append(mid)
        else:
            sources.append(mid)
            targets.append(idx[r.metabolite])
        values.append(r.mass_flow)
        link_labels.append(
            f"{r.metabolite}: {r.mass_flow:.3g} g/gDW/hr "
            f"({r.molar_flow:.3g} mmol/gDW/hr)"
        )

    link_color = "rgba(180, 180, 180, 0.4)"

    fig = go.Figure(go.Sankey(
        node=dict(label=node_labels, pad=15, thickness=20),
        link=dict(
            source=sources, target=targets, value=values,
            color=link_color, label=link_labels,
        ),
    ))
    fig.update_layout(
        title_text=title,
        font_size=12,
        width=1000,
        height=max(600, len(raw_nodes) * 25 + 100),
    )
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
        yaxis_title="Atom flow (mmol·atoms/gDW/hr)" if element_mode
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
        xaxis_title="Atom flow (mmol·atoms/gDW/hr)" if element_mode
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
