# ==========================================================================
# INSTRUCTIONS FOR CLAUDE CODE
#
# Add the function `plot_boundary_sankey_mass` to the fbautils package.
#
# 1. FILE: fbautils/input_output_flows.py
#    - Insert the function below AFTER `plot_boundary_sankey` and BEFORE
#      `plot_branch_waterfall`.  It belongs with the other boundary-flow
#      plotting functions.
#    - The file already imports `pandas as pd`, `plotly.graph_objects as go`,
#      and defines `boundary_flows` in the same module.  The function below
#      calls `boundary_flows(...)` directly (NOT `fbautils.boundary_flows`).
#    - No new imports are needed.
#
# 2. FILE: fbautils/__init__.py
#    - In the `input_output_flows` import block, add
#      `plot_boundary_sankey_mass` to the tuple.  It currently reads:
#
#        from .input_output_flows import (
#            ELEMENT_COLORS,
#            reaction_fluxes,
#            boundary_flows,
#            branch_point_flows,
#            element_balance_check,
#            plot_boundary_sankey,
#            plot_branch_waterfall,
#            plot_branch_diverging,
#            plot_branch_sankey,
#        )
#
#      Add `plot_boundary_sankey_mass` right after `plot_boundary_sankey`.
#
# 3. TESTS (if any exist for input_output_flows):
#    - Add a basic smoke test that calls plot_boundary_sankey_mass with
#      a small model/solution and checks the return is a
#      plotly.graph_objects.Figure.
#
# 4. SECTION HEADER:  Use the same comment-block style as the rest of the
#    file, i.e.:
#
#      # ---------------------------------------------------------------------------
#      # plot_boundary_sankey_mass
#      # ---------------------------------------------------------------------------
#
# ==========================================================================


# ---------------------------------------------------------------------------
# plot_boundary_sankey_mass
# ---------------------------------------------------------------------------

def plot_boundary_sankey_mass(
    model, solution, biomass_rxn_id, *,
    exclude_mets=None, title="Boundary Mass Flows",
):
    """Sankey diagram of boundary flows sized by mass (g/gDW/hr).

    Each link value is the compound molar flux (mmol/gDW/hr) multiplied by
    the metabolite's molecular weight (g/mmol), giving g/gDW/hr.  Because
    mass is conserved, the total link width entering the central
    "Metabolism" node equals the total width leaving it, producing a
    visually balanced diagram.

    Biomass uses MW = 1 g/mmol by convention (1 mmol of "biomass" produces
    1 g of dry weight).

    Node labels show both mass flow and molar flow.  Link hover text
    shows the same.

    Parameters:
        model:          A COBRApy Model.
        solution:       A COBRApy Solution.
        biomass_rxn_id: ID of the biomass reaction.
        exclude_mets:   Set of metabolite IDs to exclude from the diagram
                        (e.g. ``{"h2o_e", "h_e"}``).
        title:          Figure title.

    Returns:
        plotly.graph_objects.Figure
    """
    exclude_mets = exclude_mets or set()

    bf_comp = boundary_flows(
        model, solution, biomass_rxn_id,
        by_element=False, exclude_mets=exclude_mets,
    )

    # Look up MW only for metabolites that appear in boundary flows
    # (avoids warnings from pseudo-metabolites with placeholder formulas)
    needed_ids = set(bf_comp["met_id"])
    met_mw = {}
    for met_id in needed_ids:
        try:
            met = model.metabolites.get_by_id(met_id)
            mw = met.formula_weight
        except Exception:
            mw = None
        if mw and mw > 0:
            met_mw[met_id] = mw / 1000.0  # Da → g/mmol

    # Build rows with mass flow, excluding biomass rows from compound data
    # (biomass is added separately with MW = 1 g/mmol)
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

    # Biomass: MW = 1 g/mmol by convention
    biomass_flux = abs(solution.fluxes[biomass_rxn_id])
    rows.append({
        "metabolite": "Biomass",
        "direction": "biomass",
        "molar_flow": biomass_flux,
        "mass_flow": biomass_flux * 1.0,
    })

    link_df = pd.DataFrame(rows)

    # --- build nodes ------------------------------------------------------
    uptake_mets = sorted(
        link_df.loc[link_df.direction == "uptake", "metabolite"].unique(),
    )
    output_mets = sorted(
        link_df.loc[link_df.direction != "uptake", "metabolite"].unique(),
    )

    def _label(met_name, mass, molar):
        return f"{met_name}  ({mass:.3g} g/gDW/hr, {molar:.3g} mmol/gDW/hr)"

    node_labels = []
    for m in uptake_mets:
        sub = link_df[link_df.metabolite == m]
        node_labels.append(_label(m, sub.mass_flow.sum(), sub.molar_flow.sum()))
    node_labels.append("Metabolism")
    for m in output_mets:
        sub = link_df[link_df.metabolite == m]
        node_labels.append(_label(m, sub.mass_flow.sum(), sub.molar_flow.sum()))

    raw_nodes = uptake_mets + ["Metabolism"] + output_mets
    idx = {n: i for i, n in enumerate(raw_nodes)}
    mid = idx["Metabolism"]

    # --- build links ------------------------------------------------------
    sources, targets, values, link_labels = [], [], [], []
    for _, r in link_df.iterrows():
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

    # --- assemble figure --------------------------------------------------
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
