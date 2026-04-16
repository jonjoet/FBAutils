"""
flux_analysis.py — Analyze solved COBRApy models.

Functions in this module require a model **and** a solution (from pFBA,
FBA, loopless, etc.).  They return pandas DataFrames or plain dicts
suitable for further analysis or as input to the ``plotting`` module.

Usage:
    import fbautils

    solution = pfba(model)
    df = fbautils.boundary_flows(model, solution, "BIOMASS")
    bp = fbautils.branch_point_flows(model, solution, "pyr_c")
"""

import warnings

import pandas as pd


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
        pandas.DataFrame.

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
    for rxn in met.reactions:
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
    for rxn in met.reactions:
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
