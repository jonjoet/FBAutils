"""
model_prep.py — Apply recorded edits to COBRApy models with an audit trail.

Usage:
    import fbautils
    model = fbautils.load_and_edit("base_models/my_model.xml", my_edits)

    # Or import individual functions:
    from fbautils.model_prep import load_and_edit, apply_edits, report
    from fbautils.model_prep import transport_and_exchange_edits
"""

import warnings

import cobra
import cobra.manipulation

from .model_query import _suggest_id


# ---------------------------------------------------------------------------
# Edit type schemas: maps type name -> list of required fields
# ---------------------------------------------------------------------------

_EDIT_SCHEMAS = {
    "remove_reaction": ["id"],
    "knockout_gene": ["id"],
    "set_bounds": ["reaction", "lower", "upper"],
    "add_reaction": ["id", "metabolites", "bounds"],
    "add_metabolite": ["id", "formula", "compartment"],
    "set_objective": ["reaction"],
}


# ---------------------------------------------------------------------------
# Exception
# ---------------------------------------------------------------------------

class EditError(Exception):
    """Raised when one or more edits fail during apply_edits.

    Attributes
    ----------
    log : list of dict
        The full log from apply_edits. Use ``report(err.log)`` to inspect.
    """

    def __init__(self, log):
        self.log = log
        failed = [e for e in log if e["status"] == "error"]
        super().__init__(
            f"{len(failed)} edit(s) failed. Call report(err.log) for details."
        )


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def load_and_edit(sbml_path, edits, check=True):
    """Load an SBML model, apply edits, and optionally sanity-check.

    Parameters
    ----------
    sbml_path : str
        Path to the SBML file.
    edits : list of dict
        Edit list (see module docstring for format).
    check : bool
        If True (default), run sanity_check after editing and print warnings.

    Returns
    -------
    cobra.Model
        The edited model.
    """
    model = cobra.io.read_sbml_model(sbml_path)
    log = apply_edits(model, edits)
    report(log)

    if check:
        print()
        sanity_check(model)

    return model


def apply_edits(model, edits):
    """Apply a list of edit dicts to a model in place.

    All edits are attempted even if some fail. If any edit fails, an
    ``EditError`` is raised after all edits have been processed. The
    exception carries the full log.

    Parameters
    ----------
    model : cobra.Model
    edits : list of dict

    Returns
    -------
    list of dict
        Log entries. Each has keys: edit, status, message, previous_state.
    """
    log = []
    for edit in edits:
        entry = _apply_one(model, edit)
        log.append(entry)

    if any(e["status"] == "error" for e in log):
        raise EditError(log)

    return log


def report(log):
    """Print a formatted summary table of edit log entries.

    Parameters
    ----------
    log : list of dict
        As returned by ``apply_edits`` or ``EditError.log``.
    """
    if not log:
        print("(no edits applied)")
        return

    headers = ["#", "Type", "ID", "Status", "Previous State", "Reason"]
    rows = []
    for i, entry in enumerate(log, 1):
        edit = entry["edit"]
        etype = edit.get("type", "?")
        eid = edit.get("id", edit.get("reaction", "?"))
        status = entry["status"]
        prev = _format_prev_state(entry.get("previous_state"))
        reason = edit.get("reason", "")
        if entry["status"] == "error":
            reason = f"ERROR: {entry['message']}"
        rows.append([i, etype, eid, status, prev, reason])

    # Compute column widths
    str_rows = [[str(c) for c in row] for row in rows]
    widths = [len(h) for h in headers]
    for row in str_rows:
        for i, cell in enumerate(row):
            widths[i] = max(widths[i], len(cell))

    fmt = "  ".join(f"{{:<{w}}}" for w in widths)
    print(fmt.format(*headers))
    print(fmt.format(*("-" * w for w in widths)))
    for row in str_rows:
        print(fmt.format(*row))


def sanity_check(model, threshold=1e-6):
    """Run basic sanity checks on the model. Prints warnings, returns results.

    Checks
    ------
    - Model optimizes to a feasible solution
    - Objective value > threshold (growth check)
    - Warns about reactions that carry zero flux range (blocked)
    - Mass/charge balance on reactions with full formula annotations

    Parameters
    ----------
    model : cobra.Model
    threshold : float
        Minimum objective value to consider growth as positive.

    Returns
    -------
    dict
        Keys: feasible, objective_value, blocked_reactions, imbalanced.
    """
    print("Sanity check:")

    # Optimize
    solution = model.optimize()
    feasible = solution.status == "optimal"
    obj_val = solution.objective_value if feasible else 0.0

    if not feasible:
        warnings.warn(f"  Model is INFEASIBLE (status: {solution.status})")
    else:
        print(f"  Objective value: {obj_val:.6g}")
        if obj_val < threshold:
            warnings.warn(
                f"  Objective value ({obj_val:.6g}) is below threshold ({threshold}). "
                "Check that the objective and media are set correctly."
            )
        else:
            print(f"  Growth check: OK")

    # Blocked reactions (zero flux range, excluding exchanges)
    blocked = []
    for rxn in model.reactions:
        if rxn in model.exchanges:
            continue
        if rxn.lower_bound == 0 and rxn.upper_bound == 0:
            blocked.append(rxn.id)

    if blocked:
        print(f"  Blocked reactions (bounds=[0,0], non-exchange): {len(blocked)}")
        if len(blocked) <= 20:
            for rid in blocked:
                print(f"    - {rid}")
        else:
            for rid in blocked[:10]:
                print(f"    - {rid}")
            print(f"    ... and {len(blocked) - 10} more")
    else:
        print(f"  No blocked non-exchange reactions.")

    # Mass balance
    imbalanced = []
    for rxn in model.reactions:
        balance = rxn.check_mass_balance()
        if balance:
            imbalanced.append({"reaction": rxn.id, "imbalance": dict(balance)})

    if imbalanced:
        print(f"  Mass-imbalanced reactions: {len(imbalanced)}")
        for entry in imbalanced[:10]:
            print(f"    - {entry['reaction']}: {entry['imbalance']}")
        if len(imbalanced) > 10:
            print(f"    ... and {len(imbalanced) - 10} more")
    else:
        print(f"  All reactions mass-balanced.")

    return {
        "feasible": feasible,
        "objective_value": obj_val,
        "blocked_reactions": blocked,
        "imbalanced": imbalanced,
    }


# ---------------------------------------------------------------------------
# Edit-list generators
# ---------------------------------------------------------------------------

def transport_and_exchange_edits(met_id, met_name="", formula="", charge=0,
                                 from_compartment="c", to_compartment="e",
                                 transport_bounds=(-1000, 1000),
                                 exchange_bounds=(0, 1000),
                                 reason=""):
    """Generate edits to create a transport reaction and exchange reaction.

    This is for metabolites (typically heterologous products) that need a
    way out of the cell. It creates:

    1. An extracellular metabolite (``{base}_e``) if transporting c -> e
    2. A diffusive transport reaction: ``{base}_c -> {base}_e``
    3. An exchange reaction: ``{base}_e ->``

    The generated edits are compatible with ``apply_edits``. Append them
    to your edit list.

    Parameters
    ----------
    met_id : str
        The cytoplasmic metabolite ID (e.g., ``"prod_c"``). Must already
        exist in the model (or appear in an earlier add_metabolite edit).
    met_name : str, optional
        Human-readable name for the extracellular metabolite.
    formula : str, optional
        Molecular formula (carried over to the extracellular copy).
    charge : int, optional
        Charge (carried over to the extracellular copy).
    from_compartment : str
        Source compartment (default ``"c"``).
    to_compartment : str
        Destination compartment (default ``"e"``).
    transport_bounds : tuple of (float, float)
        Bounds for the transport reaction. Default (-1000, 1000) = reversible.
    exchange_bounds : tuple of (float, float)
        Bounds for the exchange reaction. Default (0, 1000) = export only.
    reason : str
        Reason string for the edit dicts.

    Returns
    -------
    list of dict
        Typically 3 edits: add_metabolite (extracellular), add_reaction
        (transport), add_reaction (exchange).

    Example
    -------
    >>> edits = transport_and_exchange_edits(
    ...     "novelproduct_c", met_name="Novel product",
    ...     formula="C6H12O6", reason="Export path for engineered product"
    ... )
    >>> my_edits.extend(edits)
    >>> model = load_and_edit("model.xml", my_edits)
    """
    # Derive base ID by stripping compartment suffix
    base = met_id
    suffix = f"_{from_compartment}"
    if base.endswith(suffix):
        base = base[:-len(suffix)]

    ext_met_id = f"{base}_{to_compartment}"
    transport_id = f"TR_{base}_{from_compartment}{to_compartment}"
    exchange_id = f"EX_{base}_{to_compartment}"

    if not reason:
        reason = f"Transport/exchange for {met_id}"

    edits = []

    # 1. Extracellular metabolite
    edits.append({
        "type": "add_metabolite",
        "id": ext_met_id,
        "name": (met_name + f" [{to_compartment}]") if met_name else ext_met_id,
        "formula": formula,
        "compartment": to_compartment,
        "charge": charge,
        "reason": reason,
    })

    # 2. Diffusive transport: met_c -> met_e
    edits.append({
        "type": "add_reaction",
        "id": transport_id,
        "name": f"{met_name or base} transport ({from_compartment} -> {to_compartment})",
        "metabolites": {met_id: -1, ext_met_id: 1},
        "bounds": list(transport_bounds),
        "reason": reason,
    })

    # 3. Exchange: met_e ->
    edits.append({
        "type": "add_reaction",
        "id": exchange_id,
        "name": f"{met_name or base} exchange",
        "metabolites": {ext_met_id: -1},
        "bounds": list(exchange_bounds),
        "reason": reason,
    })

    print(f"Generated 3 edits for {met_id} transport + exchange:")
    print(f"  {ext_met_id}  (extracellular metabolite)")
    print(f"  {transport_id}: {met_id} -> {ext_met_id}")
    print(f"  {exchange_id}: {ext_met_id} ->")

    return edits


# ---------------------------------------------------------------------------
# Internal: dispatcher and handlers
# ---------------------------------------------------------------------------

def _apply_one(model, edit):
    """Dispatch a single edit dict to the appropriate handler."""
    etype = edit.get("type")

    if etype not in _EDIT_SCHEMAS:
        return {
            "edit": edit,
            "status": "error",
            "message": f"Unknown edit type '{etype}'. "
                       f"Valid types: {', '.join(sorted(_EDIT_SCHEMAS))}",
            "previous_state": None,
        }

    # Validate required fields
    if "reason" not in edit:
        return {
            "edit": edit,
            "status": "error",
            "message": f"Edit is missing required field 'reason'.",
            "previous_state": None,
        }

    for field in _EDIT_SCHEMAS[etype]:
        if field not in edit:
            return {
                "edit": edit,
                "status": "error",
                "message": f"Edit type '{etype}' requires field '{field}'.",
                "previous_state": None,
            }

    handler = _HANDLERS.get(etype)
    try:
        return handler(model, edit)
    except Exception as exc:
        return {
            "edit": edit,
            "status": "error",
            "message": str(exc),
            "previous_state": None,
        }


def _remove_reaction(model, edit):
    rid = edit["id"]
    try:
        rxn = model.reactions.get_by_id(rid)
    except KeyError:
        hint = _suggest_id(model, "reaction", rid)
        raise KeyError(f"Reaction '{rid}' not found in model.{hint}")

    prev = {
        "stoichiometry": {m.id: c for m, c in rxn.metabolites.items()},
        "bounds": [rxn.lower_bound, rxn.upper_bound],
        "gene_reaction_rule": rxn.gene_reaction_rule,
    }

    model.remove_reactions([rxn])

    return {
        "edit": edit,
        "status": "ok",
        "message": f"Removed reaction {rid}",
        "previous_state": prev,
    }


def _knockout_gene(model, edit):
    gid = edit["id"]
    try:
        model.genes.get_by_id(gid)
    except KeyError:
        hint = _suggest_id(model, "gene", gid)
        raise KeyError(f"Gene '{gid}' not found in model.{hint}")

    # Track which reactions exist before
    before_rxns = {r.id for r in model.reactions}

    cobra.manipulation.remove_genes(model, [gid], remove_reactions=True)

    removed = before_rxns - {r.id for r in model.reactions}

    return {
        "edit": edit,
        "status": "ok",
        "message": f"Knocked out gene {gid}, removed {len(removed)} reaction(s)",
        "previous_state": {"removed_reactions": sorted(removed)},
    }


def _set_bounds(model, edit):
    rid = edit["reaction"]
    try:
        rxn = model.reactions.get_by_id(rid)
    except KeyError:
        hint = _suggest_id(model, "reaction", rid)
        raise KeyError(f"Reaction '{rid}' not found in model.{hint}")

    prev = {"lower": rxn.lower_bound, "upper": rxn.upper_bound}

    rxn.lower_bound = edit["lower"]
    rxn.upper_bound = edit["upper"]

    return {
        "edit": edit,
        "status": "ok",
        "message": f"Set bounds on {rid}: [{edit['lower']}, {edit['upper']}]",
        "previous_state": prev,
    }


def _add_reaction(model, edit):
    rid = edit["id"]

    # Check if reaction already exists
    if rid in model.reactions:
        raise ValueError(f"Reaction '{rid}' already exists in model.")

    rxn = cobra.Reaction(rid)
    rxn.name = edit.get("name", "")
    rxn.lower_bound = edit["bounds"][0]
    rxn.upper_bound = edit["bounds"][1]

    if "gene_reaction_rule" in edit:
        rxn.gene_reaction_rule = edit["gene_reaction_rule"]
    if "subsystem" in edit:
        rxn.subsystem = edit["subsystem"]

    # Build metabolite dict — metabolites must already exist in the model
    met_dict = {}
    for met_id, coeff in edit["metabolites"].items():
        try:
            met = model.metabolites.get_by_id(met_id)
        except KeyError:
            hint = _suggest_id(model, "metabolite", met_id)
            raise KeyError(
                f"Metabolite '{met_id}' not found in model (needed for reaction "
                f"'{rid}'). Add it first with an 'add_metabolite' edit.{hint}"
            )
        met_dict[met] = coeff

    rxn.add_metabolites(met_dict)
    model.add_reactions([rxn])

    return {
        "edit": edit,
        "status": "ok",
        "message": f"Added reaction {rid} with {len(met_dict)} metabolites",
        "previous_state": None,
    }


def _add_metabolite(model, edit):
    mid = edit["id"]

    # Check if metabolite already exists
    if mid in model.metabolites:
        raise ValueError(f"Metabolite '{mid}' already exists in model.")

    met = cobra.Metabolite(
        mid,
        formula=edit["formula"],
        compartment=edit["compartment"],
        name=edit.get("name", mid),
    )
    if "charge" in edit:
        met.charge = edit["charge"]

    model.add_metabolites([met])

    return {
        "edit": edit,
        "status": "ok",
        "message": f"Added metabolite {mid} ({edit['formula']}, {edit['compartment']})",
        "previous_state": None,
    }


def _set_objective(model, edit):
    rid = edit["reaction"]
    try:
        model.reactions.get_by_id(rid)
    except KeyError:
        hint = _suggest_id(model, "reaction", rid)
        raise KeyError(f"Reaction '{rid}' not found in model.{hint}")

    prev = {"objective": str(model.objective)}

    model.objective = rid

    return {
        "edit": edit,
        "status": "ok",
        "message": f"Set objective to {rid}",
        "previous_state": prev,
    }


# Handler dispatch table
_HANDLERS = {
    "remove_reaction": _remove_reaction,
    "knockout_gene": _knockout_gene,
    "set_bounds": _set_bounds,
    "add_reaction": _add_reaction,
    "add_metabolite": _add_metabolite,
    "set_objective": _set_objective,
}


# ---------------------------------------------------------------------------
# Internal: formatting helpers
# ---------------------------------------------------------------------------

def _format_prev_state(prev):
    """Format a previous_state dict as a compact string for the report table."""
    if prev is None:
        return "-"
    parts = []
    for k, v in prev.items():
        parts.append(f"{k}={v}")
    return "; ".join(parts)
