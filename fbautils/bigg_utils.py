"""
bigg_utils.py — Browse and import reactions from the BiGG universal model.

Usage:
    import fbautils
    uni = fbautils.load_universal("path/to/bigg_universal.xml")
    fbautils.search_universal("fumarase", universal=uni)

    # Or import individual functions:
    from fbautils.bigg_utils import load_universal, search_universal, reaction_to_edits
"""

import cobra

from .model_query import search, reaction_info as _reaction_info, _fuzzy_match, _print_table


# ---------------------------------------------------------------------------
# Module-level cache
# ---------------------------------------------------------------------------

_universal_cache = {}


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def load_universal(sbml_path, force_reload=False):
    """Load the BiGG universal model from an SBML file.

    The model is cached after the first load so subsequent calls return
    instantly. Pass ``force_reload=True`` to re-read from disk.

    Parameters
    ----------
    sbml_path : str
        Path to the universal model SBML file.
    force_reload : bool
        If True, reload even if already cached.

    Returns
    -------
    cobra.Model
    """
    if sbml_path in _universal_cache and not force_reload:
        return _universal_cache[sbml_path]

    print(f"Loading universal model from {sbml_path} (this may take a moment)...")
    model = cobra.io.read_sbml_model(sbml_path)
    _universal_cache[sbml_path] = model
    print(f"  Loaded: {len(model.reactions)} reactions, "
          f"{len(model.metabolites)} metabolites")
    return model


def search_universal(query, kind="reactions", top_n=15,
                     sbml_path=None, universal=None):
    """Fuzzy search the universal model for reactions or metabolites.

    You must provide either ``sbml_path`` (will load/cache the model) or
    an already-loaded ``universal`` model object.

    Parameters
    ----------
    query : str
        Search string.
    kind : str
        "reactions", "metabolites", or "both".
    top_n : int
        Max results per category.
    sbml_path : str, optional
        Path to universal SBML (loaded and cached automatically).
    universal : cobra.Model, optional
        Pre-loaded universal model.

    Returns
    -------
    list of dict
        As returned by model_query.search.
    """
    uni = _resolve_universal(sbml_path, universal)
    return search(uni, query, kind=kind, top_n=top_n)


def reaction_detail(rxn_id, sbml_path=None, universal=None):
    """Show full details of a reaction in the universal model.

    Parameters
    ----------
    rxn_id : str
        Reaction ID in the universal model.

    Returns
    -------
    dict
        As returned by model_query.reaction_info.
    """
    uni = _resolve_universal(sbml_path, universal)
    return _reaction_info(uni, rxn_id)


def check_metabolite_overlap(rxn_id, model, sbml_path=None, universal=None):
    """Check which metabolites from a universal reaction exist in the working model.

    Parameters
    ----------
    rxn_id : str
        Reaction ID in the universal model.
    model : cobra.Model
        The working model to check against.

    Returns
    -------
    dict
        Keys: reaction_id, found (list), missing (list).
    """
    uni = _resolve_universal(sbml_path, universal)
    rxn = uni.reactions.get_by_id(rxn_id)

    found = []
    missing = []
    for met in rxn.metabolites:
        if met.id in model.metabolites:
            found.append(met.id)
        else:
            missing.append(met.id)

    result = {
        "reaction_id": rxn_id,
        "found": sorted(found),
        "missing": sorted(missing),
    }

    print(f"Metabolite overlap for {rxn_id}:")
    print(f"  Already in model ({len(found)}): {', '.join(sorted(found)) or '(none)'}")
    print(f"  Need to add ({len(missing)}): {', '.join(sorted(missing)) or '(none)'}")

    return result


def reaction_to_edits(rxn_id, compartment="c", sbml_path=None, universal=None,
                      reason=""):
    """Convert a universal model reaction into edit dicts for model_prep.

    Generates ``add_metabolite`` edits for metabolites not typically found
    in target models, followed by one ``add_reaction`` edit.

    Compartment mapping: metabolite IDs in the universal model usually end
    with a compartment suffix (e.g., ``_c``, ``_e``). These suffixes are
    preserved as-is. If a metabolite has no recognized compartment suffix,
    the ``compartment`` parameter is used as the default.

    Parameters
    ----------
    rxn_id : str
        Reaction ID in the universal model.
    compartment : str
        Default compartment for metabolites without a compartment suffix.
    sbml_path : str, optional
    universal : cobra.Model, optional
    reason : str
        Reason string to include in every generated edit dict.

    Returns
    -------
    list of dict
        Edit dicts ready to append to an edit list and pass to
        ``model_prep.apply_edits``.
    """
    uni = _resolve_universal(sbml_path, universal)
    rxn = uni.reactions.get_by_id(rxn_id)

    edits = []
    met_id_map = {}  # universal met id -> target met id

    for met, coeff in rxn.metabolites.items():
        target_id = met.id
        target_compartment = met.compartment or _infer_compartment(met.id, compartment)

        met_id_map[met.id] = target_id

        # Generate add_metabolite edit
        edits.append({
            "type": "add_metabolite",
            "id": target_id,
            "name": met.name or target_id,
            "formula": met.formula or "",
            "compartment": target_compartment,
            "charge": met.charge if met.charge is not None else 0,
            "reason": reason or f"Metabolite for {rxn_id} (from BiGG universal)",
        })

    # Generate add_reaction edit
    stoich = {met_id_map[m.id]: c for m, c in rxn.metabolites.items()}
    rxn_edit = {
        "type": "add_reaction",
        "id": rxn_id,
        "name": rxn.name or rxn_id,
        "metabolites": stoich,
        "bounds": [rxn.lower_bound, rxn.upper_bound],
        "reason": reason or f"Added from BiGG universal model",
    }
    if rxn.gene_reaction_rule:
        rxn_edit["gene_reaction_rule"] = rxn.gene_reaction_rule
    if rxn.subsystem:
        rxn_edit["subsystem"] = rxn.subsystem

    edits.append(rxn_edit)

    # Print summary
    print(f"Generated {len(edits)} edits for reaction {rxn_id}:")
    print(f"  {len(edits) - 1} add_metabolite + 1 add_reaction")
    print(f"  Equation: {rxn.reaction}")

    return edits


def pathway_to_edits(rxn_ids, compartment="c", sbml_path=None, universal=None,
                     reason=""):
    """Convert multiple universal model reactions into an ordered edit list.

    Deduplicates ``add_metabolite`` edits when the same metabolite appears
    in multiple reactions.

    Parameters
    ----------
    rxn_ids : list of str
        Reaction IDs in the universal model.
    compartment : str
        Default compartment for unmapped metabolites.
    sbml_path : str, optional
    universal : cobra.Model, optional
    reason : str

    Returns
    -------
    list of dict
        Edit dicts (add_metabolite edits first, then add_reaction edits).
    """
    uni = _resolve_universal(sbml_path, universal)

    seen_mets = set()
    met_edits = []
    rxn_edits = []

    for rxn_id in rxn_ids:
        edits = reaction_to_edits(
            rxn_id, compartment=compartment, universal=uni,
            reason=reason,
        )
        for e in edits:
            if e["type"] == "add_metabolite":
                if e["id"] not in seen_mets:
                    seen_mets.add(e["id"])
                    met_edits.append(e)
            else:
                rxn_edits.append(e)

    all_edits = met_edits + rxn_edits

    print(f"\nPathway summary: {len(met_edits)} metabolites + {len(rxn_edits)} reactions")

    return all_edits


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _resolve_universal(sbml_path, universal):
    """Get the universal model from either argument."""
    if universal is not None:
        return universal
    if sbml_path is not None:
        return load_universal(sbml_path)
    raise ValueError(
        "Provide either sbml_path or universal (pre-loaded model)."
    )


def _infer_compartment(met_id, default="c"):
    """Infer compartment from a metabolite ID suffix like _c, _e, _p."""
    for suffix in ("_c", "_e", "_p", "_m", "_x", "_r", "_n", "_v", "_l"):
        if met_id.endswith(suffix):
            return suffix[1:]  # strip the underscore
    return default
