"""
bigg_utils.py — Browse and import reactions from the BiGG universal model.

Usage:
    import fbautils
    uni = fbautils.load_universal("path/to/universal_model.json")
    fbautils.search_universal("fumarase", universal=uni)

    # Or import individual functions:
    from fbautils.bigg_utils import load_universal, search_universal, reaction_to_edits
"""

import json

import cobra
from cobra.io.dict import model_from_dict

from .model_query import search, reaction_info as _reaction_info, _fuzzy_match, _print_table


# ---------------------------------------------------------------------------
# Module-level cache
# ---------------------------------------------------------------------------

_universal_cache = {}


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def load_universal(path, force_reload=False):
    """Load the BiGG universal model from disk.

    The BiGG universal model is distributed as JSON
    (``universal_model.json``), though SBML files are also supported.
    The loader is chosen from the file extension: ``.json`` uses
    ``cobra.io.load_json_model``; anything else falls back to
    ``cobra.io.read_sbml_model``.

    The model is cached after the first load so subsequent calls return
    instantly. Pass ``force_reload=True`` to re-read from disk.

    Parameters
    ----------
    path : str
        Path to the universal model file (``.json`` or SBML).
    force_reload : bool
        If True, reload even if already cached.

    Returns
    -------
    cobra.Model
    """
    if path in _universal_cache and not force_reload:
        return _universal_cache[path]

    print(f"Loading universal model from {path} (this may take a moment)...")
    if path.lower().endswith(".json"):
        with open(path, "r") as fh:
            obj = json.load(fh)
        _normalize_bigg_annotations(obj)
        model = model_from_dict(obj)
    else:
        model = cobra.io.read_sbml_model(path)
    _universal_cache[path] = model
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
                      reason="", replacement=None, skip_existing_metabolites=True):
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
    replacement : dict, optional
        Maps universal metabolite IDs to target model IDs for cases where
        the target model uses non-standard naming. For example::

            replacement={"glc__D_c": "glc_c", "nad_c": "NAD_c"}

        Metabolites not present in ``replacement`` keep their universal ID.
        This mirrors CobraMod's ``replacement`` parameter for manual ID
        curation when automated mapping breaks down.
    skip_existing_metabolites : bool
        If True (default), generated ``add_metabolite`` edits include
        ``skip_if_exists=True`` so that metabolites already present in the
        target model are silently skipped rather than raising an error.
        Set to False to restore the original strict behaviour (crash on
        duplicates). Changed from False in a prior version.

    Returns
    -------
    list of dict
        Edit dicts ready to append to an edit list and pass to
        ``model_prep.apply_edits``.
    """
    uni = _resolve_universal(sbml_path, universal)
    rxn = uni.reactions.get_by_id(rxn_id)

    replacement = replacement or {}
    edits = []
    met_id_map = {}  # universal met id -> target met id

    for met, coeff in rxn.metabolites.items():
        # Apply replacement mapping if provided, otherwise keep universal ID
        target_id = replacement.get(met.id, met.id)
        target_compartment = met.compartment or _infer_compartment(met.id, compartment)

        met_id_map[met.id] = target_id

        # Generate add_metabolite edit
        met_edit = {
            "type": "add_metabolite",
            "id": target_id,
            "name": met.name or target_id,
            "formula": met.formula or "",
            "compartment": target_compartment,
            "charge": met.charge if met.charge is not None else 0,
            "reason": reason or f"Metabolite for {rxn_id} (from BiGG universal)",
        }
        if skip_existing_metabolites:
            met_edit["skip_if_exists"] = True
        edits.append(met_edit)

    # Generate add_reaction edit (using remapped metabolite IDs in stoichiometry)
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
    if replacement:
        print(f"  ID replacements applied: {replacement}")

    return edits


def pathway_to_edits(rxn_ids, compartment="c", sbml_path=None, universal=None,
                     reason="", replacement=None, skip_existing_metabolites=True,
                     model=None, avoid_list=None):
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
    replacement : dict, optional
        Maps universal metabolite IDs to target model IDs. Passed through to
        each ``reaction_to_edits`` call. See ``reaction_to_edits`` for details.
    skip_existing_metabolites : bool
        Passed through to each ``reaction_to_edits`` call (default True).
    model : cobra.Model, optional
        If provided, reactions whose IDs already appear in this model are
        automatically skipped (equivalent to adding them to ``avoid_list``).
        Use this when extending an existing model to avoid duplicate-reaction
        errors. Mirrors CobraMod's behaviour of not re-adding existing reactions.
    avoid_list : list of str, optional
        Explicit list of reaction IDs to skip unconditionally, regardless of
        whether they appear in ``model``. Mirrors CobraMod's ``avoid_list``
        parameter.

    Returns
    -------
    list of dict
        Edit dicts (add_metabolite edits first, then add_reaction edits).
    """
    uni = _resolve_universal(sbml_path, universal)

    # Build the set of reaction IDs to skip
    skip_ids = set(avoid_list or [])
    if model is not None:
        skip_ids.update(r.id for r in model.reactions)

    seen_mets = set()
    met_edits = []
    rxn_edits = []

    for rxn_id in rxn_ids:
        if rxn_id in skip_ids:
            print(f"  Skipping {rxn_id} (already in model or in avoid_list)")
            continue

        edits = reaction_to_edits(
            rxn_id, compartment=compartment, universal=uni,
            reason=reason, replacement=replacement,
            skip_existing_metabolites=skip_existing_metabolites,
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


def _normalize_bigg_annotations(obj):
    """Convert BiGG JSON list-style annotations into dicts in-place.

    The BiGG universal JSON stores annotations as lists of ``[key, value]``
    pairs; cobra's ``model_from_dict`` requires dicts. Duplicate keys are
    collapsed into a list of values so no identifiers are lost.
    """
    def fix(entries):
        for entry in entries:
            ann = entry.get("annotation")
            if not isinstance(ann, list):
                continue
            as_dict = {}
            for pair in ann:
                if not (isinstance(pair, (list, tuple)) and len(pair) == 2):
                    continue
                key, value = pair
                if key in as_dict:
                    existing = as_dict[key]
                    if isinstance(existing, list):
                        existing.append(value)
                    else:
                        as_dict[key] = [existing, value]
                else:
                    as_dict[key] = value
            entry["annotation"] = as_dict

    fix(obj.get("metabolites", []))
    fix(obj.get("reactions", []))
    fix(obj.get("genes", []))


def _infer_compartment(met_id, default="c"):
    """Infer compartment from a metabolite ID suffix like _c, _e, _p."""
    for suffix in ("_c", "_e", "_p", "_m", "_x", "_r", "_n", "_v", "_l"):
        if met_id.endswith(suffix):
            return suffix[1:]  # strip the underscore
    return default
