"""
model_query.py — Search, inspect, and diagnose COBRApy models interactively.

Usage:
    import fbautils
    fbautils.search(model, "succinate")

    # Or import individual functions:
    from fbautils.model_query import search, reaction_info, metabolite_reactions, exchanges
"""

import difflib
import re

import cobra


# ---------------------------------------------------------------------------
# Internal helpers (also used by model_prep and bigg_utils)
# ---------------------------------------------------------------------------

def _fuzzy_match(query, candidates, top_n=10):
    """Core fuzzy matching against (id, name) tuples.

    Parameters
    ----------
    query : str
        Search string.
    candidates : list of (str, str)
        Each entry is (id, name).
    top_n : int
        Maximum results to return.

    Returns
    -------
    list of dict
        Sorted by score descending. Keys: id, name, score.
    """
    q = query.lower()
    results = []
    for cid, cname in candidates:
        cid_low = cid.lower()
        cname_low = cname.lower() if cname else ""

        # Exact substring match gets top score
        if q in cid_low or q in cname_low:
            score = 1.0
        else:
            score_id = difflib.SequenceMatcher(None, q, cid_low).ratio()
            score_name = difflib.SequenceMatcher(None, q, cname_low).ratio() if cname_low else 0.0
            score = max(score_id, score_name)

        if score >= 0.4:
            results.append({"id": cid, "name": cname or "", "score": round(score, 3)})

    results.sort(key=lambda r: r["score"], reverse=True)
    return results[:top_n]


def _suggest_id(model, object_type, bad_id):
    """Generate a 'did you mean?' suggestion string for error messages.

    Parameters
    ----------
    object_type : str
        One of "reaction", "metabolite", "gene".
    """
    if object_type == "reaction":
        candidates = [(r.id, r.name) for r in model.reactions]
    elif object_type == "metabolite":
        candidates = [(m.id, m.name) for m in model.metabolites]
    elif object_type == "gene":
        candidates = [(g.id, g.name) for g in model.genes]
    else:
        return ""

    matches = _fuzzy_match(bad_id, candidates, top_n=5)
    if not matches:
        return ""
    suggestions = ", ".join(m["id"] for m in matches)
    return f" Did you mean one of: {suggestions}?"


def _print_table(headers, rows):
    """Print a simple column-aligned table to stdout."""
    if not rows:
        print("(no results)")
        return

    # Compute column widths
    str_rows = [[str(cell) for cell in row] for row in rows]
    widths = [len(h) for h in headers]
    for row in str_rows:
        for i, cell in enumerate(row):
            if i < len(widths):
                widths[i] = max(widths[i], len(cell))

    # Format
    fmt = "  ".join(f"{{:<{w}}}" for w in widths)
    print(fmt.format(*headers))
    print(fmt.format(*("-" * w for w in widths)))
    for row in str_rows:
        # Pad row if shorter than headers
        padded = row + [""] * (len(headers) - len(row))
        print(fmt.format(*padded))


# ---------------------------------------------------------------------------
# Fuzzy search
# ---------------------------------------------------------------------------

def search(model, query, kind="both", top_n=10):
    """Fuzzy search for reactions and/or metabolites by name or ID.

    Parameters
    ----------
    model : cobra.Model
    query : str
        Search string (case-insensitive).
    kind : str
        "reactions", "metabolites", or "both".
    top_n : int
        Maximum results per category.

    Returns
    -------
    list of dict
        Keys: type, id, name, score.
    """
    results = []

    if kind in ("reactions", "both"):
        candidates = [(r.id, r.name) for r in model.reactions]
        for m in _fuzzy_match(query, candidates, top_n):
            m["type"] = "reaction"
            results.append(m)

    if kind in ("metabolites", "both"):
        candidates = [(m.id, m.name) for m in model.metabolites]
        for m in _fuzzy_match(query, candidates, top_n):
            m["type"] = "metabolite"
            results.append(m)

    results.sort(key=lambda r: r["score"], reverse=True)

    # Print results
    if results:
        _print_table(
            ["Type", "ID", "Name", "Score"],
            [[r["type"], r["id"], r["name"], r["score"]] for r in results],
        )
    else:
        print(f"No matches for '{query}'.")

    return results


def search_reactions(model, query, top_n=10):
    """Fuzzy search reactions only."""
    return search(model, query, kind="reactions", top_n=top_n)


def search_metabolites(model, query, top_n=10):
    """Fuzzy search metabolites only."""
    return search(model, query, kind="metabolites", top_n=top_n)


# ---------------------------------------------------------------------------
# Query functions
# ---------------------------------------------------------------------------

def metabolite_reactions(model, met_id):
    """List all reactions that a given metabolite participates in.

    Returns list of cobra.Reaction objects. Prints a summary table.
    """
    try:
        met = model.metabolites.get_by_id(met_id)
    except KeyError:
        hint = _suggest_id(model, "metabolite", met_id)
        raise KeyError(f"Metabolite '{met_id}' not found in model.{hint}")

    rxns = list(met.reactions)
    rxns.sort(key=lambda r: r.id)

    rows = []
    for r in rxns:
        coeff = r.metabolites[met]
        role = "product" if coeff > 0 else "reactant"
        rows.append([r.id, r.name, coeff, role, f"[{r.lower_bound}, {r.upper_bound}]"])

    _print_table(["Reaction", "Name", "Coeff", "Role", "Bounds"], rows)
    return rxns


def reaction_metabolites(model, rxn_id):
    """Show all metabolites in a reaction with stoichiometric coefficients.

    Returns dict {metabolite_id: coefficient}. Prints a summary table.
    """
    try:
        rxn = model.reactions.get_by_id(rxn_id)
    except KeyError:
        hint = _suggest_id(model, "reaction", rxn_id)
        raise KeyError(f"Reaction '{rxn_id}' not found in model.{hint}")

    result = {}
    rows = []
    for met, coeff in sorted(rxn.metabolites.items(), key=lambda x: x[0].id):
        result[met.id] = coeff
        rows.append([met.id, met.name, coeff, met.compartment, met.formula or ""])

    _print_table(["Metabolite", "Name", "Coeff", "Compartment", "Formula"], rows)
    return result


def exchanges(model):
    """List all boundary/exchange reactions.

    Returns list of cobra.Reaction objects. Prints a summary table.
    """
    rxns = sorted(model.exchanges, key=lambda r: r.id)

    rows = []
    for r in rxns:
        mets = ", ".join(m.id for m in r.metabolites)
        rows.append([r.id, r.name, f"[{r.lower_bound}, {r.upper_bound}]", mets])

    _print_table(["Reaction", "Name", "Bounds", "Metabolites"], rows)
    return rxns


def subsystem_reactions(model, subsystem, fuzzy=True):
    """List all reactions in a given subsystem/pathway.

    If fuzzy=True, uses case-insensitive substring matching.
    Returns list of cobra.Reaction objects.
    """
    sub_lower = subsystem.lower()
    rxns = []
    for r in model.reactions:
        rsub = r.subsystem or ""
        if fuzzy:
            if sub_lower in rsub.lower():
                rxns.append(r)
        else:
            if rsub == subsystem:
                rxns.append(r)

    rxns.sort(key=lambda r: r.id)

    rows = []
    for r in rxns:
        rows.append([r.id, r.name, r.subsystem, f"[{r.lower_bound}, {r.upper_bound}]"])

    _print_table(["Reaction", "Name", "Subsystem", "Bounds"], rows)
    return rxns


def list_subsystems(model):
    """List all unique subsystem names in the model, sorted alphabetically."""
    subs = sorted({r.subsystem for r in model.reactions if r.subsystem})
    for s in subs:
        count = sum(1 for r in model.reactions if r.subsystem == s)
        print(f"  {s} ({count} reactions)")
    return subs


def gene_reactions(model, gene_id):
    """All reactions associated with a gene.

    Returns list of cobra.Reaction objects.
    """
    try:
        gene = model.genes.get_by_id(gene_id)
    except KeyError:
        hint = _suggest_id(model, "gene", gene_id)
        raise KeyError(f"Gene '{gene_id}' not found in model.{hint}")

    rxns = sorted(gene.reactions, key=lambda r: r.id)

    rows = []
    for r in rxns:
        rows.append([r.id, r.name, r.gene_reaction_rule])

    _print_table(["Reaction", "Name", "Gene Rule"], rows)
    return rxns


# ---------------------------------------------------------------------------
# Detail functions
# ---------------------------------------------------------------------------

def reaction_info(model, rxn_id):
    """Detailed info about a single reaction. Prints a formatted summary.

    Returns
    -------
    dict with keys: id, name, stoichiometry, lower_bound, upper_bound,
    gene_reaction_rule, subsystem, reversible, flux.
    """
    try:
        rxn = model.reactions.get_by_id(rxn_id)
    except KeyError:
        hint = _suggest_id(model, "reaction", rxn_id)
        raise KeyError(f"Reaction '{rxn_id}' not found in model.{hint}")

    stoich = {m.id: c for m, c in rxn.metabolites.items()}

    flux = None
    if model.solver.status == "optimal":
        try:
            flux = rxn.flux
        except Exception:
            pass

    info = {
        "id": rxn.id,
        "name": rxn.name,
        "stoichiometry": stoich,
        "reaction_string": rxn.reaction,
        "lower_bound": rxn.lower_bound,
        "upper_bound": rxn.upper_bound,
        "gene_reaction_rule": rxn.gene_reaction_rule,
        "subsystem": rxn.subsystem,
        "reversible": rxn.reversibility,
        "flux": flux,
    }

    # Print summary
    print(f"Reaction: {rxn.id}")
    print(f"  Name:      {rxn.name}")
    print(f"  Equation:  {rxn.reaction}")
    print(f"  Bounds:    [{rxn.lower_bound}, {rxn.upper_bound}]")
    print(f"  Subsystem: {rxn.subsystem}")
    print(f"  Gene rule: {rxn.gene_reaction_rule}")
    if flux is not None:
        print(f"  Flux:      {flux:.6g}")
    print()

    return info


def metabolite_info(model, met_id):
    """Detailed info about a single metabolite. Prints a formatted summary.

    Returns
    -------
    dict with keys: id, name, formula, compartment, charge,
    reactions, producing, consuming.
    """
    try:
        met = model.metabolites.get_by_id(met_id)
    except KeyError:
        hint = _suggest_id(model, "metabolite", met_id)
        raise KeyError(f"Metabolite '{met_id}' not found in model.{hint}")

    producing = []
    consuming = []
    for rxn in met.reactions:
        coeff = rxn.metabolites[met]
        if coeff > 0:
            producing.append(rxn.id)
        else:
            consuming.append(rxn.id)

    info = {
        "id": met.id,
        "name": met.name,
        "formula": met.formula,
        "compartment": met.compartment,
        "charge": met.charge,
        "reactions": sorted(r.id for r in met.reactions),
        "producing": sorted(producing),
        "consuming": sorted(consuming),
    }

    # Print summary
    print(f"Metabolite: {met.id}")
    print(f"  Name:        {met.name}")
    print(f"  Formula:     {met.formula}")
    print(f"  Compartment: {met.compartment}")
    print(f"  Charge:      {met.charge}")
    print(f"  Reactions:   {len(met.reactions)} total")
    print(f"    Producing ({len(producing)}): {', '.join(sorted(producing)) or '(none)'}")
    print(f"    Consuming ({len(consuming)}): {', '.join(sorted(consuming)) or '(none)'}")
    print()

    return info


# ---------------------------------------------------------------------------
# Diagnostic functions
# ---------------------------------------------------------------------------

def dead_ends(model):
    """Find dead-end metabolites (only produced or only consumed).

    Excludes metabolites in boundary/exchange reactions.

    Returns
    -------
    dict with keys: only_produced, only_consumed (lists of metabolite IDs).
    """
    exchange_mets = set()
    for rxn in model.exchanges:
        for m in rxn.metabolites:
            exchange_mets.add(m.id)

    only_produced = []
    only_consumed = []

    for met in model.metabolites:
        if met.id in exchange_mets:
            continue

        has_production = False
        has_consumption = False
        for rxn in met.reactions:
            coeff = rxn.metabolites[met]
            # Account for reversibility
            if rxn.reversibility:
                has_production = True
                has_consumption = True
            else:
                if coeff > 0:
                    has_production = True
                elif coeff < 0:
                    has_consumption = True

        if has_production and not has_consumption:
            only_produced.append(met.id)
        elif has_consumption and not has_production:
            only_consumed.append(met.id)

    result = {
        "only_produced": sorted(only_produced),
        "only_consumed": sorted(only_consumed),
    }

    print(f"Dead-end metabolites (excluding exchange):")
    print(f"  Only produced ({len(only_produced)}): {', '.join(sorted(only_produced)) or '(none)'}")
    print(f"  Only consumed ({len(only_consumed)}): {', '.join(sorted(only_consumed)) or '(none)'}")

    return result


def orphan_genes(model):
    """Genes with no associated reactions.

    Returns list of gene ID strings.
    """
    orphans = sorted(g.id for g in model.genes if len(g.reactions) == 0)
    print(f"Orphan genes ({len(orphans)}): {', '.join(orphans) or '(none)'}")
    return orphans


def mass_balance_check(model, rxn_id=None):
    """Check mass/charge balance for reactions.

    Parameters
    ----------
    rxn_id : str, optional
        If given, check only that reaction. Otherwise check all and return
        only imbalanced ones.

    Returns
    -------
    list of dict
        Each dict has keys: reaction, imbalance.
    """
    if rxn_id is not None:
        try:
            rxn = model.reactions.get_by_id(rxn_id)
        except KeyError:
            hint = _suggest_id(model, "reaction", rxn_id)
            raise KeyError(f"Reaction '{rxn_id}' not found in model.{hint}")
        reactions = [rxn]
    else:
        reactions = model.reactions

    imbalanced = []
    for rxn in reactions:
        balance = rxn.check_mass_balance()
        if balance:
            imbalanced.append({"reaction": rxn.id, "imbalance": dict(balance)})

    if imbalanced:
        rows = [[d["reaction"], str(d["imbalance"])] for d in imbalanced]
        _print_table(["Reaction", "Imbalance"], rows)
    else:
        print("All checked reactions are mass-balanced.")

    return imbalanced


def reaction_feasibility_check(model, rxn_ids=None, threshold=1e-6):
    """Test whether reactions can carry non-zero flux in the current model.

    Uses flux variability analysis (FVA) to find the achievable min and max
    flux for each reaction. Reactions where both the minimum and maximum
    are within ``threshold`` of zero are classified as infeasible in the
    current model context (given the current bounds and media).

    Infeasibility here means "cannot carry flux given current model state"
    — it does not mean the reaction itself is wrong. Common causes include
    missing transport reactions, unavailable upstream metabolites, or
    overly restrictive exchange bounds. Use ``dead_ends``,
    ``metabolite_reactions``, and ``transport_and_exchange_edits`` to
    investigate.

    Parameters
    ----------
    model : cobra.Model
    rxn_ids : list of str, optional
        Reaction IDs to test. If None, all non-exchange reactions are tested.
    threshold : float
        Flux magnitude below which a reaction is considered infeasible.
        Default 1e-6.

    Returns
    -------
    dict
        Keys: ``feasible`` (list of str) and ``infeasible`` (list of str).
    """
    import cobra.flux_analysis

    # Model must be feasible before FVA is meaningful
    sol = model.optimize()
    if sol.status != "optimal":
        print(
            f"reaction_feasibility_check: model is not feasible "
            f"(status: {sol.status}). Cannot run FVA."
        )
        return {"feasible": [], "infeasible": []}

    # Resolve rxn_ids to Reaction objects
    if rxn_ids is None:
        reactions = [r for r in model.reactions if r not in model.exchanges]
    else:
        reactions = []
        for rid in rxn_ids:
            try:
                reactions.append(model.reactions.get_by_id(rid))
            except KeyError:
                hint = _suggest_id(model, "reaction", rid)
                raise KeyError(f"Reaction '{rid}' not found in model.{hint}")

    if not reactions:
        print("reaction_feasibility_check: no reactions to test.")
        return {"feasible": [], "infeasible": []}

    fva = cobra.flux_analysis.flux_variability_analysis(
        model, reaction_list=reactions
    )

    feasible = []
    infeasible = []
    rows = []
    for rxn in reactions:
        lo = fva.loc[rxn.id, "minimum"]
        hi = fva.loc[rxn.id, "maximum"]
        if abs(lo) > threshold or abs(hi) > threshold:
            feasible.append(rxn.id)
            status = "feasible"
        else:
            infeasible.append(rxn.id)
            status = "INFEASIBLE"
        rows.append([rxn.id, f"{lo:.4g}", f"{hi:.4g}", status])

    _print_table(["Reaction", "Min flux", "Max flux", "Status"], rows)
    print(
        f"\n  Feasible: {len(feasible)}  |  Infeasible: {len(infeasible)}"
    )
    if infeasible:
        print(
            "  Tip: infeasible reactions may need transport reactions, "
            "upstream metabolites, or relaxed exchange bounds."
        )

    return {"feasible": feasible, "infeasible": infeasible}
