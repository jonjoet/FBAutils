"""
model_query.py — Search, inspect, and diagnose COBRApy models interactively.

Usage:
    import fbautils
    fbautils.search(model, "succinate")

    # Or import individual functions:
    from fbautils.model_query import search, reaction_info, metabolite_reactions, exchanges

Return values from query functions are plain ``list`` / ``dict`` subclasses
whose ``repr`` is a pre-rendered summary. In a Jupyter cell that means:

    fbautils.search(model, "succ")          # shows the summary, nothing else
    results = fbautils.search(model, "succ") # silent; results is a list
    print(results)                           # shows the summary on demand

Every list or dict operation (indexing, iteration, ``len``, json dumping,
etc.) still works as expected.
"""

import difflib
import re

import cobra


# ---------------------------------------------------------------------------
# Pretty-result wrappers
# ---------------------------------------------------------------------------

class _PrettyList(list):
    """List subclass whose repr is a pre-rendered summary.

    ``_repr_pretty_`` is implemented because IPython's pretty printer
    type-dispatches on ``list`` via MRO, which would otherwise produce a
    truncated ``[{...}, {...}, ...]`` display and ignore ``__repr__``.
    """

    def __init__(self, data, summary):
        super().__init__(data)
        self._summary = summary

    def __repr__(self):
        return self._summary

    def __str__(self):
        return self._summary

    def _repr_pretty_(self, p, cycle):
        p.text(self._summary)


class _PrettyDict(dict):
    """Dict subclass whose repr is a pre-rendered summary.

    See ``_PrettyList`` for why ``_repr_pretty_`` is defined.
    """

    def __init__(self, data, summary):
        super().__init__(data)
        self._summary = summary

    def __repr__(self):
        return self._summary

    def __str__(self):
        return self._summary

    def _repr_pretty_(self, p, cycle):
        p.text(self._summary)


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
    top_n : int | None
        Maximum results to return. ``None`` returns every match above the
        score threshold.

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
    if top_n is None:
        return results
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


def _format_table(headers, rows):
    """Return a column-aligned table as a string."""
    if not rows:
        return "(no results)"

    str_rows = [[str(cell) for cell in row] for row in rows]
    widths = [len(h) for h in headers]
    for row in str_rows:
        for i, cell in enumerate(row):
            if i < len(widths):
                widths[i] = max(widths[i], len(cell))

    fmt = "  ".join(f"{{:<{w}}}" for w in widths)
    lines = [fmt.format(*headers), fmt.format(*("-" * w for w in widths))]
    for row in str_rows:
        padded = row + [""] * (len(headers) - len(row))
        lines.append(fmt.format(*padded))
    return "\n".join(lines)


def _print_table(headers, rows):
    """Backwards-compatible wrapper: prints the formatted table."""
    print(_format_table(headers, rows))


# ---------------------------------------------------------------------------
# Fuzzy search
# ---------------------------------------------------------------------------

def search(model, query, kind="both", top_n=10):
    """Fuzzy search for reactions and/or metabolites by name or ID.

    The returned value behaves as a ``list`` of result dicts and renders as
    a formatted summary table when displayed in a Jupyter cell or printed.

    Parameters
    ----------
    model : cobra.Model
    query : str
        Search string (case-insensitive).
    kind : str
        "reactions", "metabolites", or "both".
    top_n : int | None
        Maximum results per category. Pass ``None`` to return every match
        above the fuzzy-score threshold (no cap).

    Returns
    -------
    list of dict
        Keys: type, id, name, score.
    """
    results = []
    total = 0

    if kind in ("reactions", "both"):
        candidates = [(r.id, r.name) for r in model.reactions]
        all_matches = _fuzzy_match(query, candidates, top_n=None)
        total += len(all_matches)
        capped = all_matches if top_n is None else all_matches[:top_n]
        for m in capped:
            m["type"] = "reaction"
            results.append(m)

    if kind in ("metabolites", "both"):
        candidates = [(m.id, m.name) for m in model.metabolites]
        all_matches = _fuzzy_match(query, candidates, top_n=None)
        total += len(all_matches)
        capped = all_matches if top_n is None else all_matches[:top_n]
        for m in capped:
            m["type"] = "metabolite"
            results.append(m)

    results.sort(key=lambda r: r["score"], reverse=True)

    if results:
        summary = _format_table(
            ["Type", "ID", "Name", "Score"],
            [[r["type"], r["id"], r["name"], r["score"]] for r in results],
        )
        if top_n is not None and total > len(results):
            summary += (
                f"\n\nShowing top {len(results)} of {total} matches "
                f"(top_n={top_n} per category). Pass top_n=None to see all."
            )
    else:
        summary = f"No matches for '{query}'."

    return _PrettyList(results, summary)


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

    Returns a list of ``cobra.Reaction`` objects that renders as a summary
    table when displayed.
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

    summary = _format_table(["Reaction", "Name", "Coeff", "Role", "Bounds"], rows)
    return _PrettyList(rxns, summary)


def reaction_metabolites(model, rxn_id):
    """Show all metabolites in a reaction with stoichiometric coefficients.

    Returns a dict ``{metabolite_id: coefficient}`` that renders as a summary
    table when displayed.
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

    summary = _format_table(
        ["Metabolite", "Name", "Coeff", "Compartment", "Formula"], rows
    )
    return _PrettyDict(result, summary)


def exchanges(model):
    """List all boundary/exchange reactions.

    Returns a list of ``cobra.Reaction`` objects that renders as a summary
    table when displayed.
    """
    rxns = sorted(model.exchanges, key=lambda r: r.id)

    rows = []
    for r in rxns:
        mets = ", ".join(m.id for m in r.metabolites)
        rows.append([r.id, r.name, f"[{r.lower_bound}, {r.upper_bound}]", mets])

    summary = _format_table(["Reaction", "Name", "Bounds", "Metabolites"], rows)
    return _PrettyList(rxns, summary)


def subsystem_reactions(model, subsystem, fuzzy=True):
    """List all reactions in a given subsystem/pathway.

    If fuzzy=True, uses case-insensitive substring matching. Returns a list
    of ``cobra.Reaction`` objects that renders as a summary table.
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

    summary = _format_table(["Reaction", "Name", "Subsystem", "Bounds"], rows)
    return _PrettyList(rxns, summary)


def list_subsystems(model):
    """List all unique subsystem names in the model, sorted alphabetically.

    Returns a list of subsystem-name strings that renders as a per-line
    summary with reaction counts when displayed.
    """
    subs = sorted({r.subsystem for r in model.reactions if r.subsystem})
    lines = []
    for s in subs:
        count = sum(1 for r in model.reactions if r.subsystem == s)
        lines.append(f"  {s} ({count} reactions)")
    summary = "\n".join(lines) if lines else "(no subsystems)"
    return _PrettyList(subs, summary)


def gene_reactions(model, gene_id):
    """All reactions associated with a gene.

    Returns a list of ``cobra.Reaction`` objects that renders as a summary
    table when displayed.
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

    summary = _format_table(["Reaction", "Name", "Gene Rule"], rows)
    return _PrettyList(rxns, summary)


# ---------------------------------------------------------------------------
# Detail functions
# ---------------------------------------------------------------------------

def reaction_info(model, rxn_id):
    """Detailed info about a single reaction.

    Returns a dict that renders as a formatted block summary when displayed.

    Dict keys: id, name, stoichiometry, reaction_string, lower_bound,
    upper_bound, gene_reaction_rule, subsystem, reversible, flux.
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

    lines = [
        f"Reaction: {rxn.id}",
        f"  Name:      {rxn.name}",
        f"  Equation:  {rxn.reaction}",
        f"  Bounds:    [{rxn.lower_bound}, {rxn.upper_bound}]",
        f"  Subsystem: {rxn.subsystem}",
        f"  Gene rule: {rxn.gene_reaction_rule}",
    ]
    if flux is not None:
        lines.append(f"  Flux:      {flux:.6g}")
    summary = "\n".join(lines)

    return _PrettyDict(info, summary)


def metabolite_info(model, met_id):
    """Detailed info about a single metabolite.

    Returns a dict that renders as a formatted block summary when displayed.

    Dict keys: id, name, formula, compartment, charge, reactions, producing,
    consuming.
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

    summary = "\n".join([
        f"Metabolite: {met.id}",
        f"  Name:        {met.name}",
        f"  Formula:     {met.formula}",
        f"  Compartment: {met.compartment}",
        f"  Charge:      {met.charge}",
        f"  Reactions:   {len(met.reactions)} total",
        f"    Producing ({len(producing)}): "
        f"{', '.join(sorted(producing)) or '(none)'}",
        f"    Consuming ({len(consuming)}): "
        f"{', '.join(sorted(consuming)) or '(none)'}",
    ])

    return _PrettyDict(info, summary)


# ---------------------------------------------------------------------------
# Diagnostic functions
# ---------------------------------------------------------------------------

def dead_ends(model):
    """Find dead-end metabolites (only produced or only consumed).

    Excludes metabolites in boundary/exchange reactions. Returns a dict with
    keys ``only_produced`` and ``only_consumed`` (lists of metabolite IDs)
    that renders as a formatted summary when displayed.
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

    summary = "\n".join([
        "Dead-end metabolites (excluding exchange):",
        f"  Only produced ({len(only_produced)}): "
        f"{', '.join(sorted(only_produced)) or '(none)'}",
        f"  Only consumed ({len(only_consumed)}): "
        f"{', '.join(sorted(only_consumed)) or '(none)'}",
    ])

    return _PrettyDict(result, summary)


def orphan_genes(model):
    """Genes with no associated reactions.

    Returns a list of gene ID strings that renders as a summary line when
    displayed.
    """
    orphans = sorted(g.id for g in model.genes if len(g.reactions) == 0)
    summary = f"Orphan genes ({len(orphans)}): {', '.join(orphans) or '(none)'}"
    return _PrettyList(orphans, summary)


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
        Each dict has keys: reaction, imbalance. Renders as a summary table
        (or a success message when nothing is imbalanced).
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
        summary = _format_table(["Reaction", "Imbalance"], rows)
    else:
        summary = "All checked reactions are mass-balanced."

    return _PrettyList(imbalanced, summary)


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
        Renders as an FVA summary table when displayed.
    """
    import cobra.flux_analysis

    # Model must be feasible before FVA is meaningful
    sol = model.optimize()
    if sol.status != "optimal":
        summary = (
            f"reaction_feasibility_check: model is not feasible "
            f"(status: {sol.status}). Cannot run FVA."
        )
        return _PrettyDict({"feasible": [], "infeasible": []}, summary)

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
        return _PrettyDict(
            {"feasible": [], "infeasible": []},
            "reaction_feasibility_check: no reactions to test.",
        )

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

    parts = [_format_table(["Reaction", "Min flux", "Max flux", "Status"], rows)]
    parts.append(f"\n  Feasible: {len(feasible)}  |  Infeasible: {len(infeasible)}")
    if infeasible:
        parts.append(
            "  Tip: infeasible reactions may need transport reactions, "
            "upstream metabolites, or relaxed exchange bounds."
        )
    summary = "\n".join(parts)

    return _PrettyDict({"feasible": feasible, "infeasible": infeasible}, summary)
