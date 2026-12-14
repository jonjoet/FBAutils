"""
model_prep.py — Apply recorded edits to COBRApy models with an audit trail.

Usage:
    import fbautils
    model = fbautils.load_and_edit("base_models/my_model.xml", my_edits)

    # Or import individual functions:
    from fbautils.model_prep import load_and_edit, apply_edits, report
    from fbautils.model_prep import transport_and_exchange_edits
"""

import json
import warnings

import cobra
import cobra.manipulation
from cobra.io.dict import model_from_dict

from .model_query import _suggest_id


# ---------------------------------------------------------------------------
# Edit type schemas: maps type name -> list of required fields
# ---------------------------------------------------------------------------

_REQUIRED_FIELDS = {
    "remove_reaction":   ["id"],
    "knockout_gene":     ["id"],
    "set_bounds":        ["reaction", "lower", "upper"],
    "add_reaction":      ["id", "metabolites", "bounds"],
    "add_metabolite":    ["id", "formula", "compartment"],
    "update_metabolite": ["id"],
    "add_sink":          ["metabolite"],
    "swap_cofactor":     ["reaction", "from_met", "to_met"],
    "set_objective":     ["reaction"],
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
        Status values: "ok", "warning", "skipped", "error".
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

    has_strain = any(e["edit"].get("strain") for e in log)
    if has_strain:
        headers = ["#", "Strain", "Type", "ID", "Status", "Previous State", "Reason"]
    else:
        headers = ["#", "Type", "ID", "Status", "Previous State", "Reason"]

    rows = []
    for i, entry in enumerate(log, 1):
        edit = entry["edit"]
        etype = edit.get("type", "?")
        # add_sink uses "metabolite" as the primary identifier
        eid = edit.get("id", edit.get("reaction", edit.get("metabolite", "?")))
        status = entry["status"]
        prev = _format_prev_state(entry.get("previous_state"))
        reason = edit.get("reason", "")
        if status == "error":
            reason = f"ERROR: {entry['message']}"
        elif status == "skipped":
            reason = f"SKIPPED: {entry['message']}"
        elif status == "warning":
            reason = f"WARNING: {entry['message']}"
        if has_strain:
            rows.append([i, edit.get("strain", ""), etype, eid, status, prev, reason])
        else:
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
    - Solver reports an optimal solution
    - Current objective value meets the threshold. The printed growth
      check measures growth only when biomass is the objective.
    - Lists non-exchange reactions with both bounds set to zero
    - Mass/charge balance on reactions with full formula annotations

    Parameters
    ----------
    model : cobra.Model
    threshold : float
        Objective values below this threshold trigger a warning.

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
# Strain lineage: public API
# ---------------------------------------------------------------------------

def strain_tree(edits):
    """Return the strain parent map extracted from a flat edit list.

    Parameters
    ----------
    edits : list of dict
        The full edit list. Edits without a ``"strain"`` field are ignored.

    Returns
    -------
    dict[str, str | None]
        Maps each strain name to its parent strain, or ``None`` for the root.
        Every strain referenced as either a ``"strain"`` or ``"parent"`` value
        appears as a key.

    Raises
    ------
    ValueError
        If the strain graph is invalid (see ``_build_strain_graph``).

    Examples
    --------
    >>> strain_tree(edits)
    {'WT': None, 'KJ060': 'WT', 'KJ073': 'KJ060'}
    """
    parent_map, _, _, _ = _build_strain_graph(edits)
    return parent_map


def print_strain_tree(edits, verbose=False):
    """Print an ASCII tree of strain relationships with per-node edit summaries.

    Each node in the tree shows the strain name and a summary of the edits
    that are unique to that strain (not inherited from ancestors). The tree
    uses standard box-drawing characters.

    Parameters
    ----------
    edits : list of dict
        The full edit list. Edits without a ``"strain"`` field are ignored.
    verbose : bool
        If ``True``, each strain's own edits are listed as bullets beneath its
        header line, showing edit type and key fields. Default ``False``
        preserves the original compact layout.

    Raises
    ------
    ValueError
        If the strain graph is invalid (see ``_build_strain_graph``).

    Example output
    --------------
    Default (``verbose=False``)::

        WT  (base model, no own edits)
        └── KJ060  [ldhA KO, adhE KO, set EX_glc__D_e bounds]
            ├── KJ073  [focA KO, pflB KO, mgsA KO]
            └── KJ134  [poxB KO, pck overexpression]

    Verbose (``verbose=True``)::

        WT  (base model, no own edits)
        └── KJ060  [ldhA KO — eliminate D-lactate, ...]
            • knockout_gene b1380 — ldhA KO — eliminate D-lactate
            • knockout_gene b1241 — adhE KO — eliminate ethanol
            ├── KJ073  [focA KO, pflB KO, mgsA KO]
                • knockout_gene b0904 — focA KO — block formate channel
    """
    for line in _render_strain_tree_lines(edits, verbose=verbose):
        print(line)


def _render_strain_tree_lines(edits, verbose=False):
    """Build the strain tree as a list of strings (shared by print + markdown)."""
    parent_map, children_map, edits_by_strain, roots = _build_strain_graph(edits)
    root = roots[0]
    out = []

    def _bullets(strain, prefix):
        if not verbose:
            return
        for edit in edits_by_strain.get(strain, []):
            out.append(f"{prefix}• {_format_edit_line(edit)}")

    def _render(strain, prefix, is_last):
        connector = "└── " if is_last else "├── "
        annotation = _format_edit_summary(edits_by_strain.get(strain, []))
        out.append(prefix + connector + strain + annotation)
        child_prefix = prefix + ("    " if is_last else "│   ")
        _bullets(strain, child_prefix)
        children = children_map.get(strain, [])
        for i, child in enumerate(children):
            _render(child, child_prefix, i == len(children) - 1)

    annotation = _format_edit_summary(edits_by_strain.get(root, []))
    out.append(root + annotation)
    _bullets(root, "")
    children = children_map.get(root, [])
    for i, child in enumerate(children):
        _render(child, "", i == len(children) - 1)
    return out


def _format_edit_summary(strain_edits, max_width=72):
    """Format a concise bracketed summary of edits for print_strain_tree."""
    if not strain_edits:
        return "  (base model, no own edits)"
    parts = []
    for edit in strain_edits:
        label = (edit.get("reason")
                 or edit.get("id")
                 or edit.get("reaction")
                 or edit.get("metabolite")
                 or edit.get("type", "?"))
        parts.append(label)
    joined = ", ".join(parts)
    if len(joined) > max_width:
        joined = joined[:max_width].rsplit(", ", 1)[0] + ", ..."
    return f"  [{joined}]"


def _format_edit_details(edit):
    """Return a bare, type-specific detail string for an edit.

    Used by the verbose tree line and markdown Details column. Returns an
    empty string for edit types whose ID alone identifies the edit.
    """
    etype = edit.get("type")
    if etype == "set_bounds":
        return f"[{edit.get('lower', '?')}, {edit.get('upper', '?')}]"
    if etype == "add_reaction":
        mets = edit.get("metabolites", {})
        return ", ".join(f"{k}:{v}" for k, v in mets.items())
    if etype == "swap_cofactor":
        return f"{edit.get('from_met', '?')} → {edit.get('to_met', '?')}"
    if etype == "add_metabolite":
        return f"{edit.get('formula', '?')} @ {edit.get('compartment', '?')}"
    if etype == "update_metabolite":
        updated = [k for k in ("formula", "name", "charge", "compartment") if k in edit]
        return ", ".join(updated)
    return ""


def _format_edit_line(edit):
    """Format one edit as a single-line string for verbose tree bullets."""
    etype = edit.get("type", "?")
    eid = edit.get("id") or edit.get("reaction") or edit.get("metabolite") or "?"
    details = _format_edit_details(edit)
    reason = edit.get("reason", "")
    line = f"{etype} {eid}"
    if details:
        if etype in ("add_reaction", "add_metabolite", "update_metabolite"):
            line += f" ({details})"
        else:
            line += f" {details}"
    if reason:
        line += f" — {reason}"
    return line


def edits_to_markdown(edits, path=None, title=None):
    """Generate a markdown summary of an edit list.

    When edits carry ``"strain"`` fields, the document has:

    - a fenced lineage tree at the top,
    - optional Global edits section (for untagged edits),
    - one ``## Strain: X (parent: Y)`` section per strain with a 5-column
      table of that strain's own edits, in root-first topological order,
    - a flat ``## All edits`` table at the bottom with Strain + Parent
      columns for quick scanning.

    When no edit carries a ``"strain"`` field, the Lineage and per-strain
    sections are omitted; the document is the title plus a single flat
    table (without Strain/Parent columns).

    Parameters
    ----------
    edits : list of dict
    path : str | None
        If given, also writes the markdown to this file.
    title : str | None
        Level-1 heading. Defaults to ``"Edit history"``.

    Returns
    -------
    str
        The generated markdown document.
    """
    title = title or "Edit history"
    has_strain = any(e.get("strain") for e in edits)
    lines = [f"# {title}", ""]

    if has_strain:
        tagged_edits = [e for e in edits if e.get("strain")]
        global_edits = [e for e in edits if not e.get("strain")]
        parent_map, children_map, edits_by_strain, roots = _build_strain_graph(tagged_edits)

        lines.append("## Lineage")
        lines.append("")
        lines.append("```")
        lines.extend(_render_strain_tree_lines(tagged_edits, verbose=False))
        lines.append("```")
        lines.append("")

        if global_edits:
            lines.append("## Global edits (applied to all strains)")
            lines.append("")
            lines.extend(_markdown_per_strain_table(global_edits))
            lines.append("")

        topo_order = []
        stack = list(roots)
        while stack:
            s = stack.pop(0)
            topo_order.append(s)
            stack[:0] = children_map.get(s, [])

        for strain in topo_order:
            parent = parent_map.get(strain)
            suffix = "(root)" if parent is None else f"(parent: {parent})"
            lines.append(f"## Strain: {strain} {suffix}")
            lines.append("")
            own_edits = edits_by_strain.get(strain, [])
            if not own_edits:
                lines.append("(base model, no own edits)")
            else:
                lines.extend(_markdown_per_strain_table(own_edits))
            lines.append("")

        lines.append("## All edits")
        lines.append("")
        lines.extend(_markdown_flat_table(edits, include_strain=True))
    else:
        lines.extend(_markdown_flat_table(edits, include_strain=False))

    text = "\n".join(lines).rstrip() + "\n"
    if path is not None:
        with open(path, "w") as f:
            f.write(text)
        return None
    return text


# Per-type field schemas. Field order determines pprint output order.
# Apply handlers treat missing and None-valued optional fields identically,
# so expanded edits round-trip through apply_edits unchanged.
_EDIT_SCHEMAS = {
    "remove_reaction":   ["type", "id",
                          "reason", "strain", "parent"],
    "knockout_gene":     ["type", "id",
                          "reason", "strain", "parent"],
    "set_bounds":        ["type", "reaction", "lower", "upper",
                          "reason", "strain", "parent"],
    "add_reaction":      ["type", "id", "name", "metabolites", "bounds",
                          "gene_reaction_rule", "subsystem", "skip_if_exists",
                          "reason", "strain", "parent"],
    "add_metabolite":    ["type", "id", "name", "formula", "compartment", "charge",
                          "skip_if_exists",
                          "reason", "strain", "parent"],
    "update_metabolite": ["type", "id", "formula", "name", "charge", "compartment",
                          "reason", "strain", "parent"],
    "add_sink":          ["type", "metabolite", "id", "name", "bounds",
                          "skip_if_exists",
                          "reason", "strain", "parent"],
    "swap_cofactor":     ["type", "reaction", "from_met", "to_met",
                          "reason", "strain", "parent"],
    "set_objective":     ["type", "reaction",
                          "reason", "strain", "parent"],
}


def edit_template(edit_type):
    """Return a blank edit dict with every legitimate field set to None.

    Useful together with ``pprint`` as a fillable form when hand-writing
    edits: print the template, copy into a cell, fill in values.

    Parameters
    ----------
    edit_type : str
        One of the supported edit types (see ``_EDIT_SCHEMAS`` keys).

    Returns
    -------
    dict
        A dict whose ``"type"`` is set and all other fields are ``None``.
    """
    if edit_type not in _EDIT_SCHEMAS:
        valid = ", ".join(sorted(_EDIT_SCHEMAS))
        raise ValueError(f"Unknown edit type {edit_type!r}. Valid types: {valid}")
    return {k: (edit_type if k == "type" else None) for k in _EDIT_SCHEMAS[edit_type]}


def expand_edits_to_form(edits):
    """Return copies of ``edits`` with every legitimate field present.

    Missing fields are filled with ``None``; existing values are preserved.
    Any extra keys not in the schema are kept at the end of each dict.

    Intended to be printed with ``pprint`` so the edit list reads like a
    fillable form — users can see every legitimate field per edit type, edit
    the output in a cell, and reassign. ``apply_edits`` treats a field set
    to ``None`` the same as a missing field, so expanded edits apply cleanly.

    Parameters
    ----------
    edits : list of dict

    Returns
    -------
    list of dict
        New list of new dicts; the input is not modified.

    Examples
    --------
    >>> from pprint import pprint
    >>> pprint(expand_edits_to_form(edits), sort_dicts=False, width=100)
    """
    out = []
    for edit in edits:
        etype = edit.get("type")
        if etype not in _EDIT_SCHEMAS:
            out.append(dict(edit))
            continue
        schema = _EDIT_SCHEMAS[etype]
        expanded = {}
        for k in schema:
            if k == "type":
                expanded[k] = etype
            elif k in edit:
                expanded[k] = edit[k]
            else:
                expanded[k] = None
        for k, v in edit.items():
            if k not in expanded:
                expanded[k] = v
        out.append(expanded)
    return out


def annotate_edits_interactively(edits, reasons=None, skip_annotated=True,
                                 prompt_fn=input):
    """Walk an edit list and attach a reason to each edit.

    By default, skips edits with a reason. For the rest, prompts via
    ``input()``. The response is written to ``edit["reason"]``. An empty
    response leaves the existing reason unchanged. Modifies ``edits`` in place.

    For non-interactive replay (e.g. re-running a notebook cell), pass the
    returned ``reasons`` dict back in via the ``reasons`` parameter. It
    stores only the last recorded reason per entity ID across strains.

    Parameters
    ----------
    edits : list of dict
        Edit list (e.g. from ``pathway_to_edits``). Modified in place.
    reasons : dict, optional
        Map of edit key (``id`` / ``reaction`` / ``metabolite``) to reason.
        For edits that are not skipped, a matching key bypasses the prompt.
    skip_annotated : bool
        If True (default), edits that already have a non-empty ``reason``
        are skipped.
    prompt_fn : callable
        Override for ``input`` (useful for testing).

    Returns
    -------
    dict
        Map of edit key to reason, covering every edit whose reason was set
        or already present. Save and pass back in as ``reasons=`` to replay.
    """
    reasons = dict(reasons) if reasons else {}
    out = {}

    for edit in edits:
        key = edit.get("id") or edit.get("reaction") or edit.get("metabolite")
        if key is None:
            key = f"{edit.get('type', '?')}#{id(edit)}"

        existing = edit.get("reason", "")
        if skip_annotated and existing:
            out[key] = existing
            continue

        if key in reasons:
            edit["reason"] = reasons[key]
            out[key] = reasons[key]
            continue

        print(_format_edit_line(edit))
        response = prompt_fn("  reason> ").strip()
        if response:
            edit["reason"] = response
            out[key] = response
        elif existing:
            out[key] = existing

    return out


def _md_escape(s):
    """Escape pipes and collapse newlines so cells don't break the table."""
    return str(s).replace("|", "\\|").replace("\n", " ").replace("\r", " ")


def _markdown_per_strain_table(strain_edits):
    """Build a 5-column markdown table for one strain's (or global) edits."""
    headers = ["#", "Type", "ID / Reaction", "Details", "Reason"]
    rows = []
    for i, edit in enumerate(strain_edits, 1):
        etype = edit.get("type", "?")
        eid = edit.get("id") or edit.get("reaction") or edit.get("metabolite") or "?"
        details = _format_edit_details(edit)
        reason = edit.get("reason", "")
        rows.append([str(i), etype, eid, details, reason])
    return _md_table_lines(headers, rows)


def _markdown_flat_table(edits, include_strain):
    """Build the flat edit table. Adds Strain + Parent columns when requested."""
    if include_strain:
        headers = ["#", "Strain", "Parent", "Type", "ID / Reaction", "Details", "Reason"]
    else:
        headers = ["#", "Type", "ID / Reaction", "Details", "Reason"]
    rows = []
    for i, edit in enumerate(edits, 1):
        etype = edit.get("type", "?")
        eid = edit.get("id") or edit.get("reaction") or edit.get("metabolite") or "?"
        details = _format_edit_details(edit)
        reason = edit.get("reason", "")
        if include_strain:
            strain = edit.get("strain", "")
            parent = edit.get("parent", "") or ""
            rows.append([str(i), strain, parent, etype, eid, details, reason])
        else:
            rows.append([str(i), etype, eid, details, reason])
    return _md_table_lines(headers, rows)


def _md_table_lines(headers, rows):
    """Return a markdown table as a list of lines (header, separator, rows)."""
    escaped = [[_md_escape(c) for c in row] for row in rows]
    out = [
        "| " + " | ".join(headers) + " |",
        "|" + "|".join(["---"] * len(headers)) + "|",
    ]
    for row in escaped:
        out.append("| " + " | ".join(row) + " |")
    return out


def build_strain_models(sbml_path, edits, strains=None, check=False):
    """Build one COBRApy model per strain by applying cumulative lineage edits.

    For each requested strain, loads the base SBML file fresh and applies the
    cumulative edit list from the lineage root down to (and including) that
    strain. Edits without a ``"strain"`` field are treated as global edits and
    prepended to every strain's cumulative list.

    Parameters
    ----------
    sbml_path : str
        Path to the base SBML file. Loaded fresh for each strain.
    edits : list of dict
        The full edit list. Edits with ``"strain"`` define the lineage tree;
        edits without ``"strain"`` apply to every strain.
    strains : list[str] | None
        If given, only these strains are built. Defaults to all strains in the
        lineage graph.
    check : bool
        If ``True``, run ``sanity_check`` on each model. Default ``False``.

    Returns
    -------
    dict[str, cobra.Model]
        Maps strain name to the edited model. Dict is in topological order
        (root first, depth-first).

    Raises
    ------
    ValueError
        If a strain in *strains* is not in the lineage graph, or the graph is
        invalid.
    EditError
        If any edit fails for any strain.

    Examples
    --------
    >>> models = build_strain_models("iML1515.xml", edits)
    >>> models["KJ073"].optimize().objective_value
    0.37
    """
    global_edits = [e for e in edits if not e.get("strain")]
    tagged_edits  = [e for e in edits if e.get("strain")]

    parent_map, children_map, edits_by_strain, roots = _build_strain_graph(tagged_edits)

    # Validate requested strains
    if strains is not None:
        unknown = [s for s in strains if s not in parent_map]
        if unknown:
            raise ValueError(
                f"Strain(s) {unknown} not found in the lineage graph. "
                f"Available strains: {sorted(parent_map)}."
            )
        if not strains:
            return {}
        target_set = set(strains)
    else:
        target_set = set(parent_map)

    # Topological traversal order (root-first, DFS) so output dict reads naturally
    topo_order = []
    stack = list(roots)
    while stack:
        s = stack.pop(0)  # BFS-style for predictable sibling order
        if s in target_set:
            topo_order.append(s)
        stack[:0] = children_map.get(s, [])  # prepend children for DFS

    models = {}
    for strain in topo_order:
        cumulative = _lineage_edits(strain, parent_map, edits_by_strain) + global_edits
        print(f"\n=== Strain: {strain} ===")
        model = cobra.io.read_sbml_model(sbml_path)
        if cumulative:
            try:
                log = apply_edits(model, cumulative)
            except EditError as exc:
                print(f"  Error building model for strain '{strain}'.")
                raise
            report(log)
        else:
            print("  (no edits applied)")
        if check:
            print()
            sanity_check(model)
        models[strain] = model

    return models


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

    If you only need a demand/sink reaction on the cytoplasmic metabolite
    (e.g. for a quick yield FBA without modelling transport explicitly),
    use an ``add_sink`` edit instead:

        {"type": "add_sink", "metabolite": "prod_c", "reason": "..."}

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
# Strain lineage: internal helpers
# ---------------------------------------------------------------------------

def _build_strain_graph(edits):
    """Parse and validate the strain lineage graph from a flat edit list.

    Only edits that carry a ``"strain"`` field are considered. Edits without
    ``"strain"`` are ignored by this function.

    Parameters
    ----------
    edits : list of dict

    Returns
    -------
    parent_map : dict[str, str | None]
        Maps each strain name to its parent, or ``None`` for the root.
        Strains referenced only as a ``"parent"`` value (with no own edits)
        are included with an empty edit list.
    children_map : dict[str, list[str]]
        Maps each strain to its direct children (first-seen order).
    edits_by_strain : dict[str, list[dict]]
        Maps each strain to the edits that belong to it.
    roots : list[str]
        Strains whose parent is ``None``. Exactly one root is required.

    Raises
    ------
    ValueError
        If no strain-tagged edits are found, a strain has inconsistent parent
        declarations, there is not exactly one root, or a cycle is detected.
    """
    # Step 1 — collect parent declarations and per-strain edit lists
    parent_declarations = {}   # strain -> set of declared parents
    edits_by_strain = {}

    for edit in edits:
        strain = edit.get("strain")
        if strain is None:
            continue
        parent = edit.get("parent", None)
        if parent == "":
            parent = None

        parent_declarations.setdefault(strain, set()).add(parent)
        edits_by_strain.setdefault(strain, []).append(edit)

    if not edits_by_strain:
        raise ValueError(
            "No strain-tagged edits found. Add 'strain' fields to your edits "
            "or use apply_edits() directly for an untagged edit list."
        )

    # Step 2 — build parent_map, checking for consistency
    parent_map = {}
    for strain, parents in parent_declarations.items():
        if len(parents) > 1:
            declared = ", ".join(repr(p) for p in sorted(parents, key=str))
            raise ValueError(
                f"Strain '{strain}' has inconsistent parent declarations: "
                f"{declared}. All edits for a strain must agree on the parent."
            )
        parent_map[strain] = next(iter(parents))

    # Step 3 — add parent-only strains (referenced as "parent" but no own edits)
    for strain_parent in list(parent_map.values()):
        if strain_parent is not None and strain_parent not in parent_map:
            parent_map[strain_parent] = None
            edits_by_strain[strain_parent] = []

    # Step 4 — find roots
    roots = [s for s, p in parent_map.items() if p is None]
    if len(roots) == 0:
        raise ValueError(
            "No root strain found. At least one strain must have parent=None "
            "(or omit the 'parent' key)."
        )
    if len(roots) > 1:
        raise ValueError(
            f"Multiple root strains found: {roots}. Exactly one strain must "
            "be the root (parent=None or 'parent' key absent)."
        )

    # Step 5 — build children_map
    children_map = {s: [] for s in parent_map}
    for strain, parent in parent_map.items():
        if parent is not None:
            children_map[parent].append(strain)

    # Step 6 — cycle detection via BFS from root; verify all strains reachable
    root = roots[0]
    visited = set()
    queue = [root]
    while queue:
        current = queue.pop()
        if current in visited:
            raise ValueError(
                f"Cycle detected in strain lineage involving '{current}'."
            )
        visited.add(current)
        queue.extend(children_map.get(current, []))

    unreachable = set(parent_map) - visited
    if unreachable:
        raise ValueError(
            f"Strains {sorted(unreachable)} are not reachable from root "
            f"'{root}'. Check for cycles or multiple disconnected lineages."
        )

    return parent_map, children_map, edits_by_strain, roots


def _lineage_edits(strain, parent_map, edits_by_strain):
    """Return the cumulative flat edit list from the root down to *strain*.

    Parameters
    ----------
    strain : str
    parent_map : dict[str, str | None]
    edits_by_strain : dict[str, list[dict]]

    Returns
    -------
    list of dict
        Root edits first, then each child's edits in ancestry order, ending
        with *strain*'s own edits.
    """
    chain = []
    current = strain
    while current is not None:
        chain.append(current)
        current = parent_map[current]
    chain.reverse()  # root-first

    result = []
    for s in chain:
        result.extend(edits_by_strain.get(s, []))
    return result


# ---------------------------------------------------------------------------
# Internal: dispatcher and handlers
# ---------------------------------------------------------------------------

def _apply_one(model, edit):
    """Dispatch a single edit dict to the appropriate handler."""
    etype = edit.get("type")

    if etype not in _REQUIRED_FIELDS:
        return {
            "edit": edit,
            "status": "error",
            "message": f"Unknown edit type '{etype}'. "
                       f"Valid types: {', '.join(sorted(_REQUIRED_FIELDS))}",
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

    for field in _REQUIRED_FIELDS[etype]:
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
        if edit.get("skip_if_exists", False):
            existing = model.reactions.get_by_id(rid)
            return {
                "edit": edit,
                "status": "skipped",
                "message": f"Reaction '{rid}' already exists; skipped (skip_if_exists=True)",
                "previous_state": {
                    "bounds": [existing.lower_bound, existing.upper_bound],
                },
            }
        raise ValueError(f"Reaction '{rid}' already exists in model.")

    rxn = cobra.Reaction(rid)
    rxn.name = edit.get("name") or ""
    rxn.lower_bound = edit["bounds"][0]
    rxn.upper_bound = edit["bounds"][1]

    if edit.get("gene_reaction_rule") is not None:
        rxn.gene_reaction_rule = edit["gene_reaction_rule"]
    if edit.get("subsystem") is not None:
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

    # Check mass balance — warn if imbalanced (only fires when all metabolites
    # have formula annotations; silence does not guarantee balance otherwise)
    message = f"Added reaction {rid} with {len(met_dict)} metabolites"
    status = "ok"
    balance = rxn.check_mass_balance()
    if balance:
        imbalance_str = str(dict(balance))
        warnings.warn(
            f"Reaction '{rid}' may be mass-imbalanced: {imbalance_str}. "
            "Check metabolite formulas or use 'update_metabolite' to fix annotations."
        )
        status = "warning"
        message += f" [IMBALANCED: {imbalance_str}]"

    return {
        "edit": edit,
        "status": status,
        "message": message,
        "previous_state": None,
    }


def _add_metabolite(model, edit):
    mid = edit["id"]

    # Check if metabolite already exists
    if mid in model.metabolites:
        if edit.get("skip_if_exists", False):
            existing = model.metabolites.get_by_id(mid)
            return {
                "edit": edit,
                "status": "skipped",
                "message": f"Metabolite '{mid}' already exists; skipped (skip_if_exists=True)",
                "previous_state": {
                    "formula": existing.formula,
                    "compartment": existing.compartment,
                },
            }
        raise ValueError(f"Metabolite '{mid}' already exists in model.")

    met = cobra.Metabolite(
        mid,
        formula=edit["formula"],
        compartment=edit["compartment"],
        name=edit.get("name") or mid,
    )
    if edit.get("charge") is not None:
        met.charge = edit["charge"]

    model.add_metabolites([met])

    return {
        "edit": edit,
        "status": "ok",
        "message": f"Added metabolite {mid} ({edit['formula']}, {edit['compartment']})",
        "previous_state": None,
    }


def _update_metabolite(model, edit):
    """Update formula, name, charge, or compartment of an existing metabolite."""
    mid = edit["id"]
    try:
        met = model.metabolites.get_by_id(mid)
    except KeyError:
        hint = _suggest_id(model, "metabolite", mid)
        raise KeyError(f"Metabolite '{mid}' not found in model.{hint}")

    updatable = ("formula", "name", "charge", "compartment")
    fields_to_update = {k: edit[k] for k in updatable if edit.get(k) is not None}

    if not fields_to_update:
        raise ValueError(
            f"update_metabolite for '{mid}' specifies no fields to update. "
            f"Provide at least one of: {', '.join(updatable)}."
        )

    prev = {k: getattr(met, k) for k in fields_to_update}

    for field, value in fields_to_update.items():
        setattr(met, field, value)

    changed = ", ".join(f"{k}: {prev[k]!r} -> {fields_to_update[k]!r}"
                        for k in fields_to_update)
    return {
        "edit": edit,
        "status": "ok",
        "message": f"Updated metabolite {mid}: {changed}",
        "previous_state": prev,
    }


def _add_sink(model, edit):
    """Add a demand/sink reaction for a metabolite (MEResource EXT_ pattern).

    Creates a reaction ``DM_{met_id}`` (or the user-specified ``id``) that
    consumes one unit of the metabolite with no products:

        met_id -->

    This is useful for setting up product yield FBA objectives. The ``DM_``
    prefix follows the COBRApy convention for demand reactions, distinguishing
    them from exchange reactions (``EX_``) generated by
    ``transport_and_exchange_edits``.

    Supports ``skip_if_exists=True`` to silently skip if the reaction already
    exists, consistent with the behaviour of ``add_metabolite`` and
    ``add_reaction``.
    """
    met_id = edit["metabolite"]
    try:
        met = model.metabolites.get_by_id(met_id)
    except KeyError:
        hint = _suggest_id(model, "metabolite", met_id)
        raise KeyError(
            f"Metabolite '{met_id}' not found in model. "
            f"Add it first with an 'add_metabolite' edit.{hint}"
        )

    rid = edit.get("id") or f"DM_{met_id}"

    if rid in model.reactions:
        if edit.get("skip_if_exists", False):
            existing = model.reactions.get_by_id(rid)
            return {
                "edit": edit,
                "status": "skipped",
                "message": f"Sink reaction '{rid}' already exists; skipped (skip_if_exists=True)",
                "previous_state": {
                    "bounds": [existing.lower_bound, existing.upper_bound],
                },
            }
        raise ValueError(f"Reaction '{rid}' already exists in model.")

    bounds = edit.get("bounds", [0, 1000])
    rxn = cobra.Reaction(rid)
    rxn.name = edit.get("name") or f"Demand for {met_id}"
    rxn.lower_bound = bounds[0]
    rxn.upper_bound = bounds[1]
    rxn.add_metabolites({met: -1})
    model.add_reactions([rxn])

    return {
        "edit": edit,
        "status": "ok",
        "message": f"Added sink reaction {rid}: {met_id} -->",
        "previous_state": None,
    }


def _swap_cofactor(model, edit):
    """Replace one cofactor with another in a reaction's stoichiometry.

    Common use case: NAD/NADH <-> NADP/NADPH cofactor engineering.

    COBRApy stores reactant coefficients as negative values. When
    ``from_met`` is a reactant (coefficient ``c < 0``), the replacement
    call is::

        rxn.add_metabolites({from_obj: -c, to_obj: c})
        # e.g. c = -1  =>  {from_obj: +1, to_obj: -1}
        # add_metabolites adds to existing: from_obj: -1+1=0 (removed)
        #                                   to_obj: 0+(-1)=-1 (added as reactant)

    A mass balance warning is emitted if the swap produces an imbalanced
    reaction, since cofactor pairs often differ in molecular weight
    (e.g. NAD vs NADP differ by one phosphate group).
    """
    rid = edit["reaction"]
    try:
        rxn = model.reactions.get_by_id(rid)
    except KeyError:
        hint = _suggest_id(model, "reaction", rid)
        raise KeyError(f"Reaction '{rid}' not found in model.{hint}")

    from_id = edit["from_met"]
    to_id = edit["to_met"]

    # from_met must participate in this specific reaction
    from_obj = None
    for m in rxn.metabolites:
        if m.id == from_id:
            from_obj = m
            break
    if from_obj is None:
        raise KeyError(
            f"Metabolite '{from_id}' is not a participant in reaction '{rid}'. "
            f"Participants: {', '.join(m.id for m in rxn.metabolites)}."
        )

    # to_met must exist in the model (but doesn't need to be in this reaction)
    try:
        to_obj = model.metabolites.get_by_id(to_id)
    except KeyError:
        hint = _suggest_id(model, "metabolite", to_id)
        raise KeyError(f"Metabolite '{to_id}' not found in model.{hint}")

    coeff = rxn.metabolites[from_obj]

    # Replace: zero out from_met, add to_met at same stoichiometric role.
    # add_metabolites *adds* to existing coefficients, so -coeff cancels from_met.
    rxn.add_metabolites({from_obj: -coeff, to_obj: coeff})

    prev = {"from": from_id, "to": to_id, "coefficient": coeff}
    message = f"Swapped {from_id} -> {to_id} in {rid} (coefficient {coeff:+g})"
    status = "ok"

    balance = rxn.check_mass_balance()
    if balance:
        imbalance_str = str(dict(balance))
        warnings.warn(
            f"Reaction '{rid}' may be mass-imbalanced after cofactor swap: "
            f"{imbalance_str}. Cofactor pairs often differ in molecular weight; "
            "update metabolite formulas if needed."
        )
        status = "warning"
        message += f" [IMBALANCED: {imbalance_str}]"

    return {
        "edit": edit,
        "status": status,
        "message": message,
        "previous_state": prev,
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
    "remove_reaction":   _remove_reaction,
    "knockout_gene":     _knockout_gene,
    "set_bounds":        _set_bounds,
    "add_reaction":      _add_reaction,
    "add_metabolite":    _add_metabolite,
    "update_metabolite": _update_metabolite,
    "add_sink":          _add_sink,
    "swap_cofactor":     _swap_cofactor,
    "set_objective":     _set_objective,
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


# ---------------------------------------------------------------------------
# Import reactions from another model (formerly bigg_utils)
# ---------------------------------------------------------------------------

_universal_cache = {}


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


def check_metabolite_overlap(rxn_id, model, sbml_path=None, source_model=None):
    """Check which metabolites from a source reaction exist in the working model.

    Parameters
    ----------
    rxn_id : str
        Reaction ID in the source model.
    model : cobra.Model
        The working model to check against.
    sbml_path : str, optional
        Path to a universal model file (loaded and cached automatically).
    source_model : cobra.Model, optional
        Pre-loaded source model containing the reaction.

    Returns
    -------
    dict
        Keys: reaction_id, found (list), missing (list).
    """
    src = _resolve_source(sbml_path, source_model)
    rxn = src.reactions.get_by_id(rxn_id)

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


def reaction_to_edits(rxn_id, compartment="c", sbml_path=None, source_model=None,
                      reason="", replacement=None, skip_existing_metabolites=True):
    """Convert a reaction from a source model into edit dicts for apply_edits.

    Generates ``add_metabolite`` edits for metabolites not typically found
    in target models, followed by one ``add_reaction`` edit.

    Compartment mapping: metabolite IDs in the source model usually end
    with a compartment suffix (e.g., ``_c``, ``_e``). These suffixes are
    preserved as-is. If a metabolite has no recognized compartment suffix,
    the ``compartment`` parameter is used as the default.

    Parameters
    ----------
    rxn_id : str
        Reaction ID in the source model.
    compartment : str
        Default compartment for metabolites without a compartment suffix.
    sbml_path : str, optional
        Path to a universal model file (loaded and cached automatically).
    source_model : cobra.Model, optional
        Pre-loaded source model containing the reaction.
    reason : str
        Reason string to include in every generated edit dict.
    replacement : dict, optional
        Maps source metabolite IDs to target model IDs for cases where
        the target model uses non-standard naming. For example::

            replacement={"glc__D_c": "glc_c", "nad_c": "NAD_c"}

        Metabolites not present in ``replacement`` keep their source ID.
    skip_existing_metabolites : bool
        If True (default), generated ``add_metabolite`` edits include
        ``skip_if_exists=True`` so that metabolites already present in the
        target model are silently skipped rather than raising an error.

    Returns
    -------
    list of dict
        Edit dicts ready to append to an edit list and pass to
        ``apply_edits``.
    """
    src = _resolve_source(sbml_path, source_model)
    rxn = src.reactions.get_by_id(rxn_id)

    replacement = replacement or {}
    edits = []
    met_id_map = {}

    for met, coeff in rxn.metabolites.items():
        target_id = replacement.get(met.id, met.id)
        target_compartment = met.compartment or _infer_compartment(met.id, compartment)

        met_id_map[met.id] = target_id

        met_edit = {
            "type": "add_metabolite",
            "id": target_id,
            "name": met.name or target_id,
            "formula": met.formula or "",
            "compartment": target_compartment,
            "charge": met.charge if met.charge is not None else 0,
            "reason": reason or f"Metabolite for {rxn_id} (from source model)",
        }
        if skip_existing_metabolites:
            met_edit["skip_if_exists"] = True
        edits.append(met_edit)

    stoich = {met_id_map[m.id]: c for m, c in rxn.metabolites.items()}
    rxn_edit = {
        "type": "add_reaction",
        "id": rxn_id,
        "name": rxn.name or rxn_id,
        "metabolites": stoich,
        "bounds": [rxn.lower_bound, rxn.upper_bound],
        "reason": reason or f"Added from source model",
    }
    if rxn.gene_reaction_rule:
        rxn_edit["gene_reaction_rule"] = rxn.gene_reaction_rule
    if rxn.subsystem:
        rxn_edit["subsystem"] = rxn.subsystem

    edits.append(rxn_edit)

    print(f"Generated {len(edits)} edits for reaction {rxn_id}:")
    print(f"  {len(edits) - 1} add_metabolite + 1 add_reaction")
    print(f"  Equation: {rxn.reaction}")
    if replacement:
        print(f"  ID replacements applied: {replacement}")

    return edits


def pathway_to_edits(rxn_ids, compartment="c", sbml_path=None, source_model=None,
                     reason="", replacement=None, skip_existing_metabolites=True,
                     model=None, avoid_list=None):
    """Convert multiple source model reactions into an ordered edit list.

    Deduplicates ``add_metabolite`` edits when the same metabolite appears
    in multiple reactions.

    Parameters
    ----------
    rxn_ids : list of str
        Reaction IDs in the source model.
    compartment : str
        Default compartment for unmapped metabolites.
    sbml_path : str, optional
        Path to a universal model file (loaded and cached automatically).
    source_model : cobra.Model, optional
        Pre-loaded source model containing the reactions.
    reason : str
    replacement : dict, optional
        Maps source metabolite IDs to target model IDs. Passed through to
        each ``reaction_to_edits`` call.
    skip_existing_metabolites : bool
        Passed through to each ``reaction_to_edits`` call (default True).
    model : cobra.Model, optional
        If provided, reactions whose IDs already appear in this model are
        automatically skipped (equivalent to adding them to ``avoid_list``).
    avoid_list : list of str, optional
        Explicit list of reaction IDs to skip unconditionally.

    Returns
    -------
    list of dict
        Edit dicts (add_metabolite edits first, then add_reaction edits).
    """
    src = _resolve_source(sbml_path, source_model)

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
            rxn_id, compartment=compartment, source_model=src,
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
# Internal helpers for reaction import
# ---------------------------------------------------------------------------

def _resolve_source(sbml_path, source_model):
    """Get the source model from either argument."""
    if source_model is not None:
        return source_model
    if sbml_path is not None:
        return load_universal(sbml_path)
    raise ValueError(
        "Provide either sbml_path or source_model (pre-loaded model)."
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
            return suffix[1:]
    return default
