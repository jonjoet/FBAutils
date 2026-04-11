# model_prep.py — Planning Document

## What This Is

A single Python module (`model_prep.py`) that applies recorded edits to COBRApy models. You import it in a Jupyter notebook, point it at a base SBML file and an edit list, and get back a ready-to-analyze model. The edit list is the permanent record of what you changed and why.

---

## Core Design

### Edit lists are plain Python

Each edit is a dict with a `type`, an identifier, and a `reason`. Edit lists are just lists of these dicts. They can live in the notebook itself, in a separate `.py` file, in a YAML file — wherever makes sense. The module doesn't care where they come from, it just takes a list.

```python
my_edits = [
    {"type": "remove_reaction", "id": "EX_succ_e_spurious",
     "reason": "Spurious TCA exporter not in genome annotation"},

    {"type": "knockout_gene", "id": "b0721",
     "reason": "Deleted in lab strain (verified by PCR)"},

    {"type": "set_bounds", "reaction": "EX_glc__D_e",
     "lower": -10, "upper": 0,
     "reason": "Glucose-limited at 10 mmol/gDW/hr"},

    {"type": "set_bounds", "reaction": "EX_fum_e",
     "lower": 0, "upper": 0,
     "reason": "Block fumarate export — no transporter evidence"},

    {"type": "add_reaction",
     "id": "MY_NEW_RXN",
     "name": "My custom reaction",
     "metabolites": {"akg_c": -1, "nadh_c": -1, "prod_c": 1, "nad_c": 1},
     "bounds": [0, 1000],
     "reason": "Heterologous step from Org X (EC 1.2.3.4)"},
]
```

### The module provides a small API

```python
from model_prep import load_and_edit, apply_edits, report, sanity_check

# All-in-one: load SBML, apply edits, validate, return model
model = load_and_edit("base_models/icgb.xml", my_edits)

# Or step by step
model = cobra.io.read_sbml_model("base_models/icgb.xml")
log = apply_edits(model, my_edits)    # mutates model in-place, returns log
report(log)                            # prints a summary table
sanity_check(model)                    # solves, checks growth > 0, warns on issues
```

### Edit types to support

| Type | Required fields | What it does |
|------|----------------|--------------|
| `remove_reaction` | `id` | Remove reaction from model |
| `knockout_gene` | `id` | `cobra.manipulation.delete.remove_genes()` with `remove_reactions=True` |
| `set_bounds` | `reaction`, `lower`, `upper` | Change flux bounds on a reaction |
| `add_reaction` | `id`, `metabolites`, `bounds` | Create a new `cobra.Reaction` and add it |
| `add_metabolite` | `id`, `formula`, `compartment` | Create a new `cobra.Metabolite` (for use with `add_reaction`) |
| `set_objective` | `reaction` | Change model objective |

All types require `reason` (string). The dispatcher should raise a clear error if a reaction or gene ID doesn't exist (not silently pass).

### The log and report

`apply_edits()` returns a list of log entries — one per edit — recording what was done, what the previous state was (e.g., old bounds), and whether it succeeded. `report()` formats this as a table. This is the audit trail: if you print it in a notebook cell, it's right there in the rendered output alongside the analysis.

### sanity_check()

After edits, run basic checks:
- Model optimizes to a feasible solution
- Growth rate is positive (if biomass is the objective)
- Warn about any newly blocked reactions that weren't explicitly edited
- Optionally: check mass balance on any added reactions

---

## Heterologous Pathway Addition

For the short pathway that needs to be added to one of the models, there are two options:

### Option A: Use the `add_reaction` edit type

If the pathway is only a few reactions and you already know the stoichiometry, just write them out as `add_reaction` entries in the edit list. This keeps everything in one system and fully recorded.

### Option B: Use CobraMod

If you'd rather pull pathway data from KEGG/BioCyc/BiGG and get automatic metabolite matching, flux testing, and mass-balance warnings, use CobraMod:

```python
import cobramod

cobramod.add_pathway(
    model=model,
    pathway="PWY-XXXX",           # or list of reaction IDs
    database="ECOLI",             # or "KEGG", "BIGG"
    compartment="c",
    group="my_pathway",
    directory="./cobramod_cache", # local cache for reproducibility
)
```

CobraMod writes its own `debug.log` and prints addition summaries. It operates on the same COBRApy model object, so you can call it before or after `apply_edits()`. The only downside is that the pathway addition record lives in CobraMod's log rather than in your edit list — so document the call in the notebook.

CobraMod docs: https://cobramod.readthedocs.io

---

## What We Learned from Other Tools

**CarveMe** reconstructs GEMs de novo from genomes — not relevant here since we already have models.

**MEResource** (Kim et al., 2025, *Nat Commun*) does extensive model editing in their screening pipeline, but their curation code is hardcoded lists of reaction IDs with no reasons or logging (`model_manual_curation()` in `generator.py`). Their pathway construction pipeline (CHEBI → Rhea → stoichiometry → COBRApy objects) is well-structured but wired to their specific TSV table format and not importable as a library. Key pattern worth borrowing: they create `EXT_{met}_c` sink reactions for target products and save pathway variants as separate named models.

**StrainDesign / MEWpy / Cameo** are for computational strain design (predicting what to knock out), not for recording edits you've already decided on. Useful downstream.

**MEMOTE** is a GEM quality test suite — worth running as a validation step after editing, but separate from this module.

---

## Open Questions

- [ ] Exact reaction/gene IDs for each model's edits
- [ ] Whether the short pathway is easier to specify manually (Option A) or pull from a database (Option B)
- [ ] Whether to support loading edit lists from YAML (nice for sharing with non-Python collaborators) or keep it Python-only for now
- [ ] Whether `sanity_check()` should error or just warn
