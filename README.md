# FBAutils

Utility functions for FBA model analysis in Jupyter notebooks, built on COBRApy.

Copy the `fbautils/` folder next to your notebook and `import fbautils`.

## Requirements

- Python 3.9+
- [COBRApy](https://github.com/opencobra/cobrapy)

## Quick start

```python
import fbautils

# Load a model and apply recorded edits
my_edits = [
    {"type": "set_bounds", "reaction": "EX_glc__D_e",
     "lower": -10, "upper": 0,
     "reason": "Glucose-limited at 10 mmol/gDW/hr"},
]
model = fbautils.load_and_edit("my_model.xml", my_edits)

# Search for things
fbautils.search(model, "succinate")
fbautils.exchanges(model)
fbautils.metabolite_reactions(model, "pyr_c")

# Add a reaction from the BiGG universal model
uni = fbautils.load_universal("bigg_universal.xml")
fbautils.search_universal("fumarase", universal=uni)
new_edits = fbautils.reaction_to_edits("FUM", universal=uni,
                                        reason="Add fumarase from BiGG")
```

## Modules

### model_prep — Edit-list system

Apply a list of recorded edits to a COBRApy model, with an audit trail.

| Function | Description |
|----------|-------------|
| `load_and_edit(sbml_path, edits)` | Load SBML, apply edits, sanity-check, return model |
| `apply_edits(model, edits)` | Apply edits in place, return log |
| `report(log)` | Print summary table of what was done |
| `sanity_check(model)` | Check feasibility, growth, blocked reactions, mass balance |
| `transport_and_exchange_edits(met_id, ...)` | Generate transport + exchange edits for a metabolite |

Edit types: `remove_reaction`, `knockout_gene`, `set_bounds`, `add_reaction`, `add_metabolite`, `set_objective`. Each edit is a dict with a `type`, identifier fields, and a `reason` string.

### model_query — Search and inspect

Fuzzy search, queries, and diagnostics for exploring a loaded model.

| Function | Description |
|----------|-------------|
| `search(model, query)` | Fuzzy search reactions and/or metabolites by name or ID |
| `search_reactions(model, query)` | Fuzzy search reactions only |
| `search_metabolites(model, query)` | Fuzzy search metabolites only |
| `metabolite_reactions(model, met_id)` | All reactions a metabolite participates in |
| `reaction_metabolites(model, rxn_id)` | All metabolites in a reaction with coefficients |
| `exchanges(model)` | All boundary/exchange reactions |
| `subsystem_reactions(model, subsystem)` | Reactions in a subsystem (fuzzy match) |
| `list_subsystems(model)` | All subsystem names |
| `gene_reactions(model, gene_id)` | Reactions associated with a gene |
| `reaction_info(model, rxn_id)` | Detailed view of a single reaction |
| `metabolite_info(model, met_id)` | Detailed view of a single metabolite |
| `dead_ends(model)` | Metabolites only produced or only consumed |
| `orphan_genes(model)` | Genes with no associated reactions |
| `mass_balance_check(model)` | Find mass/charge-imbalanced reactions |

### bigg_utils — BiGG universal model

Browse and import reactions from the BiGG universal model.

| Function | Description |
|----------|-------------|
| `load_universal(sbml_path)` | Load and cache the universal model |
| `search_universal(query, ...)` | Fuzzy search the universal model |
| `reaction_detail(rxn_id, ...)` | Full details of a universal reaction |
| `check_metabolite_overlap(rxn_id, model, ...)` | Which metabolites already exist in your model |
| `reaction_to_edits(rxn_id, ...)` | Convert a universal reaction to edit dicts |
| `pathway_to_edits(rxn_ids, ...)` | Convert multiple reactions, deduplicating metabolites |

## Edit list format

Edits are plain Python dicts. Keep them in your notebook, a `.py` file, or wherever makes sense:

```python
my_edits = [
    {"type": "remove_reaction", "id": "EX_succ_e_spurious",
     "reason": "Spurious exporter not in genome annotation"},

    {"type": "knockout_gene", "id": "b0721",
     "reason": "Deleted in lab strain"},

    {"type": "set_bounds", "reaction": "EX_glc__D_e",
     "lower": -10, "upper": 0,
     "reason": "Glucose-limited at 10 mmol/gDW/hr"},

    {"type": "add_metabolite", "id": "prod_c",
     "formula": "C5H8O4", "compartment": "c",
     "reason": "Heterologous product"},

    {"type": "add_reaction", "id": "PROD_SYNTH",
     "metabolites": {"akg_c": -1, "nadh_c": -1, "prod_c": 1, "nad_c": 1},
     "bounds": [0, 1000],
     "reason": "Heterologous synthesis step (EC 1.2.3.4)"},

    {"type": "set_objective", "reaction": "BIOMASS_Ecoli_core_w_GAM",
     "reason": "Standard biomass objective"},
]
```
