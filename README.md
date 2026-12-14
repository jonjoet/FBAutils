# FBAutils

FBAutils is a personal library for flux balance analysis with COBRApy in Jupyter.
Record model edits and why you made them, trace which changes a strain inherits,
and visualize fluxes and feasible ranges.

- [Succinic acid](examples/succinic_acid_vignette.ipynb) walks through edit logs, strain lineage and flow diagrams.
- [Flux variability analysis](examples/fva_analysis_vignette.ipynb) maps reaction ranges and explores the growth–production tradeoff.

Both notebooks use simplified models to illustrate the workflow. They do not reproduce experimental results.

## Installation

From the repository root, create an environment and install FBAutils (POSIX shell).
The package requires Python 3.9 or later. The install and tests were checked
with Python 3.12.8, COBRApy 0.32.1 and its default GLPK 5.0 solver (swiglpk 5.0.13).

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install .
python -I -c "import fbautils; print(fbautils.__file__)"
```

For the notebooks, run `python -m pip install '.[notebook]'` to add
JupyterLab, the Python kernel and NetworkX for the FVA demo map. To install
both the notebook and test extras in one step, use
`python -m pip install -r requirements.txt` from the repository root.

To test the installed package from the repository root, run the following
commands. The tests use a small model built in memory and need no downloads.

```bash
python -m pip install '.[test]'
python -I -m pytest --import-mode=importlib -q tests
```

### Notebook inputs

The succinic acid and FVA notebooks both read [iML1515](https://bigg.ucsd.edu/models/iML1515).
The succinic acid notebook also reads the BiGG universal model. Run these
downloads **from the repository root** with `curl` and `gzip` installed.
The [BiGG Models API](https://bigg.ucsd.edu/api/v2/database_version) reported
database version 1.6.0 when checked. The URLs are unversioned.

```bash
mkdir -p base_models
curl -fL https://bigg.ucsd.edu/static/models/iML1515.xml.gz -o base_models/iML1515.xml.gz
gzip -dc base_models/iML1515.xml.gz > base_models/iML1515.xml
curl -fL https://bigg.ucsd.edu/static/namespace/universal_model.json -o base_models/universal_model.json
```

On Linux, verify the downloaded files from the same directory.

```bash
sha256sum -c <<'EOF'
2555e0f7e55a8cb8e770b9bb29cdaeb5db171941c414e7a232ff2d8e0228e308  base_models/iML1515.xml.gz
a9ebc6df7f3161722a3c5980cbcc2970f5d762b4fd995be93e373d77b6a6ea96  base_models/universal_model.json
EOF
```

Launch JupyterLab with `(cd examples && jupyter lab)` from the repository root.
Use the environment's Python kernel with `examples/` as its working directory
so that `../base_models/` resolves correctly.

## Quick start

Run this from the **repository root** after downloading both [model files](#notebook-inputs).
`load_and_edit` prints the previous glucose exchange bounds and the reason for the edit.
The last step prepares fumarase edits for inspection without applying them to iML1515.

```python
import fbautils

# Load a model and apply recorded edits
my_edits = [
    {"type": "set_bounds", "reaction": "EX_glc__D_e",
     "lower": -10, "upper": 0,
     "reason": "Glucose-limited at 10 mmol/gDW/hr"},
]
model = fbautils.load_and_edit("base_models/iML1515.xml", my_edits)

# Inspect the edited model
print(fbautils.search(model, "succinate"))
exchanges = fbautils.exchanges(model)
pyruvate_reactions = fbautils.metabolite_reactions(model, "pyr_c")
print(len(exchanges), "exchanges,", len(pyruvate_reactions), "pyruvate reactions")

# Prepare edits from the BiGG universal model
uni = fbautils.load_universal("base_models/universal_model.json")
print(fbautils.search(uni, "fumarase"))
new_edits = fbautils.reaction_to_edits(
    "FUM", source_model=uni, reason="Add fumarase from BiGG"
)
print(new_edits[-1])
```

## Modules

### model_prep — Edit-list system

Apply a list of edits to a COBRApy model and inspect the log.

| Function | Description |
|----------|-------------|
| `load_and_edit(sbml_path, edits)` | Load SBML, apply edits, sanity-check, return model |
| `apply_edits(model, edits)` | Apply edits in place, return log |
| `report(log)` | Print summary table of what was done (adds Strain column automatically when edits carry `"strain"`) |
| `sanity_check(model)` | Check solver status, current objective value, zero bounds on non-exchanges and reaction balance |
| `transport_and_exchange_edits(met_id, ...)` | Generate transport + exchange edits for a metabolite |
| `build_strain_models(sbml_path, edits, ...)` | Build one model per strain from a shared lineage edit list |
| `strain_tree(edits)` | Return `{strain: parent}` map from a strain-tagged edit list |
| `print_strain_tree(edits, verbose=False)` | Print an ASCII tree of strain relationships and per-node edits; `verbose=True` lists each strain's own edits as bullets |
| `edits_to_markdown(edits, path=None, title=None)` | Return a markdown summary: lineage tree, per-strain tables, and a flat table of all edits |
| `annotate_edits_interactively(edits, reasons=None, ...)` | Prompt for missing reasons and return a dictionary keyed by entity ID |
| `edit_template(edit_type)` | Return a blank edit dict with all legitimate fields set to `None` — a fillable form |
| `expand_edits_to_form(edits)` | Copy each edit with every legitimate field present (`None` for unset); pairs with `pprint` to edit-in-place |

Edit types:

| Type | Required fields | Description |
|------|----------------|-------------|
| `remove_reaction` | `id` | Delete a reaction |
| `knockout_gene` | `id` | Delete a gene and its associated reactions |
| `set_bounds` | `reaction`, `lower`, `upper` | Change reaction flux bounds |
| `add_reaction` | `id`, `metabolites`, `bounds` | Add a new reaction |
| `add_metabolite` | `id`, `formula`, `compartment` | Add a new metabolite |
| `update_metabolite` | `id` | Correct formula, name, charge, or compartment on an existing metabolite |
| `add_sink` | `metabolite` | Add a demand reaction `DM_{met}` consuming the metabolite (useful for product yield FBA) |
| `swap_cofactor` | `reaction`, `from_met`, `to_met` | Replace one cofactor with another in a reaction's stoichiometry |
| `set_objective` | `reaction` | Change the model objective |

Include a `reason` for each edit. FBAutils checks that the key exists, so review the text yourself. The log records the edit, its status (`ok`, `warning`, `skipped`, `error`) and the previous state when available.

**`skip_if_exists`**: `add_metabolite`, `add_reaction`, and `add_sink` all accept an optional `"skip_if_exists": True` field. When set, the edit is silently skipped (with `status="skipped"` in the log) if the ID already exists, instead of raising an error.

**Mass balance warnings**: `add_reaction` and `swap_cofactor` check mass balance after applying and emit a `warnings.warn` with `status="warning"` if the reaction is imbalanced. The reaction is still added — the warning is informational.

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
| `reaction_feasibility_check(model, rxn_ids)` | Test whether reactions can carry non-zero flux (FVA-based) |

`reaction_feasibility_check` runs flux variability analysis and classifies each reaction as feasible or infeasible in the current model context. Useful after adding a heterologous pathway to check whether new reactions are connected to the rest of the network.

### Importing reactions from another model

Load a source model and convert its reactions into edit dicts for `apply_edits`. Works with any COBRA model as the source (including the BiGG universal model).

| Function | Description |
|----------|-------------|
| `load_universal(path)` | Load and cache the BiGG universal model (JSON or SBML) |
| `check_metabolite_overlap(rxn_id, model, ...)` | Which metabolites from a source reaction already exist in your model |
| `reaction_to_edits(rxn_id, ...)` | Convert a source model reaction to edit dicts |
| `pathway_to_edits(rxn_ids, ...)` | Convert multiple reactions, deduplicating metabolites |

**`reaction_to_edits` options**:
- `replacement={"glc__D_c": "glc_c"}` — remap metabolite IDs when the target model uses non-standard naming.
- `skip_existing_metabolites=True` (default) — generated `add_metabolite` edits include `skip_if_exists=True`, so common cofactors already in the model are silently skipped.

**`pathway_to_edits` options** (all of the above, plus):
- `model=my_model` — automatically skips reactions already present in the target model.
- `avoid_list=["RXN1", "RXN2"]` — unconditionally skips specific reaction IDs.

### input_output_flows — Analyze and visualize boundary and branch-point flows

Functions that require a model **and** a solution (from pFBA, FBA, loopless, etc.). Analysis functions return DataFrames; each has a companion Plotly visualization function.

**Analysis**

| Function | Description |
|----------|-------------|
| `reaction_fluxes(model, solution, reaction_ids)` | DataFrame of reaction details with solved flux values |
| `boundary_mass_flows(model, solution, biomass_rxn_id, ...)` | Boundary flows sized by mass (g/gDW/hr) |
| `boundary_flows(model, solution, biomass_rxn_id, ...)` | All inputs and outputs including biomass, at element or compound level |
| `branch_point_flows(model, solution, met_id, ...)` | Flux contributions at a single metabolite branch point |
| `element_balance_check(model, solution, biomass_rxn_id)` | Element conservation check across model boundaries |

`boundary_mass_flows` converts molar flux to g/gDW/hr using molecular weights (1 g/mmol for biomass by convention). Exclusions such as `exclude_mets={"h2o_e", "h_e"}` and missing or invalid formula weights can leave the Sankey with unequal input and output widths.

**`boundary_flows`** provides finer-grained element-level or compound-level views when you need to trace specific atoms (e.g. carbon accounting). Options:
- `by_element=True` (default) — decompose flows into per-element atom flows. `by_element=False` gives per-compound flows instead.
- `elements=["C", "N"]` — filter to specific elements (only with `by_element=True`).
- `biomass_residual=True` — compute biomass as residual (uptake − secretion) when the biomass reaction has pseudo-metabolites without formulas.
- `exclude_mets={"h2o_e", "h_e"}` — exclude specific metabolites from boundary flows.

**`branch_point_flows` options**:
- `by_element=True` (default) — per-element atom flows. `by_element=False` gives per-reaction compound-level flows.
- `elements=["C"]` — filter elements (only with `by_element=True`).
- `threshold=1e-8` — ignore fluxes below this magnitude.

`ELEMENT_COLORS` is a dict mapping element symbols to RGBA color strings used by the plotting functions.

**Plotting** (requires [Plotly](https://plotly.com/python/))

| Function | Input | Description |
|----------|-------|-------------|
| `plot_boundary_sankey_mass(df, ...)` | `boundary_mass_flows` | Sankey sized by mass (g/gDW/hr) |
| `plot_boundary_sankey(df, ...)` | `boundary_flows(by_element=True)` | Sankey colored by element — useful for tracing specific atoms |
| `plot_branch_waterfall(df, ...)` | `branch_point_flows` | Waterfall: producers step up, consumers step down, residual bar |
| `plot_branch_diverging(df, ...)` | `branch_point_flows` | Diverging horizontal bars, stacked by element if available |
| `plot_branch_sankey(df, ...)` | `branch_point_flows` | Sankey: producing → metabolite → consuming reactions |

All branch point plots auto-detect element vs compound mode from the DataFrame columns.

### pareto_fva — Explore the growth–production tradeoff

The original sweep and `fvseof` score are an attempted reproduction of FVSEOF (Park et al. 2012, BMC Syst Biol 6:106). The mirror variant swaps the constraint and objective. Rankings suggest reactions to investigate. Neither sweep tests the effect of an intervention.

**Sweeps**

| Function | Description |
|----------|-------------|
| `pareto_fva_sweep(model, biomass_rxn, product_rxn, ...)` | Raise the product lower bound, maximize biomass and run FVA |
| `pareto_fva_sweep_mirror(model, biomass_rxn, product_rxn, ...)` | Lower the growth requirement, maximize product and run FVA |

Both return a long-format DataFrame with one row per (reaction, frontier point), including `frontier_position`, `min_flux`, `max_flux`, `midpoint`, `range`, `abs_max`, `abs_min`, and `activity`. `abs_min` is the minimum absolute flux the reaction must carry (zero when the FVA range crosses zero, i.e. the reaction can be off).

**Ranking**

| Function | Description |
|----------|-------------|
| `rank_knockout_candidates(sweep_df, ...)` | Score the drop from peak activity across the sweep to peak activity at high product |
| `rank_overexpression_candidates(sweep_df, ...)` | Score trends in flux across the sweep |
| `compare_rankings(ranking_a, ranking_b, ...)` | Cross-reference top-N from two ranking tables (e.g. original vs mirror sweep) |
| `drop_objective_reactions(ranking_df, *rxn_ids)` | Remove objective reactions to focus on other candidates |

**Overexpression scores** use frontier position as the independent variable.

- `fvseof` uses the slope of the signed FVA midpoint.
- `q_slope` (default) weights that slope by R².
- `abs_min_slope` weights the slope of the minimum absolute flux by R².
- `kim_min_corr` uses the Pearson correlation of the signed minimum flux with frontier position (Kim, Kim & Lee 2025, Nat Commun 16:2869).

All four methods keep reactions with nonpositive slopes or correlations and assign them a score of zero. Ties favor smaller mean FVA ranges at high frontier positions.

**MUST sets (OptForce-style)**

| Function | Description |
|----------|-------------|
| `extract_must_sets(sweep_df, ...)` | Classify reactions as MUSTU / MUSTL / MUSTX / OVERLAP by comparing FVA ranges at two frontier positions |
| `must_sets_along_frontier(sweep_df, ...)` | Compare each sampled point with the same reference point |

Approximates OptForce MUST set analysis (Ranganathan et al. 2010, PLoS Comput Biol 6(4):e1000744) using two points on an existing Pareto sweep:
- **MUSTU**: overproducing min > wild-type max (flux must increase)
- **MUSTL**: overproducing max < wild-type min (flux must decrease)
- **MUSTX**: overproducing abs_max ≈ 0 but wild-type abs_max > 0 (flux must go to zero)
- **OVERLAP**: ranges overlap, no first-order constraint

**Plotting**

| Function | Description |
|----------|-------------|
| `plot_reaction_envelope(sweep_df, reaction_ids, ...)` | Shaded FVA envelope (min/max band + midpoint line) along the frontier (matplotlib) |
| `plot_flux_trajectory(sweep_df, reaction_ids, metric, ...)` | Flux metric trajectory along the frontier; `metric="abs_max"` (default) or `"abs_min"` (matplotlib) |
| `plot_reaction_envelope_plotly(sweep_df, reaction_ids, ...)` | Interactive Plotly version of the FVA envelope plot |
| `plot_flux_trajectory_plotly(sweep_df, reaction_ids, metric, ...)` | Interactive Plotly version of the flux trajectory plot |

```python
sweep   = fbautils.pareto_fva_sweep(model, "BIOMASS", "EX_succ_e", n_points=12)
sweep_m = fbautils.pareto_fva_sweep_mirror(model, "BIOMASS", "EX_succ_e",
                                            n_points=12, min_growth_frac=0.05)

ko   = fbautils.rank_knockout_candidates(sweep_m)
oe   = fbautils.rank_overexpression_candidates(sweep, method="abs_min_slope")
ko   = fbautils.drop_objective_reactions(ko, "BIOMASS", "EX_succ_e")

# MUST set classification
must = fbautils.extract_must_sets(sweep)
must[must["must_set"] != "OVERLAP"]  # non-trivial targets

# Continuous MUST trajectory along the frontier
traj = fbautils.must_sets_along_frontier(sweep)

fbautils.plot_reaction_envelope(sweep, ko.index[:3].tolist())
fbautils.plot_flux_trajectory(sweep_m, ko.index[:3].tolist(), metric="abs_max")
fbautils.plot_flux_trajectory(sweep, oe.index[:3].tolist(), metric="abs_min")
```

### rank_overlap — Statistical overlap between ranked lists

Compare two ranked DataFrames (e.g. knockout candidates from original vs mirror sweep) to test whether their top ranks overlap more than expected by chance. Uses hypergeometric statistics and permutation null bands. Based on the RRHO approach (Plaisier et al. 2010, NAR 38(17):e169).

| Function | Description |
|----------|-------------|
| `overlap_accumulation(ranking_a, ranking_b, ...)` | 1D accumulation curve: overlap fraction vs top-k, with hypergeometric null and permutation null band (matplotlib) |
| `rrho_heatmap(ranking_a, ranking_b, ...)` | 2D RRHO heatmap: -log10(p-value) for overlap at every (i, j) threshold pair (matplotlib) |
| `plot_overlap_accumulation(curve_df, ...)` | Interactive Plotly version of the accumulation curve (takes DataFrame from `overlap_accumulation`) |
| `plot_rrho_heatmap(grid_df, ...)` | Interactive Plotly version of the RRHO heatmap (takes DataFrame from `rrho_heatmap`) |

Lists may have different lengths — the analysis walks to the length of the longer list. Two modes via `model=`:

- **Union mode** (default, no model): `N = |A ∪ B|`. Permutation null shuffles both lists independently.
- **Shared universe mode** (`model=` provided): `N = len(model.reactions)`. Permutation null resamples the longer list from the full universe, testing both selection and ranking overlap.

Both follow the standard plotting convention (return `plt.Axes`, accept `ax=`).

```python
ko   = fbautils.rank_knockout_candidates(sweep)
ko_m = fbautils.rank_knockout_candidates(sweep_m)
ko   = fbautils.drop_objective_reactions(ko, "BIOMASS", "EX_succ_e")
ko_m = fbautils.drop_objective_reactions(ko_m, "BIOMASS", "EX_succ_e")

# 1D accumulation curve
curve_df, ax = fbautils.overlap_accumulation(ko, ko_m,
                   labels=("original", "mirror"))

# 2D RRHO heatmap (use step=5 or step=10 for large lists)
grid_df, ax = fbautils.rrho_heatmap(ko, ko_m, step=5,
                  labels=("original", "mirror"))

# Save/load rankings to avoid re-running slow sweeps
ko.to_csv("ko_original.csv")
ko_loaded = pd.read_csv("ko_original.csv", index_col=0)
```

### fva_map — Two-thickness FVA pathway visualization

On an Escher-style map, the outer width shows the largest absolute flux in the interval. Its color follows the sign of the endpoint farthest from zero (positive wins ties). The solid core shows the smallest absolute flux and disappears whenever zero is feasible.

`[-2, 3]` and `[0, 3]` look identical at the same scale. Both show a forward outer line for +3 and no core, but only the first permits reverse flux. Hover in Plotly or check the signed `minimum` and `maximum` in the input FVA table to tell them apart.

A missing reaction row gets the same gray line and Plotly hover values as `[0, 0]`. Check that the row exists before interpreting a zero.

Requires an Escher JSON map file (`[header, {reactions, nodes, canvas, ...}]`).

| Function | Description |
|----------|-------------|
| `render_fva_map(escher_json, fva_df, ...)` | Interactive Plotly figure — hover for flux details |
| `render_fva_map_mpl(escher_json, fva_df, outfile, ...)` | Static image export via matplotlib (PNG, SVG, PDF) |

Both support two visual encodings:
- `encoding="outline"` (default) — hollow outline around the core, if any
- `encoding="halo"` — semi-transparent stroke beneath the core, if any

Other options: `flux_max` to fix the width scale across maps for visual comparison, `scale="log"` for wide dynamic ranges, `clip_percentile` to cap outliers, `min_visible_gap` to ensure narrow FVA ranges remain visible.

```python
import json
from cobra.flux_analysis import flux_variability_analysis

with open("my_escher_map.json") as f:
    escher_json = json.load(f)

fva = flux_variability_analysis(model, fraction_of_optimum=0.9)

# Interactive (Plotly)
fig = fbautils.render_fva_map(escher_json, fva)
fig.show()

# Static export (matplotlib)
fbautils.render_fva_map_mpl(escher_json, fva, "fva_map.png")
```

### ibridge — Experimental reimplementation

This experimental COBRApy reimplementation of iBridge follows [Kim WJ et al. (2023), *Cell Systems*](https://doi.org/10.1016/j.cels.2023.10.005) and the [KAIST Systems Biology implementation](https://github.com/kaistsystemsbiology/iBridge) from Sang Yup Lee's lab. Equivalence to the upstream software has not been verified.

| Function | Description |
|----------|-------------|
| `run_metscore(model, biomass_rxn, target_rxn, ...)` | Sweep target flux, collect MOMA-based distributions, return per-metabolite covariance scores |
| `find_bridge_reactions(model, universal_model, metscore_df, corr, cov, ...)` | Find native and heterologous reactions bridging negative→positive metabolites (overexpression) or positive→negative (downregulation) |
| `summarize_candidates(up_df, down_df, model, ...)` | Deduplicate candidates by stoichiometric matching, annotate Native vs Heterologous |

## Edit list format

Edits are plain Python dicts. Keep them in your notebook, a `.py` file, or wherever makes sense:

```python
my_edits = [
    {"type": "remove_reaction", "id": "EX_succ_e_spurious",
     "reason": "Spurious exporter not in genome annotation"},

    {"type": "knockout_gene", "id": "b0721",
     "reason": "Test the effect of removing this gene"},

    {"type": "set_bounds", "reaction": "EX_glc__D_e",
     "lower": -10, "upper": 0,
     "reason": "Glucose-limited at 10 mmol/gDW/hr"},

    {"type": "add_metabolite", "id": "prod_c",
     "formula": "C5H8O4", "compartment": "c",
     "reason": "Heterologous product"},

    {"type": "add_reaction", "id": "PROD_SYNTH",
     "metabolites": {"akg_c": -1, "nadh_c": -1, "prod_c": 1, "nad_c": 1},
     "bounds": [0, 1000],
     "reason": "Illustrative synthesis step"},

    # Fix a formula annotation error
    {"type": "update_metabolite", "id": "prod_c",
     "formula": "C5H8O3",
     "reason": "Revise the example product formula"},

    # Add a demand reaction for product yield FBA
    {"type": "add_sink", "metabolite": "prod_c",
     "reason": "Demand reaction for yield optimisation"},

    # Swap NAD for NADP in a heterologous reaction
    {"type": "swap_cofactor", "reaction": "PROD_SYNTH",
     "from_met": "nadh_c", "to_met": "nadph_c",
     "reason": "Explore an NADPH-dependent variant"},

    {"type": "set_objective", "reaction": "BIOMASS_Ecoli_core_w_GAM",
     "reason": "Standard biomass objective"},
]
```

## Strain lineage tracking

Tag edits with `strain` and `parent` to keep related models in one list. Each model inherits its ancestors’ edits in order, starting at the root. The simplified lineage below illustrates inheritance.

```python
edits = [
    # WT: configure media and objective (applies to all descendants)
    {"type": "set_objective", "reaction": "EX_succ_e",
     "strain": "WT", "parent": None,
     "reason": "Maximize succinate export"},
    {"type": "set_bounds", "reaction": "EX_glc__D_e",
     "lower": -10, "upper": 1000,
     "strain": "WT", "parent": None,
     "reason": "Limit glucose uptake"},

    # KJ060: eliminate main fermentation byproducts
    {"type": "knockout_gene", "id": "b1380",
     "strain": "KJ060", "parent": "WT",
     "reason": "ldhA KO — eliminate D-lactate"},
    {"type": "knockout_gene", "id": "b1241",
     "strain": "KJ060", "parent": "WT",
     "reason": "adhE KO — eliminate ethanol"},
    {"type": "knockout_gene", "id": "b2296",
     "strain": "KJ060", "parent": "WT",
     "reason": "ackA KO — reduce acetate"},

    # KJ073: derived from KJ060, eliminate formate and methylglyoxal
    {"type": "knockout_gene", "id": "b0904",
     "strain": "KJ073", "parent": "KJ060",
     "reason": "focA KO — block formate channel"},
    {"type": "knockout_gene", "id": "b0903",
     "strain": "KJ073", "parent": "KJ060",
     "reason": "pflB KO — eliminate pyruvate formate-lyase"},
    {"type": "knockout_gene", "id": "b0963",
     "strain": "KJ073", "parent": "KJ060",
     "reason": "mgsA KO — block methylglyoxal bypass"},

    # KJ134: derived from KJ073, block pyruvate oxidase and set PPCK bounds
    {"type": "knockout_gene", "id": "b0871",
     "strain": "KJ134", "parent": "KJ073",
     "reason": "poxB KO — block pyruvate oxidase"},
    {"type": "set_bounds", "reaction": "PPCK",
     "lower": 0, "upper": 100,
     "strain": "KJ134", "parent": "KJ073",
     "reason": "Set PPCK flux bounds"},
]
```

Visualise the lineage tree and build all models:

```python
fbautils.print_strain_tree(edits)
# WT  [Maximize succinate export, Limit glucose uptake]
# └── KJ060  [ldhA KO — eliminate D-lactate, adhE KO — eliminate ethanol, ...]
#     └── KJ073  [focA KO — block formate channel, pflB KO — ..., mgsA KO — ...]
#         └── KJ134  [poxB KO — block pyruvate oxidase, Set PPCK flux bounds]

fbautils.strain_tree(edits)
# {'WT': None, 'KJ060': 'WT', 'KJ073': 'KJ060', 'KJ134': 'KJ073'}

# Builds all four models; each inherits its full lineage of edits
models = fbautils.build_strain_models("base_models/iML1515.xml", edits)

# KJ134 has all 7 knockouts applied, plus the PPCK bounds
models["KJ134"].optimize().objective_value
```

`"strain"` and `"parent"` are optional — edits without them work exactly as before. Edits without `"strain"` in a `build_strain_models` call are treated as global edits and applied to every strain. `report()` automatically adds a **Strain** column when any logged edit carries the field.

### Exporting a human-readable summary

For a denser terminal view, `print_strain_tree` has a `verbose=True` mode that lists each strain's own edits as bullets with the full type + key fields:

```python
fbautils.print_strain_tree(edits, verbose=True)
# WT  [Maximize succinate export, Limit glucose uptake]
# • set_objective EX_succ_e — Maximize succinate export
# • set_bounds EX_glc__D_e [-10, 1000] — Limit glucose uptake
# └── KJ060  [ldhA KO — eliminate D-lactate, ...]
#     • knockout_gene b1380 — ldhA KO — eliminate D-lactate
#     • knockout_gene b1241 — adhE KO — eliminate ethanol
#     • knockout_gene b2296 — ackA KO — reduce acetate
#     └── KJ073  [focA KO — block formate channel, ...]
#         • knockout_gene b0904 — focA KO — block formate channel
#         ...
```

For a sharable file (good on GitHub, in a PR description, or rendered in a notebook), `edits_to_markdown` produces a full document with the lineage tree at the top, one table per strain in topological order, and a flat table of every edit at the bottom:

```python
md = fbautils.edits_to_markdown(edits,
                                path="succinate_history.md",
                                title="Succinate lineage")
```

When `edits` contains no `"strain"` fields, the Lineage and per-strain sections are omitted — the output is just the title and a single flat table.

## Importing from BiGG with ID remapping

When the target model uses non-standard metabolite IDs, use the `replacement` dict to remap them before the edits are generated:

```python
uni = fbautils.load_universal("universal_model.json")

edits = fbautils.reaction_to_edits(
    "HEX1", source_model=uni,
    replacement={"glc__D_c": "glc_c", "atp_c": "ATP_c"},
    reason="Add hexokinase from BiGG",
)
model = fbautils.load_and_edit("my_model.xml", edits)
```

## Editing edit lists as a form

A generated edit list (from `pathway_to_edits`, `reaction_to_edits`, or
`transport_and_exchange_edits`) only includes the fields the generator had
values for. If you want to fill in optional fields (name, gene_reaction_rule,
subsystem, charge, …) after the fact, `expand_edits_to_form` returns copies
with every legitimate field for each edit type present — unset fields default
to `None`. Printed with `pprint`, the result reads like a form you can edit
in place:

```python
from pprint import pprint

edits = fbautils.pathway_to_edits(["FUM", "MDH"], source_model=uni)

form = fbautils.expand_edits_to_form(edits)
pprint(form, sort_dicts=False, width=100)
# [{'type': 'add_metabolite',
#   'id': 'fum_c',
#   'name': None,
#   'formula': 'C4H2O4',
#   'compartment': 'c',
#   'charge': None,
#   'skip_if_exists': True,
#   'reason': 'Metabolite for FUM (from source model)',
#   'strain': None,
#   'parent': None},
#  ...]
```

Copy the output into a cell, fill in the `None`s you care about, reassign
to `edits`, and pass to `load_and_edit`. Apply handlers treat `None` the
same as absent, so expanded edits round-trip cleanly.

For a single blank edit of a given type, use `edit_template("add_reaction")`.

## Annotating a generated edit list

Generated edits can already contain reasons. Use `skip_annotated=False` to
replace them interactively. The returned dictionary stores one reason per
entity ID. Keep the annotated list if an ID needs different reasons across strains.

```python
edits = fbautils.pathway_to_edits(["FUM", "MDH", "SUCDi"], source_model=uni)

reasons = fbautils.annotate_edits_interactively(edits, skip_annotated=False)

# Replay saved reasons on a regenerated list with the same IDs
fbautils.annotate_edits_interactively(edits, reasons=reasons, skip_annotated=False)
```

## Checking pathway connectivity after edits

After adding a heterologous pathway, use `reaction_feasibility_check` to confirm each new reaction can carry flux:

```python
model = fbautils.load_and_edit("my_model.xml", my_edits)

fbautils.reaction_feasibility_check(
    model,
    rxn_ids=["PROD_SYNTH", "TR_prod_ce", "EX_prod_e"],
)
# Prints a table of min/max flux for each reaction.
# Infeasible reactions typically need transport reactions or
# relaxed exchange bounds — use dead_ends() and
# transport_and_exchange_edits() to investigate.
```
