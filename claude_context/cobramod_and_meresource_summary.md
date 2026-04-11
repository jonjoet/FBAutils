# CobraMod and MEResource: Summary for Pathway Addition

## CobraMod

CobraMod (Camborda et al., 2022, *Bioinformatics*) is a Python package for adding metabolic pathways to COBRApy models using data from KEGG, BioCyc (including sub-databases like EcoCyc), and BiGG.

### What it does

You give it a pathway ID and a database name, and it pulls down reactions, matches metabolites already in your model, creates COBRApy objects, and adds them. The core workflow:

```python
import cobramod

cobramod.add_pathway(
    model=model,
    pathway="PWY-XXXX",           # pathway ID, or a list of reaction IDs
    database="ECOLI",             # or "KEGG", "BIGG", any BioCyc sub-database
    compartment="c",
    group="my_pathway",           # groups reactions under a Pathway object
    directory="./cobramod_data",  # caches downloaded data locally
)
```

Individual reactions can be added with `cobramod.add_reactions()`. New metabolites with `cobramod.add_metabolites()`.

### Quality checks it performs automatically

- **Metabolite matching**: recognizes when a database metabolite (e.g., `"WATER"`, `"ATP"`, `"PHOSPHO-ENOL-PYRUVATE"`) already exists in your model as `h2o_c`, `atp_c`, `pep_c`, etc. Prints warnings like `Metabolite 'ATP' was found as 'atp_c'. Please curate if necessary.`
- **Mass balance**: warns about imbalanced reactions (controllable via `show_imbalance` and `stop_imbalance` flags)
- **Flux feasibility**: `cobramod.test_non_zero_flux(model, reaction)` checks whether a newly added reaction can carry flux. If it can't (e.g., because a metabolite is stranded), it prints suggestions for manual curation (add a transport reaction, add a sink, etc.)
- **Auxiliary reactions**: automatically creates temporary sink/demand reactions when testing reactions in new compartments, and warns you to replace them with real connections

### Logging and reproducibility

- Writes a `debug.log` file recording all changes at INFO level
- Prints a summary table after each `add_pathway` call showing counts of reactions, metabolites, exchanges, sinks, and genes added or removed
- Caches all downloaded database files in the `directory` you specify, so reruns are deterministic even if the remote database changes
- Can export summary as `.txt`, `.csv`, or `.xlsx`

### Escher integration

Added reactions are grouped into a `cobramod.Pathway` object (subclass of `cobra.Group`) with a `.visualize()` method that returns an Escher `Builder`. Supports flux overlay with customizable color gradients.

### Useful extra features

- `replacement` dict: remap metabolite/reaction IDs during addition (e.g., if the database uses a different naming convention)
- `avoid_list`: skip specific reactions when adding a long pathway
- `ignore_list`: add reactions without testing them (useful for cyclical pathways where flux testing would fail)
- Cross-reference expansion: `cobramod.add_crossreferences()` can look up equivalent IDs across databases
- Their docs include a guide on using Git + MEMOTE alongside CobraMod for tracking model quality over time

### Limitations

- Designed for **adding** pathways, not for removals, knockouts, or bound changes. Their docs page "Removing elements using COBRApy" just points you to raw `model.remove_reactions()` and `cobra.manipulation.delete.remove_genes()`.
- Pathway addition record lives in CobraMod's `debug.log` and printed output, not in a structured edit list you define. If you want the addition recorded alongside your other edits, you need to document it separately (e.g., in the notebook or a comment in your edit list).
- Last PyPI release should be checked for currency. API has been stable since v1.0.

### Install and docs

```
pip install cobramod
```

- Docs: https://cobramod.readthedocs.io
- GitHub: https://github.com/Toepfer-Lab/cobramod
- Paper: https://doi.org/10.1093/bioinformatics/btac163

---

## MEResource (Kim, Kim & Lee, 2025, *Nat Commun*)

GitHub: https://github.com/kaistsystemsbiology/MEResource

A computational pipeline from Sang Yup Lee's group at KAIST that evaluated 5 industrial microorganisms (*E. coli*, *S. cerevisiae*, *B. subtilis*, *C. glutamicum*, *P. putida*) as cell factories for 235 bio-based chemicals. The pipeline adds heterologous pathways, tests cofactor swaps, and predicts engineering targets. We reviewed the codebase for reusable model editing patterns.

### Pathway construction pattern (generator.py)

Their pathway addition pipeline has a clean data flow worth understanding:

1. **Curated TSV tables** map CHEBI IDs → Rhea reaction IDs → stoichiometry → BiGG metabolite IDs
2. `extract_bigg_info()` builds a CHEBI → BiGG ID lookup from a BiGG metabolites dump
3. `getMetabolites()` creates COBRApy `Metabolite` objects for every metabolite in the pathway, reusing objects already in the model when the BiGG ID matches
4. `getReactions()` creates COBRApy `Reaction` objects with stoichiometry from the Rhea-derived tables, and checks whether each reaction already exists in the model (skips if so)
5. `save_chemical_model()` assembles the final model: adds a `EXT_{met}_c` sink reaction for the target product, applies bound curations, and saves as SBML

They also have a `chebi_manual_curation()` function that patches known mapping errors (e.g., CHEBI:17968 → `but` for butyrate), which is a reminder that automated ID matching always needs manual overrides.

### Model curation pattern (generator.py — model_manual_curation)

This is the cautionary example. Their curation function is three hardcoded lists:

```python
curation_reverse = ['HSDy', 'G3PD2', 'SULR_1', 'ALCD2y', ...]   # → (-1000, 0)
curation_forward = ['SHK3Dr', 'GTHOr', 'DHFR', 'TRSARr', ...]   # → (0, 1000)
curation_block = ['EX_hdcea_e']                                    # → (0, 0)
```

No reasons documented. No logging. No validation that the reaction exists before trying to change it (they do check `if curate_rxn not in model_reaction_list: continue`, but silently). Additional ad-hoc curation dicts in `_curate_model()` and `_curate_reaction()` apply context-specific bound overrides, also without documentation.

This works for a paper where the curation is described in supplementary methods, but it's not a pattern to follow for ongoing lab work where you need to understand months later why a bound was changed.

### Heterologous reaction screening (yieldfinder.py)

Their `predict_heterologous_reactions()` function:

1. Loads a universal model (BiGG-derived, pre-filtered to cytoplasmic, mass-balanced reactions)
2. Removes reactions already in the target model
3. Filters out known problematic reactions via a `manually_curated_rxns` list
4. Adds all remaining universal reactions to an expanded model
5. Uses MILP gap-filling to find the minimal set of heterologous reactions that improve yield

This is a discovery tool (what *could* you add?), not a model prep tool (recording what you *did* add). But the universal model filtering logic — removing mass-imbalanced reactions, removing multi-compartment reactions, removing reactions already present — is a useful checklist for anyone manually adding reactions.

### Cofactor swap pattern (yieldfinder.py)

Their `_swap_cofactor()` function replaces one cofactor pair with another in a reaction (e.g., NAD/NADH → NADP/NADPH) by manipulating the reaction's metabolite coefficients directly. `predict_cofactor_reactions()` systematically tests all possible swaps and validates yield improvement. This is downstream analysis, not model prep, but the swap logic itself could be adapted as an edit type if needed.

### Key takeaways for our work

1. **Metabolite reuse is essential**: both CobraMod and MEResource check whether a metabolite already exists in the model before creating a new one. Any `add_reaction` implementation in `model_prep.py` should do the same.
2. **Sink reactions for target products**: MEResource's `EXT_{met}_c` pattern (a reaction that consumes the target metabolite with no products) is a clean way to set up FBA for product maximization. Consider supporting this as a convenience function or edit type.
3. **Manual ID curation is unavoidable**: MEResource's `chebi_manual_curation()` and CobraMod's metabolite-matching warnings both show that automated ID mapping breaks often enough to need manual overrides. Plan for this.
4. **Document reasons for bound changes**: MEResource's curation code is the negative example. Every bound change in our edit lists should have a `reason` field.