"""
fbautils — Utility functions for FBA model analysis in Jupyter notebooks.

    import fbautils

    model = fbautils.load_and_edit("model.xml", my_edits)
    fbautils.search(model, "succinate")
    fbautils.exchanges(model)
"""

# -- model_query: search, inspect, diagnose --
from .model_query import (
    search,
    search_reactions,
    search_metabolites,
    metabolite_reactions,
    reaction_metabolites,
    exchanges,
    subsystem_reactions,
    list_subsystems,
    gene_reactions,
    reaction_info,
    metabolite_info,
    dead_ends,
    orphan_genes,
    mass_balance_check,
    reaction_feasibility_check,
)

# -- model_prep: edit-list system --
from .model_prep import (
    load_and_edit,
    apply_edits,
    report,
    sanity_check,
    transport_and_exchange_edits,
    EditError,
    build_strain_models,
    strain_tree,
    print_strain_tree,
    edits_to_markdown,
    annotate_edits_interactively,
    edit_template,
    expand_edits_to_form,
)

# -- bigg_utils: universal model integration --
from .bigg_utils import (
    load_universal,
    search_universal,
    reaction_detail,
    check_metabolite_overlap,
    reaction_to_edits,
    pathway_to_edits,
)

# -- flux_analysis: analyze solved models --
from .flux_analysis import (
    ELEMENT_COLORS,
    reaction_fluxes,
    boundary_flows,
    branch_point_flows,
    element_balance_check,
)

# -- plotting: Plotly visualizations (requires plotly) --
from .plotting import (
    plot_boundary_sankey,
    plot_branch_waterfall,
    plot_branch_diverging,
    plot_branch_sankey,
)
