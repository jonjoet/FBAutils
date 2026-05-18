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

# -- model_prep: import reactions from another model (formerly bigg_utils) --
from .model_prep import (
    load_universal,
    check_metabolite_overlap,
    reaction_to_edits,
    pathway_to_edits,
)

# -- input_output_flows: analysis and Plotly visualizations --
from .input_output_flows import (
    ELEMENT_COLORS,
    reaction_fluxes,
    boundary_flows,
    boundary_mass_flows,
    branch_point_flows,
    element_balance_check,
    plot_boundary_sankey,
    plot_boundary_sankey_mass,
    plot_branch_waterfall,
    plot_branch_diverging,
    plot_branch_sankey,
)

# -- pareto_fva: Pareto frontier FVA target identification --
from .pareto_fva import (
    pareto_fva_sweep,
    pareto_fva_sweep_mirror,
    rank_knockout_candidates,
    rank_overexpression_candidates,
    compare_rankings,
    extract_must_sets,
    must_sets_along_frontier,
    plot_reaction_envelope,
    plot_flux_trajectory,
    plot_abs_max_trajectory,
    plot_reaction_envelope_plotly,
    plot_flux_trajectory_plotly,
    plot_abs_max_trajectory_plotly,
    drop_objective_reactions,
)

# -- rank_overlap: statistical overlap between ranked lists --
from .rank_overlap import (
    overlap_accumulation,
    rrho_heatmap,
    plot_overlap_accumulation,
    plot_rrho_heatmap,
)

# -- fva_map: two-thickness FVA pathway visualization --
from .fva_map import (
    render_fva_map,
    render_fva_map_mpl,
)

# -- ibridge: metabolite-centric target identification --
from .ibridge import (
    run_metscore,
    find_bridge_reactions,
    summarize_candidates,
)
