"""Shared fixtures for fbautils tests."""

import pytest
import cobra


@pytest.fixture()
def mini_model():
    """Minimal COBRApy model with boundary flows and a biomass reaction.

    Topology (cytoplasm only, single compartment):

        glc_c  --[GLCt]--> (boundary)     exchange / uptake
        o2_c   --[O2t]-->  (boundary)     exchange / uptake
        co2_c  --[CO2t]--> (boundary)     exchange / secretion
        succ_c --[SUCCt]--> (boundary)    exchange / secretion

        glc_c + o2_c --> succ_c + co2_c   (CORE)
        glc_c + o2_c --> biomass          (BIOMASS)

    Metabolites have valid chemical formulas so formula_weight works.
    """
    model = cobra.Model("mini")

    glc = cobra.Metabolite("glc_c", formula="C6H12O6", name="Glucose",
                           compartment="c")
    o2 = cobra.Metabolite("o2_c", formula="O2", name="Oxygen",
                          compartment="c")
    co2 = cobra.Metabolite("co2_c", formula="CO2", name="CO2",
                           compartment="c")
    succ = cobra.Metabolite("succ_c", formula="C4H6O4", name="Succinate",
                            compartment="c")

    core = cobra.Reaction("CORE")
    core.add_metabolites({glc: -1, o2: -1, succ: 1, co2: 2})
    core.bounds = (0, 1000)

    biomass = cobra.Reaction("BIOMASS")
    biomass.add_metabolites({glc: -1, o2: -0.5})
    biomass.bounds = (0, 1000)

    ex_glc = cobra.Reaction("EX_glc_c")
    ex_glc.add_metabolites({glc: -1})
    ex_glc.bounds = (-10, 0)

    ex_o2 = cobra.Reaction("EX_o2_c")
    ex_o2.add_metabolites({o2: -1})
    ex_o2.bounds = (-1000, 0)

    ex_co2 = cobra.Reaction("EX_co2_c")
    ex_co2.add_metabolites({co2: -1})
    ex_co2.bounds = (0, 1000)

    ex_succ = cobra.Reaction("EX_succ_c")
    ex_succ.add_metabolites({succ: -1})
    ex_succ.bounds = (0, 1000)

    model.add_reactions([core, biomass, ex_glc, ex_o2, ex_co2, ex_succ])
    model.objective = "BIOMASS"

    return model


@pytest.fixture()
def mini_solution(mini_model):
    """Feasible solution for the mini model."""
    return mini_model.optimize()
