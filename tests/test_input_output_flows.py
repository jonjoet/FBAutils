"""Smoke tests for fbautils.input_output_flows."""

import pandas as pd
import plotly.graph_objects as go
import pytest

import fbautils

BIOMASS_ID = "BIOMASS"


# ---------------------------------------------------------------------------
# Analysis functions
# ---------------------------------------------------------------------------

class TestBoundaryFlowsElement:
    def test_returns_dataframe(self, mini_model, mini_solution):
        df = fbautils.boundary_flows(mini_model, mini_solution, BIOMASS_ID)
        assert isinstance(df, pd.DataFrame)
        assert not df.empty
        assert "element" in df.columns
        assert "atom_flow" in df.columns


class TestBoundaryFlowsCompound:
    def test_returns_dataframe(self, mini_model, mini_solution):
        df = fbautils.boundary_flows(
            mini_model, mini_solution, BIOMASS_ID, by_element=False,
        )
        assert isinstance(df, pd.DataFrame)
        assert not df.empty
        assert "flow" in df.columns
        assert "met_id" in df.columns


class TestBoundaryMassFlows:
    def test_returns_dataframe(self, mini_model, mini_solution):
        df = fbautils.boundary_mass_flows(
            mini_model, mini_solution, BIOMASS_ID,
        )
        assert isinstance(df, pd.DataFrame)
        assert not df.empty
        assert "mass_flow" in df.columns
        assert "molar_flow" in df.columns

    def test_has_biomass_row(self, mini_model, mini_solution):
        df = fbautils.boundary_mass_flows(
            mini_model, mini_solution, BIOMASS_ID,
        )
        assert (df.direction == "biomass").any()

    def test_mass_flows_positive(self, mini_model, mini_solution):
        df = fbautils.boundary_mass_flows(
            mini_model, mini_solution, BIOMASS_ID,
        )
        assert (df.mass_flow >= 0).all()

    def test_exclude_mets(self, mini_model, mini_solution):
        df = fbautils.boundary_mass_flows(
            mini_model, mini_solution, BIOMASS_ID,
            exclude_mets={"o2_c"},
        )
        if "met_id" in df.columns:
            assert "o2_c" not in df.met_id.values


class TestBranchPointFlows:
    def test_returns_dataframe(self, mini_model, mini_solution):
        df = fbautils.branch_point_flows(
            mini_model, mini_solution, "glc_c",
        )
        assert isinstance(df, pd.DataFrame)
        assert not df.empty

    @pytest.mark.parametrize("by_element", [True, False])
    def test_reaction_order_and_signed_flows(
        self, mini_model, mini_solution, monkeypatch, by_element,
    ):
        glc = mini_model.metabolites.glc_c
        glc.formula = "H12C6O6"  # Deliberately nonalphabetical element order.
        # COBRApy normally returns a frozenset. Force reverse ID order.
        rxns = mini_model.reactions
        monkeypatch.setattr(type(glc), "reactions", (rxns.EX_glc_c, rxns.CORE, rxns.BIOMASS))

        df = fbautils.branch_point_flows(
            mini_model, mini_solution, glc.id, by_element=by_element,
        )

        # CORE has zero flux and should be omitted in both modes.
        if by_element:
            assert df.reaction.tolist() == ["BIOMASS"] * 3 + ["EX_glc_c"] * 3
            assert df.element.tolist() == ["H", "C", "O"] * 2
            assert df.atom_flow.tolist() == pytest.approx([-120, -60, -60, 120, 60, 60])
        else:
            assert df.reaction.tolist() == ["BIOMASS", "EX_glc_c"]
            assert df.flow.tolist() == pytest.approx([-10, 10])


# ---------------------------------------------------------------------------
# Plotting functions
# ---------------------------------------------------------------------------

class TestPlotBoundarySankey:
    def test_returns_figure(self, mini_model, mini_solution):
        df = fbautils.boundary_flows(mini_model, mini_solution, BIOMASS_ID)
        fig = fbautils.plot_boundary_sankey(df)
        assert isinstance(fig, go.Figure)


class TestPlotBoundarySankeyMass:
    def test_returns_figure(self, mini_model, mini_solution):
        df = fbautils.boundary_mass_flows(
            mini_model, mini_solution, BIOMASS_ID,
        )
        fig = fbautils.plot_boundary_sankey_mass(df)
        assert isinstance(fig, go.Figure)

    def test_custom_title(self, mini_model, mini_solution):
        df = fbautils.boundary_mass_flows(
            mini_model, mini_solution, BIOMASS_ID,
        )
        fig = fbautils.plot_boundary_sankey_mass(df, title="Custom Title")
        assert fig.layout.title.text == "Custom Title"


class TestPlotBranchWaterfall:
    def test_returns_figure(self, mini_model, mini_solution):
        df = fbautils.branch_point_flows(
            mini_model, mini_solution, "glc_c",
        )
        fig = fbautils.plot_branch_waterfall(df)
        assert isinstance(fig, go.Figure)


class TestPlotBranchDiverging:
    def test_returns_figure(self, mini_model, mini_solution):
        df = fbautils.branch_point_flows(
            mini_model, mini_solution, "glc_c",
        )
        fig = fbautils.plot_branch_diverging(df)
        assert isinstance(fig, go.Figure)


class TestPlotBranchSankey:
    def test_returns_figure(self, mini_model, mini_solution):
        df = fbautils.branch_point_flows(
            mini_model, mini_solution, "glc_c",
        )
        fig = fbautils.plot_branch_sankey(df)
        assert isinstance(fig, go.Figure)
