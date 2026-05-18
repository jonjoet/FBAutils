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
