"""Synthetic FVA intervals on a single straight map segment."""

import matplotlib.pyplot as plt
from matplotlib.colors import to_hex
import pandas as pd
import pytest

from fbautils import render_fva_map, render_fva_map_mpl
from fbautils.fva_map import _build_width_mapper


MAP = [{}, {
    "canvas": {"x": 0, "y": 0, "width": 100, "height": 60},
    "nodes": {"a": {"x": 10, "y": 40}, "b": {"x": 90, "y": 40}},
    "reactions": {"R": {"segments": {
        "s": {"from_node_id": "a", "to_node_id": "b"},
    }}},
}]


@pytest.mark.parametrize("scale", ["linear", "log"])
@pytest.mark.parametrize("lo, hi, outer, inner", [
    (-2, 3, 3, 0),
    (-3, 2, -3, 0),
    (-3, 3, 3, 0),
    (-3, 0, -3, 0),
    (0, 3, 3, 0),
    (0, 0, 0, 0),
    (1, 3, 3, 1),
    (-3, -1, -3, -1),
])
def test_interval_widths(scale, lo, hi, outer, inner):
    # With a large reference flux, even the outer width barely clears the
    # width floor. The minimum gap must never introduce a core at zero.
    raw, widths = _build_width_mapper(
        None, min_width=2, max_width=10, clip_percentile=95, scale=scale,
        min_visible_gap=5, eps=1e-6, flux_max=1000,
    )
    w_outer, w_inner, outer_val, inner_val = widths(lo, hi)
    assert (outer_val, inner_val) == (outer, inner)
    assert w_outer == raw(outer)
    if inner == 0:
        assert w_inner == 0
    else:
        assert 0 < w_inner < w_outer


@pytest.mark.parametrize("encoding", ["outline", "halo"])
@pytest.mark.parametrize("interval, outer, inner", [
    ((-2, 3), 3, 0),
    ((-3, 0), -3, 0),
    ((0, 3), 3, 0),
    ((0, 0), 0, 0),
    ((1, 3), 3, 1),
    ((-3, -1), -3, 1),
    (None, 0, 0),  # reaction absent from the FVA results
])
def test_rendered_strokes_and_labels(encoding, interval, outer, inner,
                                     monkeypatch, tmp_path):
    rows = {"R": interval} if interval else {}
    fva = pd.DataFrame.from_dict(rows, orient="index", columns=["minimum", "maximum"])
    options = dict(encoding=encoding, flux_max=4, min_width=2, max_width=10,
                   outline_thickness=1)
    # Linear widths are 2 + 2 * magnitude. Only an outline has a white cutout.
    widths = [2 + 2 * abs(outer)]
    if encoding == "outline" and outer:
        widths.append(widths[0] - 2)
    if inner:
        widths.append(2 + 2 * inner)
    legend = [
        f"max |flux| ({encoding}, forward)", f"max |flux| ({encoding}, reverse)",
        "min |flux| (core, forward)", "min |flux| (core, reverse)",
    ]

    fig = render_fva_map(MAP, fva, **options)
    traces = [t for t in fig.data if t.name == "R"]
    assert [t.line.width for t in traces] == widths
    keys = [t for t in fig.data if t.showlegend is not False]
    assert [t.name for t in keys] == legend
    if interval:
        hover = traces[0].hovertext
        assert f"flux interval: [{interval[0]}, {interval[1]}]" in hover
        assert f"min |flux|: {inner}<br>" in hover
        assert f"max |flux|: {abs(outer)}<br>" in hover

    # Keep a reference to the axes after the renderer saves and closes them.
    mpl_fig, ax = plt.subplots()
    monkeypatch.setattr(plt, "subplots", lambda **kwargs: (mpl_fig, ax))
    render_fva_map_mpl(MAP, fva, tmp_path / "map.svg", **options)
    assert [p.get_linewidth() for p in ax.patches] == widths
    assert [t.get_text() for t in ax.get_legend().get_texts()] == legend
    if encoding == "outline" and outer:
        assert traces[1].line.color == "white"
        assert to_hex(ax.patches[1].get_edgecolor()) == "#ffffff"
    if outer:
        direction = 0 if outer > 0 else 1
        assert traces[0].line.color == keys[direction].line.color
        outer_key = ax.get_legend().get_lines()[direction]
        assert to_hex(ax.patches[0].get_edgecolor()) == to_hex(outer_key.get_color())
    else:
        assert traces[0].line.color.startswith("rgba(180,180,180,")
        assert to_hex(ax.patches[0].get_edgecolor()) == "#b4b4b4"
    if inner:
        core_key = keys[2] if outer > 0 else keys[3]
        assert traces[-1].line.color == core_key.line.color
        expected_color = "#14329f" if outer > 0 else "#961e14"
        assert to_hex(ax.patches[-1].get_edgecolor()) == expected_color
