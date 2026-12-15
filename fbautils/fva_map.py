"""
fva_map — Two-thickness FVA rendering on Escher-style pathway maps.

The outer width represents the maximum absolute flux over the FVA
interval. Its color follows the sign of the endpoint farthest from zero
(positive wins ties). The solid core represents minimum absolute flux
and disappears when zero is feasible. To distinguish intervals such as
[-2, 3] and [0, 3], check the signed endpoints in Plotly or the FVA table.
Missing rows use the same gray line and hover values as [0, 0]. Only the
input table can confirm whether a reaction was included.

The renderer takes a standard Escher JSON (``[header, body]``).  The body
must contain ``reactions``, ``nodes``, and ``canvas`` dicts.

Typical usage::

    import json, fbautils
    from cobra.flux_analysis import flux_variability_analysis

    with open("my_map.json") as f:
        escher_json = json.load(f)

    fva = flux_variability_analysis(model, fraction_of_optimum=0.9)

    # Interactive (Plotly)
    fig = fbautils.render_fva_map(escher_json, fva)
    fig.show()

    # Static export (matplotlib)
    fbautils.render_fva_map_mpl(escher_json, fva, "fva_map.png")
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import PathPatch
from matplotlib.lines import Line2D


# ════════════════════════════════════════════════════════════════════════════
# Bezier sampling
# ════════════════════════════════════════════════════════════════════════════

def _sample_bezier(p0, p1, p2, p3, n=30):
    """Sample *n* points along a cubic Bezier defined by four control points."""
    t = np.linspace(0, 1, n)[:, None]
    p0, p1, p2, p3 = [np.array(p) for p in (p0, p1, p2, p3)]
    curve = ((1 - t) ** 3 * p0
             + 3 * (1 - t) ** 2 * t * p1
             + 3 * (1 - t) * t ** 2 * p2
             + t ** 3 * p3)
    return curve[:, 0], curve[:, 1]


def _sample_segment(nodes, seg, n=30):
    """Sample a single Escher segment (Bezier or straight line)."""
    a = nodes[seg["from_node_id"]]
    b = nodes[seg["to_node_id"]]
    p0 = (a["x"], a["y"])
    p3 = (b["x"], b["y"])
    if seg.get("b1") and seg.get("b2"):
        p1 = (seg["b1"]["x"], seg["b1"]["y"])
        p2 = (seg["b2"]["x"], seg["b2"]["y"])
        return _sample_bezier(p0, p1, p2, p3, n)
    xs = np.linspace(p0[0], p3[0], n)
    ys = np.linspace(p0[1], p3[1], n)
    return xs, ys


# ════════════════════════════════════════════════════════════════════════════
# Shared width-mapping logic
# ════════════════════════════════════════════════════════════════════════════

def _build_width_mapper(fva_df, min_width, max_width, clip_percentile,
                        min_visible_gap, scale, eps, flux_max=None):
    """Return ``(raw_width, widths_for_pair)`` callables.

    Parameters
    ----------
    fva_df : pd.DataFrame
        FVA results with ``minimum`` and ``maximum`` columns.
    min_width, max_width : float
        Rendered line-width range. A zero minimum has no core.
    clip_percentile : float
        Percentile cap to prevent outliers from dominating the scale.
        Ignored when *flux_max* is set.
    min_visible_gap : float
        Minimum pixel difference between outer and inner when they differ.
    scale : {"linear", "log"}
        Width-mapping curve.
    eps : float
        Near-zero threshold.
    flux_max : float or None
        Fixed reference flux for width scaling.  When set, a flux of
        *flux_max* maps to *max_width* and the scale is identical across
        plots — use the same value on every map you want to compare.
        Overrides *clip_percentile*.
    """
    if flux_max is not None:
        scale_max = max(float(flux_max), eps)
    else:
        all_vals = np.abs(fva_df[["minimum", "maximum"]].values.flatten())
        all_vals = all_vals[np.isfinite(all_vals) & (all_vals > eps)]
        if len(all_vals) == 0:
            scale_max = 1.0
        else:
            scale_max = float(np.percentile(all_vals, clip_percentile))
        scale_max = max(scale_max, eps)

    def raw_width(val):
        a = min(abs(val), scale_max)
        if scale == "log":
            frac = np.log1p(a) / np.log1p(scale_max)
        else:
            frac = a / scale_max
        return min_width + (max_width - min_width) * frac

    def widths_for_pair(mn, mx):
        outer_val = mx if abs(mx) >= abs(mn) else mn
        w_o = raw_width(outer_val)
        # A feasible zero must bypass both the width floor and gap adjustment.
        if mn <= 0 <= mx:
            return w_o, 0.0, outer_val, 0.0

        inner_val = mn if abs(mx) >= abs(mn) else mx
        w_i = raw_width(inner_val)
        if abs(mx - mn) > eps and (w_o - w_i) < min_visible_gap:
            w_i = max(min_width * 0.5, w_o - min_visible_gap)
        return w_o, w_i, outer_val, inner_val

    return raw_width, widths_for_pair


# ════════════════════════════════════════════════════════════════════════════
# Plotly renderer
# ════════════════════════════════════════════════════════════════════════════

def render_fva_map(escher_json, fva_df,
                   min_width=1.0, max_width=14.0,
                   flux_max=None,
                   clip_percentile=95,
                   min_visible_gap=1.0,
                   scale="linear",
                   encoding="outline",
                   outline_thickness=1.8,
                   bg_color="white",
                   fwd_color_outer="rgba(66, 135, 245, 0.35)",
                   fwd_color_inner="rgba(20, 50, 150, 1.0)",
                   rev_color_outer="rgba(245, 100, 66, 0.35)",
                   rev_color_inner="rgba(150, 30, 20, 1.0)",
                   show_metabolite_labels=True,
                   eps=1e-6):
    """Draw each reaction with two thicknesses on an Escher map (Plotly).

    The envelope shows maximum absolute flux over the FVA interval.
    The core shows minimum absolute flux and is absent when zero is feasible.

    Parameters
    ----------
    escher_json : list
        Standard Escher JSON ``[header, {reactions, nodes, ...}]``.
    fva_df : pd.DataFrame
        Index = reaction id, columns ``minimum`` and ``maximum``.
    min_width, max_width : float
        Rendered line-width range in pixels for visible strokes.
    flux_max : float or None
        Fixed reference flux for width scaling.  A flux of *flux_max*
        maps to *max_width*.  Pass the same value to every map you want
        to compare visually.  When ``None`` (default), the scale is
        derived from the data via *clip_percentile*.
    clip_percentile : float
        Percentile cap on |flux| to prevent outliers dominating the scale.
        Use 100 to disable.  Ignored when *flux_max* is set.
    min_visible_gap : float
        Minimum width difference between outer and inner when they differ.
        Set to 0 to let widths come purely from the data.
    scale : {"linear", "log"}
        Width-mapping curve.  ``"log"`` compresses wide dynamic ranges.
    encoding : {"outline", "halo"}
        ``"outline"``: hollow outline around the core, if any.
        ``"halo"``: semi-transparent stroke beneath the core, if any.
    outline_thickness : float
        Ring thickness in outline mode.  Ignored in halo mode.
    bg_color : str
        Background color (must match plot background for outline mode).
    fwd_color_outer, fwd_color_inner : str
        RGBA colors for forward-direction outer/inner traces.
    rev_color_outer, rev_color_inner : str
        RGBA colors for reverse-direction outer/inner traces.
    show_metabolite_labels : bool
        Whether to display metabolite IDs on the map.
    eps : float
        Near-zero threshold.

    Returns
    -------
    plotly.graph_objects.Figure
    """
    _, body = escher_json
    reactions = body["reactions"]
    nodes = body["nodes"]
    canvas = body["canvas"]

    _, widths_for_pair = _build_width_mapper(
        fva_df, min_width, max_width, clip_percentile,
        min_visible_gap, scale, eps, flux_max=flux_max,
    )

    fig = go.Figure()

    for rxn_key, rxn in reactions.items():
        rxn_id = rxn.get("bigg_id", rxn_key)
        if rxn_id not in fva_df.index:
            mn = mx = 0.0
        else:
            mn = fva_df.loc[rxn_id, "minimum"]
            mx = fva_df.loc[rxn_id, "maximum"]

        w_outer, w_inner, outer_val, inner_val = widths_for_pair(mn, mx)

        def _pick_color(v, outer):
            if encoding == "outline":
                if v > eps:
                    return fwd_color_inner
                if v < -eps:
                    return rev_color_inner
                return "rgba(180,180,180,1.0)"
            if v > eps:
                return fwd_color_outer if outer else fwd_color_inner
            if v < -eps:
                return rev_color_outer if outer else rev_color_inner
            return "rgba(180,180,180,0.4)"

        c_outer = _pick_color(outer_val, True)
        c_inner = _pick_color(inner_val, False)

        hover = (f"<b>{rxn_id}</b><br>"
                 f"{rxn.get('name', '')}<br>"
                 f"flux interval: [{mn:.6g}, {mx:.6g}]<br>"
                 f"min |flux|: {abs(inner_val):.6g}<br>"
                 f"max |flux|: {abs(outer_val):.6g}<br>"
                 f"range: {mx - mn:.6g}")

        draw_outer = w_inner == 0 or abs(w_outer - w_inner) > eps

        for seg in rxn["segments"].values():
            xs, ys = _sample_segment(nodes, seg, n=30)

            if draw_outer:
                fig.add_trace(go.Scatter(
                    x=xs, y=ys, mode="lines",
                    line=dict(width=w_outer, color=c_outer),
                    hoverinfo="text", hovertext=hover,
                    showlegend=False, name=rxn_id,
                ))
            if draw_outer and encoding == "outline" and outer_val != 0:
                interior_w = max(w_outer - 2 * outline_thickness,
                                 min_width * 0.5)
                fig.add_trace(go.Scatter(
                    x=xs, y=ys, mode="lines",
                    line=dict(width=interior_w, color=bg_color),
                    hoverinfo="skip",
                    showlegend=False, name=rxn_id,
                ))
            if w_inner != 0:
                fig.add_trace(go.Scatter(
                    x=xs, y=ys, mode="lines",
                    line=dict(width=w_inner, color=c_inner),
                    hoverinfo="text", hovertext=hover,
                    showlegend=False, name=rxn_id,
                ))

    # Metabolite nodes
    met_x, met_y, met_text, met_hover = [], [], [], []
    for nid, nd in nodes.items():
        if nd.get("node_type") == "metabolite":
            met_x.append(nd["x"])
            met_y.append(nd["y"])
            met_text.append(nd.get("bigg_id", "")
                            if show_metabolite_labels else "")
            met_hover.append(nd.get("name", nd.get("bigg_id", "")))

    fig.add_trace(go.Scatter(
        x=met_x, y=met_y,
        mode="markers+text" if show_metabolite_labels else "markers",
        marker=dict(size=14, color="white",
                    line=dict(color="black", width=1.5)),
        text=met_text, textposition="top center", textfont=dict(size=10),
        hoverinfo="text", hovertext=met_hover,
        showlegend=False, name="metabolites",
    ))

    # Reaction labels
    rxn_lx, rxn_ly, rxn_lt = [], [], []
    for rxn_key, rxn in reactions.items():
        rxn_lx.append(rxn.get("label_x", 0))
        rxn_ly.append(rxn.get("label_y", 0))
        rxn_lt.append(rxn.get("bigg_id", rxn_key))
    fig.add_trace(go.Scatter(
        x=rxn_lx, y=rxn_ly, mode="text",
        text=rxn_lt, textfont=dict(size=9, color="dimgray"),
        hoverinfo="skip", showlegend=False,
    ))

    # Manual legend
    outline = encoding == "outline"
    legend_items = [
        (f"max |flux| ({encoding}, forward)", fwd_color_inner if outline else fwd_color_outer, 8),
        (f"max |flux| ({encoding}, reverse)", rev_color_inner if outline else rev_color_outer, 8),
        ("min |flux| (core, forward)", fwd_color_inner, 3),
        ("min |flux| (core, reverse)", rev_color_inner, 3),
    ]
    for nm, col, width in legend_items:
        fig.add_trace(go.Scatter(
            x=[None], y=[None], mode="lines",
            line=dict(width=width, color=col), name=nm,
        ))

    cw = canvas.get("width", 1400)
    ch = canvas.get("height", 900)
    aspect = ch / cw if cw else 1.0
    fig_w = 1400
    fig_h = max(400, int(fig_w * aspect)) + 80

    fig.update_layout(
        title=(f"FVA two-thickness map ({encoding} encoding "
               f"\u00b7 outer=max|flux|, inner=min|flux|)"),
        xaxis=dict(visible=False,
                   range=[canvas["x"], canvas["x"] + cw],
                   constrain="domain"),
        yaxis=dict(visible=False,
                   range=[canvas["y"] + ch, canvas["y"]],
                   scaleanchor="x", scaleratio=1,
                   constrain="domain"),
        plot_bgcolor=bg_color, width=fig_w, height=fig_h,
        margin=dict(l=20, r=20, t=60, b=20),
        legend=dict(yanchor="top", y=0.99, xanchor="left", x=0.01,
                    bgcolor="rgba(255,255,255,0.85)"),
    )
    return fig


# ════════════════════════════════════════════════════════════════════════════
# Matplotlib renderer
# ════════════════════════════════════════════════════════════════════════════

def render_fva_map_mpl(escher_json, fva_df, outfile,
                       min_width=0.5, max_width=9.0,
                       flux_max=None,
                       clip_percentile=95,
                       min_visible_gap=0.6,
                       scale="linear",
                       encoding="outline",
                       outline_thickness=1.2,
                       bg_color="white",
                       figsize=(14, 9), eps=1e-6):
    """Draw each reaction with two thicknesses on an Escher map (matplotlib).

    The envelope shows maximum absolute flux over the FVA interval.
    The core shows minimum absolute flux and is absent when zero is feasible.

    Saves a static image to *outfile* (PNG, SVG, or PDF depending on the
    extension).

    Parameters
    ----------
    escher_json : list
        Standard Escher JSON ``[header, {reactions, nodes, ...}]``.
    fva_df : pd.DataFrame
        Index = reaction id, columns ``minimum`` and ``maximum``.
    outfile : str or pathlib.Path
        Destination file path (e.g. ``"fva_map.png"``).
    min_width, max_width : float
        Rendered line-width range in points for visible strokes.
    flux_max : float or None
        Fixed reference flux for width scaling.  See ``render_fva_map``.
    clip_percentile : float
        Percentile cap on |flux| to prevent outliers dominating the scale.
        Ignored when *flux_max* is set.
    min_visible_gap : float
        Minimum width difference between outer and inner when they differ.
    scale : {"linear", "log"}
        Width-mapping curve.
    encoding : {"outline", "halo"}
        ``"outline"``: hollow outline around the core, if any.
        ``"halo"``: semi-transparent stroke beneath the core, if any.
    outline_thickness : float
        Ring thickness in outline mode.
    bg_color : str
        Background color for the figure and outline-mode interior erase.
    figsize : tuple
        Figure size in inches.
    eps : float
        Near-zero threshold.
    """
    _, body = escher_json
    reactions = body["reactions"]
    nodes = body["nodes"]
    canvas = body["canvas"]

    _, widths_for_pair = _build_width_mapper(
        fva_df, min_width, max_width, clip_percentile,
        min_visible_gap, scale, eps, flux_max=flux_max,
    )

    fig, ax = plt.subplots(figsize=figsize, facecolor=bg_color)
    ax.set_facecolor(bg_color)
    ax.set_xlim(canvas["x"], canvas["x"] + canvas["width"])
    ax.set_ylim(canvas["y"] + canvas["height"], canvas["y"])
    ax.set_aspect("equal")
    ax.axis("off")

    for rxn_key, rxn in reactions.items():
        rxn_id = rxn.get("bigg_id", rxn_key)
        if rxn_id in fva_df.index:
            mn = fva_df.loc[rxn_id, "minimum"]
            mx = fva_df.loc[rxn_id, "maximum"]
        else:
            mn = mx = 0.0

        w_outer, w_inner, outer_val, inner_val = widths_for_pair(mn, mx)

        def _pick_color(v, outer):
            if encoding == "outline":
                if v > eps:
                    return "#14329f", 1.0
                if v < -eps:
                    return "#961e14", 1.0
                return "#b4b4b4", 1.0
            if v > eps:
                return ("#4287f5", 0.35) if outer else ("#14329f", 1.0)
            if v < -eps:
                return ("#f56442", 0.35) if outer else ("#961e14", 1.0)
            return "#b4b4b4", 0.4

        c_outer = _pick_color(outer_val, True)
        c_inner = _pick_color(inner_val, False)
        draw_outer = w_inner == 0 or abs(w_outer - w_inner) > eps

        for seg in rxn["segments"].values():
            a = nodes[seg["from_node_id"]]
            b = nodes[seg["to_node_id"]]
            if seg.get("b1") and seg.get("b2"):
                verts = [(a["x"], a["y"]),
                         (seg["b1"]["x"], seg["b1"]["y"]),
                         (seg["b2"]["x"], seg["b2"]["y"]),
                         (b["x"], b["y"])]
                codes = [Path.MOVETO, Path.CURVE4,
                         Path.CURVE4, Path.CURVE4]
            else:
                verts = [(a["x"], a["y"]), (b["x"], b["y"])]
                codes = [Path.MOVETO, Path.LINETO]
            path = Path(verts, codes)

            if draw_outer:
                ax.add_patch(PathPatch(
                    path, facecolor="none",
                    edgecolor=c_outer[0], alpha=c_outer[1],
                    lw=w_outer, capstyle="round"))
            if draw_outer and encoding == "outline" and outer_val != 0:
                interior_w = max(w_outer - 2 * outline_thickness,
                                 min_width * 0.5)
                ax.add_patch(PathPatch(
                    path, facecolor="none",
                    edgecolor=bg_color, alpha=1.0,
                    lw=interior_w, capstyle="round"))
            if w_inner != 0:
                ax.add_patch(PathPatch(
                    path, facecolor="none",
                    edgecolor=c_inner[0], alpha=c_inner[1],
                    lw=w_inner, capstyle="round"))

    # Metabolite nodes
    for nd in nodes.values():
        if nd.get("node_type") == "metabolite":
            is_primary = nd.get("node_is_primary", False)
            size = 30 if is_primary else 12
            ax.scatter(nd["x"], nd["y"], s=size, c="white",
                       edgecolors="black", linewidths=0.8, zorder=5)
            if is_primary:
                ax.annotate(nd.get("bigg_id", ""), (nd["x"], nd["y"]),
                            xytext=(4, -8), textcoords="offset points",
                            fontsize=6, zorder=6, color="black")

    # Reaction labels
    for rxn_key, rxn in reactions.items():
        ax.annotate(rxn.get("bigg_id", rxn_key),
                    (rxn.get("label_x", 0), rxn.get("label_y", 0)),
                    fontsize=6, color="dimgray", ha="center", zorder=4)

    # Legend
    outline = encoding == "outline"
    legend = [
        Line2D([0], [0], color="#14329f" if outline else "#4287f5", lw=8,
               alpha=1.0 if outline else 0.35, label=f"max |flux| ({encoding}, forward)"),
        Line2D([0], [0], color="#961e14" if outline else "#f56442", lw=8,
               alpha=1.0 if outline else 0.35, label=f"max |flux| ({encoding}, reverse)"),
        Line2D([0], [0], color="#14329f", lw=3,
               label="min |flux| (core, forward)"),
        Line2D([0], [0], color="#961e14", lw=3,
               label="min |flux| (core, reverse)"),
    ]
    ax.legend(handles=legend, loc="upper left", framealpha=0.9, fontsize=9)
    ax.set_title(f"FVA two-thickness map \u00b7 {encoding} encoding \u00b7 "
                 "outer=max|flux|, inner=min|flux|", fontsize=11)
    plt.tight_layout()
    plt.savefig(outfile, dpi=130, bbox_inches="tight")
    plt.close()


__all__ = [
    "render_fva_map",
    "render_fva_map_mpl",
]
