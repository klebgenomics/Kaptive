r"""Interactive Plotly visualization components for Kaptive serotyping and comparison maps.

Provides modular OOP plotting components for:
- Single-locus serotyping results ([`SerotypingResultPlotter`][kaptive.plotting.SerotypingResultPlotter])
- Multi-locus comparative synteny maps ([`LocusComparisonPlotter`][kaptive.plotting.LocusComparisonPlotter])

Classes:
    [`BasePlotter`][kaptive.plotting.BasePlotter]: Abstract base class providing color palette and layout helpers.
    [`GeneStyleManager`][kaptive.plotting.GeneStyleManager]: Manager for gene state visual styles and state names.
    [`GeneGlyphPlotter`][kaptive.plotting.GeneGlyphPlotter]: Component for rendering gene polygon glyphs
        and hover markers.
    [`LocusBackbonePlotter`][kaptive.plotting.LocusBackbonePlotter]: Component for rendering locus backbone lines.
    [`SerotypingResultPlotter`][kaptive.plotting.SerotypingResultPlotter]: Plotter for single-locus serotyping results.
    [`LocusComparisonPlotter`][kaptive.plotting.LocusComparisonPlotter]: Plotter for multi-locus comparison graphs.
"""

from __future__ import annotations

import zlib
from abc import ABC
from collections import defaultdict
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, ClassVar

import numpy as np
import numpy.typing as npt
import plotly.graph_objects as go

from kaptive.compare import LocusComparisons
from kaptive.core._numba import njit
from kaptive.serotyping import GeneState, SerotypingResult

_PALETTE_TUPLE: tuple[str, ...] = (
    "#AA0DFE",
    "#3283FE",
    "#85660D",
    "#782AB6",
    "#565656",
    "#1C8356",
    "#16FF32",
    "#F7E1A0",
    "#E2E2E2",
    "#1CBE4F",
    "#C4451C",
    "#DEA0FD",
    "#FE00FA",
    "#325A9B",
    "#FEAF16",
    "#F8A19F",
    "#90AD1C",
    "#F6222E",
    "#1CFFCE",
    "#2ED9FF",
    "#B10DA1",
    "#C075A6",
    "#FC1CBF",
    "#B00068",
    "#FBE426",
    "#FA0087",
)
_PALETTE_HEX: npt.NDArray[np.str_] = np.array(_PALETTE_TUPLE, dtype="<U7")
_PALETTE_HEX.flags.writeable = False

_PALETTE_RGB: npt.NDArray[np.uint8] = np.array(
    [(int(h[1:3], 16), int(h[3:5], 16), int(h[5:7], 16)) for h in _PALETTE_TUPLE],
    dtype=np.uint8,
)
_PALETTE_RGB.flags.writeable = False

_STATE_NAMES_ARR: npt.NDArray[np.str_] = np.array([s.name for s in GeneState], dtype=np.str_)
_STATE_NAMES_ARR.flags.writeable = False

_GENE_ANCHOR_FRACS: npt.NDArray[np.float64] = np.array((0.1, 0.3, 0.5, 0.7, 0.9), dtype=np.float64)
_GENE_ANCHOR_FRACS.flags.writeable = False

_RIBBON_SPINE_FRACS: npt.NDArray[np.float64] = np.array((0.25, 0.50, 0.75), dtype=np.float64)
_RIBBON_SPINE_FRACS.flags.writeable = False


def _concat_str_arrays(*parts: str | npt.NDArray[np.str_]) -> npt.NDArray[np.str_]:
    r"""Vectorized elementwise concatenation across NumPy `<U` string arrays and scalar string literals."""
    acc: npt.NDArray[np.str_] = np.asarray(parts[0], dtype=np.str_)
    for part in parts[1:]:
        acc = np.strings.add(acc, part)
    return acc


# Classes --------------------------------------------------------------------------------------------------------------
@dataclass(frozen=True, slots=True)
class BasePlotter(ABC):
    r"""Abstract base plotter providing common color palette and layout helpers.

    Attributes:
        PALETTE: Read-only `<U7` hex color array used for cluster and gene styling.
        PALETTE_RGB: Read-only `(26, 3)` `uint8` RGB color lookup table matching `PALETTE`.
    """

    PALETTE: ClassVar[npt.NDArray[np.str_]] = _PALETTE_HEX
    PALETTE_RGB: ClassVar[npt.NDArray[np.uint8]] = _PALETTE_RGB

    @classmethod
    def _get_cluster_color(cls, cluster_id_or_name: int | str | np.integer[Any]) -> str:
        r"""Get a deterministic hex color for a given cluster ID or name.

        Args:
            cluster_id_or_name (int | str | np.integer[Any]): Cluster integer ID or string identifier.

        Returns:
            str: Hexadecimal color string.
        """
        if isinstance(cluster_id_or_name, (int, np.integer)):
            cid = int(cluster_id_or_name)
            if cid < 0:
                return "#D3D3D3"
            idx = cid % len(cls.PALETTE)
        else:
            idx = zlib.crc32(str(cluster_id_or_name).encode("utf-8")) % len(cls.PALETTE)
        return str(cls.PALETTE[idx])

    @classmethod
    def _cluster_colors(cls, keys: Sequence[Any] | npt.NDArray[Any]) -> npt.NDArray[np.str_]:
        r"""Vectorized mapping from cluster IDs or names to `<U7` hex color strings."""
        arr = np.asarray(keys)
        if arr.size == 0:
            return np.empty(0, dtype="<U7")
        if arr.dtype.kind in ("i", "u"):
            return np.where(arr < 0, "#D3D3D3", cls.PALETTE[arr % len(cls.PALETTE)])
        uniq_keys, inv = np.unique(arr, return_inverse=True)
        uniq_colors = np.array(
            [cls._get_cluster_color(k.decode("utf-8") if isinstance(k, bytes) else str(k)) for k in uniq_keys.tolist()],
            dtype="<U7",
        )
        return uniq_colors[inv]

    @classmethod
    def _hex_to_rgb(cls, hex_col: str) -> tuple[int, int, int]:
        r"""Convert a hex color string into an RGB integer tuple.

        Args:
            hex_col (str): Hexadecimal color string (e.g. `'#FF0000'`).

        Returns:
            tuple[int, int, int]: RGB color tuple.
        """
        hex_col = hex_col.lstrip("#")
        if len(hex_col) == 6:
            return (int(hex_col[0:2], 16), int(hex_col[2:4], 16), int(hex_col[4:6], 16))
        return (128, 128, 128)

    @classmethod
    def _apply_standard_layout(
        cls,
        fig: go.Figure,
        title: str | None = None,
        xaxis: dict[str, Any] | None = None,
        yaxis: dict[str, Any] | None = None,
        dark_mode: bool = False,
    ) -> None:
        r"""Apply standard Plotly figure layout updates.

        Args:
            fig (go.Figure): Target Plotly figure.
            title (str | None): Optional figure title.
            xaxis (dict[str, Any] | None): Optional X-axis configuration dictionary.
            yaxis (dict[str, Any] | None): Optional Y-axis configuration dictionary.
            dark_mode (bool): Whether dark mode styling should be applied.
        """
        layout_kwargs: dict[str, Any] = dict(
            template="plotly_dark" if dark_mode else "plotly_white",
            paper_bgcolor="rgba(0,0,0,0)" if dark_mode else "white",
            plot_bgcolor="rgba(0,0,0,0)" if dark_mode else "white",
            hovermode="closest",
        )
        if title is not None:
            layout_kwargs["title"] = title
        if xaxis is not None:
            layout_kwargs["xaxis"] = xaxis
        if yaxis is not None:
            layout_kwargs["yaxis"] = yaxis

        fig.update_layout(**layout_kwargs)


@dataclass(frozen=True, slots=True)
class GeneStyleManager:
    r"""Manages visual attributes (colors, opacities, stroke styles) for gene states.

    Attributes:
        STATE_NAMES (ClassVar[dict[int, str]]): Mapping from GeneState integer value to human-readable string.
    """

    STATE_NAMES: ClassVar[dict[int, str]] = {s.value: s.name for s in GeneState}

    @classmethod
    def get_state_style(cls, state: int | GeneState | str | np.integer[Any], dark_mode: bool = False) -> dict[str, Any]:
        r"""Get Plotly line and opacity style dict for a given gene state.

        Args:
            state (int | GeneState | str | np.integer[Any]): GeneState value, integer, or name.
            dark_mode (bool): Whether dark theme line colors should be used.

        Returns:
            dict[str, Any]: Dictionary containing `'opacity'` (`float`) and `'line'` (`dict`).
        """
        if isinstance(state, GeneState):
            st_val = state.value
        elif isinstance(state, str):
            try:
                st_val = GeneState[state].value
            except KeyError:
                st_val = int(state) if state.isdigit() else 0
        else:
            st_val = int(state)

        line_color = "white" if dark_mode else "black"
        styles = {
            GeneState.NORMAL.value: dict(opacity=1.0, line=dict(width=1, dash="solid", color=line_color)),
            GeneState.NOVEL.value: dict(opacity=0.5, line=dict(width=1, dash="dot", color=line_color)),
            GeneState.PARTIAL.value: dict(opacity=0.7, line=dict(width=1, dash="dash", color="red")),
            GeneState.TRUNCATED.value: dict(opacity=0.7, line=dict(width=1, dash="dash", color="orange")),
        }
        return styles.get(st_val, dict(opacity=1.0, line=dict(width=1, dash="solid", color=line_color)))


@dataclass(frozen=True, slots=True)
class GeneGlyphPlotter:
    r"""Component for generating and rendering gene polygon glyphs and hover markers in Plotly figures."""

    @classmethod
    def _generate_gene_coordinates(
        cls,
        starts: npt.NDArray[Any],
        ends: npt.NDArray[Any],
        strands: npt.NDArray[Any],
        y_positions: npt.NDArray[np.float64],
        head_lens: npt.NDArray[np.float64],
        is_rect: npt.NDArray[np.bool_] | None = None,
    ) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        r"""Generate 2D polygon vertex coordinates for drawing gene glyphs.

        Computes 8-vertex directional arrow polygons (or 5-vertex rectangular boxes if `is_rect` is set)
        for vectorized rendering in Plotly scatter traces.

        Args:
            starts (npt.NDArray[Any]): Gene start coordinates.
            ends (npt.NDArray[Any]): Gene end coordinates.
            strands (npt.NDArray[Any]): Gene strand orientations (+1 for forward, -1 for reverse).
            y_positions (npt.NDArray[np.float64]): Baseline Y-axis positions for genes.
            head_lens (npt.NDArray[np.float64]): Arrowhead lengths.
            is_rect (npt.NDArray[np.bool_] | None): Boolean mask specifying rectangular rendering per gene.

        Returns:
            tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]: X and Y coordinate matrices of shape `(N, 9)`.
        """
        n_genes = len(starts)
        x_coords = np.full((n_genes, 9), np.nan, dtype=np.float64)
        y_coords = np.full((n_genes, 9), np.nan, dtype=np.float64)

        if is_rect is not None and np.any(is_rect):
            s = starts[is_rect]
            e = ends[is_rect]
            x_coords[is_rect, 0] = s
            x_coords[is_rect, 1] = e
            x_coords[is_rect, 2] = e
            x_coords[is_rect, 3] = s
            x_coords[is_rect, 4] = s
            y = y_positions[is_rect]
            y_coords[is_rect, 0] = y - 0.2
            y_coords[is_rect, 1] = y - 0.2
            y_coords[is_rect, 2] = y + 0.2
            y_coords[is_rect, 3] = y + 0.2
            y_coords[is_rect, 4] = y - 0.2

        is_arrow = ~is_rect if is_rect is not None else np.ones(n_genes, dtype=bool)
        is_fwd = is_arrow & (strands >= 0)
        is_rev = is_arrow & (strands < 0)

        if np.any(is_fwd):
            s, e, hl, y = starts[is_fwd], ends[is_fwd], head_lens[is_fwd], y_positions[is_fwd]
            neck = np.maximum(s, e - hl)
            x_coords[is_fwd, 0] = s
            x_coords[is_fwd, 1] = neck
            x_coords[is_fwd, 2] = neck
            x_coords[is_fwd, 3] = e
            x_coords[is_fwd, 4] = neck
            x_coords[is_fwd, 5] = neck
            x_coords[is_fwd, 6] = s
            x_coords[is_fwd, 7] = s

            y_coords[is_fwd, 0] = y - 0.2
            y_coords[is_fwd, 1] = y - 0.2
            y_coords[is_fwd, 2] = y - 0.3
            y_coords[is_fwd, 3] = y
            y_coords[is_fwd, 4] = y + 0.3
            y_coords[is_fwd, 5] = y + 0.2
            y_coords[is_fwd, 6] = y + 0.2
            y_coords[is_fwd, 7] = y - 0.2

        if np.any(is_rev):
            s, e, hl, y = starts[is_rev], ends[is_rev], head_lens[is_rev], y_positions[is_rev]
            neck = np.minimum(e, s + hl)
            x_coords[is_rev, 0] = e
            x_coords[is_rev, 1] = neck
            x_coords[is_rev, 2] = neck
            x_coords[is_rev, 3] = s
            x_coords[is_rev, 4] = neck
            x_coords[is_rev, 5] = neck
            x_coords[is_rev, 6] = e
            x_coords[is_rev, 7] = e

            y_coords[is_rev, 0] = y - 0.2
            y_coords[is_rev, 1] = y - 0.2
            y_coords[is_rev, 2] = y - 0.3
            y_coords[is_rev, 3] = y
            y_coords[is_rev, 4] = y + 0.3
            y_coords[is_rev, 5] = y + 0.2
            y_coords[is_rev, 6] = y + 0.2
            y_coords[is_rev, 7] = y - 0.2

        return x_coords, y_coords

    @classmethod
    def render(
        cls,
        fig: go.Figure,
        starts: npt.NDArray[Any],
        ends: npt.NDArray[Any],
        strands: npt.NDArray[Any],
        y_positions: npt.NDArray[np.float64],
        cluster_keys: Sequence[Any] | npt.NDArray[Any],
        states: npt.NDArray[Any] | None,
        hover_texts: Sequence[str] | npt.NDArray[np.str_],
        legend_names: Sequence[str] | npt.NDArray[np.str_] | None = None,
        dark_mode: bool = False,
        seen_clusters: set[str] | None = None,
        showlegend: bool = True,
    ) -> set[str]:
        r"""Render gene glyph polygons and multi-anchor interior hover markers onto a Plotly figure.

        Args:
            fig (go.Figure): Target Plotly figure.
            starts (npt.NDArray[Any]): Gene start X-coordinates.
            ends (npt.NDArray[Any]): Gene end X-coordinates.
            strands (npt.NDArray[Any]): Gene strands (+1 or -1).
            y_positions (npt.NDArray[np.float64]): Baseline Y-coordinates.
            cluster_keys (Sequence[Any] | npt.NDArray[Any]): Cluster identifiers for color lookup.
            states (npt.NDArray[Any] | None): Array of GeneState values per gene.
            hover_texts (Sequence[str] | npt.NDArray[np.str_]): Formatted hover text strings per gene.
            legend_names (Sequence[str] | npt.NDArray[np.str_] | None): Optional custom legend entry names per gene.
            dark_mode (bool): Whether dark theme styling is enabled.
            seen_clusters (set[str] | None): Set of cluster legend names already rendered.
            showlegend (bool): Whether legend entries should be displayed.

        Returns:
            set[str]: Updated set of cluster legend names.
        """
        n_genes = len(starts)
        if n_genes == 0:
            return seen_clusters or set()

        if seen_clusters is None:
            seen_clusters = set()

        if states is None:
            states = np.zeros(n_genes, dtype=np.int8)

        is_rect = ~((states == GeneState.NORMAL.value) | (states == GeneState.NOVEL.value))
        lengths = ends - starts
        head_lens = np.minimum(lengths * 0.3, 400.0)
        x_coords, y_coords = cls._generate_gene_coordinates(
            starts, ends, strands, y_positions, head_lens, is_rect=is_rect
        )

        ck_arr = np.asarray(cluster_keys)
        hover_colors = BasePlotter._cluster_colors(ck_arr)

        if legend_names is not None:
            leg_arr = np.asarray(legend_names, dtype=np.str_)
        elif ck_arr.dtype.kind in ("i", "u"):
            leg_arr = np.where(ck_arr >= 0, np.strings.add("Cluster ", ck_arr.astype(np.str_)), "Unique")
        elif ck_arr.dtype.kind == "S":
            leg_arr = np.strings.decode(ck_arr, "utf-8")
        else:
            leg_arr = ck_arr.astype(np.str_)

        traces_data: defaultdict[tuple[str, str, int], list[int]] = defaultdict(list)
        for i, (leg_name, col_hex, st_val) in enumerate(zip(leg_arr.tolist(), hover_colors.tolist(), states.tolist())):
            traces_data[(leg_name, col_hex, int(st_val))].append(i)

        for (leg_name, color, st), idxs in traces_data.items():
            idx_arr = np.array(idxs, dtype=np.int32)
            style = GeneStyleManager.get_state_style(st, dark_mode=dark_mode)
            show_leg = showlegend and (leg_name not in seen_clusters)
            seen_clusters.add(leg_name)

            fig.add_trace(
                go.Scatter(
                    x=x_coords[idx_arr].ravel(),
                    y=y_coords[idx_arr].ravel(),
                    mode="lines",
                    fill="toself",
                    fillcolor=color,
                    line=style["line"],
                    opacity=style["opacity"],
                    name=leg_name,
                    legendgroup=leg_name,
                    showlegend=show_leg,
                    hoverinfo="none",
                )
            )

        # Multi-anchor interior hover points spanning each gene body (pure NumPy arrays)
        hx = (starts[:, None] + (ends - starts)[:, None] * _GENE_ANCHOR_FRACS).ravel()
        hy = np.repeat(y_positions, len(_GENE_ANCHOR_FRACS))
        hover_texts_arr = np.asarray(hover_texts, dtype=np.str_)

        fig.add_trace(
            go.Scatter(
                x=hx,
                y=hy,
                mode="markers",
                marker=dict(size=1, color="rgba(0,0,0,0)"),
                text=np.repeat(hover_texts_arr, len(_GENE_ANCHOR_FRACS)).tolist(),
                hoverinfo="text",
                hoverlabel=dict(bgcolor=np.repeat(hover_colors, len(_GENE_ANCHOR_FRACS)).tolist()),
                showlegend=False,
            )
        )

        return seen_clusters


@dataclass(frozen=True, slots=True)
class LocusBackbonePlotter:
    r"""Component for rendering horizontal locus backbone lines in Plotly figures."""

    @classmethod
    def render(
        cls,
        fig: go.Figure,
        x_coords: Sequence[float | None] | npt.NDArray[np.float64],
        y_coords: Sequence[float | None] | npt.NDArray[np.float64],
        line_width: int = 2,
        dark_mode: bool = False,
    ) -> None:
        r"""Render horizontal backbone line segments onto a Plotly figure.

        Args:
            fig (go.Figure): Target Plotly figure.
            x_coords (Sequence[float | None] | npt.NDArray[np.float64]): X coordinates of backbone segments.
            y_coords (Sequence[float | None] | npt.NDArray[np.float64]): Y coordinates of backbone segments.
            line_width (int): Stroke width of the backbone line. Defaults to 2.
            dark_mode (bool): Whether dark mode theme colors should be used. Defaults to False.
        """
        line_color = "white" if dark_mode else "gray"
        fig.add_trace(
            go.Scatter(
                x=x_coords,
                y=y_coords,
                mode="lines",
                line=dict(color=line_color, width=line_width),
                hoverinfo="none",
                showlegend=False,
            )
        )


@dataclass(frozen=True, slots=True)
class SerotypingResultPlotter(BasePlotter):
    r"""Plotter for visualising single-locus serotyping results.

    Generates interactive Plotly diagrams illustrating gene hit locations, locus contig
    backbones, gene state annotations, and detailed hover metadata.
    """

    def __call__(self, result: SerotypingResult, dark_mode: bool = False) -> go.Figure:
        r"""Render an interactive Plotly diagram for a serotyping result.

        Args:
            result (SerotypingResult): The serotyping result to visualize.
            dark_mode (bool): Whether to render using dark theme styling. Defaults to False.

        Returns:
            go.Figure: Interactive Plotly figure displaying locus gene layout and metadata.
        """
        mask = result.gene_hits.is_inside
        genes = result.gene_hits[mask]
        states = result.gene_states[mask]
        identities = result.protein_identities[mask]

        n_genes = len(genes)
        if n_genes == 0:
            return go.Figure()

        arranged_intervals, piece_plot_starts, piece_plot_ends = result.locus_pieces.arrange_intervals(
            genes.t_intervals,
            ctg_indices=genes.t_indices,
        )
        plot_starts = arranged_intervals.starts
        plot_ends = arranged_intervals.ends
        plot_strands = arranged_intervals.strands

        fig = go.Figure()

        n_pieces = len(piece_plot_starts)
        nan_col = np.full(n_pieces, np.nan, dtype=np.float64)
        zero_col = np.zeros(n_pieces, dtype=np.float64)
        piece_x = np.column_stack((piece_plot_starts.astype(np.float64), piece_plot_ends.astype(np.float64), nan_col))
        piece_y = np.column_stack((zero_col, zero_col, nan_col))
        tick_vals = (piece_plot_starts + piece_plot_ends) * 0.5
        tick_text = (
            np.strings.decode(result.locus_seqs.ids[:n_pieces], "utf-8") if n_pieces > 0 else np.empty(0, dtype=np.str_)
        )

        LocusBackbonePlotter.render(fig, piece_x.ravel(), piece_y.ravel(), line_width=4, dark_mode=dark_mode)

        cluster_names = np.strings.decode(genes.cluster_names, "utf-8")
        gene_ids = np.strings.decode(genes.gene_ids, "utf-8")
        product_descs = np.strings.decode(genes.product_descriptions, "utf-8")
        strands_text = np.where(genes.strands > 0, "+", "-")
        state_idx = np.clip(states, 0, len(_STATE_NAMES_ARR) - 1)

        hover_texts = _concat_str_arrays(
            "<b>Gene:</b> ",
            gene_ids,
            "<br><b>Cluster:</b> ",
            cluster_names,
            "<br><b>Location:</b> ",
            genes.t_starts.astype(np.str_),
            "-",
            genes.t_ends.astype(np.str_),
            " (",
            strands_text,
            ")<br><b>Coverage:</b> ",
            np.strings.mod("%.1f", genes.coverages),
            "%<br><b>Identity:</b> ",
            np.strings.mod("%.1f", identities),
            "%<br><b>State:</b> ",
            _STATE_NAMES_ARR[state_idx],
            "<br><b>Product:</b> ",
            product_descs,
        )

        y_positions = np.zeros(n_genes, dtype=np.float64)

        GeneGlyphPlotter.render(
            fig=fig,
            starts=plot_starts,
            ends=plot_ends,
            strands=plot_strands,
            y_positions=y_positions,
            cluster_keys=cluster_names,
            states=states,
            hover_texts=hover_texts,
            legend_names=cluster_names,
            dark_mode=dark_mode,
        )

        self._apply_standard_layout(
            fig=fig,
            title=f"Serotype Result: {result.best_locus_name.decode('utf-8')} ({result.phenotype.decode('utf-8')})",
            xaxis=dict(
                tickmode="array",
                tickvals=tick_vals,
                ticktext=tick_text.tolist(),
                showgrid=False,
                zeroline=False,
            ),
            yaxis=dict(showticklabels=False, showgrid=False, zeroline=False, range=[-1, 1]),
            dark_mode=dark_mode,
        )

        return fig


@dataclass(frozen=True, slots=True)
class LocusComparisonPlotter(BasePlotter):
    r"""Plotter for multi-locus comparative synteny maps.

    Renders stacked multi-locus gene diagrams with homology ribbons connecting homologous
    genes across loci, offset alignments, and interactive hover tooltips.
    """

    @staticmethod
    @njit(cache=True, nogil=True)
    def _connected_components(
        n: int, edges_u: npt.NDArray[np.int32], edges_v: npt.NDArray[np.int32]
    ) -> npt.NDArray[np.int32]:
        r"""Compute connected components of a gene homology graph using disjoint-set union-find.

        Args:
            n (int): Total number of genes (nodes).
            edges_u (npt.NDArray[np.int32]): 1D array of query gene indices (edges source).
            edges_v (npt.NDArray[np.int32]): 1D array of target gene indices (edges target).

        Returns:
            npt.NDArray[np.int32]: Component cluster ID assignment array of shape `(n,)`.
        """
        parent = np.arange(n, dtype=np.int32)

        def find(i: int) -> int:
            root = i
            while root != parent[root]:
                root = parent[root]
            curr = i
            while curr != root:
                nxt = parent[curr]
                parent[curr] = root
                curr = nxt
            return root

        def union(i: int, j: int) -> None:
            root_i = find(i)
            root_j = find(j)
            if root_i != root_j:
                parent[root_i] = root_j

        for i in range(len(edges_u)):
            union(edges_u[i], edges_v[i])

        for i in range(n):
            parent[i] = find(i)

        return parent

    @staticmethod
    def _calculate_alignment_offsets(comparisons: LocusComparisons) -> npt.NDArray[np.int32]:
        r"""Calculate horizontal X-axis offsets to align syntenic gene regions across loci.

        Args:
            comparisons (LocusComparisons): Multi-locus comparison result container.

        Returns:
            npt.NDArray[np.int32]: 1D array of integer X-axis offsets for each locus.
        """
        n_loci = len(comparisons.locus_lengths)
        offsets = np.zeros(n_loci, dtype=np.float64)
        if n_loci <= 1:
            return offsets.astype(np.int32)

        for i in range(1, n_loci):
            mask = (comparisons.edges.query_locus_indices == i - 1) & (comparisons.edges.target_locus_indices == i)
            if not np.any(mask):
                found = False
                for prev_i in range(i - 1, -1, -1):
                    mask = (comparisons.edges.query_locus_indices == prev_i) & (
                        comparisons.edges.target_locus_indices == i
                    )
                    if np.any(mask):
                        found = True
                        break

                if not found:
                    continue

            q_idx = comparisons.edges.global_query_indices[mask]
            t_idx = comparisons.edges.global_target_indices[mask]
            prev_i = comparisons.edges.query_locus_indices[mask][0]

            q_starts = comparisons.gene_intervals.starts[q_idx]
            t_starts = comparisons.gene_intervals.starts[t_idx]
            shifts = (q_starts + offsets[prev_i]) - t_starts
            offsets[i] = np.median(shifts)

        min_coords = []
        for i in range(n_loci):
            l_start = comparisons.locus_offsets[i]
            l_len = comparisons.locus_lengths[i]
            if l_len > 0:
                min_coords.append(np.min(comparisons.gene_intervals.starts[l_start : l_start + l_len]) + offsets[i])

        if min_coords:
            offsets -= np.min(min_coords)

        return offsets.astype(np.int32)

    def __call__(
        self,
        comparisons: LocusComparisons,
        offsets: Sequence[int] | None = None,
        align_loci: bool = True,
        show_all_links: bool = False,
        dark_mode: bool = False,
    ) -> go.Figure:
        r"""Render an interactive Plotly diagram for multi-locus comparative analysis.

        Args:
            comparisons (LocusComparisons): Multi-locus comparison container.
            offsets (Sequence[int] | None): Custom per-locus X-axis offsets. Defaults to None.
            align_loci (bool): Whether to calculate alignment offsets automatically. Defaults to True.
            show_all_links (bool): Whether to draw homology links between all locus pairs
                or adjacent loci only. Defaults to False.
            dark_mode (bool): Whether to render using dark theme styling. Defaults to False.

        Returns:
            go.Figure: Interactive Plotly multi-locus comparison figure.
        """
        n_loci = len(comparisons.locus_lengths)
        if n_loci == 0:
            return go.Figure()

        if offsets is None:
            calculated_offsets = (
                self._calculate_alignment_offsets(comparisons) if align_loci else np.zeros(n_loci, dtype=np.int32)
            )
        else:
            calculated_offsets = np.asarray(offsets, dtype=np.int32)

        total_genes = len(comparisons.gene_intervals)
        if total_genes == 0:
            return go.Figure()

        edges = comparisons.edges

        # 1. Build Graph and cluster (connected components)
        if len(edges) > 0:
            labels = self._connected_components(total_genes, edges.global_query_indices, edges.global_target_indices)
            unique, counts = np.unique(labels, return_counts=True)
            singleton_labels = unique[counts == 1]
            labels[np.isin(labels, singleton_labels)] = -1
        else:
            labels = np.full(total_genes, -1, dtype=np.int32)

        fig = go.Figure()

        # 2. Extract spatial arrays
        global_to_locus = np.repeat(np.arange(n_loci, dtype=np.int32), comparisons.locus_lengths)
        starts = comparisons.gene_intervals.starts + calculated_offsets[global_to_locus]
        ends = comparisons.gene_intervals.ends + calculated_offsets[global_to_locus]
        strands = comparisons.gene_intervals.strands

        y_positions = -np.arange(n_loci, dtype=np.float64) * 2.0
        decoded_locus_names = np.strings.decode(comparisons.locus_names, "utf-8")
        decoded_gene_names = np.strings.decode(comparisons.gene_names, "utf-8")
        decoded_gene_descs = np.strings.decode(comparisons.gene_descriptions, "utf-8")

        # 3. Plot Backbones via vectorized reduceat
        non_empty_loci = np.flatnonzero(comparisons.locus_lengths > 0)
        if len(non_empty_loci) > 0:
            ne_offsets = comparisons.locus_offsets[non_empty_loci]
            min_starts = np.minimum.reduceat(starts, ne_offsets).astype(np.float64)
            max_ends = np.maximum.reduceat(ends, ne_offsets).astype(np.float64)
            ne_y = y_positions[non_empty_loci]
            nan_col = np.full(len(non_empty_loci), np.nan, dtype=np.float64)
            backbone_x = np.column_stack((min_starts, max_ends, nan_col))
            backbone_y = np.column_stack((ne_y, ne_y, nan_col))
            LocusBackbonePlotter.render(fig, backbone_x.ravel(), backbone_y.ravel(), line_width=2, dark_mode=dark_mode)

        # 4. Add Homology Links (Polygons with opacity binning + multi-anchor spine hover)
        if len(edges) > 0:
            link_mask = (
                np.ones(len(edges), dtype=bool)
                if show_all_links
                else (edges.target_locus_indices == edges.query_locus_indices + 1)
            )

            q_idx = edges.global_query_indices[link_mask]
            t_idx = edges.global_target_indices[link_mask]
            pidents = edges.alignments.pidents[link_mask]

            if len(q_idx) > 0:
                min_pid, max_pid = float(np.min(pidents)), float(np.max(pidents))
                if max_pid > min_pid:
                    bins = np.linspace(min_pid, max_pid, 6)
                    binned_idxs = np.digitize(pidents, bins[1:], right=True)
                else:
                    binned_idxs = np.zeros(len(pidents), dtype=np.int32)

                q_starts, q_ends = starts[q_idx], ends[q_idx]
                t_starts, t_ends = starts[t_idx], ends[t_idx]
                q_y = y_positions[global_to_locus[q_idx]] - 0.2
                t_y = y_positions[global_to_locus[t_idx]] + 0.2
                link_labels = labels[q_idx]

                unique_groups: defaultdict[tuple[int, int], list[int]] = defaultdict(list)
                for e, (lbl_val, bin_val) in enumerate(zip(link_labels.tolist(), binned_idxs.tolist())):
                    unique_groups[(int(lbl_val), int(bin_val))].append(e)

                for (cluster_id, bin_idx), e_idxs in unique_groups.items():
                    color = self._get_cluster_color(cluster_id)
                    if cluster_id < 0:
                        r_c, g_c, b_c = (211, 211, 211)
                    else:
                        rgb_row = self.PALETTE_RGB[cluster_id % len(self.PALETTE_RGB)]
                        r_c, g_c, b_c = int(rgb_row[0]), int(rgb_row[1]), int(rgb_row[2])
                    opacity = 0.4 + (bin_idx * 0.15)
                    rgba = f"rgba({r_c}, {g_c}, {b_c}, {opacity:.2f})"

                    e_arr = np.array(e_idxs, dtype=np.int32)
                    n_e = len(e_arr)
                    x_poly = np.full((n_e, 6), np.nan, dtype=np.float64)
                    y_poly = np.full((n_e, 6), np.nan, dtype=np.float64)

                    x_poly[:, 0] = q_starts[e_arr]
                    x_poly[:, 1] = q_ends[e_arr]
                    x_poly[:, 2] = t_ends[e_arr]
                    x_poly[:, 3] = t_starts[e_arr]
                    x_poly[:, 4] = q_starts[e_arr]

                    y_poly[:, 0] = q_y[e_arr]
                    y_poly[:, 1] = q_y[e_arr]
                    y_poly[:, 2] = t_y[e_arr]
                    y_poly[:, 3] = t_y[e_arr]
                    y_poly[:, 4] = q_y[e_arr]

                    name = f"Cluster {cluster_id}" if cluster_id >= 0 else "Unique"

                    fig.add_trace(
                        go.Scatter(
                            x=x_poly.ravel(),
                            y=y_poly.ravel(),
                            mode="lines",
                            fill="toself",
                            fillcolor=rgba,
                            line=dict(color="rgba(0,0,0,0)", width=0),
                            showlegend=False,
                            legendgroup=name,
                            hoverinfo="none",
                        )
                    )

                    q_sub = q_idx[e_arr]
                    t_sub = t_idx[e_arr]
                    q_mid = (q_starts[e_arr] + q_ends[e_arr]) * 0.5
                    t_mid = (t_starts[e_arr] + t_ends[e_arr]) * 0.5
                    lx = (q_mid[:, None] + (t_mid - q_mid)[:, None] * _RIBBON_SPINE_FRACS).ravel()
                    ly = (q_y[e_arr, None] + (t_y[e_arr] - q_y[e_arr])[:, None] * _RIBBON_SPINE_FRACS).ravel()

                    link_texts = _concat_str_arrays(
                        "<b>Query:</b> ",
                        decoded_locus_names[global_to_locus[q_sub]],
                        " (",
                        starts[q_sub].astype(np.str_),
                        "-",
                        ends[q_sub].astype(np.str_),
                        ")<br><b>Target:</b> ",
                        decoded_locus_names[global_to_locus[t_sub]],
                        " (",
                        starts[t_sub].astype(np.str_),
                        "-",
                        ends[t_sub].astype(np.str_),
                        ")<br><b>Identity:</b> ",
                        np.strings.mod("%.1f", pidents[e_arr]),
                        "%",
                    )

                    fig.add_trace(
                        go.Scatter(
                            x=lx,
                            y=ly,
                            mode="markers",
                            marker=dict(size=1, color="rgba(0,0,0,0)"),
                            text=np.repeat(link_texts, len(_RIBBON_SPINE_FRACS)).tolist(),
                            hoverinfo="text",
                            hoverlabel=dict(bgcolor=color),
                            legendgroup=name,
                            showlegend=False,
                        )
                    )

        # 5. Render Vectorised Gene Arrows & Hover Tooltips via GeneGlyphPlotter
        base_y = y_positions[global_to_locus]
        states_arr = (
            comparisons.gene_states if comparisons.gene_states is not None else np.zeros(total_genes, dtype=np.int8)
        )
        state_idx = np.clip(states_arr, 0, len(_STATE_NAMES_ARR) - 1)
        cluster_str = np.where(labels >= 0, labels.astype(np.str_), "Unique")

        cluster_hover_texts = _concat_str_arrays(
            "<b>Locus:</b> ",
            decoded_locus_names[global_to_locus],
            "<br><b>Gene:</b> ",
            decoded_gene_names,
            "<br><b>Product:</b> ",
            decoded_gene_descs,
            "<br><b>Coordinates:</b> ",
            starts.astype(np.str_),
            "-",
            ends.astype(np.str_),
            "<br><b>State:</b> ",
            _STATE_NAMES_ARR[state_idx],
            "<br><b>Cluster:</b> ",
            cluster_str,
        )

        GeneGlyphPlotter.render(
            fig=fig,
            starts=starts,
            ends=ends,
            strands=strands,
            y_positions=base_y,
            cluster_keys=labels,
            states=states_arr,
            hover_texts=cluster_hover_texts,
            dark_mode=dark_mode,
        )

        self._apply_standard_layout(
            fig=fig,
            yaxis=dict(
                tickmode="array",
                tickvals=y_positions,
                ticktext=decoded_locus_names.tolist(),
                showgrid=False,
                zeroline=False,
            ),
            xaxis=dict(showgrid=False, zeroline=False),
            dark_mode=dark_mode,
        )

        return fig
