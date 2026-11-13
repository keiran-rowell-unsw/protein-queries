"""At-a-glance residue position map: the report's centrepiece.

A single 1-based axis carrying one track per annotation class, so locations read as
*where* rather than as a list of rows. This module draws and annotates only; it computes
no property and asserts no fact. Every coordinate it plots is passed in by the caller
from either a fetched UniProt feature (``curated``) or a pattern match on the analysed
sequence (``motif``).

Provenance is encoded in geometry, not just colour, so the distinction survives greyscale
printing and colour-vision deficiency: **filled markers are annotated in the retrieved
entry**, **hollow markers are motif predictions with no annotation**. The legend states it
in words as well, and predicted O-linked sites are never drawn because the sequon scan
does not attempt them.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")  # headless node: no display, write files only
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import blended_transform_factory

# Track order is the priority a designer reads in: glycosylation first, then other PTMs,
# then the features that bound a construct.
TRACK_ORDER: tuple[str, ...] = (
    "Glycosylation (annotated)",
    "N-glycan sequon (predicted)",
    "Other PTM",
    "Disulfide bond",
    "Active / binding site",
    "Transmembrane / topology",
    "Domain",
    "Deamidation risk",
    "Variants",
)

TRACK_COLORS: dict[str, str] = {
    "Glycosylation (annotated)": "#0e7490",
    "N-glycan sequon (predicted)": "#0e7490",
    "Other PTM": "#7c3aed",
    "Disulfide bond": "#b45309",
    "Active / binding site": "#dc2626",
    "Transmembrane / topology": "#2563eb",
    "Domain": "#475569",
    "Deamidation risk": "#ca8a04",
    "Variants": "#16a34a",
}

SPAN_TRACKS = {"Transmembrane / topology", "Domain", "Variants"}
MAX_LABELLED_POSITIONS = 24
MAX_RENDERED_PER_TRACK = 400
# Smallest on-image thickness a span band may take, in points. Bands used to be a fixed
# 0.4 data units tall, which pinned their pixel height to the track count; the floor
# below keeps a band legible whatever the axes is squeezed to.
MIN_BAND_PT = 11.5
# Radius of the circle markers, in points; half of it becomes the axis-edge pad so a
# marker at position 1 or at position `length` is not sliced in half by the spine.
MARKER_SIZE_PT = 7.5

__all__ = [
    "MAX_LABELLED_POSITIONS",
    "MAX_RENDERED_PER_TRACK",
    "SPAN_TRACKS",
    "TRACK_COLORS",
    "TRACK_ORDER",
    "build_tracks",
    "plot_position_map",
]


def _positions(features: Sequence[dict[str, Any]], types: set[str]) -> list[tuple[int, int, str]]:
    """Normalise fetched/derived features to (start, end, detail) tuples."""
    out: list[tuple[int, int, str]] = []
    for feature in features:
        if feature.get("type") not in types:
            continue
        start, end = feature.get("start"), feature.get("end")
        if not isinstance(start, int):
            continue
        stop = end if isinstance(end, int) else start
        detail = str(feature.get("description") or feature.get("type") or "")
        out.append((start, max(start, stop), detail))
    return out


def build_tracks(
    *,
    uniprot_features: Sequence[dict[str, Any]] | None,
    sequons: Sequence[dict[str, Any]] | None,
    deamidation: Sequence[dict[str, Any]] | None,
) -> dict[str, list[tuple[int, int, str]]]:
    """Group the caller's evidence into plottable tracks, keeping provenance separate.

    ``uniprot_features`` must come from a UniProt response in this run. Predicted entries
    are only ever drawn on their own tracks, never merged onto an annotated one.
    """
    features = list(uniprot_features or [])
    annotated_glycan = {
        site["position"] for site in (sequons or []) if site.get("annotation_state") == "confirmed"
    }
    tracks: dict[str, list[tuple[int, int, str]]] = {name: [] for name in TRACK_ORDER}

    for start, end, detail in _positions(features, {"Glycosylation"}):
        tracks["Glycosylation (annotated)"].append((start, end, detail))

    for site in sequons or []:
        position = site.get("position")
        if not isinstance(position, int):
            continue
        # A confirmed sequon is already drawn as an annotated site; plotting it twice would
        # read as two independent pieces of evidence, so predicted tracks stay predicted-only.
        if position in annotated_glycan or site.get("annotation_state") != "predicted_only":
            continue
        tracks["N-glycan sequon (predicted)"].append(
            (position, position, f"{site.get('sequon', '')} sequon; occupancy not annotated")
        )

    tracks["Other PTM"] = _positions(
        features,
        {"Modified residue", "Lipidation", "Cross-link", "Non-standard residue"},
    )
    tracks["Disulfide bond"] = _positions(features, {"Disulfide bond"})
    tracks["Active / binding site"] = _positions(
        features,
        {
            "Active site",
            "Binding site",
            "Site",
            "Metal binding",
            "Calcium binding",
            "Nucleotide binding",
            "DNA binding",
        },
    )
    tracks["Transmembrane / topology"] = _positions(
        features,
        {"Transmembrane", "Intramembrane", "Topological domain", "Signal", "Transit peptide"},
    )
    tracks["Domain"] = _positions(
        features, {"Domain", "Repeat", "Zinc finger", "Coiled coil", "Region", "Motif"}
    )
    tracks["Deamidation risk"] = [
        (item["position"], item["position"], str(item.get("sequon", "")))
        for item in (deamidation or [])
        if isinstance(item.get("position"), int)
    ]
    tracks["Variants"] = _positions(
        features,
        {"Natural variant", "Mutagenesis", "Sequence conflict"},
    )
    return {name: items[:MAX_RENDERED_PER_TRACK] for name, items in tracks.items()}


def plot_position_map(
    length: int,
    tracks: dict[str, list[tuple[int, int, str]]],
    *,
    label: str = "sequence",
    out_path: str | Path,
    dpi: int = 150,
) -> dict[str, Any]:
    """Render the position map; returns what was drawn plus its provenance caveats."""
    if length < 1:
        return {"status": "skipped", "reason": "No residues to plot."}
    active = [name for name in TRACK_ORDER if tracks.get(name)]
    if not active:
        return {
            "status": "empty",
            "reason": (
                "No annotated features and no predicted sequons were available for this "
                "sequence; the map is intentionally blank rather than assumed."
            ),
        }

    height = max(2.6, 0.52 * len(active) + 1.5)
    fig, ax = plt.subplots(figsize=(9.6, height))
    y0, y1 = 0.2, len(active) + 0.8
    y_span = y1 - y0
    # Span bands are drawn with x in data units but y in AXES FRACTION, so their on-image
    # thickness can be floored in pixels after the layout is known instead of being pinned
    # to 0.4 data units (which went thin as the track count grew).
    band_transform = blended_transform_factory(ax.transData, ax.transAxes)
    label_transform = blended_transform_factory(ax.transAxes, ax.transData)
    band_rects: list[Rectangle] = []
    for row, name in enumerate(active):
        y = len(active) - row
        y_frac = (y - y0) / y_span
        color = TRACK_COLORS.get(name, "#334155")
        predicted = "predicted" in name
        for start, end, _detail in tracks[name]:
            if name == "Disulfide bond":
                # UniProt encodes a disulfide as the two bonded cysteines in start/end,
                # NOT as a covered range. Drawing that as a bar would imply a domain
                # spanning e.g. 149 residues, which is the wrong claim entirely.
                for position in {start, end}:
                    ax.plot(
                        [position],
                        [y],
                        marker="|",
                        markersize=13,
                        color=color,
                        markeredgewidth=2.2,
                        linestyle="none",
                        zorder=3,
                    )
                if start != end:
                    ax.plot(
                        [start, end],
                        [y, y],
                        color=color,
                        lw=0.7,
                        alpha=0.45,
                        linestyle=":",
                        zorder=1,
                    )
                continue
            if start == end or name in {"Deamidation risk", "N-glycan sequon (predicted)"}:
                ax.plot(
                    [start],
                    [y],
                    marker="o",
                    markersize=7.5,
                    markerfacecolor="white" if predicted else color,
                    markeredgecolor=color,
                    markeredgewidth=1.6,
                    linestyle="none",
                    zorder=3,
                )
            elif end - start < 4:
                # A 1-3 residue feature is a marker, not a band: at 1/770 of the axis a
                # rectangle is an invisible hairline that reads as "nothing annotated".
                for position in {start, end}:
                    ax.plot(
                        [position],
                        [y],
                        marker="o",
                        markersize=7.5,
                        markerfacecolor="white" if predicted else color,
                        markeredgecolor=color,
                        markeredgewidth=1.6,
                        linestyle="none",
                        zorder=3,
                    )
            else:
                band_frac = 0.4 / y_span  # provisional; re-floored in px after layout
                rect = Rectangle(
                    (start, y_frac - band_frac / 2),
                    max(1, end - start),
                    band_frac,
                    transform=band_transform,
                    facecolor=color,
                    edgecolor=color,
                    alpha=0.35,
                    zorder=2,
                )
                ax.add_patch(rect)
                band_rects.append(rect)
        ax.text(
            -0.012,
            y,
            name,
            ha="right",
            va="center",
            fontsize=7.8,
            color="#1f2937",
            clip_on=False,
            transform=label_transform,
        )

    ax.axhline(0.45, color="#94a3b8", lw=0.8, zorder=1)
    # Residue-centred bounds: residue N is AT x=N, so half a residue of margin exists at
    # each end instead of the old 0..length bounds that put the position-`length` marker
    # exactly on the spine and sliced it in half. An extra half-marker pad (added below,
    # once the axes box is known in pixels) keeps even the position-1 marker whole.
    ax.set_xlim(0.5, length + 0.5)
    ax.set_ylim(y0, y1)
    ax.set_yticks([])
    ax.set_xlabel("residue position", fontsize=9)
    ax.tick_params(labelsize=8)
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)
    ax.set_title(
        f"{label} — feature positions ({length} residues)",
        fontsize=10.5,
        loc="left",
        pad=10,
    )

    fig.tight_layout()
    # Ask Agg for the renderer explicitly rather than trusting fig.canvas to have been
    # promoted to FigureCanvasAgg by the preceding draw calls; a bare FigureCanvasBase has
    # no get_renderer and would raise on any path that reaches here without one.
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    renderer = FigureCanvasAgg(fig).get_renderer()
    axes_bb = ax.get_window_extent(renderer)
    dpi = fig.dpi

    # Half-marker pad beyond the residue-centred bounds, so a marker at position 1 or at
    # position `length` is not clipped by the spine even when one residue is well under
    # one pixel wide (long sequences). Position N stays exactly above the N tick.
    pad_px = MARKER_SIZE_PT * dpi / 144.0 + 1.0
    pad_data = pad_px / axes_bb.width * length
    ax.set_xlim(0.5 - pad_data, length + 0.5 + pad_data)
    locator = MaxNLocator(integer=True)
    ax.set_xticks(
        [
            tick
            for tick in locator.tick_values(0.5 - pad_data, length + 0.5 + pad_data)
            if 1 <= tick <= length and float(tick).is_integer()
        ]
    )

    # Floor the span-band thickness in physical pixels: whatever the track count (and
    # hence the figure height), a band never renders thinner than MIN_BAND_PT, while
    # never growing past 0.6 of a row so neighbouring bands cannot touch.
    min_band_frac = (MIN_BAND_PT * dpi / 72.0) / axes_bb.height
    band_frac = min(0.6 / y_span, max(0.4 / y_span, min_band_frac))
    for rect in band_rects:
        centre = rect.get_y() + rect.get_height() / 2
        rect.set_height(band_frac)
        rect.set_y(centre - band_frac / 2)

    handles = [
        Line2D(
            [],
            [],
            marker="o",
            linestyle="none",
            markersize=7.5,
            markerfacecolor="#0e7490",
            markeredgecolor="#0e7490",
            label="annotated in the retrieved UniProt entry",
        ),
        Line2D(
            [],
            [],
            marker="o",
            linestyle="none",
            markersize=7.5,
            markerfacecolor="white",
            markeredgecolor="#0e7490",
            label="motif prediction — occupancy not established",
        ),
        Rectangle(
            (0, 0),
            1,
            1,
            facecolor="#475569",
            edgecolor="#475569",
            alpha=0.35,
            label="span (domain / topological region)",
        ),
        Line2D(
            [],
            [],
            marker="|",
            linestyle="none",
            markersize=11,
            color="#b45309",
            markeredgewidth=2.2,
            label="disulfide: paired tick marks join two bonded cysteines",
        ),
    ]
    # Anchor the legend below the x-axis label: measure the label's rendered extent and
    # park the legend's top edge a few pixels under it. A fixed sub-axes offset collided
    # with a free-text footnote once already, so the offset is derived from the measured
    # label box instead of guessed. The filled/hollow distinction is carried by the legend
    # entries themselves; the caveat lives in the returned payload and the page.
    xlabel_bb = ax.xaxis.label.get_window_extent(renderer)
    if xlabel_bb.height > 0:
        anchor_y = -(axes_bb.y0 - xlabel_bb.y0 + 4.0) / axes_bb.height
    else:
        anchor_y = -0.16 / max(1, height / 3)
    ax.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(0.0, anchor_y),
        fontsize=7.5,
        frameon=False,
        ncol=2,
        columnspacing=1.4,
        handletextpad=0.5,
    )

    destination = Path(out_path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(destination, dpi=dpi, bbox_inches="tight")
    plt.close(fig)

    counts = {name: len(tracks[name]) for name in active}
    return {
        "status": "rendered",
        "image": destination.name,
        "length_residues": length,
        "tracks": counts,
        "labelled_positions": {
            name: sorted({start for start, _end, _ in tracks[name]})[:MAX_LABELLED_POSITIONS]
            for name in active
        },
        "provenance": {
            "annotated_tracks": "UniProt feature list retrieved in this run",
            "predicted_tracks": "sequon/deamidation pattern match on the analysed sequence",
        },
        "caveats": [
            "hollow markers are sequence-pattern predictions and do not establish that any "
            "modification occurs",
            "positions refer to the analysed sequence, which may be an isoform or construct "
            "rather than the canonical entry",
            "absence of a marker is not evidence that a modification is absent",
        ],
    }
