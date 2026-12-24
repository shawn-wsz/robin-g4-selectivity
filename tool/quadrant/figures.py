"""The two renderings the tool draws for one compound.

`planarity_figure` is plan v7 T2's planarity rendering: the compound's own conformer projected
face-on and edge-on against its plane of best fit, every atom coloured by its signed distance
from that plane, with the molecule's `pbf` value marked on the model's planarity curve against
the 0.758 Å crossing. It is exact rather than attributed — the plane drawn is the plane whose
mean absolute atom distance *is* the `pbf` term the model reads, checked against RDKit's own
`CalcPBF` to six decimal places in `tests/test_planarity_plane.py`.

`explanation_figure` is T3: the three or four terms that moved this compound's score most, each
as its own curve with the compound's position on it.

Matplotlib only, styled here rather than through any house package, so the figures look the same
on a laptop as in the repository. Two presets: `screen` for the interface, `poster` for print.
"""
from __future__ import annotations

import io
import math

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

from . import glossary  # noqa: E402
from .branding import NAME  # noqa: E402
from .model import PBF_CROSSING_A  # noqa: E402

#: the fixed colour scale for atom distance, so two compounds are comparable side by side
DIST_LIMIT_A = 2.0
UP = "#B2182B"      # above the plane
DOWN = "#2166AC"    # below the plane
INK = "#1A1A1A"
META = "#6B6B6B"
BOND = "#9E9E9E"
FOCAL = "#B2182B"
POS = "#B2182B"     # pushes the score up
NEG = "#2166AC"     # pushes the score down

PRESETS = {
    # name: (base, annotation, tick) font sizes, line width, marker size
    "screen": ((11, 10, 9), 1.1, 7.0),
    "poster": ((32, 28, 24), 2.4, 16.0),
}


def _wrap(text: str, width: int) -> str:
    import textwrap
    return "\n".join(textwrap.wrap(text, width)[:2])


def style(preset: str = "screen") -> tuple[tuple[int, int, int], float, float]:
    sizes, lw, ms = PRESETS[preset]
    base, annot, tick = sizes
    plt.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 200, "savefig.bbox": "tight",
        "font.size": base, "axes.titlesize": base, "axes.labelsize": base,
        "legend.fontsize": annot, "xtick.labelsize": tick, "ytick.labelsize": tick,
        "axes.titlelocation": "left", "axes.titleweight": "regular",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": INK, "ytick.color": INK,
        "xtick.direction": "out", "ytick.direction": "out",
        "axes.linewidth": 0.8 if preset == "screen" else 1.6,
        "lines.linewidth": lw, "legend.frameon": False,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    return sizes, lw, ms


def _panel_letter(ax, letter: str, size: int, dx: float | None = None,
                  dy: float | None = None) -> None:
    """Rule 5.7 — bold, outside the axes' top-left, clear of the y-label and a wrapped title."""
    if dx is None:
        dx = -0.22 if ax.get_ylabel() else -0.08
    if dy is None:
        lines = ax.get_title().count("\n") + 1
        dy = 1.03 + 0.085 * (lines - 1)
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=size + 1,
            fontweight="bold", va="bottom", ha="left", color=INK)


_CORNERS = {
    "upper left": (0.03, 0.97, "left", "top"),
    "upper right": (0.97, 0.97, "right", "top"),
    "lower left": (0.03, 0.03, "left", "bottom"),
    "lower right": (0.97, 0.03, "right", "bottom"),
}


def _free_corner(ax, cx, cy, marker_xy, box=0.42, avoid=()):
    """The corner of `ax` with the least drawn in it, so a note never lands on the data.

    Rule 2.7 — no line runs through text — has to hold for an arbitrary compound, and which
    corner is empty depends on the compound, so it is chosen here rather than fixed.
    """
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    fx = (np.asarray(cx) - x0) / (x1 - x0)
    fy = (np.asarray(cy) - y0) / (y1 - y0)
    mfx = (marker_xy[0] - x0) / (x1 - x0)
    mfy = (marker_xy[1] - y0) / (y1 - y0)
    zero_f = (0.0 - y0) / (y1 - y0)          # the horizontal reference line
    best, best_cost = "upper right", None
    for name, (ax_f, ay_f, ha, va) in _CORNERS.items():
        lo_x, hi_x = (0.0, box) if "left" in name else (1.0 - box, 1.0)
        lo_y, hi_y = (0.0, box) if "lower" in name else (1.0 - box, 1.0)
        inside = ((fx >= lo_x) & (fx <= hi_x) & (fy >= lo_y) & (fy <= hi_y)).sum()
        cost = float(inside) / max(len(fx), 1)
        if lo_y <= zero_f <= hi_y:
            cost += 0.60
        if lo_x <= mfx <= hi_x and lo_y <= mfy <= hi_y:
            cost += 0.45
        for ax0, ay0, ax1, ay1 in avoid:
            if lo_x < ax1 and hi_x > ax0 and lo_y < ay1 and hi_y > ay0:
                cost += 0.80
        # prefer a corner on the far side of the marker, so the leader is visible
        cost -= 0.08 * abs(ax_f - mfx)
        if best_cost is None or cost < best_cost:
            best, best_cost = name, cost
    return _CORNERS[best]


# ---------------------------------------------------------------------------- geometry
def plane_of_best_fit(mol_with_hs):
    """Centroid, unit normal and the two in-plane axes of the conformer's best-fit plane.

    Every atom including hydrogens enters the fit, which is the convention RDKit's `CalcPBF`
    uses; `tests/test_planarity_plane.py` holds this against `CalcPBF` itself.
    """
    pos = mol_with_hs.GetConformer().GetPositions()
    centroid = pos.mean(axis=0)
    centred = pos - centroid
    _, _, vt = np.linalg.svd(centred, full_matrices=False)
    normal = vt[-1]
    in_plane = vt[0], vt[1]
    distance = centred @ normal
    return centroid, normal, in_plane, distance


def _bonds(mol_with_hs):
    return [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol_with_hs.GetBonds()]


def _atom_sizes(mol_with_hs, ms: float):
    out = []
    for a in mol_with_hs.GetAtoms():
        out.append(ms ** 2 * (0.28 if a.GetAtomicNum() == 1 else 1.0))
    return np.array(out)


# ---------------------------------------------------------------------------- figure 1
def planarity_figure(score, mol_with_hs, model, preset: str = "screen", path=None):
    """The planarity rendering. Returns the figure, and writes `path` when given."""
    (base, annot, tick), lw, ms = style(preset)
    pos = mol_with_hs.GetConformer().GetPositions()
    centroid, normal, (u, v), dist = plane_of_best_fit(mol_with_hs)
    centred = pos - centroid
    a, b = centred @ u, centred @ v
    pbf = float(score.terms["pbf"])
    curve = model.curve_of("pbf")
    contribution = curve.contribution(pbf)
    heavy = np.array([at.GetAtomicNum() > 1 for at in mol_with_hs.GetAtoms()])
    sizes = _atom_sizes(mol_with_hs, ms)
    bonds = _bonds(mol_with_hs)

    width = 7.2 if preset == "screen" else 16.0
    x_span = float(max(a.max() - a.min(), 4.0)) * 1.12
    y_span = 2 * max(1.2, float(np.abs(dist).max()) * 1.15)
    strip = float(np.clip(y_span / x_span, 0.16, 0.55))
    fig = plt.figure(figsize=(width, width * (0.47 + strip * 0.52)), layout="constrained")
    gs = fig.add_gridspec(2, 2, width_ratios=(1.0, 1.25), height_ratios=(1.0, strip * 1.9))
    ax_face = fig.add_subplot(gs[0, 0])
    ax_curve = fig.add_subplot(gs[0, 1])
    ax_edge = fig.add_subplot(gs[1, :])

    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "plane", [DOWN, "#F7F7F7", UP])
    norm = matplotlib.colors.Normalize(-DIST_LIMIT_A, DIST_LIMIT_A)

    # --- (a) face on ------------------------------------------------------------------
    for i, j in bonds:
        ax_face.plot([a[i], a[j]], [b[i], b[j]], color=BOND, lw=lw * 0.9, zorder=1)
    ax_face.scatter(a, b, c=dist, cmap=cmap, norm=norm, s=sizes, zorder=2,
                    edgecolors=INK, linewidths=0.4 if preset == "screen" else 0.9)
    ax_face.set_aspect("equal", adjustable="datalim")
    ax_face.set_xlabel("in-plane axis 1 (Å)")
    ax_face.set_ylabel("in-plane axis 2 (Å)")
    ax_face.set_title("Face on", fontsize=base)
    ax_face.margins(0.08)
    _panel_letter(ax_face, "a", base)

    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax_face,
                      fraction=0.05, pad=0.03, extend="both",
                      ticks=[-DIST_LIMIT_A, 0, DIST_LIMIT_A])
    cb.set_label("distance from the plane (Å)", fontsize=annot)
    cb.ax.tick_params(labelsize=tick)

    # --- (b) the planarity curve ------------------------------------------------------
    cx, cy = curve.as_steps()
    ax_curve.axhline(0.0, color=META, lw=0.7, zorder=1)
    ax_curve.step(cx, cy, where="post", color=INK, lw=lw * 1.3, zorder=3)
    ax_curve.axvline(PBF_CROSSING_A, color=META, lw=0.9, ls=(0, (4, 3)), zorder=2)
    inside = cx[0] <= pbf <= cx[-1]
    mx = float(np.clip(pbf, cx[0], cx[-1]))
    ax_curve.scatter([mx], [contribution], s=ms ** 2 * 1.5, color=FOCAL, zorder=5,
                     edgecolors="white", linewidths=1.0)
    ax_curve.margins(x=0.04, y=0.20)
    ax_curve.annotate(f"stops paying\nat {PBF_CROSSING_A} Å",
                      xy=(PBF_CROSSING_A, ax_curve.get_ylim()[1]), xytext=(4, -2),
                      textcoords="offset points", color=META, fontsize=annot,
                      va="top", ha="left")
    note = f"this compound\n{pbf:.3f} Å, {contribution:+.3f}"
    if not inside:
        note += "\nbeyond the fitted range"
    x0c, x1c = ax_curve.get_xlim()
    cross_f = (PBF_CROSSING_A - x0c) / (x1c - x0c)
    cxp, cyp, cha, cva = _free_corner(
        ax_curve, cx, cy, (mx, contribution),
        avoid=[(cross_f - 0.04, 0.74, cross_f + 0.42, 1.0)])
    ax_curve.annotate(note, xy=(mx, contribution), xytext=(cxp, cyp),
                      textcoords="axes fraction", color=FOCAL, fontsize=annot,
                      ha=cha, va=cva,
                      arrowprops=dict(arrowstyle="-", color=FOCAL, lw=0.8,
                                      shrinkA=2, shrinkB=4))
    ax_curve.set_xlabel("flatness: mean atom distance from the plane (Å)")
    ax_curve.set_ylabel("contribution to the score")
    ax_curve.set_title("Flatter scores higher, to a point", fontsize=base)
    _panel_letter(ax_curve, "b", base)

    # --- (c) edge on ------------------------------------------------------------------
    ax_edge.axhspan(-pbf, pbf, color="#EDEDED", zorder=0)
    ax_edge.axhline(0.0, color=INK, lw=0.9, zorder=1)
    for i, j in bonds:
        ax_edge.plot([a[i], a[j]], [dist[i], dist[j]], color=BOND, lw=lw * 0.9, zorder=2)
    ax_edge.scatter(a, dist, c=dist, cmap=cmap, norm=norm, s=sizes, zorder=3,
                    edgecolors=INK, linewidths=0.4 if preset == "screen" else 0.9)
    ax_edge.set_xlim(a.min() - 0.06 * x_span, a.max() + 0.06 * x_span)
    ax_edge.set_ylim(-y_span / 2, y_span / 2)
    ax_edge.set_aspect("equal", adjustable="box")
    ax_edge.set_xlabel("in-plane axis 1 (Å)")
    ax_edge.set_ylabel("distance (Å)")
    ax_edge.set_title(
        f"Edge on, to scale: the band is the {pbf:.3f} Å average", fontsize=base)
    _panel_letter(ax_edge, "c", base, dx=-0.055)

    n_heavy = int(heavy.sum())
    fig.suptitle(
        f"{NAME}: flatness of this compound, and what the model does with it\n"
        f"{n_heavy} heavy atoms and {len(heavy) - n_heavy} hydrogens; "
        f"all of them enter the plane fit, as RDKit's PBF does",
        fontsize=base, ha="left", x=0.0)
    if path:
        fig.savefig(path)
    return fig


# ---------------------------------------------------------------------------- figure 2
def explanation_figure(score, model, n_terms: int = 4, preset: str = "screen", path=None):
    """T3: the terms that drove this compound's score, each with its own curve."""
    (base, annot, tick), lw, ms = style(preset)
    top = score.top(n_terms)
    ncol = 2 if n_terms > 2 else n_terms
    nrow = int(math.ceil(len(top) / ncol))
    width = 7.2 if preset == "screen" else 16.0
    fig, axes = plt.subplots(nrow, ncol, figsize=(width, width * 0.36 * nrow),
                             layout="constrained", squeeze=False)
    flat = [ax for row in axes for ax in row]
    for ax in flat[len(top):]:
        ax.set_visible(False)

    for k, (ax, c) in enumerate(zip(flat, top)):
        curve = c.curve
        cx, cy = curve.as_steps()
        colour = POS if c.contribution > 0 else NEG
        ax.axhline(0.0, color=META, lw=0.7, zorder=1)
        ax.step(cx, cy, where="post", color=INK, lw=lw * 1.2, zorder=2)
        mx = float(np.clip(c.value, cx[0], cx[-1]))
        ax.scatter([mx], [c.contribution], s=ms ** 2 * 1.5, color=colour, zorder=4,
                   edgecolors="white", linewidths=1.0)
        ax.margins(x=0.05, y=0.22)
        beyond = "" if cx[0] <= c.value <= cx[-1] else "\nbeyond the fitted range"
        nx, ny, nha, nva = _free_corner(ax, cx, cy, (mx, c.contribution))
        ax.annotate(f"this compound\n{c.value:.3g}{beyond}",
                    xy=(mx, c.contribution), xytext=(nx, ny), textcoords="axes fraction",
                    color=colour, fontsize=annot, ha=nha, va=nva,
                    arrowprops=dict(arrowstyle="-", color=colour, lw=0.8,
                                    shrinkA=2, shrinkB=4))
        ax.set_xlabel(glossary.label(c.term))
        name = glossary.short(c.term)
        ax.set_title(_wrap(f"{name[:1].upper()}{name[1:]}: {c.contribution:+.3f}", 38),
                     fontsize=base)
        _panel_letter(ax, "abcdefgh"[k], base)

    fig.supylabel("contribution to the score", fontsize=base)
    shown = sum(c.contribution for c in top)
    pct = (f"top {100 - score.percentile:.1f}% of the ROBIN library"
           if score.percentile is not None else "percentile unavailable")
    fig.legend(handles=[Line2D([], [], color=POS, marker="o", ls="none", label="pushes the score up"),
                        Line2D([], [], color=NEG, marker="o", ls="none", label="pushes it down")],
               loc="outside lower center", ncols=2, fontsize=annot)
    fig.suptitle(
        f"{NAME}: the {len(top)} terms that moved this compound most, "
        f"of {len(score.contributions)}\n"
        f"they sum to {shown:+.3f}; every term together gives {score.logit_offset:+.3f}, {pct}",
        fontsize=base, ha="left", x=0.0)
    if path:
        fig.savefig(path)
    return fig


def to_png_bytes(fig) -> bytes:
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return buf.getvalue()
