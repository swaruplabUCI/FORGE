"""FORGE house plotting style: print-size panels, one type scale, editable vector text.

Matplotlib-only (works on 3.6.3 in scenicplus.sif, 3.8.4 in snapatac_extended.sif, 3.10.8 in
scgpu_extended.sif), so no container needs a new package. Import it from any bin/ script
(``import forge_plot_style as fps``) or from manuscript_figures/ (which puts bin/ on sys.path).

The rcParams values and setup_ax() logic are adapted from cnsplots 0.8.0
(https://github.com/faridrashidi/cnsplots), _setup.py: setup_matplotlib/config and setup_ax.
  Copyright (c) 2023-2026, Farid Rashidi. BSD 3-Clause License:
  Redistribution and use in source and binary forms, with or without modification, are
  permitted provided that the following conditions are met: (1) Redistributions of source
  code must retain the above copyright notice, this list of conditions and the following
  disclaimer. (2) Redistributions in binary form must reproduce the above copyright notice,
  this list of conditions and the following disclaimer in the documentation and/or other
  materials provided with the distribution. (3) Neither the name of the copyright holder nor
  the names of its contributors may be used to endorse or promote products derived from
  this software without specific prior written permission. THIS SOFTWARE IS PROVIDED BY THE
  COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES ... ARE
  DISCLAIMED. (Full text: https://github.com/faridrashidi/cnsplots/blob/main/LICENSE.md)
Changes vs cnsplots: FORGE type scale (7/6/5 pt instead of 8/7/7), no palette registration,
no PyComplexHeatmap, plus mm-sized figures and a colourbar helper.

Usage
-----
    import forge_plot_style as fps
    fps.apply()                                  # once, before drawing
    fig, ax = fps.figure(45, 40)                 # axes area in mm (Cell Press: 85/114/174 mm wide)
    ...draw...
    fps.finish(ax, title="MultiVI label transfer")
    fps.save(fig, "out/panel")                   # .pdf + .svg (editable text) + .png preview
"""
from __future__ import annotations

import os

import matplotlib as mpl

MM = 1 / 25.4
COL1, COL15, COL2 = 85, 114, 174                 # Cell Press column widths (mm)

# One type scale for every FORGE panel, in points at 100 % print size.
FS_TITLE, FS_LABEL, FS_TICK, FS_ANNOT = 7, 6, 5, 4.5
LINEWIDTH = 0.5                                  # axes / spines
TICK_LEN, TICK_W = 2, 0.6

# Liberation Sans (SIL OFL 1.1; metric-identical to Arial) ships in bin/fonts/ and is
# registered at apply(), so every container and env embeds the same font. None of the FORGE
# containers has an embeddable Helvetica/Arial (their Nimbus Sans is AFM-only, so matplotlib
# falls back to DejaVu Sans). Swapping to Arial in Illustrator reflows nothing.
FONT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fonts")
FONTS = ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"]


def rcparams() -> dict:
    """cnsplots' setup_matplotlib() rcParams, at the FORGE type scale."""
    return {
        "font.family": "sans-serif",
        "font.sans-serif": FONTS,
        "font.size": FS_LABEL,
        "mathtext.fontset": "custom",
        "svg.fonttype": "none",                  # real <text> in SVG -> editable in Illustrator
        "pdf.fonttype": 42,                      # TrueType, not Type-3 outlines
        "ps.fonttype": 42,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.01,
        "savefig.dpi": 600,                      # raster layers (rasterized=True scatters / images)
        "savefig.transparent": False,            # cnsplots default is True; white previews read better
        "axes.titlesize": FS_TITLE,
        "axes.titleweight": "bold",
        "axes.titlelocation": "center",
        "axes.titlepad": 4,
        "axes.labelsize": FS_LABEL,
        "axes.labelpad": 2,
        "axes.labelcolor": "black",
        "axes.linewidth": LINEWIDTH,
        "axes.edgecolor": "black",
        "axes.grid": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.xmargin": 0.05,
        "axes.ymargin": 0.05,
        "legend.fontsize": FS_TICK,
        "legend.title_fontsize": FS_LABEL,
        "legend.frameon": False,
        "legend.markerscale": 0.5,
        "legend.handlelength": 0.7,
        "legend.handleheight": 0.7,
        "legend.handletextpad": 0.3,
        "xtick.labelsize": FS_TICK,
        "xtick.color": "black",
        "xtick.major.size": TICK_LEN,
        "xtick.major.width": TICK_W,
        "xtick.major.pad": 1,
        "ytick.labelsize": FS_TICK,
        "ytick.color": "black",
        "ytick.major.size": TICK_LEN,
        "ytick.major.width": TICK_W,
        "ytick.major.pad": 1,
        "lines.linewidth": 0.8,
        "patch.linewidth": 0.5,
    }


def _register_fonts() -> None:
    from matplotlib import font_manager as fm
    if os.path.isdir(FONT_DIR):
        for f in sorted(os.listdir(FONT_DIR)):
            if f.endswith(".ttf"):
                fm.fontManager.addfont(os.path.join(FONT_DIR, f))


def apply() -> None:
    _register_fonts()
    mpl.rcParams.update(rcparams())


def figure(w_mm: float, h_mm: float, **subplot_kw):
    """Figure whose single axes area is w x h mm (labels/legends extend outside; the tight
    bbox at save keeps them). This is cnsplots' panel sizing without its layout engine."""
    import matplotlib.pyplot as plt
    pad = 12 * MM                                # room for labels while drawing; trimmed at save
    fig = plt.figure(figsize=(w_mm * MM + 2 * pad, h_mm * MM + 2 * pad))
    W, H = fig.get_size_inches()
    ax = fig.add_axes([pad / W, pad / H, w_mm * MM / W, h_mm * MM / H], **subplot_kw)
    return fig, ax


def finish(ax, title: str | None = None):
    """cnsplots setup_ax(): restyle an axes drawn by any code (seaborn, scanpy, our own)."""
    if title is not None:
        ax.set_title(title, fontsize=FS_TITLE, fontweight="bold", pad=4)
    else:
        ax.title.set_fontsize(FS_TITLE)
        ax.title.set_fontweight("bold")
    ax.xaxis.label.set_size(FS_LABEL)
    ax.yaxis.label.set_size(FS_LABEL)
    for side in ("top", "right", "bottom", "left"):
        ax.spines[side].set_linewidth(LINEWIDTH)
    ax.tick_params(labelsize=FS_TICK, length=TICK_LEN, width=TICK_W, pad=1)
    leg = ax.get_legend()
    if leg is not None:
        leg.set_frame_on(False)
        for t in leg.get_texts():
            t.set_fontsize(FS_TICK)
        if leg.get_title() is not None:
            leg.get_title().set_fontsize(FS_LABEL)
    return ax


def colorbar(fig, mappable, ax, label: str = "", ticks=None, fraction=0.04, pad=0.02):
    cb = fig.colorbar(mappable, ax=ax, fraction=fraction, pad=pad, ticks=ticks)
    cb.set_label(label, fontsize=FS_TICK)
    cb.ax.tick_params(labelsize=FS_TICK, width=0.4, length=1.5)
    cb.outline.set_linewidth(0.4)
    return cb


def save(fig, stem: str, png: bool = True) -> None:
    """stem without extension -> stem.pdf, stem.svg (+ stem.png preview at 300 dpi)."""
    import matplotlib.pyplot as plt
    os.makedirs(os.path.dirname(os.path.abspath(stem)), exist_ok=True)
    fig.savefig(f"{stem}.pdf")
    fig.savefig(f"{stem}.svg")
    if png:
        fig.savefig(f"{stem}.png", dpi=300, transparent=False, facecolor="white")
    plt.close(fig)
