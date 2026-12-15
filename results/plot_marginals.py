#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Regenerate the marginal-posterior figure of a synthetic scenario from the
published CSV files (results/<scenario>/rect_allsamples.csv and
rot_rect_allsamples.csv).

Adapted from plot_marginals_combined_rect_vs_rotrect.py of the paper's
result_compare directories:
  - rectangular source (blue #0072BD, 3 x 3 panels, 9 geometric parameters)
  - rotated-rectangular source (orange #D95319, 2 x 5 panels, 10 geometric
    parameters)
  - the median of each marginal posterior is marked by a dashed dark-red line
  - figure sized 16.0 x 22.1 cm @ 300 DPI (Word A4 page)

Usage:
    python plot_marginals.py <scenario_dir> [output.png]

Example:
    python plot_marginals.py scenario_01_th0
    python plot_marginals.py scenario_03_th45 my_figure.png
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe

BASE = os.path.dirname(os.path.abspath(__file__))
SCEN = sys.argv[1] if len(sys.argv) > 1 else 'scenario_01_th0'
SCEN_DIR = SCEN if os.path.isabs(SCEN) else os.path.join(BASE, SCEN)
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
    SCEN_DIR, 'marginals_geo_combined_rect_vs_rot_rect_from_csv.png')

rect = np.loadtxt(os.path.join(SCEN_DIR, 'rect_allsamples.csv'),
                  delimiter=",")[:, :9]    # 9 geometric params
rot = np.loadtxt(os.path.join(SCEN_DIR, 'rot_rect_allsamples.csv'),
                 delimiter=",")[:, :10]    # 10 geometric params
print("rect samples:", rect.shape, "| rot-rect samples:", rot.shape)

rect_labels = ["x [km]", "y [km]", "z (Depth) [km]",
               "Strike ($\\phi$) [°]", "Dip ($\\delta$) [°]",
               "Length (L) [km]", "Width (W) [km]",
               "Rake ($\\lambda$) [°]", "Slip (D) [m]"]
rot_labels = ["x [km]", "y [km]", "z (Depth) [km]",
              "Strike ($\\phi$) [°]", "Dip ($\\delta$) [°]",
              "Width (W) [km]", "$\\Delta$ [km]",
              "Rotation angle ($\\theta$) [°]",
              "Rake ($\\lambda$) [°]", "Slip (D) [m]"]

COL_RECT = "#0072BD"
COL_ROT = "#D95319"
MED_COLOR = "#A2142F"   # dark red for the median marker line

# ---- page geometry (cm), figure 16.0 x 22.1 cm @ 300 DPI ----
W, H = 16.0, 22.1
LM = 0.85            # room for the shared rotated y-label
RM = TM = 0.15
BM = 0.8             # bottom margin: room for the last row's x-axis labels
GAP_H = 0.12         # horizontal gap between panel frames (kept minimal)
GAP_V = 0.90         # vertical gap: room for each row's x-axis labels
ROW_H = 3.5
GRID_W = W - LM - RM                # 15.0 cm
C = (GRID_W - 14 * GAP_H) / 15      # width of one grid column
TOP = H - TM

def panel_rect(row, col, ncols, span):
    """Absolute axes rectangle (figure fraction) for row `row` (0 = top)."""
    panel_w = span * C + (span - 1) * GAP_H
    x = LM + col * span * (C + GAP_H)
    y_bot = TOP - (row + 1) * ROW_H - row * GAP_V
    return [x / W, y_bot / H, panel_w / W, ROW_H / H]

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 7.5,
    "axes.linewidth": 0.6, "lines.linewidth": 1.5,
})

fig = plt.figure(figsize=(W / 2.54, H / 2.54))

def draw_panels(samples, labels, color, ncols, first_row, start_letter=0,
                max_xticks=None):
    n = len(labels)
    for i in range(n):
        row = first_row + i // ncols
        col = i % ncols
        ax = fig.add_axes(panel_rect(row, col, ncols, 15 // ncols))
        ax.hist(samples[:, i], bins=50, color=color, edgecolor="none")
        ax.axvline(np.nanmedian(samples[:, i]), color=MED_COLOR,
                   linestyle="--", linewidth=1.5)
        ax.set_yticks([])
        ax.tick_params(axis="x", pad=2.5, length=2)
        # anchor each x-axis label inside the vertical gap, below its panel,
        # far enough from the tick numbers (default placement gets covered by
        # the panel below)
        ax.set_xlabel(labels[i])
        ax.xaxis.set_label_coords(0.5, -0.15)
        # panel number (a)(b)(c)... top-left, row-major, colored per model
        ax.text(0.03, 0.97, "(%s)" % chr(ord("a") + start_letter + i),
                transform=ax.transAxes, ha="left", va="top",
                fontsize=11, fontweight="bold", color=color,
                path_effects=[pe.withStroke(linewidth=2.5, foreground="white")])
        if max_xticks is not None:
            ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(max_xticks))

draw_panels(rect, rect_labels, COL_RECT, ncols=3, first_row=0, start_letter=0)
draw_panels(rot, rot_labels, COL_ROT, ncols=5, first_row=3, start_letter=9,
            max_xticks=3)

fig.text(0.012, 0.5, "Number of samples", rotation=90,
         va="center", ha="center", fontsize=11)

fig.savefig(OUT, dpi=300)
print("saved:", OUT)
print("size: %.1f x %.1f cm @ 300 DPI" % (W, H))
