#!/usr/bin/env python3
"""
Figure: the pipeline, with each decision point and its parameter.

Solid boxes are steps that decide something. Dashed boxes are checks that
report but do not filter: nothing in the dashed column can remove a read or a
k-mer from the output. That distinction is the point of the figure, because
the assembly appears only there.

Usage:  python3 plot_pipeline.py OUT_STEM
Writes PNG and PDF.
"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

BLUE = "#2a78d6"
ORANGE = "#eb6834"
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#8a8984"
SURFACE = "#ffffff"
FILL = "#eef4fc"
FILL2 = "#fdf0ea"


def box(ax, x, y, w, h, title, detail, edge, fill, dashed=False):
    p = FancyBboxPatch((x, y), w, h,
                       boxstyle="round,pad=0.012,rounding_size=0.02",
                       linewidth=1.3, edgecolor=edge, facecolor=fill,
                       linestyle=(0, (4, 3)) if dashed else "solid", zorder=2)
    ax.add_patch(p)
    ax.text(x + w / 2, y + h - 0.030, title, ha="center", va="top",
            fontsize=9, color=INK, fontweight="bold", zorder=3)
    ax.text(x + w / 2, y + h - 0.076, detail, ha="center", va="top",
            fontsize=7.4, color=INK2, linespacing=1.45, zorder=3)


def arrow(ax, x1, y1, x2, y2, color=INK2, dashed=False):
    ax.add_patch(FancyArrowPatch(
        (x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=11,
        linewidth=1.1, color=color, zorder=1,
        linestyle=(0, (3, 3)) if dashed else "solid",
        shrinkA=0, shrinkB=0))


def main(argv):
    stem = argv[1] if len(argv) > 1 else "fig1_pipeline"
    fig, ax = plt.subplots(figsize=(10.0, 8.0))
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    ax.set_facecolor(SURFACE)

    LX, LW = 0.035, 0.40      # main path column
    RX, RW = 0.565, 0.40      # checks column
    H = 0.160

    ax.text(LX, 0.985, "What decides the output", fontsize=9.5,
            color=INK, fontweight="bold")
    ax.text(RX, 0.985, "What only reports", fontsize=9.5,
            color=MUTED, fontweight="bold")

    rows = [0.780, 0.590, 0.400, 0.210, 0.020]

    box(ax, LX, rows[0], LW, H, "Illumina panel",
        "17 B. mori resequencing samples\n"
        "6 female, 11 male, 12 to 27x", BLUE, FILL)

    box(ax, LX, rows[1], LW, H, "Count 31-mers per sample",
        "k = 31, stored from 2 observations up\n"
        "so a one-off sequencing error is not kept", BLUE, FILL)

    box(ax, LX, rows[2], LW, H, "Female-specific set",
        "count >= 4 in at least 3 females\n"
        "and below 2 in every male\n"
        "1,144,328 31-mers", BLUE, FILL)

    box(ax, LX, rows[3], LW, H, "Score the HiFi reads",
        "a read is called W if at least 50\n"
        "of its 31-mers are in the set", ORANGE, FILL2)

    box(ax, LX, rows[4], LW, H, "Deliverables",
        "two k-mer tables and one FASTA\n"
        "per dataset, headers annotated", ORANGE, FILL2)

    for a, b in zip(rows[:-1], rows[1:]):
        arrow(ax, LX + LW / 2, a, LX + LW / 2, b + H)

    box(ax, RX, rows[0], RW, H, "Sex validation",
        "Z-to-autosome coverage, three measures\n"
        "that must agree: mosdepth, idxstats,\n"
        "indexcov. Females near 0.5, males 1.0", MUTED, SURFACE, dashed=True)

    box(ax, RX, rows[2], RW, H, "Assembly placement",
        "each k-mer labelled W_only, W_and_rest,\n"
        "rest_only or absent. A column, not a filter:\n"
        "the assembled W is incomplete", MUTED, SURFACE, dashed=True)

    box(ax, RX, rows[3], RW, H, "Align the called reads",
        "where each read lands, recorded in the\n"
        "header. Never used in the call, so the two\n"
        "approaches can be compared", MUTED, SURFACE, dashed=True)

    arrow(ax, RX, rows[0] + H / 2, LX + LW, rows[0] + H / 2, MUTED, dashed=True)
    for r in (rows[2], rows[3]):
        arrow(ax, LX + LW, r + H / 2, RX, r + H / 2, MUTED, dashed=True)

    ax.text(0.5, -0.045,
            "In a ZW system, sequence present in females and absent from males is W-linked: "
            "the female-specific set is the W set by construction.",
            ha="center", va="top", fontsize=8, color=INK2, style="italic")

    for ext in ("png", "pdf"):
        fig.savefig(f"{stem}.{ext}", dpi=200, facecolor=SURFACE,
                    bbox_inches="tight")
        print(f"wrote {stem}.{ext}")


if __name__ == "__main__":
    main(sys.argv)
