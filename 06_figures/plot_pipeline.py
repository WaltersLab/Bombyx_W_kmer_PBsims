#!/usr/bin/env python3
"""
Figure 1 of the write-up: the pipeline, with each decision and its parameter.

Solid boxes on the left decide what reaches the output. Dashed boxes on the
right check and report but never filter, and the assembly appears only there.

Changed on 29 Oct, in place:

  Every number is now an argument. 43_package_deliverables.sh reads them from
  the panel, the sexing tables and the criteria set, and draws one version per
  k-mer set. They were typed in before, and two had gone stale: the depth range
  read 12 to 27x, and the sexing box said three measures must agree, with
  females near 0.5 and males near 1.0.

  Sexing has moved to the left-hand column. It decides which libraries count as
  female, which excluded two libraries and relabelled one, so it was never a
  check that only reports. indexcov, which is for inspection only, keeps a
  dashed box on the right.

  The sentence that ran along the bottom of the image is now in the caption.

  python3 plot_pipeline.py --out STEM --panel "B. mori" --libraries 17 \
      --females 6 --males 11 --depth "12.3 to 23.3" \
      --female-ratio "0.61 to 0.64" --male-ratio "1.11 to 1.22" \
      --rule "at least 3 of 6 females" --size 1144328 \
      --thresholds "p50T: 50" --thresholds "p50ma: 30 and 50"

Writes STEM.png and STEM.pdf.
"""
import argparse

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
    ax.text(x + w / 2, y + h - 0.026, title, ha="center", va="top",
            fontsize=9, color=INK, fontweight="bold", zorder=3)
    ax.text(x + w / 2, y + h - 0.064, detail, ha="center", va="top",
            fontsize=7.4, color=INK2, linespacing=1.45, zorder=3)


def arrow(ax, x1, y1, x2, y2, color=INK2, dashed=False):
    ax.add_patch(FancyArrowPatch(
        (x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=11,
        linewidth=1.1, color=color, zorder=1,
        linestyle=(0, (3, 3)) if dashed else "solid",
        shrinkA=0, shrinkB=0))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--panel", required=True, help='e.g. "B. mori"')
    ap.add_argument("--libraries", type=int, required=True, help="libraries sexed")
    ap.add_argument("--females", type=int, required=True)
    ap.add_argument("--males", type=int, required=True)
    ap.add_argument("--depth", required=True, help='mean autosomal depth range, e.g. "12.3 to 23.3"')
    ap.add_argument("--female-ratio", required=True)
    ap.add_argument("--male-ratio", required=True)
    ap.add_argument("--rule", required=True, help='e.g. "at least 3 of 6 females"')
    ap.add_argument("--size", type=int, required=True, help="k-mers in the set")
    ap.add_argument("--thresholds", action="append", required=True,
                    help='one per dataset, e.g. "p50ma: 30 and 50"')
    a = ap.parse_args()

    kept = a.females + a.males
    fig, ax = plt.subplots(figsize=(10.0, 9.2))
    ax.set_xlim(0, 1); ax.set_ylim(-0.02, 1.0); ax.axis("off")
    ax.set_facecolor(SURFACE)

    LX, LW = 0.035, 0.40      # main path column
    RX, RW = 0.565, 0.40      # checks column
    H = 0.138

    ax.text(LX, 0.99, "What decides the output", fontsize=9.5,
            color=INK, fontweight="bold")
    ax.text(RX, 0.99, "What only reports", fontsize=9.5,
            color=MUTED, fontweight="bold")

    rows = [0.825, 0.660, 0.495, 0.330, 0.165, 0.000]

    excluded = a.libraries - kept
    box(ax, LX, rows[0], LW, H, "Illumina panel",
        f"{a.libraries} {a.panel} resequencing libraries\n"
        f"mean autosomal depth {a.depth}x", BLUE, FILL)

    box(ax, LX, rows[1], LW, H, "Sex from Z coverage",
        "mosdepth and samtools idxstats must agree\n"
        f"females {a.female_ratio}, males {a.male_ratio}\n"
        f"{a.females} female and {a.males} male kept"
        + (f", {excluded} excluded" if excluded > 0 else ""), BLUE, FILL)

    box(ax, LX, rows[2], LW, H, "Count 31-mers per library",
        "k = 31, stored from 2 observations up\n"
        "so a one-off sequencing error is not kept", BLUE, FILL)

    box(ax, LX, rows[3], LW, H, "Female-specific set",
        f"count >= 4 in {a.rule}\n"
        "and below 2 in every male\n"
        f"{a.size:,} 31-mers", BLUE, FILL)

    box(ax, LX, rows[4], LW, H, "Score the HiFi reads",
        "a read is called W if at least T\n"
        "of its 31-mers are in the set\n"
        + "; ".join(a.thresholds), ORANGE, FILL2)

    box(ax, LX, rows[5], LW, H, "Deliverables",
        "two k-mer tables per dataset and one\n"
        "FASTA per threshold, headers annotated", ORANGE, FILL2)

    for top, bottom in zip(rows[:-1], rows[1:]):
        arrow(ax, LX + LW / 2, top, LX + LW / 2, bottom + H)

    box(ax, RX, rows[1], RW, H, "Coverage overview",
        "goleft indexcov across the panel,\n"
        "for inspection only; not part of the call", MUTED, SURFACE, dashed=True)

    box(ax, RX, rows[3], RW, H, "Assembly placement",
        "each k-mer labelled W_only, W_and_rest,\n"
        "rest_only or absent. A column, not a filter:\n"
        "the assembled W is incomplete", MUTED, SURFACE, dashed=True)

    box(ax, RX, rows[4], RW, H, "Align the called reads",
        "where each read lands, recorded in the\n"
        "header. Never used in the call, so the two\n"
        "approaches can be compared", MUTED, SURFACE, dashed=True)

    arrow(ax, RX, rows[1] + H / 2, LX + LW, rows[1] + H / 2, MUTED, dashed=True)
    for r in (rows[3], rows[4]):
        arrow(ax, LX + LW, r + H / 2, RX, r + H / 2, MUTED, dashed=True)

    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=200, facecolor=SURFACE,
                    bbox_inches="tight")
        print(f"wrote {a.out}.{ext}")


if __name__ == "__main__":
    main()
