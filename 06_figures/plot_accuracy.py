#!/usr/bin/env python3
"""Figure 2 for the write-up: accuracy against known truth.

The threshold figure that 43_plot_threshold.sh draws is a diagnostic, four
datasets by three rows, and it is illegible at page width. This is the same
result reduced to the one comparison the document needs: how recall and
precision vary with the threshold on simulated reads where the origin of every
read is known, with the u50 criterion marked for comparison.

Numbers come from the sweep tables and from the u50 intersection; they are
written here rather than read from the cluster because the figure belongs to
the document, and the document is built here. The cluster holds the canonical
diagnostic figures.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, GREY = "#2a78d6", "#eb6834", "#8a8984"
INK, INK2, RULE = "#0b0b0b", "#52514e", "#d9d8d4"
CHOSEN = 50

# threshold, called, true_W   (pbsim3, the set with a u50 comparison)
SWEEP = {
    "p50T": ([10, 20, 30, 40, 50, 60, 70, 80, 100, 150, 200, 300, 500, 1000],
             [21476, 14047, 8780, 8188, 7829, 7731, 7685, 7658, 7629, 7574,
              7521, 7415, 7195, 6230],
             [7703, 7697, 7686, 7678, 7660, 7652, 7643, 7629, 7606, 7553,
              7504, 7415, 7195, 6230],
             7707),
    "p50ma": ([10, 20, 30, 40, 50, 60, 70, 80, 100, 150, 200, 300, 500, 1000],
              [24512, 16445, 10799, 9703, 8997, 8535, 8136, 7762, 7103, 5816,
               4959, 3750, 2417, 1137],
              [9590, 9330, 9092, 8769, 8494, 8185, 7870, 7577, 6979, 5745,
               4892, 3713, 2387, 1137],
              9995),
}
# u50 on the same read sets: called, truly W
U50 = {"p50T": (5852, 5120), "p50ma": (7977, 7012)}
COLOUR = {"p50T": BLUE, "p50ma": ORANGE}


def style(ax, title):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(RULE)
    ax.tick_params(colors=INK2, labelsize=9, length=3)
    ax.grid(True, axis="y", color=RULE, lw=0.6, alpha=0.8)
    ax.set_axisbelow(True)
    ax.set_title(title, fontsize=11.5, color=INK, pad=8, loc="left")


fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.9), sharey=True)
for ax, name in zip(axes, ["p50T", "p50ma"]):
    thr, called, tw, nw = SWEEP[name]
    c = COLOUR[name]
    rec = [100 * w / nw for w in tw]
    pre = [100 * w / n for n, w in zip(called, tw)]

    ax.plot(thr, rec, "-o", color=c, lw=2.0, ms=4.5, label="recall", zorder=3)
    ax.plot(thr, pre, "-s", color=GREY, lw=1.7, ms=4, label="precision", zorder=3)

    un, uw = U50[name]
    u_rec, u_pre = 100 * uw / nw, 100 * uw / un
    ax.axhline(u_rec, color=c, lw=1.2, ls=(0, (5, 3)), alpha=0.65, zorder=2)
    ax.annotate(f"u50 recall {u_rec:.0f}%", xy=(0.015, u_rec), xycoords=("axes fraction", "data"),
                xytext=(0, 4), textcoords="offset points",
                fontsize=8.5, color=c, ha="left", va="bottom",
                bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"))
    ax.axhline(u_pre, color=GREY, lw=1.2, ls=(0, (5, 3)), alpha=0.65, zorder=2)
    ax.annotate(f"u50 precision {u_pre:.0f}%", xy=(0.015, u_pre), xycoords=("axes fraction", "data"),
                xytext=(0, -5), textcoords="offset points",
                fontsize=8.5, color=INK2, ha="left", va="top",
                bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"))

    ax.axvline(CHOSEN, color=INK, lw=1.0, ls=(0, (4, 3)), alpha=0.7, zorder=1)
    ax.annotate("50", xy=(CHOSEN, 3), xycoords=("data", "data"),
                xytext=(4, 0), textcoords="offset points",
                fontsize=9, color=INK, ha="left", va="bottom")

    ax.set_xscale("log")
    ax.set_ylim(0, 103)
    ax.set_xlabel("minimum matching 31-mers", fontsize=9.5, color=INK2)
    style(ax, name)
    if name == "p50T":
        ax.set_ylabel("per cent", fontsize=9.5, color=INK2)
        ax.legend(frameon=False, fontsize=9, loc="lower left",
                  bbox_to_anchor=(0.0, 0.08))

fig.tight_layout()
for ext in ("png", "pdf"):
    f = f"fig2_accuracy.{ext}"
    fig.savefig(f, dpi=300 if ext == "png" else None, bbox_inches="tight",
                facecolor="white")
    print("wrote", f)
