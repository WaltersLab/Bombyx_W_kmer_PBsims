#!/usr/bin/env python3
"""Recall and precision against known read origin, with u50 marked.

Figure 4 of the write-up: the threshold result reduced to the comparison that
matters. One panel per dataset, on the PBSIM3 reads, because those are the
reads the u50 criterion was built on. Recall is drawn in the dataset's colour
with circles, precision in grey with squares, u50 as dashed horizontal lines,
and the delivered thresholds as dashed verticals.

Until 29 Oct every number here was typed into the script, because the figure
was drawn where the document was built rather than on the cluster. Now each is
read from the file that holds it:

  --sweep  DATASET=PATH   sweep.tsv from 44_simulated_partition.sh (PBSIM3)
  --u50    DATASET=PATH   the u50 read ids, one per line (config.sh U50_IDS)
  --truth  DATASET=PATH   the simulation's truth table: read_id, compartment, ...
  --mark   DATASET=T[,T]  the delivered thresholds
  --title  TEXT           a short title for the image
  --clean                 no point markers and no threshold lines
  --out    STEM           writes STEM.png and STEM.pdf

The u50 recall and precision are computed from the ids and the truth table,
and the number of W reads in the truth table is checked against the
denominator the sweep used, so the two sides of the comparison are measured
against the same reads. The numbers drawn are printed.
"""
import argparse
import csv
import sys
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, GREY = "#2a78d6", "#eb6834", "#8a8984"
INK, INK2, RULE = "#0b0b0b", "#52514e", "#d9d8d4"
COLOUR = {"p50T": BLUE, "p50ma": ORANGE}
TRUTH_W = "W"          # the compartment label for reads simulated from the W
XMAX = 1000            # as in plot_threshold.py: the tail past 1000 is for tables


def fail(msg):
    sys.exit(f"plot_accuracy.py: {msg}")


def pairs(specs, flag):
    out = {}
    for s in specs:
        if "=" not in s:
            fail(f"{flag} needs DATASET=VALUE, got {s!r}")
        k, v = s.split("=", 1)
        out[k.strip()] = v.strip()
    return out


def read_sweep(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        fail(f"{path} has no rows")
    for col in ("threshold", "called", "true_W", "recall", "precision"):
        if col not in rows[0]:
            fail(f"{path} has no '{col}' column; is it a simulated sweep?")
    out = []
    for r in rows:
        t = int(r["threshold"])
        if t > XMAX or int(r["called"]) == 0:
            continue
        out.append((t, int(r["called"]), int(r["true_W"]),
                    float(r["recall"]), float(r["precision"])))
    if not out:
        fail(f"{path}: nothing to draw")
    return sorted(out)


def read_truth(path):
    origin = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == "read_id" or len(f) < 2:
                continue
            origin[f[0]] = f[1]
    if not origin:
        fail(f"{path}: no reads")
    return origin


def u50_numbers(ids_path, origin):
    with open(ids_path) as fh:
        ids = {ln.strip() for ln in fh if ln.strip()}
    missing = [i for i in ids if i not in origin]
    if missing:
        fail(f"{ids_path}: {len(missing):,} ids are not in the truth table, "
             f"for example {missing[0]}; the two are from different read sets")
    nw = sum(1 for v in origin.values() if v == TRUTH_W)
    tw = sum(1 for i in ids if origin[i] == TRUTH_W)
    return len(ids), tw, nw


def style(ax, title):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(RULE)
    ax.tick_params(colors=INK2, labelsize=9, length=3)
    ax.grid(True, axis="y", color=RULE, lw=0.6, alpha=0.8)
    ax.set_axisbelow(True)
    ax.set_title(title, fontsize=11.5, color=INK, pad=8, loc="left")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sweep", action="append", required=True)
    ap.add_argument("--u50", action="append", required=True)
    ap.add_argument("--truth", action="append", required=True)
    ap.add_argument("--mark", action="append", default=[])
    ap.add_argument("--title", default="")
    ap.add_argument("--clean", action="store_true",
                    help="the curves and the u50 lines alone: no point markers "
                         "and no threshold lines")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    sweeps, u50s, truths = pairs(a.sweep, "--sweep"), pairs(a.u50, "--u50"), pairs(a.truth, "--truth")
    marks = {k: sorted(int(t) for t in v.split(",") if t.strip())
             for k, v in pairs(a.mark, "--mark").items()}
    datasets = [d for d in ("p50T", "p50ma") if d in sweeps] + \
               [d for d in sweeps if d not in ("p50T", "p50ma")]
    for d in datasets:
        if d not in u50s or d not in truths:
            fail(f"{d} needs --sweep, --u50 and --truth")

    fig, axes = plt.subplots(1, len(datasets), figsize=(4.5 * len(datasets), 3.9),
                             sharey=True, squeeze=False)
    print(f"{'dataset':8} {'W reads':>8} {'u50 n':>7} {'u50 W':>7} {'u50 rec':>8} {'u50 prec':>9}")
    for ax, name in zip(axes[0], datasets):
        rows = read_sweep(sweeps[name])
        origin = read_truth(truths[name])
        un, uw, nw = u50_numbers(u50s[name], origin)

        # The sweep's recall is true_W over the W reads in the truth table it
        # was given. If that number differs from the one here, the u50 lines
        # and the curves are measured against different reads.
        for t, called, tw, rec, prec in rows:
            if rec > 0 and abs(tw / rec - nw) > max(2.0, 0.002 * nw):
                fail(f"{name}: the sweep implies {tw / rec:,.0f} W reads at {t}, "
                     f"the truth table has {nw:,}")
        for m in marks.get(name, []):
            if m not in [r[0] for r in rows]:
                fail(f"{name}: the sweep has no rung at the marked threshold {m}")

        c = COLOUR.get(name, BLUE)
        thr = [r[0] for r in rows]
        ax.plot(thr, [100 * r[3] for r in rows], "-" if a.clean else "-o", color=c, lw=2.0, ms=4.5,
                label="recall", zorder=3)
        ax.plot(thr, [100 * r[4] for r in rows], "-" if a.clean else "-s", color=GREY, lw=1.7, ms=4,
                label="precision", zorder=3)

        u_rec, u_pre = 100 * uw / nw, 100 * uw / un
        print(f"{name:8} {nw:>8,} {un:>7,} {uw:>7,} {u_rec:>7.1f}% {u_pre:>8.1f}%")
        ax.axhline(u_rec, color=c, lw=1.2, ls=(0, (5, 3)), alpha=0.65, zorder=2)
        ax.annotate(f"u50 recall {u_rec:.0f}%", xy=(0.015, u_rec),
                    xycoords=("axes fraction", "data"), xytext=(0, 4),
                    textcoords="offset points", fontsize=8.5, color=c,
                    ha="left", va="bottom",
                    bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"))
        ax.axhline(u_pre, color=GREY, lw=1.2, ls=(0, (5, 3)), alpha=0.65, zorder=2)
        ax.annotate(f"u50 precision {u_pre:.0f}%", xy=(0.015, u_pre),
                    xycoords=("axes fraction", "data"), xytext=(0, -5),
                    textcoords="offset points", fontsize=8.5, color=INK2,
                    ha="left", va="top",
                    bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"))

        for m in ([] if a.clean else marks.get(name, [])):
            ax.axvline(m, color=INK, lw=1.0, ls=(0, (4, 3)), alpha=0.7, zorder=1)
            ax.annotate(str(m), xy=(m, 3), xycoords=("data", "data"),
                        xytext=(3, 0), textcoords="offset points",
                        fontsize=9, color=INK, ha="left", va="bottom")

        ax.set_xscale("log")
        ax.set_ylim(0, 103)
        ax.set_xlabel("minimum matching 31-mers", fontsize=9.5, color=INK2)
        style(ax, name)
        if ax is axes[0][0]:
            ax.set_ylabel("per cent", fontsize=9.5, color=INK2)
            # Placed where it covers least. For the mori sets that is the lower
            # left, as in the write-up; the mandarina curves run through it.
            ax.legend(fontsize=9, loc="best", frameon=False)

    if a.title:
        # A species name is never split across lines.
        fig.suptitle(textwrap.fill(a.title.replace("B. ", "B.\u00a0"), width=max(30, 50 * len(datasets))),
                     fontsize=12.5, color=INK, x=0.012, ha="left", y=1.0)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        f = f"{a.out}.{ext}"
        fig.savefig(f, dpi=300 if ext == "png" else None, bbox_inches="tight",
                    facecolor="white")
        print("wrote", f)


if __name__ == "__main__":
    main()
