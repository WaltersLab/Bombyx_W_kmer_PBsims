#!/usr/bin/env python3
"""Threshold calibration figures for the female-specific k-mer read caller.

Two modes, one layout. Both draw the reads retained, the marginal trade at
each step, and recall and precision; they differ in what counts as a W read.

  --kind sim    every read's origin is known, so a W read is a read simulated
                from the assembled W.

  --kind real   nobody knows which real reads came from the W, so the reads
                whose primary alignment is on the assembled W stand in for them
                (Jamie, 7 Dec). Recall needs how many such reads the whole
                dataset has, which the sweep cannot see, since it only aligns
                reads already called: give it with --w-total, from
                46_real_W_truth.sh. Until 7 Dec this row showed the share of
                called reads on the W and the W-aligned reads kept relative to
                the lowest rung, because no such total had been counted.

Input is one sweep table per dataset. The schema is detected from the header:

  real   min_kmers  called  on_W
  sim    threshold  called  true_W  false_pos  [recall  precision  F1]

Usage:
  python3 plot_threshold.py --kind real \\
      --sweep p50T=sweep_p50T.tsv --sweep p50ma=sweep_p50ma.tsv \\
      --w-total p50T=15000 --w-total p50ma=17000 \\
      --mark p50T=70 --mark p50ma=50 --out fig_threshold_real

  python3 plot_threshold.py --kind sim \\
      --sweep "p50T pbsim3=sweep.tsv" ... --out fig_threshold_sim

Colour gives the dataset, blue for p50T and orange for p50ma, in every panel and
every figure, so a reader moving between figures never has to relearn it. The
thresholds to highlight are given with --mark, once per dataset; without it 50
is marked, which is what the first version of the write-up showed. --clean
draws the same figure with the curves alone, for use beside the marked one.

Writes <out>.png and <out>.pdf. Captions live in captions.md, not on the image,
and since 7 Dec there is no title on it either unless --title gives one: the
figures go into the write-up, where the caption does that job.
"""

import argparse
import csv
import math
import sys
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.legend_handler import HandlerTuple
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

BLUE, ORANGE, GREY = "#2a78d6", "#eb6834", "#8a8984"
INK, INK2, RULE = "#0b0b0b", "#52514e", "#d9d8d4"
SERIES = [BLUE, ORANGE, "#3f8f5c", "#8e5bb5"]

CHOSEN = 50          # marked when no --mark is given
CLEAN = False        # --clean: curves only, no point markers, no threshold marks


def fmt(marker):
    """A line with point markers, or the bare line in a clean figure."""
    return "-" if CLEAN else "-" + marker
DATASET_COLOUR = {"p50T": BLUE, "p50ma": ORANGE}


def colour_for(label, j):
    """Blue for p50T and orange for p50ma, whatever order the panels come in.

    The first version coloured panels by position, so in the simulated figure
    p50T under pbsim3 came out orange, the colour p50ma has everywhere else.
    """
    head = label.split()[0]
    return DATASET_COLOUR.get(head, SERIES[j % len(SERIES)])


def mark_label(ax, marks):
    """The thresholds, written inside the top of the panel beside their lines.

    Alternate labels sit a line lower, because 50 and 70 are close on a log
    axis and side by side they read as 5070.

    Changed on 30 Oct: the top of the axis is raised first, so the labels sit
    in a strip no data reaches. They used to rely on every series starting
    below its own maximum, which holds for the mori sets; the mandarina set's
    called curve starts at its maximum, top left, and the labels' white boxes
    cut it.
    """
    if marks:
        lo, hi = ax.get_ylim()
        # On a log axis: put the highest data at HEADROOM of the height.
        span = math.log10(hi) - math.log10(lo)
        ax.set_ylim(lo, 10 ** (math.log10(lo) + span / HEADROOM))
    for i, m in enumerate(sorted(marks)):
        ax.axvline(m, color=INK, lw=1.0, ls=(0, (4, 3)), alpha=0.7)
        ax.annotate(str(m), xy=(m, 0.97 if i % 2 == 0 else 0.86),
                    xycoords=("data", "axes fraction"),
                    xytext=(3, 0), textcoords="offset points",
                    fontsize=8.5, color=INK, ha="left", va="top",
                    bbox=dict(boxstyle="square,pad=0.12", fc="white", ec="none"))


REAL_COLS = ["min_kmers", "called", "on_W"]
SIM_COLS = ["threshold", "called", "true_W", "false_pos"]


def read_sweep(path, xmax=0.0):
    """Return (thresholds, called, hit, miss, recall, precision, kind).

    Accepts a table with a header, and also the headerless three-column
    sweep.tsv that script 41 writes, so an existing sweep can be plotted
    without rerunning it.
    """
    with open(path, newline="") as fh:
        lines = [ln for ln in fh.read().splitlines() if ln.strip()]
    if not lines:
        sys.exit(f"{path}: empty")

    first = lines[0].split("\t")
    headerless = all(tok.strip().lstrip("-").isdigit() for tok in first)
    if headerless:
        names = REAL_COLS if len(first) == 3 else SIM_COLS[:len(first)]
        if len(first) not in (3, 4, 7):
            sys.exit(f"{path}: headerless file with {len(first)} columns, "
                     f"expected 3 (real) or 4 (simulated)")
        lines = ["\t".join(names)] + lines

    rows = list(csv.DictReader(lines, delimiter="\t"))
    if not rows:
        sys.exit(f"{path}: no data rows")

    head = set(rows[0])
    if {"min_kmers", "called", "on_W"} <= head:
        kind = "real"
        thr = [int(r["min_kmers"]) for r in rows]
        called = [int(r["called"]) for r in rows]
        hit = [int(r["on_W"]) for r in rows]
        miss = [c - h for c, h in zip(called, hit)]
        rec = prec = None
    elif {"threshold", "called", "true_W"} <= head:
        kind = "sim"
        thr = [int(r["threshold"]) for r in rows]
        called = [int(r["called"]) for r in rows]
        hit = [int(r["true_W"]) for r in rows]
        if "false_pos" in head:
            miss = [int(r["false_pos"]) for r in rows]
        else:
            miss = [c - h for c, h in zip(called, hit)]
        nw = max(hit) if max(hit) else 1
        rec = [float(r["recall"]) for r in rows] if "recall" in head \
            else [h / nw for h in hit]
        prec = [float(r["precision"]) for r in rows] if "precision" in head \
            else [(h / c if c else 0.0) for c, h in zip(called, hit)]
    else:
        sys.exit(f"{path}: unrecognised header {sorted(head)}")

    # A rung nothing cleared carries no information: it would put a zero on a
    # log axis and make the agreement percentage 0/0, which reads as 0% rather
    # than undefined. Dropped, and said out loud rather than silently.
    keep = [i for i, c in enumerate(called) if c > 0]
    if len(keep) < len(called):
        dropped = [thr[i] for i in range(len(thr)) if i not in keep]
        print(f"{path}: no reads called at {', '.join(map(str, dropped))}; "
              f"those rungs are left off the figure", file=sys.stderr)
        thr = [thr[i] for i in keep]; called = [called[i] for i in keep]
        hit = [hit[i] for i in keep]; miss = [miss[i] for i in keep]
        if rec: rec = [rec[i] for i in keep]
        if prec: prec = [prec[i] for i in keep]

    if xmax and max(thr) > xmax:
        keep = [i for i, t in enumerate(thr) if t <= xmax]
        print(f"{path}: drawing up to {int(xmax)}; rungs above it are in the "
              f"table but not on the figure", file=sys.stderr)
        thr = [thr[i] for i in keep]; called = [called[i] for i in keep]
        hit = [hit[i] for i in keep]; miss = [miss[i] for i in keep]
        if rec: rec = [rec[i] for i in keep]
        if prec: prec = [prec[i] for i in keep]

    order = sorted(range(len(thr)), key=lambda i: thr[i])
    pick = lambda xs: [xs[i] for i in order] if xs else None
    thr, called, hit, miss = pick(thr), pick(called), pick(hit), pick(miss)

    # The sets are nested: a read clearing a higher threshold cleared every
    # lower one, so all three counts must fall as the threshold rises. If one
    # climbs, the table was not built by a single nested sweep, and the marginal
    # trade below it would be meaningless. On a log axis a negative bar simply
    # disappears, so this has to be caught here rather than drawn.
    for name, series in (("called", called), ("on target", hit), ("off target", miss)):
        for i in range(1, len(series)):
            if series[i] > series[i - 1]:
                sys.exit(
                    f"{path}: {name} rises from {series[i-1]:,} to {series[i]:,} "
                    f"between thresholds {thr[i-1]} and {thr[i]}. The sweep must "
                    f"be nested, so this table is wrong or was assembled from "
                    f"separate runs."
                )

    return thr, called, hit, miss, pick(rec), pick(prec), kind


def trade(thr, hit, miss):
    """Off-target removed per on-target lost, for each consecutive step."""
    out = []
    for i in range(1, len(thr)):
        d_miss = miss[i - 1] - miss[i]
        d_hit = hit[i - 1] - hit[i]
        ratio = (d_miss / d_hit) if d_hit > 0 else None
        out.append((f"{thr[i-1]}→{thr[i]}", d_miss, d_hit, ratio))
    return out


def thousands(v, _):
    return f"{int(v):,}" if v >= 1 else f"{v:g}"


HEADROOM = 0.76     # top panel: data below this fraction, threshold labels above
LEGEND_W = 1.45     # inches, the column to the right of the panels
LEGEND_WRAP = 18    # characters per legend line


def row_legend(lax, row, fontsize):
    """One legend per row, in its own column to the right of the panels.

    Changed on 30 Oct. Each panel used to carry its own legend inside the axes
    at loc="best", without a frame. For the mori sets "best" found a clear
    corner. For the mandarina set the curves run corner to corner, there is no
    clear corner, and the legend was written over the lines, which showed
    through it. A frame would have hidden the data instead, so the legend has
    left the axes.

    The entries are the same in every column of a row; only the colour, which
    gives the dataset, differs. So each entry shows one short line per colour
    it appears in, blue and orange where the row has both datasets.
    """
    order, by_label = [], {}
    for ax in row:
        for h, lab in zip(*ax.get_legend_handles_labels()):
            if lab not in by_label:
                order.append(lab)
                by_label[lab] = []
            colours = [x.get_color() for x in by_label[lab]]
            if h.get_color() not in colours:
                by_label[lab].append(h)
    if not order:
        return
    lax.legend([tuple(by_label[lab]) for lab in order],
               [textwrap.fill(lab, LEGEND_WRAP) for lab in order],
               handler_map={tuple: HandlerTuple(ndivide=None, pad=0.4)},
               handlelength=2.6, fontsize=fontsize, frameon=False,
               loc="center left", bbox_to_anchor=(0.0, 0.5),
               labelspacing=0.9, borderaxespad=0.0)


def style(ax, title=None, xlabel=None, ylabel=None):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(RULE)
    ax.tick_params(colors=INK2, labelsize=8.5, length=3)
    ax.grid(True, axis="y", color=RULE, lw=0.6, alpha=0.8)
    ax.set_axisbelow(True)
    if title:
        ax.set_title(title, fontsize=10.5, color=INK, pad=7, loc="left")
    if xlabel:
        ax.set_xlabel(xlabel, fontsize=9, color=INK2)
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=9, color=INK2)


# Legend wording, in the terms the write-up uses (Jamie, 29 Oct). Changed on
# 2 Nov from "called", "on the assembled W" / "truly from the W", "elsewhere",
# "none left, exactly zero", "on-W reads kept, relative to 20" and "called
# reads on the assembled W". On 7 Dec the real-read bottom row became recall
# and precision, against the reads aligned to the W, so it takes the same two
# labels as the simulated one.
LABELS = {
    "real": {"called": "Total classified W", "hit": "Aligned to W",
             "miss": "Aligned off W", "zero": "Zero reads",
             "recall": "Recall", "precision": "Precision"},
    "sim":  {"called": "Total classified W", "hit": "True W",
             "miss": "Not W", "zero": "Zero reads",
             "recall": "Recall", "precision": "Precision"},
}


def panel_retention(ax, thr, called, hit, miss, colour, title, lab, marks):
    # A log axis cannot show zero, so a series reaching zero simply stops and
    # reads as missing data, when for the off-target series it means none left,
    # the best possible outcome. Zeros are drawn at a floor as hollow markers.
    pos = [v for v in called + hit + miss if v > 0]
    floor = max(min(pos) / 3.0, 0.3) if pos else 0.3

    ax.plot(thr, called, fmt("o"), color=colour, lw=1.8, ms=4, label=lab["called"])
    ax.plot(thr, hit, fmt("s"), color=colour, lw=1.4, ms=3.5, alpha=0.5,
            label=lab["hit"])
    ax.plot(thr, [v if v > 0 else floor for v in miss], fmt("^"),
            color=GREY, lw=1.4, ms=3.5, label=lab["miss"])
    zx = [t for t, v in zip(thr, miss) if v == 0]
    if zx:
        ax.plot(zx, [floor] * len(zx), "^", mfc="white", mec=GREY, mew=1.2,
                ms=5.5, ls="none", label=lab["zero"])
    ax.set_xscale("log")
    ax.set_yscale("log")
    # Decade ticks only. The default fills the gaps with 2x10^3, 6x10^3 and so
    # on, which reads as noise on a panel this size.
    ax.yaxis.set_major_locator(LogLocator(base=10.0))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_major_formatter(FuncFormatter(thousands))
    # Inside the top of the panel. Above the axes it lands on the panel title,
    # along the bottom on the legend, and at mid height it lands on the legend
    # again once the panels are shrunk for a document. The top strip is clear
    # in every case because the series all start below their own maximum.
    mark_label(ax, marks)
    style(ax, title, "minimum matching 31-mers", "reads")


def panel_trade(ax, steps, colour, title, ylabel, marks):
    labels = [s[0] for s in steps]
    vals = [s[3] for s in steps]
    xs = list(range(len(labels)))
    # Only the steps that land on a delivered threshold are coloured. Colouring
    # every bar above break-even picks out 150->200 and 200->300 on p50T, which
    # clear the line on a few dozen reads and are not the argument.
    ends = {f"\u2192{m}" for m in marks}
    cols = [colour if any(lab.endswith(e) for e in ends) else GREY for lab in labels]
    if CLEAN:                  # no threshold is singled out, so none is coloured
        cols = [colour] * len(labels)

    # Three cases, and on a log axis two of them both render as no bar while
    # meaning opposite things: None is an infinite ratio, a step that cost no
    # true W read at all, and 0.0 is a step that removed nothing. Drawn
    # explicitly rather than left as gaps a reader will take for missing data.
    pos = [v for v in vals if v not in (None, 0.0)]
    lo = min(min(pos) / 6.0, 0.5) if pos else 0.01
    hi = max(max(pos) * 6.0, 2.0) if pos else 100.0
    ax.set_yscale("log")
    ax.set_ylim(lo, hi)

    for x, v, c in zip(xs, vals, cols):
        if v is None:                    # no true W read lost: ratio infinite
            ax.bar(x, hi, bottom=lo, color=c, width=0.68, alpha=0.30)
            ax.annotate("∞", xy=(x, hi), xytext=(0, -12),
                        textcoords="offset points", fontsize=10, color=INK2,
                        ha="center", va="top", clip_on=True)
        elif v == 0.0:                   # removed nothing, at whatever cost
            ax.plot([x - 0.34, x + 0.34], [lo * 1.3, lo * 1.3],
                    color=c, lw=2.2, solid_capstyle="butt")
            ax.annotate("0", xy=(x, lo * 1.3), xytext=(0, 3),
                        textcoords="offset points", fontsize=7.5, color=INK2,
                        ha="center", va="bottom", clip_on=True)
        else:
            ax.bar(x, v, color=c, width=0.68)

    ax.axhline(1.0, color=INK, lw=1.0, ls=(0, (4, 3)), alpha=0.8)
    # Inside the axes and clipped. At x=1.0 and unclipped it is drawn over the
    # neighbouring panel, which is why that panel appeared to have two labels.
    # Just outside the right edge of the axes, on two lines, level with the
    # line it names. Inside the axes it met either the value labels of the bars
    # that clear break-even or the bars below it once the ladder had rungs
    # every 10; on one line outside, it reached the neighbouring panel.
    ax.annotate("break\neven", xy=(1.0, 1.0), xycoords=("axes fraction", "data"),
                xytext=(3, 0), textcoords="offset points",
                fontsize=7.5, color=INK2, ha="left", va="center",
                linespacing=1.0, annotation_clip=False)
    ax.set_xticks(list(xs))
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    chosen = {i for i, lab in enumerate(labels) if any(lab.endswith(e) for e in ends)}
    for x, v in zip(xs, vals):
        # Label the steps that matter: those that still pay for themselves, and
        # the one that lands on the chosen threshold. Below break-even the bars
        # crowd and the exact figure carries nothing the axis does not.
        if v is None or v == 0.0 or (v < 1.0 and x not in chosen):
            continue
        # Rotated. Horizontally these collide as soon as the panels are shrunk
        # for a document, and a clipped number is worse than none. With the
        # text rotated, ha is along the text, so "left" starts it at the top of
        # the bar; "center" had half of it, and its white box, over the bar.
        ax.annotate(f"{v:.3g}" if v < 100 else f"{v:.0f}",
                    xy=(x, v), xytext=(0, 3), textcoords="offset points",
                    fontsize=7.5, color=INK2, ha="left", va="center",
                    rotation=90, rotation_mode="anchor",
                    bbox=dict(boxstyle="square,pad=0.12", fc="white", ec="none"))
    style(ax, title, "step", ylabel)
    ax.grid(False, axis="x")


def panel_accuracy(ax, thr, rec, prec, colour, title, marks, lab):
    ax.plot(thr, [100 * v for v in rec], fmt("o"), color=colour, lw=1.8, ms=4,
            label=lab["recall"])
    ax.plot(thr, [100 * v for v in prec], fmt("s"), color=GREY, lw=1.6, ms=3.5,
            label=lab["precision"])
    ax.set_xscale("log")
    ax.set_ylim(0, 102)
    for m in marks:
        ax.axvline(m, color=INK, lw=1.0, ls=(0, (4, 3)), alpha=0.7)
    style(ax, title, "minimum matching 31-mers", "per cent")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kind", choices=["real", "sim"], required=True)
    ap.add_argument("--sweep", action="append", required=True,
                    metavar="LABEL=PATH",
                    help="repeat once per dataset, e.g. p50T=sweep_p50T.tsv")
    ap.add_argument("--out", default="fig_threshold")
    ap.add_argument("--mark", action="append", default=[], metavar="DATASET=T[,T]",
                    help="delivered thresholds to mark, once per dataset, e.g. "
                         "p50ma=30,50. Applies to every panel whose label starts "
                         f"with that dataset. Without any, {CHOSEN} is marked.")
    ap.add_argument("--clean", action="store_true",
                    help="the curves alone: no point markers and no threshold "
                         "lines, labels or highlighted bars. The hollow markers "
                         "for exact zeros stay, because without them a zero on "
                         "the log axis reads as a small count.")
    ap.add_argument("--w-total", action="append", default=[], metavar="DATASET=N",
                    help="--kind real only, once per dataset: how many reads of "
                         "the whole dataset have their primary alignment on the "
                         "assembled W (46_real_W_truth.sh). Recall is the "
                         "W-aligned reads called over this.")
    ap.add_argument("--title", default="",
                    help="a short title for the figure; none by default")
    ap.add_argument("--panel", default="4.6x3.3", metavar="WxH",
                    help="inches per panel. The default suits a screen. For a "
                         "document use something smaller, e.g. 3.3x2.6: the "
                         "font sizes are fixed in points, so a smaller figure "
                         "scaled to the same page width has larger type.")
    ap.add_argument("--xmax", type=float, default=1000.0,
                    help="highest rung to draw; 0 for all. The long tail past "
                         "1000 was swept to measure per-read density without "
                         "hitting a ceiling, and it belongs in the tables. On "
                         "the figure it adds a run of zeros and, worse, a last "
                         "point computed from a couple of dozen reads that "
                         "looks like a trend.")
    args = ap.parse_args()
    global CLEAN
    CLEAN = args.clean

    data = []
    for spec in args.sweep:
        if "=" not in spec:
            sys.exit(f"--sweep needs LABEL=PATH, got {spec!r}")
        label, path = spec.split("=", 1)
        data.append((label.strip(), *read_sweep(path.strip(), args.xmax)))

    marks = {}
    for spec in args.mark:
        if "=" not in spec:
            sys.exit(f"--mark needs DATASET=T[,T], got {spec!r}")
        ds, ts = spec.split("=", 1)
        marks[ds.strip()] = sorted(int(t) for t in ts.split(",") if t.strip())
    for label, thr, *_ in data:
        for m in marks.get(label.split()[0], []):
            if m not in thr:
                sys.exit(f"{label}: the sweep has no rung at the marked threshold {m}; "
                         f"rerun it on a ladder that includes {m}")

    w_total = {}
    for spec in args.w_total:
        ds, _, n = spec.partition("=")
        if not n.strip().isdigit() or int(n) <= 0:
            sys.exit(f"--w-total needs DATASET=N with N a positive count, got {spec!r}")
        w_total[ds.strip()] = int(n)
    if args.kind == "sim" and w_total:
        sys.exit("--w-total is for real reads; simulated sweeps carry their own recall")
    if args.kind == "real":
        filled = []
        for label, thr, called, hit, miss, rec, prec, k in data:
            n = w_total.get(label.split()[0])
            if n is None:
                sys.exit(f"{label}: give --w-total {label.split()[0]}=N for its recall")
            if max(hit) > n:
                sys.exit(f"{label}: the sweep calls {max(hit):,} W-aligned reads, more "
                         f"than the {n:,} given as the whole dataset's")
            rec = [h / n for h in hit]
            prec = [(h / c if c else 0.0) for c, h in zip(called, hit)]
            filled.append((label, thr, called, hit, miss, rec, prec, k))
        data = filled

    kinds = {d[-1] for d in data}
    if len(kinds) > 1:
        sys.exit("do not mix real and simulated tables in one figure: "
                 "the y axes mean different things")
    if kinds != {args.kind}:
        sys.exit(f"--kind {args.kind} but the tables look like {kinds.pop()}")

    nrow = 3   # both kinds: the third row differs in what it can honestly show
    ncol = len(data)
    pw, ph = (float(v) for v in args.panel.lower().split("x"))
    # One extra, narrower column on the right holds each row's legend, so the
    # panels stay the same width as each other and nothing is drawn over data.
    fig, grid = plt.subplots(nrow, ncol + 1, figsize=(pw * ncol + LEGEND_W, ph * nrow),
                             squeeze=False,
                             gridspec_kw={"width_ratios": [pw] * ncol + [LEGEND_W]})
    axes = [row[:ncol] for row in grid]
    for row in grid:
        row[ncol].axis("off")
    fig.patch.set_facecolor("white")

    for j, (label, thr, called, hit, miss, rec, prec, _k) in enumerate(data):
        colour = colour_for(label, j)
        mk = [] if args.clean else marks.get(label.split()[0], [CHOSEN] if not marks else [])
        steps = trade(thr, hit, miss)

        lab = LABELS[args.kind]
        panel_retention(axes[0][j], thr, called, hit, miss, colour, label,
                        lab, mk)
        ylab = "off-W removed per on-W lost" if args.kind == "real" \
            else "false positives removed per true W lost"
        panel_trade(axes[1][j], steps, colour, "", ylab if j == 0 else "", mk)
        panel_accuracy(axes[2][j], thr, rec, prec, colour, "", mk, lab)

    for i in range(nrow):
        row_legend(grid[i][ncol], axes[i], 8)

    # Wrapped to the width of the panels. On a one-column figure an unwrapped
    # title runs past the panel and the saved image grows a blank margin.
    # A species name is never split across lines.
    if args.title:
        title = textwrap.fill(args.title.replace("B. ", "B.\u00a0"), width=max(30, int(pw * ncol * 11)))
        fig.suptitle(title, fontsize=12.5, color=INK,
                     x=0.012, ha="left", y=0.995)
        fig.tight_layout(rect=(0, 0, 1, 0.97))
    else:
        fig.tight_layout()

    for ext in ("png", "pdf"):
        path = f"{args.out}.{ext}"
        fig.savefig(path, dpi=300 if ext == "png" else None,
                    bbox_inches="tight", facecolor="white")
        print("wrote", path)

    # The numbers behind the bars, printed so the figure can be checked against
    # the table rather than taken on trust.
    for label, thr, called, hit, miss, rec, prec, _k in data:
        print(f"\n{label}")
        print(f"  {'step':>12}  {'off_removed':>12}  {'on_lost':>8}  {'ratio':>8}")
        for name, d_miss, d_hit, ratio in trade(thr, hit, miss):
            r = "inf" if ratio is None else f"{ratio:.2f}"
            print(f"  {name:>12}  {d_miss:>12,}  {d_hit:>8,}  {r:>8}")
        n = w_total.get(label.split()[0])
        print(f"  {'threshold':>12}  {'recall':>8}  {'precision':>9}"
              + (f"   (recall against {n:,} reads aligned to the W)" if n else ""))
        for t, q, p in zip(thr, rec, prec):
            print(f"  {t:>12}  {100 * q:>7.1f}%  {100 * p:>8.1f}%")


if __name__ == "__main__":
    main()
