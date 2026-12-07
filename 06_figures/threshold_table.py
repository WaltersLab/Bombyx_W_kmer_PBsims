#!/usr/bin/env python3
"""One table of every threshold result behind the figures.

Run from the root of the repo:

    python3 06_figures/threshold_table.py

It reads only files already in the repo:

  results/sim/<dataset>_<simulator>[_<set>]_sweep.tsv
        reads called, true W, false calls, recall, precision and F1 at every
        threshold, for each simulator (PBSIM3, Badread)
  results/real/<dataset>[_<set>]_sweep.tsv
        headerless: threshold, reads called, reads whose primary alignment is
        on the assembled W
  results/real/<dataset>_W_truth.tsv
        how many reads of the whole real dataset have their primary alignment
        on the assembled W, from 46_real_W_truth.sh. On the real reads those
        reads stand in for the truth the simulations have (Jamie, 7 Dec), so
        recall, false negatives, total errors and F1 can be given for them too
  results/deliverables/README.md
        the delivered thresholds and the results table they are checked
        against
  figures/deliverables/figure_numbers.txt
        the number of PBSIM3 W reads per dataset, as plot_accuracy.py counted
        it in the truth table; every PBSIM3 sweep on that dataset has to fit
        it. Every kmer set was called on the same simulated reads, so all the
        sweeps of one dataset and simulator also have to fit one number

The 3-of-6 B. mori set (mori_f3) has no set name in its file names; the other
two sets do. And writes:

  results/threshold_table.tsv   one row per set, dataset, source and threshold
  results/threshold_table.md    the same, laid out to read, with a summary of
                                where each selection rule lands

A W read is a read simulated from the assembled W, or, for the real reads, a
read whose primary alignment is on it. Then, at each threshold, true_pos is
the W reads called, false_pos the other reads called, false_neg the W reads not
called and total_errors false_pos + false_neg. For each step up the threshold
ladder (from the threshold before to this one):

  ratio         false positives removed per true positive lost. Above 1, the
                step removes more wrong calls than right ones.
  extra_errors  how many more reads are misclassified than at that run's best
                threshold, and that as a share of its W reads.

Selection rules reported in the summary:

  break-even    keep raising the threshold while each step removes more wrong
                calls than right ones; stop before the first step that does
                not. This is the same as fewest errors whenever the error
                curve has a single minimum; the table shows both, so any
                difference is visible.
  fewest errors the threshold with the lowest total_errors
  best F1       the threshold with the highest F1

Every check below stops the run if it fails, so the table cannot disagree
with the files it was built from or with the delivered results.
"""
import argparse
import csv
import math
import re
import sys
from pathlib import Path

SETS = [("mori_f3", "B. mori, at least 3 of 6 females", ["p50T", "p50ma"]),
        ("mori_f6", "B. mori, all 6 females", ["p50T", "p50ma"]),
        ("mandarina_7M_f6", "B. mandarina, all 6 females", ["p50ma"])]
SIMS = [("pbsim3", "PBSIM3"), ("badread", "Badread")]
SHOW_MAX = 1000          # the figures stop at 1000; the TSV keeps every rung
RULE_THRESHOLDS = (30, 50, 70)


def fail(msg):
    sys.exit(f"threshold_table.py: {msg}")


# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------
def sweep_path(root, kind, ds, sim, st):
    suffix = "" if st == "mori_f3" else f"_{st}"
    if kind == "sim":
        return root / "results" / "sim" / f"{ds}_{sim}{suffix}_sweep.tsv"
    return root / "results" / "real" / f"{ds}{suffix}_sweep.tsv"


def read_sim(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    need = ("threshold", "called", "true_W", "false_pos", "recall", "precision", "F1")
    if not rows or any(c not in rows[0] for c in need):
        fail(f"{path}: expected columns {', '.join(need)}")
    out = []
    for r in rows:
        t, c, w, f = (int(r[k]) for k in ("threshold", "called", "true_W", "false_pos"))
        out.append({"threshold": t, "called": c, "W": w, "not_W": f,
                    "recall": float(r["recall"]), "precision": float(r["precision"]),
                    "F1": float(r["F1"])})
    return out


def read_real(path):
    lines = [l.split("\t") for l in path.read_text().splitlines() if l.strip()]
    if not lines:
        fail(f"{path}: empty")
    if not all(tok.strip().isdigit() for tok in lines[0]):
        lines = lines[1:]                 # a header, if one is ever added
    out = []
    for f in lines:
        if len(f) != 3 or not all(tok.strip().isdigit() for tok in f):
            fail(f"{path}: expected three integer columns, got {f}")
        t, c, w = (int(x) for x in f)
        out.append({"threshold": t, "called": c, "W": w, "not_W": c - w})
    return out


def read_real_truth(root, ds):
    """Reads of the whole real dataset with their primary alignment on the
    assembled W, as 46_real_W_truth.sh counted them."""
    path = root / "results" / "real" / f"{ds}_W_truth.tsv"
    if not path.is_file():
        fail(f"missing {path}; it is Partition/{ds}_W_truth/W_truth.tsv from 46_real_W_truth.sh")
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    need = ("dataset", "reads", "on_W", "elsewhere", "unmapped")
    if len(rows) != 1 or any(c not in rows[0] for c in need):
        fail(f"{path}: expected one row with {', '.join(need)}")
    r = rows[0]
    if r["dataset"] != ds:
        fail(f"{path} is for {r['dataset']}, not {ds}")
    n, w, o, u = (int(r[k]) for k in ("reads", "on_W", "elsewhere", "unmapped"))
    if w + o + u != n or w <= 0:
        fail(f"{path}: on_W, elsewhere and unmapped do not add up to the reads")
    return w


# ---------------------------------------------------------------------------
# Checks on each sweep
# ---------------------------------------------------------------------------
def check_common(path, rows):
    thr = [r["threshold"] for r in rows]
    if thr != sorted(set(thr)):
        fail(f"{path}: thresholds are not strictly increasing")
    for a, b in zip(rows, rows[1:]):
        if b["called"] > a["called"] or b["W"] > a["W"] or b["not_W"] > a["not_W"]:
            fail(f"{path}: counts rise from {a['threshold']} to {b['threshold']}; "
                 f"a higher threshold can only call a subset")
    for r in rows:
        if not 0 <= r["W"] <= r["called"] or r["not_W"] != r["called"] - r["W"]:
            fail(f"{path}: counts at {r['threshold']} do not add up")


ROUND_TOL = 0.5e-4 + 1e-9   # four decimals: off by at most half the last place


def check_sim(path, rows):
    """precision must follow from the counts, and F1 from recall and precision."""
    if max(r["W"] for r in rows) == 0:
        fail(f"{path}: no W reads called at any threshold")
    for r in rows:
        if r["called"] and abs(r["W"] / r["called"] - r["precision"]) > ROUND_TOL:
            fail(f"{path}: precision at {r['threshold']} does not match the counts")
        p, q = r["precision"], r["recall"]
        f1 = 2 * p * q / (p + q) if p + q else 0.0
        if abs(f1 - r["F1"]) > 2e-4:
            fail(f"{path}: F1 at {r['threshold']} does not follow from recall and precision")


def w_total_range(path, rows):
    """The whole numbers of simulated W reads that fit the recall at every
    threshold. Recall is printed to four decimals, so one threshold on its own
    can put the total one or two reads out; all of them together close in on
    it. Returns (lowest, highest) and stops if no number fits them all."""
    lo, lo_at = max(r["W"] for r in rows), "the counts"
    hi, hi_at = float("inf"), None
    for r in rows:
        q, t = r["recall"], r["threshold"]
        if r["W"] == 0:
            if q > ROUND_TOL:
                fail(f"{path}: recall at {t} is {q} with no W reads called")
            continue
        a = math.ceil(r["W"] / (q + ROUND_TOL))
        if a > lo:
            lo, lo_at = a, f"the recall at {t}"
        if q > ROUND_TOL:
            b = math.floor(r["W"] / (q - ROUND_TOL))
            if b < hi:
                hi, hi_at = b, f"the recall at {t}"
    if lo > hi:
        fail(f"{path}: no single number of W reads fits the recall at every "
             f"threshold ({lo_at} needs at least {lo:,}, {hi_at} at most {hi:,})")
    return lo, hi


# ---------------------------------------------------------------------------
# Derived columns and rules
# ---------------------------------------------------------------------------
def add_steps(rows):
    prev = None
    for r in rows:
        if prev is None:
            r["not_W_removed"] = r["W_lost"] = r["ratio"] = None
        else:
            rem, lost = prev["not_W"] - r["not_W"], prev["W"] - r["W"]
            r["not_W_removed"], r["W_lost"] = rem, lost
            r["ratio"] = (rem / lost) if lost else (float("inf") if rem else None)
        prev = r


def break_even(rows):
    """The last threshold before the first step that removes fewer wrong
    calls than right ones. Ties (equal numbers) keep going."""
    for r in rows[1:]:
        if r["not_W_removed"] < r["W_lost"]:
            return rows[rows.index(r) - 1]["threshold"]
    return rows[-1]["threshold"]


def add_real_scores(path, rows, w_total):
    """Recall, precision and F1 for the real reads, with the reads aligned to
    the W standing in for the true W reads. Every W-aligned read the sweep
    called is one of the dataset's W-aligned reads, so the total cannot be
    smaller than the most the sweep ever called."""
    if max(r["W"] for r in rows) > w_total:
        fail(f"{path}: the sweep calls more W-aligned reads than the whole "
             f"dataset has ({w_total:,})")
    for r in rows:
        q = r["W"] / w_total
        p = r["W"] / r["called"] if r["called"] else 0.0
        r["recall"], r["precision"] = q, p
        r["F1"] = 2 * p * q / (p + q) if p + q else 0.0


def add_errors(rows, w_total):
    """total_errors = false negatives (W reads not called) + false positives."""
    for r in rows:
        r["W_truth"] = w_total
        r["false_neg"] = w_total - r["W"]
        r["total_errors"] = r["false_neg"] + r["not_W"]
    low = min(r["total_errors"] for r in rows)
    for r in rows:
        r["extra_errors"] = r["total_errors"] - low
        r["extra_errors_pct"] = 100 * r["extra_errors"] / w_total
    return [r["threshold"] for r in rows if r["total_errors"] == low]


# ---------------------------------------------------------------------------
# Cross-checks against the delivered results
# ---------------------------------------------------------------------------
def readme_results(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    try:
        i = next(k for k, l in enumerate(lines) if l.startswith("| reads | set | threshold"))
    except StopIteration:
        fail(f"{path}: no results table")
    out = []
    for l in lines[i + 2:]:
        if not l.startswith("|"):
            break
        out.append([c.strip() for c in l.strip("|").split("|")])
    if not out or any(len(r) != 9 for r in out):
        fail(f"{path}: the results table is not nine columns wide")
    return out


def pct(x):
    return f"{100 * x:.1f}%"


def cross_check_readme(results, data):
    for ds, st, t, rp, pp, rb, pb, called, onw in results:
        t = int(t)
        for sim, rec, prec in (("pbsim3", rp, pp), ("badread", rb, pb)):
            r = next((r for r in data[(st, ds, sim)] if r["threshold"] == t), None)
            if r is None or (pct(r["recall"]), pct(r["precision"])) != (rec, prec):
                fail(f"README gives {ds} {st} {sim} at {t} as {rec} / {prec}; "
                     f"the sweep does not")
        r = next((r for r in data[(st, ds, "real")] if r["threshold"] == t), None)
        if r is None or f"{r['called']:,}" != called or pct(r["W"] / r["called"]) != onw:
            fail(f"README gives {ds} {st} real at {t} as {called} called, {onw} on W; "
                 f"the sweep does not")


def truth_w_reads(path):
    """The PBSIM3 W reads per dataset, as plot_accuracy.py counted them in the
    truth table and printed them to figure_numbers.txt."""
    seen = {}
    for m in re.finditer(r"^(p50\w+)\s+([\d,]+)\s+[\d,]+\s+[\d,]+\s+[\d.]+%\s+[\d.]+%\s*$",
                         path.read_text(), re.M):
        seen.setdefault(m.group(1), set()).add(int(m.group(2).replace(",", "")))
    for ds, ns in seen.items():
        if len(ns) != 1:
            fail(f"{path}: more than one W read count for {ds}: {sorted(ns)}")
    return {ds: ns.pop() for ds, ns in seen.items()}


def resolve_w_totals(ranges, truth):
    """Every kmer set was called on the same simulated reads, so each dataset
    and simulator has one number of W reads. It has to fit every sweep on those
    reads. For PBSIM3 it also has to be the number in the truth table, and that
    is the number used; for Badread the sweeps must pin it to one number."""
    out = {}
    for (ds, sim), fits in ranges.items():
        lo = max(f[1] for f in fits)
        hi = min(f[2] for f in fits)
        each = "; ".join(f"{st} fits {a:,} to {b:,}" for st, a, b in fits)
        if lo > hi:
            fail(f"{ds} {sim}: the kmer sets disagree on how many W reads were "
                 f"simulated ({each})")
        if sim == "pbsim3":
            n = truth.get(ds)
            if n is None:
                fail(f"figure_numbers.txt has no W read count for {ds}")
            if not lo <= n <= hi:
                fail(f"{ds} PBSIM3: the truth table has {n:,} W reads, but the "
                     f"sweeps fit {lo:,} to {hi:,} ({each})")
        else:
            if lo != hi:
                fail(f"{ds} {sim}: the sweeps fit anywhere from {lo:,} to {hi:,} "
                     f"W reads, so the total cannot be pinned down ({each})")
            n = lo
        out[(ds, sim)] = n
    return out


# ---------------------------------------------------------------------------
# Writing
# ---------------------------------------------------------------------------
def fmt_ratio(x):
    if x is None:
        return ""
    if x == float("inf"):
        return "∞"
    if x >= 100:
        return f"{x:,.0f}"
    return f"{x:.1f}" if x >= 10 else f"{x:.2f}"


# The TSV's columns, in the order Jamie laid them out on 7 Dec, with what each
# holds. The same list is written into the readable table as its key, so the
# two cannot describe the columns differently.
TSV_COLUMNS = [
    ("set", "the kmer set: mori_f3 (B. mori, at least 3 of 6 females), mori_f6 "
            "(B. mori, all 6) or mandarina_7M_f6 (B. mandarina, all 6)"),
    ("dataset", "the HiFi dataset and its assembly: p50T or p50ma"),
    ("source", "pbsim3 or badread for simulated reads, real for the empirical ones"),
    ("W_truth", "the W reads in the whole dataset: reads simulated from the "
                "assembled W, or, for real reads, reads whose primary alignment "
                "is on it"),
    ("threshold", "the minimum number of a read's 31-mers that must be in the set "
                  "for the read to be classified W"),
    ("delivered", "yes where a FASTA of the reads classified W at this threshold "
                  "is delivered"),
    ("called", "reads classified W (positives)"),
    ("true_pos", "W reads classified W"),
    ("false_pos", "other reads classified W"),
    ("false_neg", "W reads not classified W: W_truth - true_pos"),
    ("total_errors", "false_pos + false_neg"),
    ("recall", "true_pos / W_truth"),
    ("precision", "true_pos / called"),
    ("F1", "2 x precision x recall / (precision + recall)"),
    ("false_pos_removed", "false positives removed by the step up from the "
                          "threshold before"),
    ("true_pos_lost", "true positives lost by that step"),
    ("ratio", "false_pos_removed / true_pos_lost; above 1 the step removed more "
              "wrong calls than right ones, and inf is a step that lost no true "
              "positive"),
    ("extra_errors", "total_errors minus the lowest total_errors of that set, "
                     "dataset and source"),
    ("extra_errors_pct_of_W", "extra_errors as a percentage of W_truth"),
]


def write_tsv(path, data, delivered):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow([c for c, _ in TSV_COLUMNS])
        for (st, ds, src), rows in data.items():
            for r in rows:
                ratio = r["ratio"]
                w.writerow([
                    st, ds, src, r["W_truth"], r["threshold"],
                    "yes" if r["threshold"] in delivered.get((st, ds), ()) else "",
                    r["called"], r["W"], r["not_W"], r["false_neg"], r["total_errors"],
                    f"{r['recall']:.4f}", f"{r['precision']:.4f}", f"{r['F1']:.4f}",
                    "" if r["not_W_removed"] is None else r["not_W_removed"],
                    "" if r["W_lost"] is None else r["W_lost"],
                    "" if ratio is None else ("inf" if ratio == float("inf") else f"{ratio:.4f}"),
                    r["extra_errors"], f"{r['extra_errors_pct']:.2f}",
                ])


def italic(label):
    return label.replace("B. mori", "*B. mori*").replace("B. mandarina", "*B. mandarina*")


SOURCE_NAMES = dict(SIMS, real="Empirical")


def write_md(path, data, rules, delivered):
    L = []
    L.append("# Threshold table\n")
    L.append("Every number behind the threshold figures, in one place: each kmer "
             "set on each HiFi dataset, for the reads simulated with PBSIM3 and "
             "Badread and for the empirical reads, at every threshold from the "
             "lowest tested up to 1000. Delivered thresholds are in bold. The "
             "full table, with every rung, is `threshold_table.tsv` next to this "
             "file; its columns are described at the end.\n")
    L.append("On the simulated reads, the W reads are the reads simulated from "
             "the assembled W. On the empirical reads nobody knows which reads "
             "came from the W, so the reads whose primary alignment is on the "
             "assembled W stand in for them. That proxy misses W reads from parts "
             "of the W the assembly lacks, which align elsewhere and count here "
             "as false positives. Recall is the share of the W reads that were "
             "classified W, precision the share of reads classified W that are W "
             "reads, and total errors the false positives plus the false "
             "negatives. The ratio is for the step from the previous threshold "
             "to this one: false positives removed per true positive lost. Above "
             "1, raising the threshold to here removed more wrong calls than "
             "right ones.\n")
    L.append("## Where each rule lands\n")
    L.append("Break-even: keep raising the threshold while each step removes "
             "more wrong calls than right ones. Fewest errors: the threshold "
             "with the fewest total errors, counting a false negative and a "
             "false positive equally. Best F1: the highest F1. W reads: the W "
             "reads in the whole dataset, simulated or, for the empirical reads, "
             "aligned to the W. The last three columns give how many more reads "
             "are misclassified at 30, 50 and 70 than at that run's best, and "
             "that as a share of its W reads. The *B. mandarina* set was only "
             "run on p50ma, whose W is *B. mandarina*.\n")
    hdr = ["Set", "Reads", "Source", "W reads", "Break-even", "Fewest errors",
           "Best F1"] + [f"Extra errors at {t}" for t in RULE_THRESHOLDS]
    L.append("| " + " | ".join(hdr) + " |")
    L.append("|" + "---|" * len(hdr))
    for (st, ds, src), rule in rules.items():
        label = italic(next(l for s, l, _ in SETS if s == st))
        rows = {r["threshold"]: r for r in data[(st, ds, src)]}
        extra = []
        for t in RULE_THRESHOLDS:
            r = rows.get(t)
            extra.append("" if r is None else
                         ("best" if r["extra_errors"] == 0 else
                          f"+{r['extra_errors']:,} ({r['extra_errors_pct']:.1f}%)"))
        w_truth = data[(st, ds, src)][0]["W_truth"]
        cells = [label, ds, SOURCE_NAMES[src], f"{w_truth:,}",
                 str(rule["break_even"]), " and ".join(map(str, rule["fewest"])),
                 str(rule["best_f1"])] + extra
        L.append("| " + " | ".join(cells) + " |")
    L.append("")

    for st, label, datasets in SETS:
        L.append(f"## {italic(label)}\n")
        for ds in datasets:
            L.append(f"### {ds}\n")
            for src in [s for s, _ in SIMS] + ["real"]:
                rows = [r for r in data[(st, ds, src)] if r["threshold"] <= SHOW_MAX]
                what = "simulated" if src != "real" else "aligned to the W"
                L.append(f"#### {SOURCE_NAMES[src]}: {rows[0]['W_truth']:,} W reads {what}\n")
                hdr = ["Threshold", "Called", "True pos.", "False pos.", "False neg.",
                       "Total errors", "Recall", "Precision", "F1", "Ratio"]
                L.append("| " + " | ".join(hdr) + " |")
                L.append("|" + "---:|" * len(hdr))
                for r in rows:
                    t = r["threshold"]
                    L.append("| " + " | ".join([
                        f"**{t}**" if t in delivered.get((st, ds), ()) else str(t),
                        f"{r['called']:,}", f"{r['W']:,}", f"{r['not_W']:,}",
                        f"{r['false_neg']:,}", f"{r['total_errors']:,}",
                        pct(r["recall"]), pct(r["precision"]), f"{r['F1']:.3f}",
                        fmt_ratio(r["ratio"])]) + " |")
                L.append("")
    L.append("## Columns of threshold_table.tsv\n")
    L.append("| Column | What it holds |")
    L.append("|---|---|")
    for c, what in TSV_COLUMNS:
        L.append(f"| `{c}` | {what} |")
    L.append("")
    L.append("Built by `06_figures/threshold_table.py` from `results/sim/` and "
             "`results/real/`, and checked against the results table in "
             "`results/deliverables/README.md`.\n")
    path.write_text("\n".join(L), encoding="utf-8")


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".", help="the repo root")
    ap.add_argument("--out", default="results/threshold_table",
                    help="output stem, relative to the root")
    a = ap.parse_args()
    root = Path(a.root)

    data, rules, ranges = {}, {}, {}
    for st, _, datasets in SETS:
        for ds in datasets:
            for src in [s for s, _ in SIMS] + ["real"]:
                kind = "real" if src == "real" else "sim"
                p = sweep_path(root, kind, ds, src, st)
                if not p.is_file():
                    fail(f"missing {p}")
                rows = read_real(p) if kind == "real" else read_sim(p)
                check_common(p, rows)
                add_steps(rows)
                rule = {"break_even": break_even(rows)}
                if kind == "sim":
                    check_sim(p, rows)
                    ranges.setdefault((ds, src), []).append((st, *w_total_range(p, rows)))
                data[(st, ds, src)] = rows
                rules[(st, ds, src)] = rule

    truth = truth_w_reads(root / "figures" / "deliverables" / "figure_numbers.txt")
    w_reads = resolve_w_totals(ranges, truth)
    real_w = {ds: read_real_truth(root, ds) for ds in sorted({d for _, _, ds_ in SETS for d in ds_})}
    for (st, ds, src), rows in data.items():
        if src == "real":
            add_real_scores(sweep_path(root, "real", ds, src, st), rows, real_w[ds])
            n = real_w[ds]
        else:
            n = w_reads[(ds, src)]
        rules[(st, ds, src)]["fewest"] = add_errors(rows, n)
        rules[(st, ds, src)]["best_f1"] = max(rows, key=lambda r: r["F1"])["threshold"]

    readme = root / "results" / "deliverables" / "README.md"
    results = readme_results(readme)
    cross_check_readme(results, data)
    delivered = {}
    for ds, st, t, *_ in results:
        delivered.setdefault((st, ds), set()).add(int(t))

    out = root / a.out
    write_tsv(out.with_suffix(".tsv"), data, delivered)
    write_md(out.with_suffix(".md"), data, rules, delivered)

    print(f"{'set':16} {'reads':6} {'source':8} {'break-even':>10} {'fewest':>8} {'best F1':>8}")
    for (st, ds, src), r in rules.items():
        print(f"{st:16} {ds:6} {src:8} {r['break_even']:>10} "
              f"{' '.join(map(str, r.get('fewest', ['-']))):>8} {r.get('best_f1', '-'):>8}")
    print("simulated W reads: " + "; ".join(
        f"{ds} {dict(SIMS)[sim]} {n:,}" for (ds, sim), n in sorted(w_reads.items())))
    print("real reads aligned to the W: " + "; ".join(f"{ds} {n:,}" for ds, n in sorted(real_w.items())))
    print(f"checked {len(results)} delivered results against the README")
    print(f"wrote {out.with_suffix('.tsv')} and {out.with_suffix('.md')}")


if __name__ == "__main__":
    main()
