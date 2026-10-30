#!/usr/bin/env python3
"""Where each k-mer set sits on the two assembled Ws.

For each set, the share of its 31-mers that an assembly places on its W and
nowhere else in that assembly, for the p50T assembly (B. mori W) and the p50ma
assembly (B. mandarina W). Drawn in the write-up's colours, blue for p50T and
orange for p50ma, which here mean the assemblies those datasets come with.

  --placement SET:ASSEMBLY:W_ONLY:SET_SIZE   once per set and assembly, from
                                            each set's W_validation/partition.tsv
  --out STEM                                writes STEM.png and STEM.pdf

The shares drawn are printed.
"""
import argparse
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE = "#2a78d6", "#eb6834"
INK, INK2, RULE = "#0b0b0b", "#52514e", "#d9d8d4"
ASSEMBLIES = [("p50T_ASM2736675v1", "p50T assembly (B. mori W)", BLUE),
              ("p50ma_ASM3026992v2", "p50ma assembly (B. mandarina W)", ORANGE)]
SET_LABEL = {"mori_f3": "B. mori, 3 of 6 females",
             "mori_f6": "B. mori, all 6 females",
             "mandarina_7M_f6": "B. mandarina, all 6 females"}
SET_ORDER = ["mori_f3", "mori_f6", "mandarina_7M_f6"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--placement", action="append", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    share = {}
    for s in a.placement:
        try:
            st, asm, wonly, size = s.split(":")
            share[(st, asm)] = 100 * int(wonly) / int(size)
        except ValueError:
            sys.exit(f"--placement needs SET:ASSEMBLY:W_ONLY:SET_SIZE, got {s!r}")
    sets = [st for st in SET_ORDER if any(k[0] == st for k in share)]
    for st in sets:
        for asm, _, _ in ASSEMBLIES:
            if (st, asm) not in share:
                sys.exit(f"no placement for {st} on {asm}")

    fig, ax = plt.subplots(figsize=(7.2, 0.95 * len(sets) + 1.1))
    h = 0.36
    for i, st in enumerate(sets):
        y = len(sets) - 1 - i
        for j, (asm, label, colour) in enumerate(ASSEMBLIES):
            v = share[(st, asm)]
            yy = y + (h / 2 + 0.02 if j == 0 else -(h / 2 + 0.02))
            ax.barh(yy, v, height=h, color=colour, label=label if i == 0 else None)
            ax.annotate(f"{v:.1f}%", xy=(v, yy), xytext=(4, 0), textcoords="offset points",
                        fontsize=8.5, color=INK, ha="left", va="center")
            print(f"{st:16} {asm:20} {v:5.1f}%")
    ax.set_yticks(range(len(sets)))
    ax.set_yticklabels([SET_LABEL.get(st, st) for st in reversed(sets)], fontsize=9.5, color=INK)
    ax.set_xlim(0, 100)
    ax.set_xlabel("share of the set placed on that assembly's W and nowhere else in it (per cent)",
                  fontsize=9, color=INK2)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(RULE)
    ax.tick_params(colors=INK2, labelsize=8.5, length=3)
    ax.grid(True, axis="x", color=RULE, lw=0.6, alpha=0.8)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=8.5, loc="upper center",
              bbox_to_anchor=(0.5, -0.32), ncol=2)
    fig.suptitle("Where each k-mer set sits on the two assembled Ws", fontsize=12,
                 color=INK, x=0.012, ha="left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=300 if ext == "png" else None,
                    bbox_inches="tight", facecolor="white")
        print(f"wrote {a.out}.{ext}")


if __name__ == "__main__":
    main()
