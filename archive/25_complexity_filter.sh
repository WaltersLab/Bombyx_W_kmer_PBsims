#!/bin/bash
#SBATCH --job-name=kmer_cplx
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=8:00:00
#SBATCH --output=logs/kmercplx_%j.out
#SBATCH --error=logs/kmercplx_%j.err
#
# 25_complexity_filter.sh
#
# Measures how much of a female-specific k-mer table is low-complexity
# sequence rather than W sequence, and writes a filtered k-mer list.
#
# ---------------------------------------------------------------------------
# Why
#
# The first entries of the real KmerGO2 output on resequencing data were
#
#   ATATAAAAAAAAAAAAAAAAAAAAAAAAACC
#   ATATAAAAAAAAAAAAAAAAAAAAAAAAATG
#
# which are not W sequence. They are a homopolymer tract that a sequencing
# error has lengthened or shortened in one sex and not the other, and every
# distinct error length becomes its own "specific" k-mer. Homopolymer tracts
# occur throughout any genome, so a female-specific table contaminated this
# way is inflated by sequence that is not female-specific at all, and the
# count we would quote is wrong.
#
# The same contamination is expected in the simulated tables, which is why
# this runs against those first: there we can check whether removing it costs
# any recall, because we know which reads are truly W.
#
# ---------------------------------------------------------------------------
# How complexity is measured
#
# Three cheap statistics per k-mer, each catching a different kind of junk:
#
#   max_run    longest run of a single base. Catches poly-A and friends.
#   distinct3  how many different 3-mers the k-mer contains, out of a possible
#              29 for k=31. A random sequence has nearly 29; a dinucleotide
#              repeat such as ATATAT has 2; a homopolymer has 1. This is the
#              most informative of the three because it catches period-2 and
#              period-3 repeats that max_run misses entirely.
#   max_base   the commonest base as a fraction of the k-mer. Catches
#              composition skew that is spread out rather than in one run.
#
# Nothing here is a published complexity measure such as DUST, deliberately.
# DUST was designed for masking long sequences and its score is awkward to
# interpret on a 31 bp window. Three transparent statistics whose thresholds
# can be read off the observed distribution are easier to justify in a methods
# section than one opaque score.
#
# ---------------------------------------------------------------------------
# Output
#
#   complexity_profile.txt   the distributions, and retention at a grid of
#                            thresholds, so the chosen cut is a decision taken
#                            from the data rather than a default
#   kept.kmers               the filtered k-mer list, one per line
#   dropped_examples.txt     200 of the k-mers removed, so the filter can be
#                            eyeballed rather than trusted
#
# The filtered list is in the same format script 22 writes when it dumps a
# table, so 22 can be pointed straight at it with KMER_LIST.
#
# Submit from the project root:
#   sbatch --export=ALL,ASSEMBLY=p50ma_ASM3026992v2,SIMULATOR=pbsim3,MINCOUNT=5 \
#          Kmer/scripts/25_complexity_filter.sh
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ASSEMBLY="${ASSEMBLY:?Set ASSEMBLY, e.g. p50ma_ASM3026992v2}"
SIMULATOR="${SIMULATOR:-pbsim3}"
MINCOUNT="${MINCOUNT:-5}"
K="${K:-31}"

# Chosen cut. The profile is printed whatever these are set to, so a first run
# can leave them alone and a second run can set them from what it showed.
MAX_RUN="${MAX_RUN:-8}"
MIN_DISTINCT3="${MIN_DISTINCT3:-12}"
MAX_BASE="${MAX_BASE:-0.70}"

KMER="${ROOT}/Kmer/results/${ASSEMBLY}/${SIMULATOR}/full"
OUT="${ROOT}/Kmer/results/${ASSEMBLY}/${SIMULATOR}/complexity"
TABLE="${KMER}/female_specific_t${MINCOUNT}"

mkdir -p "${OUT}"
module purge
module load fastk/1.2

echo "assembly  : ${ASSEMBLY}"
echo "simulator : ${SIMULATOR}"
echo "table     : ${TABLE}"
echo "k         : ${K}"
echo "cut       : max_run <= ${MAX_RUN}, distinct3 >= ${MIN_DISTINCT3}, max_base <= ${MAX_BASE}"
echo "output    : ${OUT}"
echo

[[ -s "${TABLE}.ktab" ]] || { echo "Missing table: ${TABLE}.ktab" >&2; exit 1; }

DUMP="${OUT}/female_specific.kmers"
if [[ ! -s "${DUMP}" ]]; then
    echo "Dumping the table ..."
    Tabex -A "${TABLE}" > "${DUMP}"
fi
echo "dumped rows: $(wc -l < "${DUMP}")"
echo

python3 - <<'PYTHON' \
    "${DUMP}" "${OUT}" "${K}" "${MAX_RUN}" "${MIN_DISTINCT3}" "${MAX_BASE}"
import sys
from collections import Counter

dump, out_dir, k, max_run_cut, min_d3_cut, max_base_cut = sys.argv[1:7]
k = int(k); max_run_cut = int(max_run_cut)
min_d3_cut = int(min_d3_cut); max_base_cut = float(max_base_cut)

valid = set("ACGT")


def stats(s):
    """longest single-base run, distinct 3-mers, commonest base fraction"""
    run = best = 1
    for i in range(1, len(s)):
        run = run + 1 if s[i] == s[i - 1] else 1
        if run > best:
            best = run
    d3 = len({s[i:i + 3] for i in range(len(s) - 2)})
    mb = max(s.count(b) for b in "ACGT") / len(s)
    return best, d3, mb


print("Reading and scoring ...", flush=True)
kmers = []
with open(dump) as fh:
    for line in fh:
        for field in line.split():
            if len(field) != k:
                continue
            field = field.upper()
            if not (set(field) - valid):
                kmers.append(field)
                break

n = len(kmers)
if n == 0:
    sys.exit(f"No {k}-mers parsed from {dump}")
print(f"  {n} k-mers", flush=True)

scored = [(s,) + stats(s) for s in kmers]

run_hist = Counter(x[1] for x in scored)
d3_hist = Counter(x[2] for x in scored)

report = []
w = report.append

w("=" * 74)
w(" Complexity of the female-specific table")
w("=" * 74)
w("")
w(f"  {n} k-mers of length {k}")
w("")
w("  Longest single-base run")
w(f"  {'run':>5} {'count':>12} {'%':>7} {'cum %':>8}")
cum = 0
for r in sorted(run_hist):
    cum += run_hist[r]
    w(f"  {r:>5} {run_hist[r]:>12} {100*run_hist[r]/n:>6.2f}% {100*cum/n:>7.2f}%")
w("")
w(f"  Distinct 3-mers (maximum possible {k-2})")
w(f"  {'d3':>5} {'count':>12} {'%':>7} {'cum %':>8}")
cum = 0
for d in sorted(d3_hist):
    cum += d3_hist[d]
    w(f"  {d:>5} {d3_hist[d]:>12} {100*d3_hist[d]/n:>6.2f}% {100*cum/n:>7.2f}%")
w("")

w("=" * 74)
w(" Retention at a grid of thresholds")
w("=" * 74)
w("")
w("  Each cell is the percentage of the table kept. Read down a column to see")
w("  what tightening the homopolymer limit costs, across a row for the 3-mer")
w("  limit. A sharp drop means the cut is biting into real sequence.")
w("")
d3_grid = [0, 6, 8, 10, 12, 14, 16]
run_grid = [31, 16, 12, 10, 8, 6, 5]
w("  " + "max_run".rjust(8) + "".join(f"{d:>9}" for d in d3_grid))
w("  " + " " * 8 + "".join(f"{'d3>=' + str(d):>9}" for d in d3_grid))
for r in run_grid:
    cells = []
    for d in d3_grid:
        keep = sum(1 for _, mr, dd, mb in scored if mr <= r and dd >= d)
        cells.append(f"{100*keep/n:>8.2f}%")
    w(f"  {r:>8}" + "".join(cells))
w("")

kept = [x for x in scored
        if x[1] <= max_run_cut and x[2] >= min_d3_cut and x[3] <= max_base_cut]
dropped = [x for x in scored
           if not (x[1] <= max_run_cut and x[2] >= min_d3_cut and x[3] <= max_base_cut)]

w("=" * 74)
w(" The chosen cut")
w("=" * 74)
w("")
w(f"  max_run   <= {max_run_cut}")
w(f"  distinct3 >= {min_d3_cut}")
w(f"  max_base  <= {max_base_cut}")
w("")
w(f"  kept    {len(kept):>12}   {100*len(kept)/n:>6.2f}%")
w(f"  dropped {len(dropped):>12}   {100*len(dropped)/n:>6.2f}%")
w("")
w("  A table reported as female-specific should be quoted after this filter,")
w("  not before it. Whether the filter costs recall is a separate question and")
w("  is answered by rescoring the reads against kept.kmers with script 22.")
w("")

text = "\n".join(report)
print(text)
with open(f"{out_dir}/complexity_profile.txt", "w") as fh:
    fh.write(text + "\n")

with open(f"{out_dir}/kept.kmers", "w") as fh:
    for s, _, _, _ in kept:
        fh.write(s + "\n")

with open(f"{out_dir}/dropped_examples.txt", "w") as fh:
    fh.write(f"{'kmer':<33} {'run':>4} {'d3':>4} {'maxbase':>8}\n")
    step = max(1, len(dropped) // 200)
    for s, mr, d3, mb in dropped[::step][:200]:
        fh.write(f"{s:<33} {mr:>4} {d3:>4} {mb:>8.2f}\n")
PYTHON

echo
echo "Profile  : ${OUT}/complexity_profile.txt"
echo "Kept     : ${OUT}/kept.kmers"
echo "Examples : ${OUT}/dropped_examples.txt"
