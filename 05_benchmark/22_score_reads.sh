#!/bin/bash
#SBATCH --job-name=kmer_score
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/kmerscore_%j.out
#SBATCH --error=logs/kmerscore_%j.err
#
# 22_score_reads.sh
#
# Asks the question that decides whether the k-mer approach is worth pursuing:
# do the W reads that u50 misses carry female-specific k-mers at all?
#
# The reads u50 misses are missed for a specific reason. They are built almost
# entirely from repeat families that also occur on the autosomes, so they align
# well along their length and look autosomal. The hope is that they
# nevertheless contain stretches found nowhere in a male, because the W's copy
# of a shared repeat family has diverged from the autosomal copies. If that
# hope is wrong, those reads contain no W-specific sequence, and no k-mer
# method will ever recover them: the ceiling on recall would be wherever
# alignment already sits, and we should say so rather than build further.
#
# So this scores four groups of reads against the female-specific table:
#
#   W_kept     true W reads that u50 found        - the positive control
#   W_missed   true W reads that u50 missed       - THE GROUP THAT MATTERS
#   FP_auto    autosomal reads u50 wrongly called - u50's false positives
#   A_random   random autosomal reads             - the negative control
#
# W_kept sets the scale for what a W read looks like. A_random sets the floor.
# W_missed is the result: if it resembles W_kept there is real headroom, if it
# resembles A_random there is none.
#
# Only these groups are scored, not the whole read set. Counting every k-mer of
# all 791,645 reads would be billions of lookups for no extra information,
# since the comparison above is the entire question.
#
# Both orientations of every table k-mer are loaded, so the script does not
# depend on assuming which of a k-mer and its reverse complement FastK
# considers canonical. That costs memory and removes a silent failure mode.
#
# Submit from the project root, after 21_kmer_build.sh has produced a full
# (not test) female-specific table:
#   sbatch --export=ALL,ASSEMBLY=p50ma_ASM3026992v2,MINCOUNT=5 Kmer/scripts/22_score_reads.sh
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ASSEMBLY="${ASSEMBLY:?Set ASSEMBLY, e.g. p50ma_ASM3026992v2}"
SIMULATOR="${SIMULATOR:-pbsim3}"
MINCOUNT="${MINCOUNT:-5}"
K="${K:-31}"
N_CONTROL="${N_CONTROL:-2000}"     # random autosomal reads, as a floor
SEED="${SEED:-42}"
U50="${U50:-0.5}"                  # the published threshold: best_frac below this is called W
THREADS="${SLURM_CPUS_PER_TASK:-4}"

SIM="${ROOT}/Simulation/${ASSEMBLY}/${SIMULATOR}"
KMER="${ROOT}/Kmer/results/${ASSEMBLY}/${SIMULATOR}/full"
OUT="${ROOT}/Kmer/results/${ASSEMBLY}/${SIMULATOR}/scoring"

# Scoring against a filtered list writes somewhere else, so the unfiltered
# result stays on disk to be compared against rather than overwritten.
[[ -n "${KMER_LIST:-}" ]] && OUT="${OUT}_filtered"

# A sweep over thresholds needs each run kept separately, so OUT_TAG names
# the variant. Without it a sweep silently overwrites itself and only the
# last value survives, which looks like a result rather than a bug.
[[ -n "${OUT_TAG:-}" ]] && OUT="${OUT}_${OUT_TAG}"
TMP="${OUT}/tmp"

READS="${SIM}/female/${ASSEMBLY}_female_hifi.fastq.gz"
TABLE="${KMER}/female_specific_t${MINCOUNT}"

# The u50 table from the mitogenome-augmented reference, which is the
# configuration we are recommending: u50 there runs at 87.9% precision rather
# than 83.4%, so comparing against it is comparing against the better rule
# rather than the published one.
PER_READ="${PER_READ:-${ROOT}/Improve/results/${ASSEMBLY}/mito_both/per_read.tsv}"

mkdir -p "${OUT}" "${TMP}"
module purge
module load fastk/1.2 seqkit/2.13.0

echo "assembly   : ${ASSEMBLY}"
echo "k          : ${K}"
echo "min count  : ${MINCOUNT}"
echo "u50 cutoff : best_frac < ${U50}"
echo "table      : ${TABLE}"
echo "reads      : ${READS}"
echo "u50 table  : ${PER_READ}"
echo "output     : ${OUT}"
echo

for f in "${TABLE}.ktab" "${READS}" "${PER_READ}"; do
    [[ -s "${f}" ]] || { echo "Missing input: ${f}" >&2; exit 1; }
done

# ---------------------------------------------------------------------------
# Dump the table
#
# Tabex -A writes one k-mer per line as tab-delimited ASCII. For a few million
# k-mers this is a file of a few hundred MB, which is a fair price for not
# having to guess at an API.
# ---------------------------------------------------------------------------
# A pre-filtered list of k-mers can be supplied instead of dumping the table.
# That is how the complexity filter is evaluated: the same reads, the same
# groups, the same cutoff, only the k-mer set differs, so any change in recall
# is attributable to the filter and nothing else.
if [[ -n "${KMER_LIST:-}" ]]; then
    [[ -s "${KMER_LIST}" ]] || { echo "KMER_LIST not found: ${KMER_LIST}" >&2; exit 1; }
    DUMP="${KMER_LIST}"
    echo "Scoring against a supplied list: ${DUMP}"
else
    DUMP="${TMP}/female_specific.kmers"
    if [[ ! -s "${DUMP}" ]]; then
        echo "Dumping the female-specific table ..."
        Tabex -A "${TABLE}" > "${DUMP}"
    fi
fi
echo "table rows : $(wc -l < "${DUMP}")"
echo "first rows :"
head -3 "${DUMP}" | sed 's/^/  /'
echo

# ---------------------------------------------------------------------------
# Score
# ---------------------------------------------------------------------------
python3 - <<'PYTHON' \
    "${DUMP}" "${PER_READ}" "${READS}" "${OUT}" "${K}" "${N_CONTROL}" "${SEED}" "${U50}"
import gzip
import random
import sys
from collections import defaultdict

dump, per_read, reads, out_dir, k, n_control, seed, u50 = sys.argv[1:9]
k = int(k); n_control = int(n_control); seed = int(seed); u50 = float(u50)

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


# ---------------------------------------------------------------------------
# The k-mer set
#
# Tabex -A puts the k-mer in whichever column is a run of ACGT and the count in
# the other, and it writes the sequence in LOWER case, so everything is
# upper-cased on the way in and read sequences are upper-cased on the way
# through. Both orientations go in, so no assumption is made about which form
# FastK stores as canonical.
# ---------------------------------------------------------------------------
print("Loading k-mers ...", flush=True)
kmers = set()
valid = set("ACGT")
with open(dump) as fh:
    for line in fh:
        for field in line.split():
            if len(field) != k:
                continue
            field = field.upper()
            if not (set(field) - valid):
                kmers.add(field)
                kmers.add(revcomp(field))
                break

if not kmers:
    sys.exit(f"No {k}-mers parsed from {dump}. Check Tabex output format:\n"
             f"  head -3 {dump}")
print(f"  {len(kmers) // 2} k-mers, held in both orientations", flush=True)

# ---------------------------------------------------------------------------
# Group the reads, using the u50 table from script 06
#
# Columns are located by name rather than position, so a change in that
# script's output is an error here rather than silently wrong numbers.
# ---------------------------------------------------------------------------
print("Reading the u50 table ...", flush=True)
with open(per_read) as fh:
    header = fh.readline().rstrip("\n").split("\t")

    def find(*names):
        for n in names:
            if n in header:
                return header.index(n)
        return None

    i_read = find("read_id", "read", "name", "qname")
    i_true = find("true_compartment", "compartment", "truth", "origin", "true")
    i_frac = find("best_frac", "u50_frac", "frac")

    if None in (i_read, i_true, i_frac):
        sys.exit("Could not find the needed columns in " + per_read +
                 "\n  columns present: " + ", ".join(header) +
                 "\n  need a read id, a true compartment, and best_frac.")

    # The u50 rule itself: a read whose longest primary alignment covers less
    # than half its length is called W. Reads with no alignment at all have no
    # best_frac, and count as called, since nothing aligned.
    groups = defaultdict(set)
    autosomal_not_called = []
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) <= max(i_read, i_true, i_frac):
            continue
        rid, true = f[i_read], f[i_true]
        raw = f[i_frac].strip()
        try:
            called = float(raw) < u50
        except ValueError:
            called = True

        if true == "W":
            groups["W_kept" if called else "W_missed"].add(rid)
        elif true == "autosomes":
            if called:
                groups["FP_auto"].add(rid)
            else:
                autosomal_not_called.append(rid)

random.seed(seed)
if len(autosomal_not_called) > n_control:
    groups["A_random"] = set(random.sample(autosomal_not_called, n_control))
else:
    groups["A_random"] = set(autosomal_not_called)

wanted = {}
for name, ids in groups.items():
    for rid in ids:
        wanted[rid] = name

print("Groups to score:", flush=True)
for name in ("W_kept", "W_missed", "FP_auto", "A_random"):
    print(f"  {name:<10} {len(groups.get(name, ())):>8}", flush=True)
print(flush=True)

# ---------------------------------------------------------------------------
# Walk the reads
# ---------------------------------------------------------------------------
print("Scoring ...", flush=True)
rows = []
opener = gzip.open if reads.endswith(".gz") else open
with opener(reads, "rt") as fh:
    while True:
        name = fh.readline()
        if not name:
            break
        seq = fh.readline().strip().upper()
        fh.readline()
        fh.readline()

        rid = name[1:].split()[0]
        group = wanted.get(rid)
        if group is None:
            continue

        n_total = len(seq) - k + 1
        if n_total <= 0:
            continue
        hits = 0
        for i in range(n_total):
            if seq[i:i + k] in kmers:
                hits += 1
        rows.append((rid, group, len(seq), n_total, hits, hits / n_total))

print(f"  scored {len(rows)} reads", flush=True)

with open(f"{out_dir}/per_read_kmer.tsv", "w") as fh:
    fh.write("read\tgroup\tread_len\tn_kmers\tn_hits\tfrac_hits\n")
    for r in rows:
        fh.write("%s\t%s\t%d\t%d\t%d\t%.6f\n" % r)

# ---------------------------------------------------------------------------
# Summarise
# ---------------------------------------------------------------------------


def quantile(values, q):
    if not values:
        return float("nan")
    s = sorted(values)
    idx = min(int(q * (len(s) - 1) + 0.5), len(s) - 1)
    return s[idx]


by_group = defaultdict(list)
for _, group, _, _, _, frac in rows:
    by_group[group].append(frac)

print()
print("=" * 78)
print(" Female-specific k-mer content, as a fraction of each read's k-mers")
print("=" * 78)
print()
print(f"  {'group':<10} {'n':>7} {'mean':>8} {'median':>8} {'Q1':>8} {'Q3':>8} "
      f"{'>1%':>7} {'>5%':>7}")
for name in ("W_kept", "W_missed", "FP_auto", "A_random"):
    v = by_group.get(name, [])
    if not v:
        print(f"  {name:<10} {'0':>7}")
        continue
    print(f"  {name:<10} {len(v):>7} {sum(v)/len(v):>8.4f} "
          f"{quantile(v, 0.5):>8.4f} {quantile(v, 0.25):>8.4f} "
          f"{quantile(v, 0.75):>8.4f} "
          f"{sum(1 for x in v if x > 0.01)/len(v):>7.1%} "
          f"{sum(1 for x in v if x > 0.05)/len(v):>7.1%}")

print()
print("=" * 78)
print(" How to read this")
print("=" * 78)
print("""
 W_kept is the scale: this is what a W read that alignment already finds looks
 like. A_random is the floor, and should be near zero.

 W_missed is the result. If it sits close to W_kept, the reads u50 loses do
 carry W-specific sequence and a k-mer rule can recover them: there is real
 headroom and the approach is worth building out.

 If W_missed sits close to A_random, those reads contain nothing a male genome
 lacks. No k-mer method would find them either, the recall ceiling is roughly
 where alignment already is, and that is a finding worth reporting rather than
 a reason to keep going.

 FP_auto is a bonus: autosomal reads that u50 wrongly calls W. If they score
 near zero, a k-mer criterion would correct u50's precision as well as its
 recall.
""")

with open(f"{out_dir}/summary.txt", "w") as fh:
    for name in ("W_kept", "W_missed", "FP_auto", "A_random"):
        v = by_group.get(name, [])
        if v:
            fh.write(f"{name}\tn={len(v)}\tmean={sum(v)/len(v):.6f}\t"
                     f"median={quantile(v, 0.5):.6f}\n")
PYTHON

echo
echo "Per-read table: ${OUT}/per_read_kmer.tsv"
echo "Summary       : ${OUT}/summary.txt"
