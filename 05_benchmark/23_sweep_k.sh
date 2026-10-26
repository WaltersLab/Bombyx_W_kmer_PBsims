#!/bin/bash
#SBATCH --job-name=kmer_sweep
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=logs/kmersweep_%A_%a.out
#SBATCH --error=logs/kmersweep_%A_%a.err
#
# 23_sweep_k.sh
#
# Tests whether k = 31 was a good choice, by building the whole female-specific
# pipeline at several k and measuring how well each separates W reads from
# everything else.
#
# k = 31 was a convention, not a result: odd, so a k-mer cannot be its own
# reverse complement; 62 bits, so it packs into one 64-bit word; and long
# enough to be mostly unique in a 450 Mb genome. FastK's own default is 40,
# which is reason enough to check.
#
# Odd values only, for the reverse-complement reason above.
#
# ---------------------------------------------------------------------------
# Why the comparison is recall at matched precision, not mean k-mer content
#
# Raw fractions are not comparable across k. A longer k-mer is more often
# unique, so more of a W read's k-mers qualify as W-specific and every mean
# drifts upward with k; but a longer k-mer is also destroyed by more
# sequencing errors, so the floor drifts too. Comparing means would mostly
# measure that drift.
#
# What matters is separation. So for each k this computes recall over the full
# set of true W reads at a range of cut-offs, together with the false-positive
# rate estimated from a random sample of non-W reads and scaled to the whole
# non-W population. The k to prefer is the one giving the best recall at a
# false-positive rate we would actually accept.
# ---------------------------------------------------------------------------
#
# The control sample is drawn from ALL non-W reads rather than autosomes
# alone, and reported per compartment. The Z is the interesting part of it: in
# a female the Z is single-copy exactly as the W is, but unlike the W it is
# present in males, so Z k-mers ought to be removed by the subtraction. If Z
# reads score like W reads, the subtraction is not working and a coverage
# artefact is being mistaken for sex-specificity.
#
# Submit from the project root, after a male read set exists for the assembly:
#   sbatch --array=1-4 --export=ALL,ASSEMBLY=p50ma_ASM3026992v2 Kmer/scripts/23_sweep_k.sh
#
# Then collect the comparison:
#   bash Kmer/scripts/23_sweep_k.sh --summarise
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ASSEMBLY="${ASSEMBLY:-p50ma_ASM3026992v2}"
SIMULATOR="${SIMULATOR:-pbsim3}"
MINCOUNT="${MINCOUNT:-5}"

# The male table is evidence that a k-mer occurs elsewhere in the genome, and
# any evidence at all should disqualify it, so it is counted as low as FastK
# allows. Running both sides at the same threshold let k-mers the male had
# seen once or twice survive the subtraction, which inflated the tables
# roughly fivefold. That error scales with k, so a k sweep built symmetrically
# is not a fair comparison between k values either.
MALE_MINCOUNT="${MALE_MINCOUNT:-1}"
N_CONTROL="${N_CONTROL:-20000}"
SEED="${SEED:-42}"
U50="${U50:-0.5}"
K_LIST="${K_LIST:-21 31 41 51}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"
MEM_GB="${MEM_GB:-48}"

SIM="${ROOT}/Simulation/${ASSEMBLY}/${SIMULATOR}"
OUT="${ROOT}/Kmer/results/${ASSEMBLY}/${SIMULATOR}/sweep_k"
PER_READ="${PER_READ:-${ROOT}/Improve/results/${ASSEMBLY}/mito_both/per_read.tsv}"
READS="${SIM}/female/${ASSEMBLY}_female_hifi.fastq.gz"
MALE="${SIM}/male/${ASSEMBLY}_male_hifi.fastq.gz"

mkdir -p "${OUT}" "${ROOT}/logs"

# ---------------------------------------------------------------------------
# Summary mode: gather what the array produced
# ---------------------------------------------------------------------------
if [[ "${1:-}" == "--summarise" ]]; then
    echo "=============================================================="
    echo " k sweep: ${ASSEMBLY}"
    echo "=============================================================="
    echo
    if ! ls "${OUT}"/roc_k*.tsv >/dev/null 2>&1; then
        echo "No results in ${OUT} yet." >&2
        exit 1
    fi

    printf '%4s %8s %10s %10s %10s %10s %10s\n' \
           'k' 'cutoff' 'recall' 'precision' 'TP' 'FP_est' 'kmers'
    for f in "${OUT}"/roc_k*.tsv; do
        awk -F'\t' 'NR > 1 { printf "%4s %8s %10s %10s %10s %10s %10s\n",
                              $1, $2, $3, $4, $5, $6, $7 }' "${f}"
    done

    echo
    echo "=============================================================="
    echo " Best cut-off per k, taking the highest recall at precision >= 0.98"
    echo "=============================================================="
    printf '%4s %8s %10s %10s\n' 'k' 'cutoff' 'recall' 'precision'
    for f in "${OUT}"/roc_k*.tsv; do
        awk -F'\t' 'NR > 1 && $4 + 0 >= 0.98 { if ($3 + 0 > best) { best = $3 + 0; line = sprintf("%4s %8s %10s %10s", $1, $2, $3, $4) } }
                    END { if (line) print line; else printf "%4s   no cut-off reached precision 0.98\n", k }' \
            k="$(basename "${f}" .tsv | sed 's/roc_k//')" "${f}"
    done
    echo
    echo "Per-group detail is in ${OUT}/groups_k*.tsv"
    exit 0
fi

# ---------------------------------------------------------------------------
# One k per array task
# ---------------------------------------------------------------------------
read -r -a KS <<< "${K_LIST}"
TASK="${SLURM_ARRAY_TASK_ID:-1}"
K="${KS[$((TASK - 1))]:-}"
if [[ -z "${K}" ]]; then
    echo "No k for array task ${TASK}. K_LIST is '${K_LIST}'." >&2
    exit 1
fi
if (( K % 2 == 0 )); then
    echo "k=${K} is even. A k-mer can then be its own reverse complement," >&2
    echo "which makes the canonical form ambiguous. Use an odd k." >&2
    exit 1
fi

TMP="${OUT}/tmp_k${K}"
mkdir -p "${TMP}"
module purge
module load fastk/1.2

FEM="${OUT}/female_k${K}_t${MINCOUNT}"
MAL="${OUT}/male_k${K}_t${MALE_MINCOUNT}"
SPEC="${OUT}/female_specific_k${K}_t${MINCOUNT}"

echo "assembly   : ${ASSEMBLY}"
echo "k          : ${K}"
echo "min count  : ${MINCOUNT} female, ${MALE_MINCOUNT} male"
echo "control    : ${N_CONTROL} non-W reads"
echo "u50 cutoff : best_frac < ${U50}"
echo

for f in "${READS}" "${MALE}" "${PER_READ}"; do
    [[ -s "${f}" ]] || { echo "Missing input: ${f}" >&2; exit 1; }
done

if [[ ! -s "${FEM}.ktab" ]]; then
    echo "counting female at k=${K} ..."
    FastK -k"${K}" -t"${MINCOUNT}" -T"${THREADS}" -M"${MEM_GB}" -P"${TMP}" -N"${FEM}" "${READS}"
fi
if [[ ! -s "${MAL}.ktab" ]]; then
    echo "counting male at k=${K} ..."
    FastK -k"${K}" -t"${MALE_MINCOUNT}" -T"${THREADS}" -M"${MEM_GB}" -P"${TMP}" -N"${MAL}" "${MALE}"
fi
if [[ ! -s "${SPEC}.ktab" ]]; then
    echo "subtracting ..."
    Logex -T"${THREADS}" -h1:32767 "${SPEC} = A-B" "${FEM}" "${MAL}"
fi

DUMP="${TMP}/specific.kmers"
if [[ ! -s "${DUMP}" ]]; then
    echo "dumping ..."
    Tabex -A "${SPEC}" > "${DUMP}"
fi
N_KMERS=$(wc -l < "${DUMP}")
echo "female-specific k-mers: ${N_KMERS}"
echo

python3 - <<'PYTHON' \
    "${DUMP}" "${PER_READ}" "${READS}" "${OUT}" "${K}" "${N_CONTROL}" "${SEED}" "${U50}" "${N_KMERS}"
import gzip
import random
import sys
from collections import defaultdict

dump, per_read, reads, out_dir, k, n_control, seed, u50, n_kmers = sys.argv[1:10]
k = int(k); n_control = int(n_control); seed = int(seed); u50 = float(u50)

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


# Tabex -A writes the k-mer in lower case, so everything is upper-cased on the
# way in. Both orientations are stored, so nothing depends on assuming which
# form FastK treats as canonical.
print("loading k-mers ...", flush=True)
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
    sys.exit(f"No {k}-mers parsed from {dump}")
print(f"  {len(kmers) // 2}", flush=True)

# ---------------------------------------------------------------------------
# Groups
#
# Every true W read is scored, so recall is exact rather than estimated. Non-W
# reads are sampled, and the false-positive count is scaled back up to the
# whole non-W population, which is what makes a precision estimate possible
# without scoring 780,000 reads.
# ---------------------------------------------------------------------------
with open(per_read) as fh:
    header = fh.readline().rstrip("\n").split("\t")

    def find(*names):
        for n in names:
            if n in header:
                return header.index(n)
        return None

    i_read = find("read_id", "read", "name")
    i_true = find("true_compartment", "compartment", "truth")
    i_frac = find("best_frac", "u50_frac")
    if None in (i_read, i_true, i_frac):
        sys.exit("Missing columns in " + per_read + "; present: " + ", ".join(header))

    w_kept, w_missed, fp_auto = set(), set(), set()
    nonw = []
    compartment = {}
    n_nonw_total = 0
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) <= max(i_read, i_true, i_frac):
            continue
        rid, true = f[i_read], f[i_true]
        try:
            called = float(f[i_frac]) < u50
        except ValueError:
            called = True

        if true == "W":
            (w_kept if called else w_missed).add(rid)
        else:
            n_nonw_total += 1
            nonw.append(rid)
            compartment[rid] = true
            if called and true == "autosomes":
                fp_auto.add(rid)

random.seed(seed)
control = set(random.sample(nonw, min(n_control, len(nonw))))
n_control_actual = len(control)

wanted = {}
for rid in w_kept:
    wanted[rid] = "W_kept"
for rid in w_missed:
    wanted[rid] = "W_missed"
for rid in fp_auto:
    wanted.setdefault(rid, "FP_auto")
for rid in control:
    wanted.setdefault(rid, "control")

print(f"true W: {len(w_kept)} kept, {len(w_missed)} missed", flush=True)
print(f"non-W : {n_nonw_total} total, {n_control_actual} sampled", flush=True)
print("scoring ...", flush=True)

fracs = {}
groups = {}
opener = gzip.open if reads.endswith(".gz") else open
with opener(reads, "rt") as fh:
    while True:
        name = fh.readline()
        if not name:
            break
        seq = fh.readline().strip().upper()
        fh.readline(); fh.readline()
        rid = name[1:].split()[0]
        g = wanted.get(rid)
        if g is None:
            continue
        n = len(seq) - k + 1
        if n <= 0:
            continue
        hits = sum(1 for i in range(n) if seq[i:i + k] in kmers)
        fracs[rid] = hits / n
        groups[rid] = g

print(f"  scored {len(fracs)}", flush=True)

# ---------------------------------------------------------------------------
# Per-group summary
# ---------------------------------------------------------------------------


def quantile(v, q):
    if not v:
        return float("nan")
    s = sorted(v)
    return s[min(int(q * (len(s) - 1) + 0.5), len(s) - 1)]


by_group = defaultdict(list)
for rid, f in fracs.items():
    by_group[groups[rid]].append(f)

# the control, broken out by true compartment: the Z is the one to watch
by_comp = defaultdict(list)
for rid, f in fracs.items():
    if groups[rid] == "control":
        by_comp[compartment.get(rid, "?")].append(f)

with open(f"{out_dir}/groups_k{k}.tsv", "w") as fh:
    fh.write("k\tgroup\tn\tmean\tmedian\tq1\tq3\n")
    for name in ("W_kept", "W_missed", "FP_auto", "control"):
        v = by_group.get(name, [])
        if v:
            fh.write(f"{k}\t{name}\t{len(v)}\t{sum(v)/len(v):.6f}\t"
                     f"{quantile(v,0.5):.6f}\t{quantile(v,0.25):.6f}\t{quantile(v,0.75):.6f}\n")
    for comp, v in sorted(by_comp.items()):
        fh.write(f"{k}\tcontrol:{comp}\t{len(v)}\t{sum(v)/len(v):.6f}\t"
                 f"{quantile(v,0.5):.6f}\t{quantile(v,0.25):.6f}\t{quantile(v,0.75):.6f}\n")

print()
print(f"  {'group':<18} {'n':>7} {'mean':>9} {'median':>9}")
for name in ("W_kept", "W_missed", "FP_auto", "control"):
    v = by_group.get(name, [])
    if v:
        print(f"  {name:<18} {len(v):>7} {sum(v)/len(v):>9.4f} {quantile(v,0.5):>9.4f}")
for comp, v in sorted(by_comp.items()):
    print(f"  {'control:' + comp:<18} {len(v):>7} {sum(v)/len(v):>9.4f} {quantile(v,0.5):>9.4f}")

# ---------------------------------------------------------------------------
# Recall and precision across cut-offs
# ---------------------------------------------------------------------------
w_all = [f for rid, f in fracs.items() if groups[rid] in ("W_kept", "W_missed")]
ctrl = [f for rid, f in fracs.items() if groups[rid] == "control"]
n_w = len(w_all)
scale = n_nonw_total / n_control_actual if n_control_actual else 0

cutoffs = [0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20]
rows = []
for c in cutoffs:
    tp = sum(1 for f in w_all if f >= c)
    fp = sum(1 for f in ctrl if f >= c) * scale
    recall = tp / n_w if n_w else 0
    prec = tp / (tp + fp) if (tp + fp) else 0
    rows.append((c, recall, prec, tp, fp))

with open(f"{out_dir}/roc_k{k}.tsv", "w") as fh:
    fh.write("k\tcutoff\trecall\tprecision\tTP\tFP_est\tn_kmers\n")
    for c, recall, prec, tp, fp in rows:
        fh.write(f"{k}\t{c}\t{recall:.4f}\t{prec:.4f}\t{tp}\t{fp:.0f}\t{n_kmers}\n")

print()
print("=" * 70)
print(f" k = {k}: recall and precision by cut-off")
print("=" * 70)
print(f"  {'cutoff':>8} {'recall':>9} {'precision':>10} {'TP':>8} {'FP_est':>9}")
for c, recall, prec, tp, fp in rows:
    print(f"  {c:>8.3f} {recall:>9.4f} {prec:>10.4f} {tp:>8d} {fp:>9.0f}")
print()
print(f" Recall is over all {n_w} true W reads, so it is exact.")
print(f" FP_est scales the {len(ctrl)} sampled non-W reads up to the"
      f" {n_nonw_total} actual ones,")
print(" so precision is an estimate with sampling error, and is least reliable")
print(" where the sampled count is zero or near it.")
PYTHON

echo
echo "Results for k=${K} in ${OUT}"
echo "Once every task is done:  bash Kmer/scripts/23_sweep_k.sh --summarise"
