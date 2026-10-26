#!/bin/bash
#SBATCH --job-name=kgo_prep
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=8:00:00
#SBATCH --output=logs/kgoprep_%A_%a.out
#SBATCH --error=logs/kgoprep_%A_%a.err
#
# 10_kmergo_prep.sh
#
# Prepares the validated samples of one species for KmerGO2.
#
# ---------------------------------------------------------------------------
# What KmerGO2 needs, and why this script exists
#
# KmerGO2 takes one file per sample from a directory that must contain nothing
# else, and a CSV mapping each filename to its trait value. Our data is paired,
# two files per sample, so the mates have to be joined. For k-mer counting the
# pairing carries no information, so they are simply concatenated.
#
# gzip streams concatenate: cat a.gz b.gz is a valid gzip file holding the
# contents of both. So this is a byte copy rather than a decompress and
# recompress, which matters when the species totals 84 GB.
#
# Only samples the coverage analysis actually called are included. A sample
# that is NOT_ALIGNED, AMBIGUOUS or LOW_DEPTH is left out: an uncalled sample
# cannot be assigned a trait, and a shallow one is worse than useless on the
# male side, where a coverage gap is indistinguishable from true absence and
# so manufactures female-specific k-mers.
#
# ---------------------------------------------------------------------------
# Three modes
#
#   --trait      write the trait CSV and the sample list, then stop. Run this
#                first: it is instant and shows exactly which samples will be
#                used and with what labels, before 84 GB is written.
#
#   (array)      concatenate one sample's mates. Submit as an array over the
#                row numbers the --trait run prints.
#
#   --histogram  count one sample with KMC and print its k-mer count
#                histogram, so -ci for the real run is read off the valley
#                rather than left at the default. Doing this at the wrong
#                value is what inflated the simulated tables fivefold, so it
#                is worth the few minutes.
#
# Examples, from the project root:
#   bash   scripts/10_kmergo_prep.sh --trait mori
#   sbatch --array=1-15%4 --export=ALL,SPECIES=mori scripts/10_kmergo_prep.sh
#   sbatch --export=ALL,SPECIES=mori,SAMPLE=DRR783202 scripts/10_kmergo_prep.sh --histogram
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_kmer"
SPECIES="${SPECIES:-${2:-mori}}"
CALLS="${ROOT}/Validation/sex_calls.tsv"
IN_DIR="${ROOT}/Kmer/input/${SPECIES}"
META_DIR="${ROOT}/Kmer/meta"
TRAIT="${META_DIR}/${SPECIES}_trait.csv"
LIST="${META_DIR}/${SPECIES}_samples.tsv"
MODE="${1:-array}"
K="${K:-31}"

mkdir -p "${IN_DIR}" "${META_DIR}" "${ROOT}/logs"

[[ -s "${CALLS}" ]] || { echo "No sex calls at ${CALLS}. Run 05_sex_call.sh first." >&2; exit 1; }

# ---------------------------------------------------------------------------
# The usable set, in a fixed order so array task N always means the same
# sample however many times this is run.
# ---------------------------------------------------------------------------
select_samples() {
    awk -F'\t' -v sp="${SPECIES}" '
        NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        $col["species"] != sp { next }
        {
            c = $col["call_depth"]
            if (c != "F" && c != "M") next
            if ($col["agree"] != "yes") next
            print $col["accession"] "\t" c "\t" $col["mean_depth"]
        }' "${CALLS}" | sort
}

# ---------------------------------------------------------------------------
# --trait: write the CSV and the list, show what will be used, stop
# ---------------------------------------------------------------------------
if [[ "${MODE}" == "--trait" ]]; then
    select_samples > "${LIST}"
    n=$(wc -l < "${LIST}")
    (( n > 0 )) || { echo "No usable ${SPECIES} samples in ${CALLS}." >&2; exit 1; }

    echo "id,trait" > "${TRAIT}"
    awk -F'\t' '{printf "%s.fastq.gz,%s\n", $1, $2}' "${LIST}" >> "${TRAIT}"

    echo "=============================================================="
    echo " ${SPECIES}: ${n} usable samples"
    echo "=============================================================="
    awk -F'\t' '{printf "  %3d  %-14s %-2s  %6.2fx\n", NR, $1, $2, $3}' "${LIST}"
    echo
    awk -F'\t' '{c[$2]++} END {for (s in c) printf "  %s: %d\n", s, c[s]}' "${LIST}"
    echo
    echo "  The male count is what constrains the result: a k-mer is only"
    echo "  female specific if no male carries it, so each male narrows the"
    echo "  candidate set. Too few and the output is sequence merely unobserved"
    echo "  in males rather than genuinely absent from them."
    echo
    echo "trait csv : ${TRAIT}"
    cat "${TRAIT}" | sed 's/^/  /'
    echo
    echo "sample list: ${LIST}"
    echo
    echo "Next: sbatch --array=1-${n}%4 --export=ALL,SPECIES=${SPECIES} scripts/10_kmergo_prep.sh"
    exit 0
fi

[[ -s "${LIST}" ]] || { echo "No sample list. Run with --trait first." >&2; exit 1; }

# ---------------------------------------------------------------------------
# --histogram: count one sample and show where its valley sits
# ---------------------------------------------------------------------------
if [[ "${MODE}" == "--histogram" ]]; then
    acc="${SAMPLE:?Set SAMPLE, e.g. SAMPLE=DRR783202}"
    f1="${ROOT}/Raw_seq/${SPECIES}/${acc}/${acc}_1.fastq.gz"
    f2="${ROOT}/Raw_seq/${SPECIES}/${acc}/${acc}_2.fastq.gz"
    for f in "${f1}" "${f2}"; do
        [[ -s "${f}" ]] || { echo "Missing ${f}" >&2; exit 1; }
    done

    module purge
    module load kmc/3.2.4
    H="${META_DIR}/hist_${acc}"
    mkdir -p "${H}.tmp"
    printf '%s\n%s\n' "${f1}" "${f2}" > "${H}.files"

    echo "Counting ${acc} at k=${K}, keeping every k-mer seen at least once ..."
    kmc -k"${K}" -ci1 -cs10000 -m"${KMC_MEM:-12}" -t"${SLURM_CPUS_PER_TASK:-2}" \
        "@${H}.files" "${H}" "${H}.tmp" || exit 1
    kmc_tools transform "${H}" histogram "${H}.hist" -cx200 || exit 1

    echo
    echo "=============================================================="
    echo " ${acc} k-mer count histogram"
    echo "=============================================================="
    echo "  Counts fall away from the error peak at 1, reach a minimum, then"
    echo "  rise again to the genomic peak. The minimum is the boundary, and"
    echo "  -ci belongs just above it. Set it too high and real single-copy"
    echo "  W sequence is discarded; too low and errors enter the comparison."
    echo
    awk '{printf "  %4d %12d %s\n", $1, $2, ($1 <= 60 ? "" : "")}' "${H}.hist" | head -60
    echo
    awk 'NR > 1 && $1 <= 60 {
            c[$1] = $2
         } END {
            lowest = 1; for (i = 2; i <= 40; i++) if (c[i] < c[lowest]) lowest = i
            printf "  minimum within counts 1 to 40 is at %d (%d k-mers)\n", lowest, c[lowest]
            printf "  suggested -ci %d\n", lowest + 1
         }' "${H}.hist"
    rm -rf "${H}.tmp"
    exit 0
fi

# ---------------------------------------------------------------------------
# array mode: concatenate one sample's mates
# ---------------------------------------------------------------------------
TASK="${SLURM_ARRAY_TASK_ID:-1}"
row=$(sed -n "${TASK}p" "${LIST}")
[[ -n "${row// /}" ]] || { echo "No row ${TASK} in ${LIST}" >&2; exit 1; }
IFS=$'\t' read -r acc trait depth <<< "${row}"

f1="${ROOT}/Raw_seq/${SPECIES}/${acc}/${acc}_1.fastq.gz"
f2="${ROOT}/Raw_seq/${SPECIES}/${acc}/${acc}_2.fastq.gz"
out="${IN_DIR}/${acc}.fastq.gz"

echo "=============================================================="
echo " ${acc}  (${SPECIES}, ${trait}, ${depth}x)"
echo "=============================================================="

for f in "${f1}" "${f2}"; do
    [[ -s "${f}" ]] || { echo "Missing ${f}" >&2; exit 1; }
done

want=$(( $(stat -c%s "${f1}") + $(stat -c%s "${f2}") ))
if [[ -s "${out}" ]] && (( $(stat -c%s "${out}") == want )); then
    echo "Already prepared, ${want} bytes. Nothing to do."
    exit 0
fi

free_gb=$(lfs quota -u "$(whoami)" /scratch 2>/dev/null \
    | awk '/\/scratch/ {printf "%d", ($4-$2)/1048576}')
need_gb=$(( want / 1073741824 + 1 ))
echo "Quota headroom : ${free_gb:-unknown} GB, this sample needs ${need_gb} GB"
if [[ -n "${free_gb}" ]] && (( free_gb < need_gb + 50 )); then
    echo "Too little headroom. Stopping rather than filling the filesystem." >&2
    exit 1
fi

echo "Concatenating mates ..."
started=$(date +%s)
cat "${f1}" "${f2}" > "${out}" || { rm -f "${out}"; exit 1; }
elapsed=$(( $(date +%s) - started ))

got=$(stat -c%s "${out}")
if (( got != want )); then
    echo "Size mismatch: expected ${want}, got ${got}. Removing." >&2
    rm -f "${out}"
    exit 1
fi

# A truncated gzip member would be invisible in the byte count if a mate were
# already corrupt, so the result is tested rather than assumed.
echo "Testing the joined stream ..."
gzip -t "${out}" || { echo "gzip -t failed on ${out}. Removing." >&2; rm -f "${out}"; exit 1; }

awk -v s="${got}" -v t="${elapsed}" \
    'BEGIN {printf "  %.2f GB in %d s\n", s/1073741824, t}'
echo "Done. ${out}"
