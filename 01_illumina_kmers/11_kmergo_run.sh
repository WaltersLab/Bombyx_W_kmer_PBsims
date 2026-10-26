#!/bin/bash
#SBATCH --job-name=kgo_run
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=logs/kgorun_%j.out
#SBATCH --error=logs/kgorun_%j.err
#
# 11_kmergo_run.sh
#
# Runs KmerGO2 over the prepared samples of one species, one step at a time.
#
# ---------------------------------------------------------------------------
# Why one step at a time rather than "KmerGO2 all"
#
# kmc3 is per sample, cheap in memory and heavy on disk. union and filtering
# are the opposite: they hold the whole cross-sample matrix and a four-sample
# pilot exhausted 32 GB on its own. Running them separately lets each get the
# resources it actually needs, and lets the 88 GB of concatenated reads be
# deleted in between, since nothing after kmc3 ever looks at them again.
#
# Steps:
#   kmc3       count every sample. Run on a normal node.
#   drop       delete the concatenated FASTQs once their databases exist.
#              Checked, not assumed: a sample is only deleted if its .kmc_pre
#              and .kmc_suf are both present and non-empty.
#   union      build the cross-sample k-mer matrix. Needs a big-memory node.
#   filtering  test each k-mer for association with the trait. Same.
#   cap3       assemble the associated k-mers into contigs. Optional, and it
#              will fail on a very large input, which is informative in itself.
#
# ---------------------------------------------------------------------------
# Parameters, and why they are what they are
#
#   -k 31   matches the simulation arm, where 21, 31, 41 and 51 were swept and
#           31, 41 and 51 were indistinguishable. 31 keeps the tables smallest.
#
#   -ci 2   NOT the counting threshold for calling a k-mer real. The criteria
#           are absent from all ten males and present in at least three of the
#           five females, so the two sides need different thresholds and
#           KmerGO2 applies one to everything. The answer is to count low and
#           apply both conditions when parsing the matrix, where the counts
#           are still available.
#
#           2 rather than 1 because the count-1 bin holds 450 million
#           singleton errors per sample, almost all unique to that sample, and
#           fifteen samples of those would make the union matrix several
#           billion rows for no information. From count 2 upward the error
#           tail has fallen a hundredfold, and a k-mer genuinely present in a
#           male at 25x being seen once or less in all ten males is not a
#           realistic failure.
#
#           Counting at 4, as an earlier version of this script did, would
#           have been actively wrong: a k-mer seen once, twice or three times
#           in a male falls below the threshold, is therefore absent from his
#           database, and survives as female specific. That is the same error
#           found and fixed in the simulation arm this morning.
#
#   filtering is run for comparison only. Its association score cannot express
#           "absent from all males and present in at least three of five
#           females", which is why the criteria are applied by parsing the
#           union matrix afterwards.
#
# This must run from the project root. KmerGO2 resolves kmc, kmc_tools and
# cap3 relative to the working directory, which is why they are symlinked
# into bin/ there.
#
# Examples:
#   sbatch --export=ALL,SPECIES=mori,STEP=kmc3 scripts/11_kmergo_run.sh
#   bash   scripts/11_kmergo_run.sh            # STEP=drop, interactive
#   sbatch --partition=bigm --mem=400G --cpus-per-task=40 \
#          --export=ALL,SPECIES=mori,STEP=union scripts/11_kmergo_run.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_kmer"
SPECIES="${SPECIES:-mori}"
STEP="${STEP:-kmc3}"
K="${K:-31}"
CI="${CI:-2}"
CS="${CS:-65535}"
MODE="${MODE:-0}"
ASSL="${ASSL:-0.8}"
PVAL="${PVAL:-0.01}"
NPROC="${NPROC:-${SLURM_CPUS_PER_TASK:-16}}"

IN_DIR="${ROOT}/Kmer/input/${SPECIES}"
OUT_DIR="${ROOT}/Kmer/output/${SPECIES}"
TMP_DIR="${ROOT}/Kmer/tmp/${SPECIES}"
TRAIT="${ROOT}/Kmer/meta/${SPECIES}_trait.csv"

mkdir -p "${OUT_DIR}" "${TMP_DIR}" "${ROOT}/logs"
cd "${ROOT}" || exit 1

echo "=============================================================="
echo " KmerGO2 ${STEP}, ${SPECIES}"
echo "=============================================================="
echo " input   : ${IN_DIR}"
echo " output  : ${OUT_DIR}"
echo " trait   : ${TRAIT}"
echo " k=${K}  -ci ${CI}  -cs ${CS}  mode ${MODE}  assl ${ASSL}  p ${PVAL}  threads ${NPROC}"
echo " helpers : $(ls bin 2>/dev/null | tr '\n' ' ')"
echo

[[ -d "${IN_DIR}" ]]  || { echo "No input directory ${IN_DIR}. Run 10_kmergo_prep.sh." >&2; exit 1; }
[[ -s "${TRAIT}" ]]   || { echo "No trait file ${TRAIT}. Run 10_kmergo_prep.sh --trait." >&2; exit 1; }

n_in=$(ls "${IN_DIR}"/*.fastq.gz 2>/dev/null | wc -l)
n_tr=$(( $(wc -l < "${TRAIT}") - 1 ))
echo " samples : ${n_in} files, ${n_tr} rows in the trait file"

# Every trait row must name a file that exists, and the directory must hold
# nothing else, because KmerGO2 counts whatever it finds there.
missing=0
while IFS=, read -r id trait; do
    [[ "${id}" == "id" ]] && continue
    [[ -s "${IN_DIR}/${id}" ]] || { echo "   trait names a missing file: ${id}" >&2; missing=1; }
done < "${TRAIT}"
extra=$(ls "${IN_DIR}" 2>/dev/null | grep -vc '\.fastq\.gz$' || true)
(( extra > 0 )) && { echo "   ${extra} non-FASTQ entries in ${IN_DIR}; KmerGO2 requires none" >&2; missing=1; }
(( missing == 1 )) && exit 1
echo " inputs and trait file agree"
echo

module purge
module load kmergo2/2.0.1

case "${STEP}" in

kmc3)
    started=$(date +%s)
    KmerGO2 kmc3 -i "${IN_DIR}" -o "${OUT_DIR}" -e "${TMP_DIR}" \
                 -k "${K}" -ci "${CI}" -cs "${CS}" -n "${NPROC}"
    rc=$?
    echo
    echo "kmc3 exit ${rc}, $(( ($(date +%s) - started) / 60 )) minutes"
    echo "databases written:"
    ls -la "${OUT_DIR}"/*.kmc_pre 2>/dev/null | wc -l
    du -sh "${OUT_DIR}"
    exit "${rc}"
    ;;

drop)
    # Only delete a sample's reads once its database is demonstrably there.
    freed=0
    for f in "${IN_DIR}"/*.fastq.gz; do
        [[ -e "${f}" ]] || continue
        b=$(basename "${f}")
        pre="${OUT_DIR}/${b}.kmc_pre"
        suf="${OUT_DIR}/${b}.kmc_suf"
        if [[ -s "${pre}" && -s "${suf}" ]]; then
            sz=$(stat -c%s "${f}")
            rm -f "${f}"
            freed=$(( freed + sz ))
            printf '  dropped %-28s (%.2f GB)\n' "${b}" "$(awk -v s="${sz}" 'BEGIN {print s/1073741824}')"
        else
            echo "  KEEPING ${b}: no database for it yet" >&2
        fi
    done
    awk -v s="${freed}" 'BEGIN {printf "  freed %.1f GB\n", s/1073741824}'
    echo
    echo "  Note: the reads can be rebuilt by rerunning 10_kmergo_prep.sh, so"
    echo "  this is reversible at the cost of recopying, not a loss."
    exit 0
    ;;

union)
    started=$(date +%s)
    KmerGO2 union -i "${IN_DIR}" -o "${OUT_DIR}" -e "${TMP_DIR}" -n "${NPROC}"
    rc=$?
    echo
    echo "union exit ${rc}, $(( ($(date +%s) - started) / 60 )) minutes"
    du -sh "${OUT_DIR}"
    exit "${rc}"
    ;;

filtering)
    started=$(date +%s)
    KmerGO2 filtering -i "${IN_DIR}" -o "${OUT_DIR}" -t "${TRAIT}" \
                      -m "${MODE}" -assl "${ASSL}" -p "${PVAL}" -n "${NPROC}"
    rc=$?
    echo
    echo "filtering exit ${rc}, $(( ($(date +%s) - started) / 60 )) minutes"
    for f in "${OUT_DIR}"/F_specific.fa "${OUT_DIR}"/M_specific.fa; do
        [[ -s "${f}" ]] || continue
        awk -v n="$(basename "${f}")" '
            /^>/ {c++; next} {s += length($0)}
            END {printf "  %-18s %10d sequences, %.1f Mb\n", n, c, s/1e6}' "${f}"
    done
    echo
    echo "  F_specific.fa is the female-only set: in Bombyx that is the W."
    echo "  M_specific.fa is its mirror and should be small, since males carry"
    echo "  no chromosome the females lack. A large M_specific is a warning"
    echo "  that something other than sex is driving the association."
    exit "${rc}"
    ;;

cap3)
    started=$(date +%s)
    KmerGO2 cap3 -i "${IN_DIR}" -o "${OUT_DIR}" -n "${NPROC}"
    rc=$?
    echo "cap3 exit ${rc}, $(( ($(date +%s) - started) / 60 )) minutes"
    ls -la "${OUT_DIR}" | grep -i cap
    exit "${rc}"
    ;;

*)
    echo "Unknown STEP '${STEP}'. One of: kmc3, drop, union, filtering, cap3." >&2
    exit 1
    ;;
esac
