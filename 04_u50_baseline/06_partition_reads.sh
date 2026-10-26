#!/bin/bash
#SBATCH --job-name=partition
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=logs/partition_%j.out
#SBATCH --error=logs/partition_%j.err
#
# 06_partition_reads.sh
#
# Reimplements the two W-read criteria from Dalikova & Walters (bioRxiv
# 2026.07.21.739781) on the simulated reads, where the true origin of every
# read is known, and scores them.
#
# The criteria, from the Methods of that preprint:
#   - reads are aligned to the T2T assembly, which contains no W chromosome,
#     using minimap2 with the map-hifi preset
#   - reads whose alignment covers more than 80% of their length are assigned
#     to the Z or an autosome
#   - u50: a read is called W-linked if its longest primary alignment covers
#     less than 50% of the read
#   - masked: a read is called W-linked if it does not map to the repeat-masked
#     T2T assembly but has at least 100 bp aligning to the unmasked one
#
# The 80% rule does not say whether it means one alignment or the sum of all
# of them, so the table records both and the scoring reports both readings.
#
# Note: in the T2T assembly the Z chromosome is named Chr01.
#
# Submit from the project root:
#   sbatch --export=ALL,ASSEMBLY=p50T_ASM2736675v1,REF=/path/T2T.fas.bgz \
#          scripts/06_partition_reads.sh
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ASSEMBLY="${ASSEMBLY:?Set ASSEMBLY, e.g. p50T_ASM2736675v1}"
SIMULATOR="${SIMULATOR:-pbsim3}"
SET="${SET:-female}"
REF="${REF:?Set REF to the unmasked T2T assembly}"
MASKED_REF="${MASKED_REF:-}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

SIM_DIR="${ROOT}/Simulation/${ASSEMBLY}/${SIMULATOR}/${SET}"
READS="${SIM_DIR}/${ASSEMBLY}_${SET}_hifi.fastq.gz"
TRUTH="${SIM_DIR}/${ASSEMBLY}_${SET}_read_truth.tsv"
OUT_DIR="${OUT_DIR:-${ROOT}/Partition/${ASSEMBLY}/${SIMULATOR}/${SET}}"

[[ -s "${READS}" ]] || { echo "Missing reads: ${READS}" >&2; exit 1; }
[[ -s "${TRUTH}" ]] || { echo "Missing truth table: ${TRUTH}" >&2; exit 1; }
[[ -s "${REF}"   ]] || { echo "Missing reference: ${REF}" >&2; exit 1; }

mkdir -p "${OUT_DIR}"
module purge
module load minimap2/2.30

echo "assembly   : ${ASSEMBLY}"
echo "simulator  : ${SIMULATOR}"
echo "reads      : ${READS}"
echo "reference  : ${REF}"
echo "masked ref : ${MASKED_REF:-none supplied, u50 only}"
echo

PAF="${OUT_DIR}/vs_unmasked.paf"
if [[ ! -s "${PAF}" ]]; then
    echo "Aligning to the unmasked reference ..."
    minimap2 -t "${THREADS}" -x map-hifi "${REF}" "${READS}" > "${PAF}" 2> "${OUT_DIR}/minimap2_unmasked.log"
fi
echo "alignments (unmasked): $(wc -l < "${PAF}")"

MASKED_PAF=""
if [[ -n "${MASKED_REF}" ]]; then
    [[ -s "${MASKED_REF}" ]] || { echo "Missing masked reference: ${MASKED_REF}" >&2; exit 1; }
    MASKED_PAF="${OUT_DIR}/vs_masked.paf"
    if [[ ! -s "${MASKED_PAF}" ]]; then
        echo "Aligning to the masked reference ..."
        minimap2 -t "${THREADS}" -x map-hifi "${MASKED_REF}" "${READS}" > "${MASKED_PAF}" 2> "${OUT_DIR}/minimap2_masked.log"
    fi
    echo "alignments (masked)  : $(wc -l < "${MASKED_PAF}")"
fi

TABLE="${OUT_DIR}/per_read.tsv"
echo
echo "Building the per-read table ..."

awk -F'\t' '
    /tp:A:P/ {
        span = $4 - $3
        qlen[$1] = $2
        total[$1] += span
        if (span > best[$1]) { best[$1] = span; target[$1] = $6 }
    }
    END { for (r in qlen) printf "%s\t%d\t%d\t%d\t%s\n", r, qlen[r], best[r], total[r], target[r] }
' "${PAF}" | sort -k1,1 > "${OUT_DIR}/.unmasked_agg"

if [[ -n "${MASKED_PAF}" ]]; then
    awk -F'\t' '/tp:A:P/ {print $1}' "${MASKED_PAF}" | sort -u > "${OUT_DIR}/.masked_hits"
else
    : > "${OUT_DIR}/.masked_hits"
fi

{
    printf 'read_id\ttrue_compartment\ttrue_contig\tqlen\tbest_span\tbest_frac\ttotal_span\ttotal_frac\tbest_target\tmasked_hit\n'
    tail -n +2 "${TRUTH}" | sort -k1,1 \
      | join -t $'\t' -a1 -e '0' -o '0,1.2,1.3,2.2,2.3,2.4,2.5' - "${OUT_DIR}/.unmasked_agg" \
      | sort -k1,1 \
      | join -t $'\t' -a1 -e '' -o '0,1.2,1.3,1.4,1.5,1.6,1.7,2.1' - <(awk '{print $1"\t1"}' "${OUT_DIR}/.masked_hits" | sort -k1,1) \
      | awk -F'\t' 'BEGIN {OFS="\t"} {
            qlen = ($4 == "" ? 0 : $4)
            bf = (qlen > 0 ? $5 / qlen : 0)
            tf = (qlen > 0 ? $6 / qlen : 0)
            mh = ($8 == "" || $8 == "0" ? 0 : 1)
            print $1, $2, $3, qlen, $5, sprintf("%.4f", bf), $6, sprintf("%.4f", tf), ($7 == "" ? "none" : $7), mh
        }'
} > "${TABLE}"

rm -f "${OUT_DIR}/.unmasked_agg" "${OUT_DIR}/.masked_hits"
echo "rows: $(( $(wc -l < "${TABLE}") - 1 ))"

score() {
    local label="$1" crit="$2"
    awk -F'\t' -v L="${label}" -v crit="${crit}" '
        NR == 1 { next }
        {
            bf=$6; mh=$10; total=$7
            isW = 0
            if (crit == "u50")    isW = (bf < 0.5)
            if (crit == "masked") isW = (mh == 0 && total >= 100)
            trueW = ($2 == "W")
            if (isW && trueW) tp++
            else if (isW && !trueW) { fp++; src[$2]++ }
            else if (!isW && trueW) fn++
            else tn++
        }
        END {
            prec = (tp + fp > 0 ? 100 * tp / (tp + fp) : 0)
            rec  = (tp + fn > 0 ? 100 * tp / (tp + fn) : 0)
            f1   = (prec + rec > 0 ? 2 * prec * rec / (prec + rec) : 0)
            printf "%-8s  called W: %-8d  true W kept: %-7d missed: %-7d\n", L, tp + fp, tp, fn
            printf "          precision %.1f%%   recall %.1f%%   F1 %.1f\n", prec, rec, f1
            if (fp > 0) {
                printf "          false positives by true origin:"
                for (k in src) printf " %s=%d", k, src[k]
                printf "\n"
            }
            printf "\n"
        }' "${TABLE}"
}

echo
echo "=== Scoring at the published thresholds ==="
echo
score "u50" "u50"
[[ -n "${MASKED_PAF}" ]] && score "masked" "masked"

echo "=== The 80% assignment rule, both readings ==="
awk -F'\t' 'NR>1 {
        n++
        if ($6 > 0.8) a++
        if ($8 > 0.8) b++
    }
    END {
        printf "  longest alignment  > 80%% of read: %d (%.1f%%)\n", a, 100*a/n
        printf "  all alignments sum > 80%% of read: %d (%.1f%%)\n", b, 100*b/n
    }' "${TABLE}"

echo
echo "=== u50 threshold sweep ==="
printf '%8s %10s %10s %10s %10s\n' threshold calledW recall precision F1
for t in 0.2 0.3 0.4 0.5 0.6 0.7 0.8; do
    awk -F'\t' -v t="${t}" 'NR>1 {
            isW = ($6 < t); trueW = ($2 == "W")
            if (isW && trueW) tp++; else if (isW) fp++; else if (trueW) fn++
        }
        END {
            prec = (tp+fp > 0 ? 100*tp/(tp+fp) : 0)
            rec  = (tp+fn > 0 ? 100*tp/(tp+fn) : 0)
            f1   = (prec+rec > 0 ? 2*prec*rec/(prec+rec) : 0)
            printf "%8s %10d %9.1f%% %9.1f%% %10.1f\n", t, tp+fp, rec, prec, f1
        }' "${TABLE}"
done

echo
echo "Per-read table: ${TABLE}"
