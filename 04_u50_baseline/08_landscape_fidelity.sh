#!/bin/bash
#SBATCH --job-name=landscape
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=logs/landscape_%j.out
#SBATCH --error=logs/landscape_%j.err
#
# 08_landscape_fidelity.sh
#
# Asks the question the paper actually depends on: does the repeat landscape
# built from the reads u50 selects match the landscape of the true W?
#
# Recall and precision describe how well individual reads are classified, but
# the preprint's conclusions are about the W's repeat composition in
# aggregate. A method can misclassify a third of reads and still give the
# right landscape, if the reads it misses are compositionally like the ones it
# keeps.
#
# Three sets are compared:
#   TRUE_W     all reads that really come from the W (the right answer)
#   CALLED_W   every read u50 calls W-linked, including the false positives
#              (what the method actually delivers)
#   KEPT_W     only the true W reads u50 found (CALLED_W without its errors)
#
# CALLED_W against TRUE_W is the comparison that matters. KEPT_W separates the
# effect of the reads that were missed from the effect of the reads wrongly
# included.
#
# Each set is cut to the same number of reads, repeat-masked with the Bombyx
# library at the preprint's settings, and summarised by the proportion masked,
# the share of masked sequence per repeat class, and the divergence
# distribution. Overlapping annotations are merged before any base is counted.
#
# Divergence here is RepeatMasker's own percentage, not the Kimura-corrected
# value the preprint plots. The two are monotonically related, so the
# comparison between sets holds, but the numbers are not directly comparable
# with the figures in the paper.
#
# Submit from the project root, after 06_partition_reads.sh:
#   sbatch --export=ALL,ASSEMBLY=p50T_ASM2736675v1 scripts/08_landscape_fidelity.sh
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ASSEMBLY="${ASSEMBLY:?Set ASSEMBLY, e.g. p50T_ASM2736675v1}"
SIMULATOR="${SIMULATOR:-pbsim3}"
SET="${SET:-female}"
U50="${U50:-0.5}"
N="${SUBSAMPLE_N:-1500}"
LIB="${LIB:-${ROOT}/config/repeat_library/Bombyx_repeat_library_v1.fasta}"
SEED="${SEED:-42}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

SIM_DIR="${ROOT}/Simulation/${ASSEMBLY}/${SIMULATOR}/${SET}"
READS="${SIM_DIR}/${ASSEMBLY}_${SET}_hifi.fastq.gz"
TABLE="${ROOT}/Partition/${ASSEMBLY}/${SIMULATOR}/${SET}/per_read.tsv"
OUT="${ROOT}/Partition/${ASSEMBLY}/${SIMULATOR}/${SET}/landscape"

[[ -s "${TABLE}" ]] || { echo "Missing ${TABLE}; run 06_partition_reads.sh first" >&2; exit 1; }
[[ -s "${READS}" ]] || { echo "Missing ${READS}" >&2; exit 1; }
[[ -s "${LIB}"   ]] || { echo "Missing repeat library ${LIB}" >&2; exit 1; }

mkdir -p "${OUT}"
module purge
module load seqkit/2.13.0 repeatmasker/4.1.5

# ---------------------------------------------------------------------------
# Read sets
# ---------------------------------------------------------------------------
awk -F'\t'               'NR>1 && $2=="W"            {print $1}' "${TABLE}" > "${OUT}/TRUE_W.ids"
awk -F'\t' -v t="${U50}" 'NR>1 && $6 <  t            {print $1}' "${TABLE}" > "${OUT}/CALLED_W.ids"
awk -F'\t' -v t="${U50}" 'NR>1 && $2=="W" && $6 < t  {print $1}' "${TABLE}" > "${OUT}/KEPT_W.ids"

echo "set sizes before subsampling:"
for s in TRUE_W CALLED_W KEPT_W; do printf '  %-10s %d\n' "$s" "$(wc -l < "${OUT}/${s}.ids")"; done
echo
echo "subsampling every set to ${N} reads (seed ${SEED})"

for s in TRUE_W CALLED_W KEPT_W; do
    avail=$(wc -l < "${OUT}/${s}.ids")
    [[ "${avail}" -ge "${N}" ]] || { echo "Only ${avail} reads in ${s}; lower SUBSAMPLE_N" >&2; exit 1; }
    shuf -n "${N}" --random-source=<(yes "${SEED}") "${OUT}/${s}.ids" > "${OUT}/${s}.sub.ids"
done

# ---------------------------------------------------------------------------
# Extract and mask
# ---------------------------------------------------------------------------
for s in TRUE_W CALLED_W KEPT_W; do
    fa="${OUT}/${s}.fasta"
    if [[ ! -s "${fa}" ]]; then
        echo
        echo "extracting ${s} ..."
        seqkit grep -f "${OUT}/${s}.sub.ids" -j 4 "${READS}" | seqkit fq2fa > "${fa}"
    fi
    if [[ ! -s "${OUT}/${s}/${s}.fasta.out" ]]; then
        mkdir -p "${OUT}/${s}"
        echo "masking ${s} ..."
        RepeatMasker -e rmblast -lib "${LIB}" -pa $(( THREADS / 4 )) -a -cutoff 250 \
            -dir "${OUT}/${s}" "${fa}" > "${OUT}/${s}/RepeatMasker.log" 2>&1
    fi
done

# ---------------------------------------------------------------------------
# Per-set summary, merging overlapping annotations
# ---------------------------------------------------------------------------
summarise() {
    local s="$1"
    local o="${OUT}/${s}/${s}.fasta.out"
    local fa="${OUT}/${s}.fasta"
    local tot
    tot=$(awk '!/^>/ {t += length($0)} END {print t}' "${fa}")

    awk 'NR>3 && NF>10 {print $5"\t"$6"\t"$7"\t"$11"\t"$2}' "${o}" \
      | sort -k1,1 -k2,2n \
      | awk -v s="${s}" -v tot="${tot}" -v out="${OUT}" '
            {
                cls = $4; sub(/\/.*/, "", cls)
                if (cls == "RC") cls = "Helitron"
                if (cls == "PLE") cls = "Penelope"
                len = $3 - $2 + 1
                bycls[cls] += len
                bin = int($5)
                if (bin > 50) bin = 50
                bydiv[bin] += len
                dsum += $5 * len; dlen += len
                if ($5 < 15) low += len

                if ($1 != cur) { if (cur != "") merged += end - start + 1; cur = $1; start = $2; end = $3 }
                else if ($2 > end + 1) { merged += end - start + 1; start = $2; end = $3 }
                else if ($3 > end) { end = $3 }
            }
            END {
                if (cur != "") merged += end - start + 1
                printf "%s\tmasked_pct\t%.2f\n", s, 100*merged/tot
                printf "%s\tmean_div\t%.2f\n", s, dsum/dlen
                printf "%s\tpct_div_under15\t%.2f\n", s, 100*low/dlen
                for (c in bycls) printf "%s\tclass_%s\t%.2f\n", s, c, 100*bycls[c]/dlen
                for (b in bydiv) printf "%s\tdivbin_%d\t%.3f\n", s, b, 100*bydiv[b]/dlen
            }' >> "${OUT}/summary.tsv"
}

: > "${OUT}/summary.tsv"
for s in TRUE_W CALLED_W KEPT_W; do summarise "${s}"; done

# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------
val() { awk -F'\t' -v s="$1" -v k="$2" '$1==s && $2==k {print $3}' "${OUT}/summary.tsv"; }

echo
echo "=============================================================="
echo " Repeat landscape: what u50 delivers against the true W"
echo " ${ASSEMBLY}, ${N} reads per set"
echo "=============================================================="
echo
printf '%-22s %12s %12s %12s\n' '' TRUE_W CALLED_W KEPT_W
for k in masked_pct mean_div pct_div_under15; do
    printf '%-22s %12s %12s %12s\n' "${k}" "$(val TRUE_W "${k}")" "$(val CALLED_W "${k}")" "$(val KEPT_W "${k}")"
done

echo
echo "Share of masked sequence by repeat class (%)"
printf '%-22s %12s %12s %12s %12s\n' class TRUE_W CALLED_W KEPT_W 'called-true'
for c in LINE LTR DNA SINE Helitron Satellite Penelope Unknown; do
    t=$(val TRUE_W "class_${c}"); a=$(val CALLED_W "class_${c}"); k=$(val KEPT_W "class_${c}")
    [[ -z "${t}${a}${k}" ]] && continue
    printf '%-22s %12s %12s %12s %12s\n' "${c}" "${t:-0}" "${a:-0}" "${k:-0}" \
        "$(awk -v a="${a:-0}" -v t="${t:-0}" 'BEGIN {printf "%+.2f", a-t}')"
done

echo
echo "Divergence distribution, share of masked sequence per 1% bin"
printf '%6s %12s %12s %12s %12s\n' bin TRUE_W CALLED_W KEPT_W 'called-true'
for b in $(seq 0 20); do
    t=$(val TRUE_W "divbin_${b}"); a=$(val CALLED_W "divbin_${b}"); k=$(val KEPT_W "divbin_${b}")
    [[ -z "${t}${a}${k}" ]] && continue
    printf '%6s %12s %12s %12s %12s\n' "${b}" "${t:-0}" "${a:-0}" "${k:-0}" \
        "$(awk -v a="${a:-0}" -v t="${t:-0}" 'BEGIN {printf "%+.3f", a-t}')"
done

echo
echo "Largest single-bin difference between CALLED_W and TRUE_W:"
awk -F'\t' '$2 ~ /^divbin_/ {v[$2"\t"$1] = $3; bins[$2] = 1}
    END {
        for (b in bins) {
            d = v[b"\tCALLED_W"] - v[b"\tTRUE_W"]
            if (d < 0) d = -d
            if (d > mx) { mx = d; mb = b }
        }
        sub(/divbin_/, "", mb)
        printf "  %.3f percentage points, at %s%% divergence\n", mx, mb
    }' "${OUT}/summary.tsv"

echo
echo "If CALLED_W tracks TRUE_W closely, the landscape the paper reports is"
echo "sound despite the misclassified reads. KEPT_W shows what the missed"
echo "reads alone cost; the gap between KEPT_W and CALLED_W is the cost of"
echo "the false positives."
echo
echo "Output in ${OUT}"
