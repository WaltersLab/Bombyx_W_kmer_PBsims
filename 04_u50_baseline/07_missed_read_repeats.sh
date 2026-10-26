#!/bin/bash
#SBATCH --job-name=missedW
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=logs/missedW_%j.out
#SBATCH --error=logs/missedW_%j.err
#
# 07_missed_read_repeats.sh
#
# Asks whether the W reads that u50 misses are a biased sample.
#
# The u50 criterion finds W reads by their failure to align to a reference
# with no W. A W read made mostly of a repeat family that is also common on
# the autosomes will align well, cover most of its length, and be called
# autosomal. If that is what happens, the reads u50 keeps will be enriched for
# W-specific repeats and depleted of repeats shared with the rest of the
# genome, which would inflate both the reduced-richness result and the
# taxon-specificity figures in Dalikova & Walters (bioRxiv 2026.07.21.739781).
#
# Four read sets are compared, all of equal size so that richness can be
# compared directly (richness rises with sample size):
#   W_kept     true W reads that u50 called W
#   W_missed   true W reads that u50 missed
#   FP_auto    autosomal reads that u50 wrongly called W
#   A_random   a random sample of true autosomal reads, as a baseline
#
# Each set is repeat-masked with the Bombyx library using the same settings as
# the preprint (rmblast engine, cutoff 250), and summarised by the proportion
# masked, the number of repeat families found, and the divergence distribution.
# The families found in one set but not another are listed at the end, which is
# where any bias will show.
#
# Submit from the project root, after 06_partition_reads.sh:
#   sbatch --export=ALL,ASSEMBLY=p50T_ASM2736675v1 scripts/07_missed_read_repeats.sh
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ASSEMBLY="${ASSEMBLY:?Set ASSEMBLY, e.g. p50T_ASM2736675v1}"
SIMULATOR="${SIMULATOR:-pbsim3}"
SET="${SET:-female}"
U50="${U50:-0.5}"                 # the published threshold
LIB="${LIB:-${ROOT}/config/repeat_library/Bombyx_repeat_library_v1.fasta}"
SEED="${SEED:-42}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

SIM_DIR="${ROOT}/Simulation/${ASSEMBLY}/${SIMULATOR}/${SET}"
READS="${SIM_DIR}/${ASSEMBLY}_${SET}_hifi.fastq.gz"
TABLE="${ROOT}/Partition/${ASSEMBLY}/${SIMULATOR}/${SET}/per_read.tsv"
OUT="${ROOT}/Partition/${ASSEMBLY}/${SIMULATOR}/${SET}/repeats"

[[ -s "${TABLE}" ]] || { echo "Missing ${TABLE}; run 06_partition_reads.sh first" >&2; exit 1; }
[[ -s "${READS}" ]] || { echo "Missing ${READS}" >&2; exit 1; }
[[ -s "${LIB}"   ]] || { echo "Missing repeat library ${LIB}" >&2; exit 1; }

mkdir -p "${OUT}"
module purge
module load seqkit/2.13.0 repeatmasker/4.1.5

RM=$(readlink -f "$(command -v RepeatMasker)")
UTIL="$(dirname "${RM}")/util"

# ---------------------------------------------------------------------------
# Read sets
# ---------------------------------------------------------------------------
awk -F'\t' -v t="${U50}" 'NR>1 && $2=="W"          && $6 <  t {print $1}' "${TABLE}" > "${OUT}/W_kept.ids"
awk -F'\t' -v t="${U50}" 'NR>1 && $2=="W"          && $6 >= t {print $1}' "${TABLE}" > "${OUT}/W_missed.ids"
awk -F'\t' -v t="${U50}" 'NR>1 && $2=="autosomes"  && $6 <  t {print $1}' "${TABLE}" > "${OUT}/FP_auto.ids"
awk -F'\t'               'NR>1 && $2=="autosomes"            {print $1}' "${TABLE}" > "${OUT}/.A_all.ids"

echo "set sizes before subsampling:"
for s in W_kept W_missed FP_auto; do printf '  %-10s %d\n' "$s" "$(wc -l < "${OUT}/${s}.ids")"; done
printf '  %-10s %d\n' "A_all" "$(wc -l < "${OUT}/.A_all.ids")"

# Equal size, set by the smallest of the three real sets, so richness is
# comparable between them.
N="${SUBSAMPLE_N:-$(for s in W_kept W_missed FP_auto; do wc -l < "${OUT}/${s}.ids"; done | sort -n | head -1)}"
echo
echo "subsampling every set to ${N} reads (seed ${SEED})"

for s in W_kept W_missed FP_auto; do
    shuf -n "${N}" --random-source=<(yes "${SEED}") "${OUT}/${s}.ids" > "${OUT}/${s}.sub.ids"
done
shuf -n "${N}" --random-source=<(yes "${SEED}") "${OUT}/.A_all.ids" > "${OUT}/A_random.sub.ids"
rm -f "${OUT}/.A_all.ids"

# ---------------------------------------------------------------------------
# Extract and mask
# ---------------------------------------------------------------------------
for s in W_kept W_missed FP_auto A_random; do
    fa="${OUT}/${s}.fasta"
    if [[ ! -s "${fa}" ]]; then
        echo
        echo "extracting ${s} ..."
        seqkit grep -f "${OUT}/${s}.sub.ids" -j 4 "${READS}" | seqkit fq2fa > "${fa}"
    fi
    if [[ ! -s "${OUT}/${s}/$(basename "${fa}").out" ]]; then
        mkdir -p "${OUT}/${s}"
        echo "masking ${s} ..."
        RepeatMasker -e rmblast -lib "${LIB}" -pa $(( THREADS / 4 )) -a -cutoff 250 \
            -dir "${OUT}/${s}" "${fa}" > "${OUT}/${s}/RepeatMasker.log" 2>&1
    fi
    align="${OUT}/${s}/$(basename "${fa}").align"
    [[ -s "${align}" ]] && [[ ! -s "${OUT}/${s}.divsum" ]] && \
        "${UTIL}/calcDivergenceFromAlign.pl" -s "${OUT}/${s}.divsum" "${align}" > /dev/null 2>&1
done

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
echo
echo "=============================================================="
echo " Repeat content and richness, all sets at ${N} reads"
echo "=============================================================="
printf '%-10s %10s %12s %10s %10s %12s\n' set reads bp masked% families medianDiv

for s in W_kept W_missed FP_auto A_random; do
    o="${OUT}/${s}/$(basename "${OUT}/${s}.fasta").out"
    [[ -s "${o}" ]] || { printf '%-10s  (no RepeatMasker output)\n' "$s"; continue; }
    tot=$(awk '!/^>/ {s+=length($0)} END {print s}' "${OUT}/${s}.fasta")
    awk -v s="${s}" -v n="${N}" -v tot="${tot}" '
        NR > 3 && NF > 10 {
            masked += $7 - $6 + 1
            fam[$10] = 1
            d[++k] = $2
        }
        END {
            nf = 0; for (f in fam) nf++
            asort(d)
            printf "%-10s %10d %12d %9.1f%% %10d %12.1f\n", s, n, tot, 100*masked/tot, nf, d[int(k/2)+1]
        }' "${o}"
done

# ---------------------------------------------------------------------------
# Which families differ between the kept and missed W reads
# ---------------------------------------------------------------------------
echo
echo "=============================================================="
echo " Repeat families: W reads kept versus missed"
echo "=============================================================="
for s in W_kept W_missed FP_auto A_random; do
    o="${OUT}/${s}/$(basename "${OUT}/${s}.fasta").out"
    [[ -s "${o}" ]] && awk 'NR>3 && NF>10 {print $10}' "${o}" | sort -u > "${OUT}/${s}.families"
done

if [[ -s "${OUT}/W_kept.families" && -s "${OUT}/W_missed.families" ]]; then
    printf '  in both kept and missed : %d\n' "$(comm -12 "${OUT}/W_kept.families" "${OUT}/W_missed.families" | wc -l)"
    printf '  only in kept W reads    : %d\n' "$(comm -23 "${OUT}/W_kept.families" "${OUT}/W_missed.families" | wc -l)"
    printf '  only in missed W reads  : %d\n' "$(comm -13 "${OUT}/W_kept.families" "${OUT}/W_missed.families" | wc -l)"

    echo
    echo "  Of the families found only in the missed W reads, how many also"
    echo "  occur in a random sample of autosomal reads? If most of them do,"
    echo "  that is the bias: u50 is dropping the W reads whose repeats are"
    echo "  shared with the rest of the genome."
    if [[ -s "${OUT}/A_random.families" ]]; then
        comm -13 "${OUT}/W_kept.families" "${OUT}/W_missed.families" > "${OUT}/.missed_only"
        both=$(comm -12 "${OUT}/.missed_only" "${OUT}/A_random.families" | wc -l)
        tot=$(wc -l < "${OUT}/.missed_only")
        [[ "${tot}" -gt 0 ]] && printf '    %d of %d (%.0f%%)\n' "${both}" "${tot}" \
            "$(awk -v a="${both}" -v b="${tot}" 'BEGIN {print 100*a/b}')"
        rm -f "${OUT}/.missed_only"
    fi

    echo
    echo "  Families most over-represented in the missed W reads (masked bp):"
    for s in W_kept W_missed; do
        awk -v s="${s}" 'NR>3 && NF>10 {bp[$10] += $7 - $6 + 1}
            END {for (f in bp) printf "%s\t%s\t%d\n", f, s, bp[f]}' \
            "${OUT}/${s}/$(basename "${OUT}/${s}.fasta").out"
    done | awk -F'\t' '
        {v[$1"\t"$2] = $3; fam[$1] = 1}
        END {
            for (f in fam) {
                k = v[f"\tW_kept"] + 0; m = v[f"\tW_missed"] + 0
                if (m + k > 20000) printf "%.2f\t%s\t%d\t%d\n", (m + 1) / (k + 1), f, k, m
            }
        }' | sort -rn | head -15 \
      | awk -F'\t' 'BEGIN {printf "    %-28s %10s %10s %8s\n", "family", "kept_bp", "missed_bp", "ratio"}
                    {printf "    %-28s %10d %10d %8.2f\n", $2, $3, $4, $1}'
fi

echo
echo "Output in ${OUT}"
