#!/bin/bash
#SBATCH --job-name=kmer_W_val
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=8:00:00
#SBATCH --output=logs/kmerWval_%j.out
#SBATCH --error=logs/kmerWval_%j.err
#
# 14_validate_against_W.sh
#
# Tests the female-specific k-mer set against assembled W sequence directly,
# rather than only against a reference that lacks a W.
#
# ---------------------------------------------------------------------------
# Why this is a better test than 13_validate_kmers.sh
#
# Script 13 asks whether the female-specific k-mers are absent from Martina's
# mandarina reference, which has no W. A high absent fraction is consistent
# with the set being W sequence, but it is only consistent with it: sequence
# absent from a mandarina assembly could be W, could be mori-specific
# autosomal sequence, could be anything the assembly happens to lack. The test
# can fail informatively but it cannot succeed informatively.
#
# This script asks the positive question instead. Two mori assemblies carry a
# fully assembled W, 8.62 Mb in p50T and 11.22 Mb in p50ma. If the criteria are
# finding W sequence then a substantial share of the 1.14 million k-mers should
# be found in those W sequences, and should be found there and nowhere else in
# the same assembly.
#
# ---------------------------------------------------------------------------
# The partition
#
# Against one assembly split into its W and everything else:
#
#   W_only     in the W and not elsewhere in that assembly. This is the
#              fraction the method is claiming to find, and the number that
#              matters.
#   W_and_rest in the W and also elsewhere. Transposable element families that
#              occur on the W and on the autosomes. These are real W sequence
#              but not diagnostic of it, and a read carrying only these cannot
#              be assigned on them alone.
#   neither    in neither. Expected and not a failure: these are strains the
#              assembly does not represent. The W is the fastest evolving and
#              most repetitive chromosome in the genome and the six females
#              here are not the assembled strain, so W variation absent from
#              any single assembly is the normal case rather than an anomaly.
#
# Run against both assemblies. p50T and p50ma differ in their W, p50ma's being
# reported as introgressed from B. mandarina, so agreement between them is
# stronger evidence than either alone and disagreement localises the problem.
#
# ---------------------------------------------------------------------------
# A note on where the assemblies come from
#
# The W subsets live in the simulation project, Bombyx_W_chromosome, because
# that is where the assemblies were prepared. Reading an assembly from there is
# not mixing the two workstreams: a published reference sequence is shared
# input, not a result. No simulated reads, no simulated k-mer tables and no
# simulation output of any kind are touched by this script.
#
# ---------------------------------------------------------------------------
# Outputs, under Kmer/criteria/<species>/W_validation/
#
#   partition.tsv      the three-way split, per assembly
#   W_only.kmers       the diagnostic k-mers from the p50T comparison, which
#                      are the ones worth carrying into read scoring
#   summary.txt        the report, as printed
#
# Submit from the project root:
#   sbatch --export=ALL,SPECIES=mori scripts/14_validate_against_W.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_kmer"
SIM_ROOT="${SIM_ROOT:-/scratch/y344n359/Bombyx_W_chromosome}"
SPECIES="${SPECIES:-mori}"
K="${K:-31}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"
KMC_MEM="${KMC_MEM:-48}"

SET="${ROOT}/Kmer/criteria/${SPECIES}${OUT_TAG:+_${OUT_TAG}}/female_specific"
OUT="${ROOT}/Kmer/criteria/${SPECIES}${OUT_TAG:+_${OUT_TAG}}/W_validation"
TMP="${OUT}/tmp"

mkdir -p "${OUT}" "${TMP}" "${ROOT}/logs"
module purge
module load kmc/3.2.4

echo "=============================================================="
echo " Female-specific k-mers against assembled W, ${SPECIES}"
echo "=============================================================="
echo " set        : ${SET}"
echo " assemblies : ${SIM_ROOT}/Assemblies/subsets"
echo " k          : ${K}"
echo

for ext in kmc_pre kmc_suf; do
    [[ -s "${SET}.${ext}" ]] || { echo "Missing ${SET}.${ext}. Run 12_kmer_criteria.sh." >&2; exit 1; }
done

count_db() {
    local db="$1" h
    [[ -s "${db}.kmc_pre" ]] || { echo 0; return; }
    h=$(mktemp "${TMP}/hist.XXXXXX")
    if kmc_tools -t"${THREADS}" transform "${db}" histogram "${h}" -cx1000000 >/dev/null 2>&1; then
        awk '{s += $2} END {printf "%d", s}' "${h}"
    else
        printf 'NA'
    fi
    rm -f "${h}"
}

N_SET=$(count_db "${SET}")
echo " k-mers in the set : ${N_SET}"
echo

: > "${OUT}/partition.tsv"
printf 'assembly\tW_bp\tW_only\tW_and_rest\trest_only\tneither\ttotal\n' >> "${OUT}/partition.tsv"

# ---------------------------------------------------------------------------
# One assembly at a time
# ---------------------------------------------------------------------------
for asm in p50T_ASM2736675v1 p50ma_ASM3026992v2; do

    W_FA="${SIM_ROOT}/Assemblies/subsets/${asm}_W.fas.gz"
    R_FA="${SIM_ROOT}/Assemblies/subsets/${asm}_noW.fas.gz"

    echo "=============================================================="
    echo " ${asm}"
    echo "=============================================================="

    missing=0
    for f in "${W_FA}" "${R_FA}"; do
        [[ -s "${f}" ]] || { echo " missing ${f}" >&2; missing=1; }
    done
    if (( missing == 1 )); then
        echo " skipping ${asm}" >&2
        echo
        continue
    fi

    W_BP=$(awk '{s += $2} END {print s+0}' "${W_FA}.fai" 2>/dev/null || echo 0)
    echo " W sequence : ${W_BP} bp"

    # Count the assembly's own k-mers. -ci1 because presence in an assembly is
    # presence: there is no depth to threshold and no error to exclude.
    for part in W noW; do
        fa="${SIM_ROOT}/Assemblies/subsets/${asm}_${part}.fas.gz"
        db="${TMP}/${asm}_${part}"
        if [[ ! -s "${db}.kmc_pre" ]]; then
            echo " counting ${part} ..."
            mkdir -p "${db}.tmp"
            kmc -k"${K}" -ci1 -cs255 -fm -t"${THREADS}" -m"${KMC_MEM}" \
                "${fa}" "${db}" "${db}.tmp" >"${OUT}/kmc_${asm}_${part}.log" 2>&1 \
                || { echo " kmc failed on ${fa}; see ${OUT}/kmc_${asm}_${part}.log" >&2; exit 1; }
            rm -rf "${db}.tmp"
        fi
        printf '   %-4s %s distinct %s-mers\n' "${part}" "$(count_db "${db}")" "${K}"
    done

    DB_W="${TMP}/${asm}_W"
    DB_R="${TMP}/${asm}_noW"

    # in the W at all
    kmc_tools -t"${THREADS}" simple "${SET}" "${DB_W}" intersect "${TMP}/${asm}_inW" \
        >/dev/null 2>&1 || { echo " intersect failed" >&2; exit 1; }
    n_inW=$(count_db "${TMP}/${asm}_inW")

    # in the W and nowhere else in that assembly
    kmc_tools -t"${THREADS}" simple "${TMP}/${asm}_inW" "${DB_R}" kmers_subtract \
              "${TMP}/${asm}_Wonly" >/dev/null 2>&1 || { echo " subtract failed" >&2; exit 1; }
    n_Wonly=$(count_db "${TMP}/${asm}_Wonly")

    # in neither part of the assembly
    kmc_tools -t"${THREADS}" simple "${SET}" "${DB_W}" kmers_subtract \
              "${TMP}/${asm}_notW" >/dev/null 2>&1 || exit 1
    kmc_tools -t"${THREADS}" simple "${TMP}/${asm}_notW" "${DB_R}" kmers_subtract \
              "${TMP}/${asm}_neither" >/dev/null 2>&1 || exit 1
    n_neither=$(count_db "${TMP}/${asm}_neither")

    n_both=$(( n_inW - n_Wonly ))

    n_rest=$(( N_SET - n_Wonly - n_both - n_neither ))
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
           "${asm}" "${W_BP}" "${n_Wonly}" "${n_both}" "${n_rest}" "${n_neither}" "${N_SET}" \
           >> "${OUT}/partition.tsv"

    awk -v t="${N_SET}" -v a="${n_Wonly}" -v b="${n_both}" -v c="${n_neither}" -v r="${n_rest}" -v w="${n_inW}" '
        BEGIN {
            printf "\n   in the W at all   %10d  %6.2f%%\n", w, 100*w/t
            printf "     W only          %10d  %6.2f%%\n", a, 100*a/t
            printf "     W and elsewhere %10d  %6.2f%%\n", b, 100*b/t
            printf "   outside the W     %10d  %6.2f%%\n", r, 100*r/t
            printf "   in neither        %10d  %6.2f%%\n", c, 100*c/t
            if (r < 0)
                printf "\n   WARNING: the derived outside-W count is negative (%d). The\n   operations are not disjoint and these shares are unsafe.\n", r
        }'
    echo

    # Keep the diagnostic set from p50T, which is the assembly whose real HiFi
    # reads we hold and so the one the read scoring will be tested against.
    if [[ "${asm}" == "p50T_ASM2736675v1" && -s "${TMP}/${asm}_Wonly.kmc_pre" ]]; then
        kmc_tools -t"${THREADS}" transform "${TMP}/${asm}_Wonly" dump "${OUT}/W_only.kmers" \
            >/dev/null 2>&1 && echo " diagnostic set written: ${OUT}/W_only.kmers"
        echo
    fi
done

# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------
{
    echo "=============================================================="
    echo " Summary"
    echo "=============================================================="
    echo
    column -t "${OUT}/partition.tsv"
    echo
    echo "W_only is the number that matters: k-mers present in the assembled W"
    echo "and absent from every other chromosome of the same assembly. Those are"
    echo "diagnostic of the W on their own, and a read carrying several of them"
    echo "can be assigned on that basis."
    echo
    echo "W_and_rest are W sequence that is not diagnostic, because the same"
    echo "sequence occurs on the autosomes. They are not errors and should not"
    echo "be discarded from the set, but a read carrying only these cannot be"
    echo "called W from them."
    echo
    echo "neither is expected to be substantial and is not a failure. The six"
    echo "females are not the assembled strain, and the W is both the fastest"
    echo "evolving and the most repetitive chromosome in the genome, so W"
    echo "variation missing from any one assembly is the normal case. It becomes"
    echo "a concern only if it is so large that the W_only share is negligible,"
    echo "which would mean the criteria are finding something other than W."
    echo
    echo "The two assemblies should broadly agree. p50ma's W is reported as"
    echo "introgressed from B. mandarina and is 2.6 Mb longer than p50T's, so"
    echo "exact agreement is not expected, but a large discrepancy in the W_only"
    echo "share would need explaining before either number is quoted."
} | tee "${OUT}/summary.txt"

echo
echo "Partition : ${OUT}/partition.tsv"
echo "Summary   : ${OUT}/summary.txt"
echo "Diagnostic: ${OUT}/W_only.kmers"
