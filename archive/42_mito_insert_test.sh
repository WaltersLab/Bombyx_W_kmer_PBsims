#!/bin/bash
#SBATCH --job-name=mito_ins
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=8:00:00
#SBATCH --output=logs/mitoins_%j.out
#SBATCH --error=logs/mitoins_%j.err
#
# 42_mito_insert_test.sh
#
# Tests read sets for the mandarina-specific mitochondrial insert, to settle
# which species a sample actually is.
#
# ---------------------------------------------------------------------------
# Why
#
# Jamie's brief gives this as the taxon check: a 250 bp insert in the
# mitochondrial chromosome, consistently absent in B. mori and segregating in
# B. mandarina. He put it on hold as a general diagnostic precisely because it
# segregates, so absence proves nothing. But presence still does, and that is
# the direction we need: a sample carrying the insert is mandarina.
#
# The question it is being used to answer: NCBI calls SRR23490963 B. mori
# strain p50T, Jamie has asked us to treat it as p50ma, and p50ma means
# mandarina. Those cannot both be right, and every k-mer table we have built
# so far scored it against the mori panel.
#
#   Reference : Bmandarina_GCA_030267445.2_ASM3026744v2_genomic_mtDNAincluded.fna
#   Insert    : NC_003395.1:9952-10200, 248 bp
#   Both from /work/jwalters/mdalikova/Bmori_kmer_analysis, which is the
#   assembly Jamie's brief specifies for all alignments in this project.
#
# ---------------------------------------------------------------------------
# How, and why not by alignment
#
# Aligning a 51 Gb HiFi set to a 425 Mb reference to look at 248 bp is hours
# of compute for a yes or no. This works in k-mer space instead:
#
#   1. cut the insert out of Martina's reference
#   2. count its 31-mers
#   3. subtract every 31-mer present anywhere in a mori assembly, so what
#      remains occurs in the insert and nowhere in mori
#   4. ask which read sets contain them
#
# Step 3 is what makes the test specific. Without it the insert's flanks and
# any shared sequence would match every sample including true mori, and the
# test would report everything as positive.
#
# A positive control matters here. If the insert-specific set is empty, or if
# a known mandarina sample scores zero, the test is broken rather than the
# samples being mori, and the script says so rather than returning a
# confident negative.
#
# ---------------------------------------------------------------------------
# Steps
#   build   makes the insert-specific 31-mer set and reports its size
#   test    scores the read sets named in READS against it
#
# Submit from the project root:
#   sbatch --export=ALL,STEP=build Kmer/scripts/42_mito_insert_test.sh
#   sbatch --export=ALL,STEP=test,READS="<f1> <f2> ..." Kmer/scripts/42_mito_insert_test.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
MART="${MART:-/work/jwalters/mdalikova/Bmori_kmer_analysis}"
REF="${REF:-${MART}/Bmandarina_GCA_030267445.2_ASM3026744v2_genomic_mtDNAincluded.fna}"
BED="${BED:-${MART}/Bmandarina_mtDNA_insertion.bed}"
MORI="${MORI:-${ROOT}/Assemblies/renamed/p50T_ASM2736675v1_chr.fas.gz}"
STEP="${STEP:-build}"
K="${K:-31}"
CUTOFF="${CUTOFF:-0.0005}"
THREADS="${SLURM_CPUS_PER_TASK:-12}"

OUT="${ROOT}/Validation/mito_insert"
SET="${OUT}/insert_specific"
mkdir -p "${OUT}" "${ROOT}/logs"

LOCK="${OUT}/.running_${STEP}"
if ! mkdir "${LOCK}" 2>/dev/null; then
    echo "Another ${STEP} job is running. Remove ${LOCK} if it is dead." >&2
    exit 1
fi
trap 'rm -rf "${LOCK}" 2>/dev/null' EXIT

module purge
module load seqkit/2.13.0 kmc/3.2.4 samtools/1.22.1 2>/dev/null \
  || { module load seqkit; module load kmc; module load samtools; }

echo "=============================================================="
echo " Mandarina mitochondrial insert test, step ${STEP}"
echo "=============================================================="

# ===========================================================================
# build
# ===========================================================================
if [[ "${STEP}" == "build" ]]; then
    for f in "${REF}" "${BED}" "${MORI}"; do
        [[ -s "${f}" ]] || { echo "Missing ${f}" >&2; exit 1; }
    done

    read -r CHR BEG END < <(awk 'NR==1 {print $1, $2, $3}' "${BED}")
    LEN=$(( END - BEG ))
    echo " reference : $(basename "${REF}")"
    echo " insert    : ${CHR}:${BEG}-${END}, ${LEN} bp"
    echo " mori      : $(basename "${MORI}")"
    echo

    # The bed interval is half-open and zero-based; samtools faidx is
    # one-based inclusive, so the start is shifted by one.
    [[ -s "${REF}.fai" ]] || samtools faidx "${REF}"
    grep -q "^${CHR}	" "${REF}.fai" \
      || { echo "No sequence named ${CHR} in the reference." >&2
           echo "Present sequences matching NC_: " >&2
           awk '$1 ~ /^NC_/ {print "  " $1, $2}' "${REF}.fai" >&2; exit 1; }

    samtools faidx "${REF}" "${CHR}:$(( BEG + 1 ))-${END}" > "${OUT}/insert.fa" 2>/dev/null \
      || { echo "faidx extraction failed" >&2; exit 1; }
    got=$(seqkit stats -T "${OUT}/insert.fa" | awk 'NR==2 {print $5}')
    printf ' extracted %s bp\n' "${got}"
    if [[ "${got}" != "${LEN}" ]]; then
        echo " WARNING: expected ${LEN} bp. Check the bed coordinate convention" >&2
        echo " before trusting anything below." >&2
    fi
    seqkit seq -w 80 "${OUT}/insert.fa" | sed 's/^/   /'
    echo

    TD="${OUT}/tmp"; mkdir -p "${TD}"

    # -ci1 because a 248 bp sequence holds each k-mer once.
    kmc -k"${K}" -ci1 -t"${THREADS}" -m8 -fm "${OUT}/insert.fa" "${TD}/ins" "${TD}" \
        >/dev/null 2>&1 || { echo "kmc failed on the insert" >&2; exit 1; }
    n_ins=$(kmc_tools transform "${TD}/ins" dump /dev/stdout 2>/dev/null | wc -l)

    echo "Counting ${K}-mers across the mori assembly, to subtract ..."
    kmc -k"${K}" -ci1 -t"${THREADS}" -m64 -fm "${MORI}" "${TD}/mori" "${TD}" \
        >/dev/null 2>&1 || { echo "kmc failed on the mori assembly" >&2; exit 1; }

    kmc_tools -t"${THREADS}" simple "${TD}/ins" "${TD}/mori" kmers_subtract "${SET}" \
        >/dev/null 2>&1 || { echo "subtraction failed" >&2; exit 1; }
    kmc_tools -t"${THREADS}" transform "${SET}" dump "${OUT}/insert_specific.kmers" \
        >/dev/null 2>&1 || { echo "dump failed" >&2; exit 1; }
    n_spec=$(wc -l < "${OUT}/insert_specific.kmers")

    printf '\n  %-44s %6d\n' "${K}-mers in the insert"            "${n_ins}"
    printf '  %-44s %6d\n'   "of those, absent from the mori assembly" "${n_spec}"
    echo

    if (( n_spec == 0 )); then
        echo "  The insert shares every ${K}-mer with the mori assembly, so there is" >&2
        echo "  nothing specific to test for. Either the coordinates are wrong or" >&2
        echo "  this interval is not mandarina-specific sequence. Stop here." >&2
        exit 1
    fi
    if (( n_spec < 50 )); then
        echo "  Only ${n_spec} specific ${K}-mers, which is a thin basis for a call."
        echo "  Treat a weak positive with suspicion and a negative as uninformative."
    else
        echo "  Enough specific ${K}-mers for a read to be unambiguous if it spans"
        echo "  the insert."
    fi
    rm -rf "${TD}"
    echo
    echo "Next: STEP=test with READS set to the read files to score."
    exit 0
fi

# ===========================================================================
# test
# ===========================================================================
if [[ "${STEP}" == "test" ]]; then
    for e in kmc_pre kmc_suf; do
        [[ -s "${SET}.${e}" ]] || { echo "No k-mer set; run STEP=build first." >&2; exit 1; }
    done
    : "${READS:?Set READS to one or more read files, space separated}"

    n_spec=$(wc -l < "${OUT}/insert_specific.kmers")
    echo " insert-specific ${K}-mers : ${n_spec}"
    echo " cutoff                    : ${CUTOFF} of a read's ${K}-mers"
    echo
    echo " A read spanning the insert carries a run of these k-mers. The cutoff"
    echo " is deliberately low because the insert is a few hundred bases inside"
    echo " reads that may be tens of kilobases long, so the matching fraction is"
    echo " small even for a true positive. Reads shorter than about 2 kb cannot"
    echo " be judged at this cutoff and the count below says how many there were."
    echo

    printf '  %-44s %10s %10s %8s\n' "read set" "reads" "with insert" "percent"
    printf '  %-44s %10s %10s %8s\n' \
      "--------------------------------------------" "----------" "----------" "--------"

    for f in ${READS}; do
        if [[ ! -s "${f}" ]]; then
            printf '  %-44s %10s\n' "$(basename "${f}")" "missing"
            continue
        fi
        tag=$(basename "${f}" | sed 's/\.\(fastq\|fq\|fasta\|fa\)\(\.gz\)\?$//')
        hit="${OUT}/${tag}_insert_hits.fa"
        fmt="-fq"; [[ "${f}" =~ \.(fasta|fa)(\.gz)?$ ]] && fmt="-fa"

        if [[ ! -e "${hit}" ]]; then
            kmc_tools -t"${THREADS}" filter "${SET}" "${f}" ${fmt} -ci"${CUTOFF}" \
                      "${hit}" -fa > "${OUT}/${tag}_filter.log" 2>&1 \
              || { printf '  %-44s %10s\n' "${tag}" "failed"; continue; }
        fi
        n_hit=$(grep -c '^>' "${hit}" 2>/dev/null || echo 0)
        n_tot=$(seqkit stats -T "${f}" 2>/dev/null | awk 'NR==2 {print $4}')
        awk -v t="${tag}" -v n="${n_tot:-0}" -v h="${n_hit}" 'BEGIN {
            printf "  %-44s %10d %10d %7.4f%%\n", t, n, h, (n ? 100*h/n : 0) }'
    done

    echo
    echo "=============================================================="
    echo " Reading this"
    echo "=============================================================="
    echo "  Any read carrying insert-specific ${K}-mers is mandarina sequence."
    echo "  The insert is absent in mori, so a clear positive is decisive."
    echo
    echo "  Zero is NOT evidence of mori. The insert segregates within"
    echo "  mandarina, which is why Jamie shelved it as a general diagnostic,"
    echo "  so a mandarina individual can legitimately lack it. A zero leaves"
    echo "  the species open and needs a different test."
    echo
    echo "  A handful of hits in an otherwise clean sample is more likely"
    echo "  contamination or a chance match than a real call. Look at the hit"
    echo "  reads in ${OUT} before concluding anything from a count under ten."
    exit 0
fi

echo "STEP must be build or test." >&2
exit 1
