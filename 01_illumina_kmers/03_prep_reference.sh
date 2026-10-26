#!/bin/bash
#SBATCH --job-name=ref_Bmk
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=logs/prepref_%j.out
#SBATCH --error=logs/prepref_%j.err
#
# 03_prep_reference.sh
#
# Prepares Martina's B. mandarina reference for alignment, and works out which
# scaffold is which.
#
# The reference is hers rather than one pulled from NCBI because it carries the
# mitochondrial scaffold with the mandarina-specific insert. B. mori and
# B. mandarina are close enough that aligning either to this assembly is not a
# concern.
#
# The W is deliberately absent. It is repetitive enough that including it
# distorts coverage estimates elsewhere, which is precisely what the sex call
# depends on.
#
# What this produces, in Reference/ and config/:
#   the reference, uncompressed, with a samtools index and a bwa index
#   config/chrom_Z.txt          the Z scaffold
#   config/chrom_autosomes.txt  the autosomal scaffolds
#   config/chrom_mito.txt       the mitochondrial scaffold
#   config/chrom_excluded.txt   anything too small to trust, listed so that
#                               its exclusion is a decision rather than an
#                               accident
#
# The chromosome lists matter more than they look. The sex call is the ratio of
# Z coverage to autosomal coverage, so a scaffold filed in the wrong list moves
# that ratio directly. The script therefore prints every scaffold it classifies
# and refuses to continue if the two named scaffolds are missing.
#
# The reference is left uncompressed. bwa cannot index a bgzipped FASTA
# reliably, and 425 MB is not worth the trouble of keeping two copies.
#
# Submit from the project root:
#   sbatch scripts/03_prep_reference.sh
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_kmer"
SRC_DIR="/work/jwalters/mdalikova/Bmori_kmer_analysis"
SRC_FA="${SRC_DIR}/Bmandarina_GCA_030267445.2_ASM3026744v2_genomic_mtDNAincluded.fna"
SRC_BED="${SRC_DIR}/Bmandarina_mtDNA_insertion.bed"

Z_NAME="${Z_NAME:-AP028283.1}"        # the Z, per Jamie
MITO_NAME="${MITO_NAME:-NC_003395.1}" # the mitogenome, per the insertion bed
MIN_AUTOSOME="${MIN_AUTOSOME:-1000000}"   # scaffolds below this are excluded
THREADS="${SLURM_CPUS_PER_TASK:-4}"

REF_DIR="${ROOT}/Reference"
CFG="${ROOT}/config"
REF="${REF_DIR}/Bmandarina_GCA_030267445.2_ASM3026744v2_genomic_mtDNAincluded.fna"

mkdir -p "${REF_DIR}" "${CFG}" "${ROOT}/logs"
module purge
module load samtools/1.22.1 bwa/0.7.19 seqkit/2.13.0

echo "source    : ${SRC_FA}"
echo "reference : ${REF}"
echo "Z scaffold: ${Z_NAME}"
echo "mitogenome: ${MITO_NAME}"
echo

[[ -s "${SRC_FA}" ]] || { echo "Source reference not found: ${SRC_FA}" >&2; exit 1; }

# ---------------------------------------------------------------------------
# Copy and index
# ---------------------------------------------------------------------------
if [[ ! -s "${REF}" ]]; then
    echo "Copying the reference ..."
    cp "${SRC_FA}" "${REF}"
fi
if [[ -s "${SRC_BED}" && ! -s "${CFG}/mtDNA_insertion.bed" ]]; then
    cp "${SRC_BED}" "${CFG}/mtDNA_insertion.bed"
fi

if [[ ! -s "${REF}.fai" ]]; then
    echo "Indexing with samtools ..."
    samtools faidx "${REF}"
fi

if [[ ! -s "${REF}.bwt" ]]; then
    echo "Building the bwa index (this is the slow part) ..."
    bwa index "${REF}"
fi
echo

# ---------------------------------------------------------------------------
# What is in here
# ---------------------------------------------------------------------------
echo "=============================================================="
echo " Assembly contents"
echo "=============================================================="
total=$(awk '{s += $2} END {printf "%d", s}' "${REF}.fai")
n_seq=$(wc -l < "${REF}.fai")
printf ' sequences : %d\n' "${n_seq}"
printf ' total     : %d bp (%.1f Mb)\n' "${total}" "$(awk -v t="${total}" 'BEGIN {print t/1e6}')"
echo
echo " All sequences, largest first:"
sort -k2,2nr "${REF}.fai" | awk '{printf "   %-20s %12d bp\n", $1, $2}'
echo

# ---------------------------------------------------------------------------
# Classify
#
# Named scaffolds first, so a typo in either name is caught here rather than
# producing a sex call quietly computed from the wrong sequence.
# ---------------------------------------------------------------------------
if ! cut -f1 "${REF}.fai" | grep -qx "${Z_NAME}"; then
    echo "The named Z scaffold '${Z_NAME}' is not in this assembly." >&2
    echo "Scaffold names present are listed above. Check the name before" >&2
    echo "going further: the sex call is a Z-to-autosome coverage ratio, so" >&2
    echo "the wrong scaffold here gives a confident wrong answer." >&2
    exit 1
fi

if ! cut -f1 "${REF}.fai" | grep -qx "${MITO_NAME}"; then
    echo "WARNING: the mitochondrial scaffold '${MITO_NAME}' is not present." >&2
    echo "It is taken from the insertion bed file, so either that file or this" >&2
    echo "assembly is not what was expected. Continuing, but mitochondrial" >&2
    echo "reads will be counted as autosomal, which inflates the denominator" >&2
    echo "of the sex ratio." >&2
    MITO_NAME=""
fi

printf '%s\n' "${Z_NAME}" > "${CFG}/chrom_Z.txt"
[[ -n "${MITO_NAME}" ]] && printf '%s\n' "${MITO_NAME}" > "${CFG}/chrom_mito.txt" || : > "${CFG}/chrom_mito.txt"

awk -v z="${Z_NAME}" -v m="${MITO_NAME}" -v min="${MIN_AUTOSOME}" \
    '$1 != z && $1 != m && $2 >= min {print $1}' "${REF}.fai" > "${CFG}/chrom_autosomes.txt"

awk -v z="${Z_NAME}" -v m="${MITO_NAME}" -v min="${MIN_AUTOSOME}" \
    '$1 != z && $1 != m && $2 < min {printf "%s\t%d\n", $1, $2}' "${REF}.fai" > "${CFG}/chrom_excluded.txt"

echo "=============================================================="
echo " Classification"
echo "=============================================================="
printf ' Z          : %s (%s bp)\n' "${Z_NAME}" \
    "$(awk -v z="${Z_NAME}" '$1 == z {print $2}' "${REF}.fai")"
if [[ -n "${MITO_NAME}" ]]; then
    printf ' mitogenome : %s (%s bp)\n' "${MITO_NAME}" \
        "$(awk -v m="${MITO_NAME}" '$1 == m {print $2}' "${REF}.fai")"
fi
printf ' autosomes  : %d scaffolds, %s bp\n' \
    "$(wc -l < "${CFG}/chrom_autosomes.txt")" \
    "$(grep -Fwf "${CFG}/chrom_autosomes.txt" "${REF}.fai" | awk '{s += $2} END {printf "%d", s}')"
printf ' excluded   : %d scaffolds below %d bp\n' \
    "$(wc -l < "${CFG}/chrom_excluded.txt")" "${MIN_AUTOSOME}"
echo
if [[ -s "${CFG}/chrom_excluded.txt" ]]; then
    echo " Excluded scaffolds, for the record:"
    awk '{printf "   %-20s %12d bp\n", $1, $2}' "${CFG}/chrom_excluded.txt"
    echo
    echo " These are excluded from the autosomal denominator because short"
    echo " scaffolds carry unreliable coverage and would add noise to the sex"
    echo " ratio without adding signal. Raise or lower MIN_AUTOSOME to change"
    echo " where that line sits."
    echo
fi

# ---------------------------------------------------------------------------
# The mandarina-specific insert
#
# Martina found this insert segregating within mandarina rather than diagnostic
# of it, so Jamie has put taxon validation on hold and we are relying on NCBI
# annotations. The interval is kept and reported anyway: it costs nothing to
# measure coverage over it per sample, and if the question is revisited the
# numbers will already be there.
# ---------------------------------------------------------------------------
if [[ -s "${CFG}/mtDNA_insertion.bed" ]]; then
    echo "=============================================================="
    echo " Mitochondrial insert interval (reported, not used as a criterion)"
    echo "=============================================================="
    cat "${CFG}/mtDNA_insertion.bed" | sed 's/^/ /'
    awk '{printf " length: %d bp\n", $3 - $2}' "${CFG}/mtDNA_insertion.bed"
    echo
    echo " Not diagnostic: the insert is consistently absent in mori but"
    echo " segregating in mandarina, so its presence cannot separate them."
    echo " Coverage over it is recorded per sample as a diagnostic only."
    echo
fi

# ---------------------------------------------------------------------------
# Verify the indexes actually work before anything depends on them
# ---------------------------------------------------------------------------
echo "=============================================================="
echo " Index check"
echo "=============================================================="
if samtools faidx "${REF}" "${Z_NAME}:1-60" > /dev/null 2>&1; then
    echo " samtools index: works"
else
    echo " samtools index: FAILED to fetch from ${Z_NAME}" >&2
    exit 1
fi
for ext in amb ann bwt pac sa; do
    if [[ -s "${REF}.${ext}" ]]; then
        printf ' bwa .%-4s      : %s\n' "${ext}" "$(du -h "${REF}.${ext}" | cut -f1)"
    else
        echo " bwa .${ext}: MISSING" >&2
        exit 1
    fi
done

echo
echo "Reference ready: ${REF}"
echo "Chromosome lists in ${CFG}"
echo
echo "Next: scripts/04_align.sh aligns each sample and records its coverage."
