#!/bin/bash
#SBATCH --job-name=deliver
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=logs/deliver_%j.out
#SBATCH --error=logs/deliver_%j.err
#
# 34_deliverables.sh
#
# Builds the six outputs Jamie asked for, per dataset:
#
#   1. a table of every female-specific k-mer identified from the samples
#   2. a table of the subset that are W chromosome k-mers
#   3. a FASTA of the PacBio reads called W, with annotated headers
#
# Naming follows Jamie's supplemental table: DATASET=p50ma is SRR23490963.
#
# ---------------------------------------------------------------------------
# What the three outputs actually contain
#
# The k-mer tables come from the Illumina resequencing panel, not from the
# PacBio data, so they are a property of the species panel rather than of the
# individual being parsed. Both datasets are therefore scored against the same
# mori k-mer set; what differs between them is the reads.
#
#   <ds>_kmers_all.tsv     every k-mer meeting the criteria, with its count,
#                          which is the number of panel females carrying it
#   <ds>_kmers_W.tsv       the subset present in an assembled W and absent
#                          from every other chromosome of that assembly, so
#                          these are the diagnostic ones
#   <ds>_W_reads.fasta     the called reads, headers carrying the read length,
#                          the cutoff used, and what the alignment made of
#                          each read so the two methods can be cross-checked
#
# Each file opens with a provenance block naming the samples, the thresholds
# and the assembly used, so none of them can be read out of context later.
#
# ---------------------------------------------------------------------------
# Submit from the project root:
#   sbatch --export=ALL,DATASET=p50ma Kmer/scripts/34_deliverables.sh
#   sbatch --export=ALL,DATASET=p50T  Kmer/scripts/34_deliverables.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
KMER_ROOT="${KMER_ROOT:-/scratch/y344n359/Bombyx_W_kmer}"
DATASET="${DATASET:-p50ma}"
SPECIES="${SPECIES:-mori}"
CUTOFF="${CUTOFF:-0.02}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

case "${DATASET}" in
    p50ma)
        ACC="SRR23490963"
        ASM="p50T_ASM2736675v1"
        BASE="${ROOT}/Partition/${ACC}_full"
        ;;
    p50T)
        ACC="${ACC:-}"
        ASM="${ASM:-p50ma_ASM3026992v2}"
        BASE="${ROOT}/Partition/${ACC:-UNSET}_full"
        ;;
    *)
        echo "DATASET must be p50ma or p50T" >&2; exit 1 ;;
esac

OUT="${ROOT}/Deliverables"
mkdir -p "${OUT}" "${ROOT}/logs"

SET_DB="${KMER_ROOT}/Kmer/criteria/${SPECIES}/female_specific"
W_KMERS="${KMER_ROOT}/Kmer/criteria/${SPECIES}/W_validation/W_only.kmers"
TRAIT="${KMER_ROOT}/Kmer/meta/${SPECIES}_trait.csv"
READS="${BASE}/W_reads.fastq.gz"
IDS="${BASE}/called_c${CUTOFF}.ids"
STATUS="${BASE}/read_status.tsv"
TRUTH="${BASE}/W_reads_alignment.txt"

echo "=============================================================="
echo " Deliverables for ${DATASET}"
echo "=============================================================="
echo " accession : ${ACC:-NOT SET}"
echo " assembly  : ${ASM}"
echo " k-mer set : ${SET_DB}"
echo " output    : ${OUT}"
echo

module purge
module load kmc/3.2.4 seqkit/2.13.0 2>/dev/null || { module load kmc; module load seqkit; }

# ---------------------------------------------------------------------------
# A provenance header, written into every file
# ---------------------------------------------------------------------------
provenance() {
    local what="$1"
    echo "# ${what}"
    echo "# dataset              ${DATASET}"
    echo "# pacbio accession     ${ACC:-not set}"
    echo "# assembly used        ${ASM}"
    echo "# k                    31"
    echo "# generated            $(date -Is)"
    echo "#"
    echo "# k-mer criteria: present at count >= 4 in at least 3 panel females,"
    echo "# absent from every panel male at count >= 2."
    if [[ -s "${TRAIT}" ]]; then
        echo "# panel:"
        awk -F, 'NR>1 {sub(/\.fastq\.gz$/,"",$1); printf "#   %-14s %s\n", $1, $2}' "${TRAIT}"
    fi
    echo "#"
}

# ---------------------------------------------------------------------------
# 1 and 2: the k-mer tables
# ---------------------------------------------------------------------------
for ext in kmc_pre kmc_suf; do
    [[ -s "${SET_DB}.${ext}" ]] || { echo "Missing ${SET_DB}.${ext}" >&2; exit 1; }
done

ALL="${OUT}/${DATASET}_kmers_all.tsv"
if [[ ! -s "${ALL}" ]]; then
    echo "Writing the full k-mer table ..."
    kmc_tools -t"${THREADS}" transform "${SET_DB}" dump "${OUT}/.tmp_all" \
        >/dev/null 2>&1 || { echo "dump failed" >&2; exit 1; }
    {
        provenance "All female-specific 31-mers"
        echo "# count is the number of panel females carrying the k-mer."
        echo "#"
        printf 'kmer\tn_females\n'
        sort -k1,1 "${OUT}/.tmp_all"
    } > "${ALL}"
    rm -f "${OUT}/.tmp_all"
fi
echo "  ${ALL}  $(grep -vc '^#' "${ALL}") rows"

WTAB="${OUT}/${DATASET}_kmers_W.tsv"
if [[ ! -s "${WTAB}" ]]; then
    if [[ -s "${W_KMERS}" ]]; then
        echo "Writing the W k-mer table ..."
        {
            provenance "W chromosome 31-mers"
            echo "# The subset of the table above that is present in the assembled W of"
            echo "# ${ASM} and absent from every other chromosome of that assembly, so"
            echo "# each of these is diagnostic of the W on its own."
            echo "#"
            printf 'kmer\tn_females\n'
            awk '{print $1}' "${W_KMERS}" | sort -u > "${OUT}/.tmp_w"
            join -t$'\t' "${OUT}/.tmp_w" <(grep -v '^#' "${ALL}" | tail -n +2 | sort -k1,1)
        } > "${WTAB}"
        rm -f "${OUT}/.tmp_w"
    else
        echo "  No W k-mer list at ${W_KMERS}; run 14_validate_against_W.sh" >&2
    fi
fi
[[ -s "${WTAB}" ]] && echo "  ${WTAB}  $(grep -vc '^#' "${WTAB}") rows"
echo

# ---------------------------------------------------------------------------
# 3: the W read FASTA, with annotated headers
# ---------------------------------------------------------------------------
FA="${OUT}/${DATASET}_W_reads.fasta"
if [[ -z "${ACC}" ]]; then
    echo "No accession set for ${DATASET}; skipping the FASTA." >&2
elif [[ ! -s "${READS}" ]]; then
    echo "No called reads at ${READS}." >&2
    echo "Run 31_full_run_W_reads.sh for ${ACC} first." >&2
elif [[ ! -s "${FA}" ]]; then
    echo "Writing the W read FASTA ..."
    sort -u "${TRUTH}" > "${OUT}/.tmp_truth" 2>/dev/null || : > "${OUT}/.tmp_truth"

    seqkit fx2tab -nl "${READS}" | awk '{print $1"\t"$NF}' | sort -k1,1 > "${OUT}/.tmp_len"
    sort -k1,1 "${STATUS}" 2>/dev/null > "${OUT}/.tmp_status" || : > "${OUT}/.tmp_status"

    # One annotation line per read: length, where the alignment put it, and
    # how much of the read that alignment covered.
    join -t$'\t' -a1 -e NA -o 0,1.2,2.2,2.4 "${OUT}/.tmp_len" "${OUT}/.tmp_status" \
      | awk -F'\t' -v ds="${DATASET}" -v acc="${ACC}" -v cut="${CUTOFF}" \
            -v truth="${OUT}/.tmp_truth" '
          BEGIN { while ((getline t < truth) > 0) onW[t] = 1 }
          { aln = ($3 == "NA" ? "unmapped" : $3)
            cls = (($1 in onW) ? "aligned_W" : (aln == "unmapped" ? "unmapped" : "aligned_" aln))
            printf "%s\tdataset=%s accession=%s len=%s call=W method=kmer31 cutoff=%s aln=%s aln_cov=%s\n",
                   $1, ds, acc, $2, cut, cls, $4 }' > "${OUT}/.tmp_hdr"

    {
        provenance "PacBio HiFi reads called W" | sed 's/^/;/'
        seqkit fq2fa "${READS}" 2>/dev/null \
          | seqkit replace -p '^(\S+).*$' -r '$1 {kv}' -k "${OUT}/.tmp_hdr" --keep-key 2>/dev/null \
          || seqkit fq2fa "${READS}" 2>/dev/null
    } > "${FA}"
    rm -f "${OUT}/.tmp_truth" "${OUT}/.tmp_len" "${OUT}/.tmp_status" "${OUT}/.tmp_hdr"
fi

if [[ -s "${FA}" ]]; then
    echo "  ${FA}"
    seqkit stats -a "${FA}" 2>/dev/null | sed 's/^/    /'
    echo "  first headers:"
    grep '^>' "${FA}" | head -3 | sed 's/^/    /'
fi

echo
echo "=============================================================="
echo " Files"
echo "=============================================================="
ls -la "${OUT}"/${DATASET}_* 2>/dev/null | sed 's/^/  /'
