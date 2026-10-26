#!/bin/bash
#SBATCH --job-name=taxon_Bmk
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=logs/taxon_%A_%a.out
#SBATCH --error=logs/taxon_%A_%a.err
#
# 06_taxon_check.sh
#
# Decides whether each sample is B. mori or B. mandarina from mitochondrial
# sequence, rather than trusting the NCBI annotation.
#
# ---------------------------------------------------------------------------
# Why not the insert
#
# The original plan was the 248 bp mandarina-specific insert, but Martina found
# it segregating within mandarina rather than fixed, so Jamie put that on hold.
# Note what survives of it: the insert is consistently absent in mori, so
# PRESENCE still means mandarina. What fails is absence, which no longer
# distinguishes a mori sample from a mandarina one that happens to lack it. So
# it is a one-sided test, and 04_align.sh records depth over the interval for
# exactly that purpose. An annotated-mori sample carrying the insert would be
# worth investigating.
#
# This script uses a stronger signal instead: divergence across the whole
# mitogenome. The two species' mitogenomes differ by roughly 3 to 4%, which at
# mitochondrial copy number is an enormous margin. The same comparison settled
# the question earlier in this project's simulation work, where the real p50ma
# reads matched mandarina at 99.41% against 96.25% for mori, and the p50T reads
# matched mori at 99.58% against 96.39% for mandarina. Those are not marginal
# calls.
# ---------------------------------------------------------------------------
#
# How it works, per sample:
#   pull the reads that aligned to the mitochondrial scaffold out of the CRAM
#   realign them to a two-sequence reference holding both mitogenomes
#   for each read, take its best alignment and record which mitogenome it chose
#   and at what identity
#
# The verdict rests on two numbers that should agree: which mitogenome more
# reads prefer, and the gap in mean identity between the two. A sample whose
# reads split evenly, or where the identity gap is small, is reported as
# ambiguous rather than forced, since that is what contamination or a mixed
# library looks like.
#
# Mitochondrial reads are a small fraction of a library but sit at high copy
# number, so a 25-fold sample yields thousands of them, which is ample.
#
# Build the two-mitogenome reference once:
#   bash scripts/06_taxon_check.sh --build-ref
#
# Then one sample per array task:
#   sbatch --array=1-14,16,20%4 scripts/06_taxon_check.sh
#
# Then collect:
#   bash scripts/06_taxon_check.sh --summarise
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_kmer"
SIMROOT="/scratch/y344n359/Bombyx_W_chromosome"
MANIFEST="${ROOT}/config/samples.tsv"
CFG="${ROOT}/config"
ALN_DIR="${ROOT}/Alignment"
OUT="${ROOT}/Taxon"
REF="${ROOT}/Reference/Bmandarina_GCA_030267445.2_ASM3026744v2_genomic_mtDNAincluded.fna"
MITO_REF="${ROOT}/Reference/both_mitogenomes.fasta"

# The mitochondrial scaffold in the alignment reference, from the insert bed
MITO_SCAF="${MITO_SCAF:-NC_003395.1}"

# Minimum identity gap, in percentage points, to call a species rather than
# report ambiguity. The expected gap is 3 or more, so 1.0 is generous and
# anything below it genuinely needs looking at.
MIN_GAP="${MIN_GAP:-1.0}"
MIN_READS="${MIN_READS:-100}"
THREADS="${SLURM_CPUS_PER_TASK:-4}"

mkdir -p "${OUT}" "${ROOT}/logs"

# ---------------------------------------------------------------------------
# Build the two-mitogenome reference
#
# Both sequences are already in the simulation project's config, having been
# fetched for the mitochondrial copy-number work. If they are not there the
# accessions are NC_002355.1 (B. mori) and NC_003395.1 (B. mandarina).
# ---------------------------------------------------------------------------
if [[ "${1:-}" == "--build-ref" ]]; then
    module purge
    module load samtools/1.22.1 bwa/0.7.19 seqkit/2.13.0

    MORI=$(ls "${SIMROOT}"/config/*NC_002355* 2>/dev/null | head -1 || true)
    MAND=$(ls "${SIMROOT}"/config/*NC_003395* 2>/dev/null | head -1 || true)

    if [[ -z "${MORI}" || -z "${MAND}" ]]; then
        echo "Could not find both mitogenomes under ${SIMROOT}/config/" >&2
        echo "Found mori    : ${MORI:-none}" >&2
        echo "Found mandarina: ${MAND:-none}" >&2
        echo >&2
        echo "They were fetched for the mitochondrial copy-number work. If" >&2
        echo "they have moved, the accessions are NC_002355.1 (B. mori) and" >&2
        echo "NC_003395.1 (B. mandarina)." >&2
        exit 1
    fi

    echo "mori mitogenome      : ${MORI}"
    echo "mandarina mitogenome : ${MAND}"
    echo

    # Headers rewritten to unambiguous labels, so a result cannot be misread.
    # Both files hold a single record, so replacing the header line and keeping
    # the sequence lines is all that is needed.
    for f in "${MORI}" "${MAND}"; do
        n=$(grep -c '^>' "${f}")
        if (( n != 1 )); then
            echo "${f} holds ${n} records; this expects one." >&2
            exit 1
        fi
    done

    rm -f "${MITO_REF}" "${MITO_REF}.fai"
    {
        echo ">mori_NC_002355.1"
        grep -v '^>' "${MORI}"
        echo ">mandarina_NC_003395.1"
        grep -v '^>' "${MAND}"
    } > "${MITO_REF}"

    samtools faidx "${MITO_REF}"
    bwa index "${MITO_REF}" 2>/dev/null

    echo "Two-mitogenome reference built:"
    awk '{printf "  %-26s %8d bp\n", $1, $2}' "${MITO_REF}.fai"

    # ---------------------------------------------------------------------
    # Verify the margin the whole test depends on
    #
    # If these two sequences are too similar there is nothing to discriminate
    # on. The expected figure is 96 to 97% identity, giving the 3-point gap
    # the call uses. Measured here rather than assumed, by aligning one
    # mitogenome to the other.
    # ---------------------------------------------------------------------
    echo
    echo "Divergence between the two mitogenomes:"
    if command -v minimap2 >/dev/null 2>&1 || module load minimap2/2.30 2>/dev/null; then
        # -c matters: without it minimap2 skips base-level alignment and the
        # match count in column 10 is a chaining estimate, not real matches,
        # which reads far too low. Mitogenomes are circular and these two are
        # deposited from different start points, so the result can fragment
        # into blocks; the longest block is reported rather than a sum across
        # them, since summing mixes in short spurious hits.
        minimap2 -x asm10 -c "${MORI}" "${MAND}" 2>/dev/null \
          | awk -F'\t' '
                { if ($11 + 0 > best_b) { best_b = $11; best_m = $10 }
                  n++ }
                END {
                    if (best_b > 0) {
                        printf "  %d matching bases over %d aligned = %.2f%% identity",
                               best_m, best_b, 100 * best_m / best_b
                        if (n > 1) printf "  (longest of %d blocks)", n
                        printf "\n  divergence: %.2f%%\n", 100 - 100 * best_m / best_b
                    } else {
                        print "  no alignment produced; check the sequences"
                    }
                }'
        echo
        echo "  Expect roughly 94 to 97% identity, so 3 to 6 points of"
        echo "  divergence. That is the margin the call threshold of"
        echo "  ${MIN_GAP} points sits inside. Much above 98% identity and the"
        echo "  test would have too little to work with."
    else
        echo "  minimap2 unavailable; margin not verified."
    fi
    exit 0
fi

# ---------------------------------------------------------------------------
# Summarise
# ---------------------------------------------------------------------------
if [[ "${1:-}" == "--summarise" ]]; then
    echo "=============================================================="
    echo " Taxon assignment from mitochondrial divergence"
    echo "=============================================================="
    echo
    printf '%-12s %-10s %-10s %7s %9s %9s %7s %-12s\n' \
        'accession' 'annotated' 'call' 'reads' 'id_mori' 'id_mand' 'gap' 'agreement'
    for f in "${OUT}"/*.taxon.tsv; do
        [[ -s "${f}" ]] || continue
        tail -n +2 "${f}" | awk -F'\t' '{
            printf "%-12s %-10s %-10s %7s %9s %9s %7s %-12s\n", $1, $2, $3, $4, $5, $6, $7, $8
        }'
    done
    echo
    echo " id_mori and id_mand are mean percentage identity of this sample's"
    echo " mitochondrial reads to each mitogenome. The gap between them is the"
    echo " evidence; a gap below ${MIN_GAP} points is reported as ambiguous."
    echo
    echo "=============================================================="
    echo " Disagreements with the NCBI annotation"
    echo "=============================================================="
    found=0
    for f in "${OUT}"/*.taxon.tsv; do
        [[ -s "${f}" ]] || continue
        tail -n +2 "${f}" | awk -F'\t' '$8 != "agrees" { print "  " $0; found = 1 }
            END { exit !found }' && found=1
    done
    (( found )) || echo "  none"
    exit 0
fi

# ---------------------------------------------------------------------------
# One sample per array task
# ---------------------------------------------------------------------------
TASK="${SLURM_ARRAY_TASK_ID:-1}"
row=$(sed -n "$((TASK + 1))p" "${MANIFEST}")
if [[ -z "${row// /}" ]]; then
    echo "No manifest row for array task ${TASK}." >&2
    exit 1
fi
IFS=$'\t' read -r species acc sex layout platform strategy reads bases cov bytes ftp1 ftp2 <<< "${row}"

module purge
module load samtools/1.22.1 bwa/0.7.19

CRAM="${ALN_DIR}/${species}/${acc}/${acc}.cram"
RESULT="${OUT}/${acc}.taxon.tsv"

echo "=============================================================="
echo " ${acc}  (annotated ${species})"
echo "=============================================================="
echo

for f in "${MITO_REF}" "${MITO_REF}.bwt"; do
    [[ -s "${f}" ]] || { echo "Missing ${f}. Run --build-ref first." >&2; exit 1; }
done
if [[ ! -s "${CRAM}" ]]; then
    echo "No alignment at ${CRAM}; run 04_align.sh first." >&2
    exit 1
fi

TMP="${OUT}/tmp_${acc}"
mkdir -p "${TMP}"

# ---------------------------------------------------------------------------
# Pull the mitochondrial reads out
#
# Taken from the alignment against the mandarina reference, so they are reads
# that resembled a mitogenome closely enough to align there. That is a loose
# filter and deliberately so: the point is to collect mitochondrial reads, not
# to prejudge which species they came from.
# ---------------------------------------------------------------------------
echo "extracting reads aligned to ${MITO_SCAF} ..."
samtools view -@ "${THREADS}" -T "${REF}" -b "${CRAM}" "${MITO_SCAF}" \
    | samtools fastq -@ 2 -n -1 "${TMP}/mito_1.fq" -2 "${TMP}/mito_2.fq" -s /dev/null -0 /dev/null - \
    2> "${TMP}/fastq.log"

n1=$(( $(wc -l < "${TMP}/mito_1.fq") / 4 ))
echo "  ${n1} read pairs"

if (( n1 < MIN_READS )); then
    echo "Fewer than ${MIN_READS} mitochondrial read pairs. Not enough to call." >&2
    printf 'accession\tannotated\tcall\treads\tid_mori\tid_mand\tgap\tagreement\n' > "${RESULT}"
    printf '%s\t%s\tTOO_FEW_READS\t%d\tNA\tNA\tNA\tinsufficient\n' \
           "${acc}" "${species}" "${n1}" >> "${RESULT}"
    exit 0
fi

# ---------------------------------------------------------------------------
# Realign to both mitogenomes at once
#
# Both sequences in one reference means bwa chooses between them per read, and
# the choice is the primary signal. Identity is computed from the NM tag over
# the aligned length, which counts mismatches and indels against the reference.
# ---------------------------------------------------------------------------
echo "realigning to both mitogenomes ..."
bwa mem -t "${THREADS}" "${MITO_REF}" "${TMP}/mito_1.fq" "${TMP}/mito_2.fq" 2> "${TMP}/bwa.log" \
  | samtools view -@ 2 -F 0x900 -q 1 - \
  | awk -F'\t' '
      {
          nm = -1
          for (i = 12; i <= NF; i++) if ($i ~ /^NM:i:/) { split($i, a, ":"); nm = a[3] }
          if (nm < 0) next

          # aligned length from the CIGAR: M, I, D and = X consume reference or
          # query, S and H do not
          cig = $6; alen = 0
          while (match(cig, /^[0-9]+[MIDNSHP=X]/)) {
              op = substr(cig, RSTART + RLENGTH - 1, 1)
              n  = substr(cig, RSTART, RLENGTH - 1) + 0
              if (op ~ /[MID=X]/) alen += n
              cig = substr(cig, RSTART + RLENGTH)
          }
          if (alen <= 0) next

          id = 100 * (1 - nm / alen)
          if ($3 ~ /^mori/)           { n_mori++;  s_mori += id }
          else if ($3 ~ /^mandarina/) { n_mand++;  s_mand += id }
      }
      END {
          printf "%d\t%d\t%.4f\t%.4f\n",
                 n_mori + 0, n_mand + 0,
                 (n_mori ? s_mori / n_mori : 0),
                 (n_mand ? s_mand / n_mand : 0)
      }' > "${TMP}/counts.txt"

IFS=$'\t' read -r n_mori n_mand id_mori id_mand < "${TMP}/counts.txt"

echo
echo "  reads choosing mori      : ${n_mori}  (mean identity ${id_mori}%)"
echo "  reads choosing mandarina : ${n_mand}  (mean identity ${id_mand}%)"

# ---------------------------------------------------------------------------
# Verdict
#
# Two signals, and they should agree. Which mitogenome more reads chose, and
# which gives higher identity among the reads that chose it. If they disagree,
# or the identity gap is small, the sample is ambiguous rather than called.
# ---------------------------------------------------------------------------
read -r call gap agreement < <(awk -v nm="${n_mori}" -v na="${n_mand}" \
    -v im="${id_mori}" -v ia="${id_mand}" -v g="${MIN_GAP}" -v ann="${species}" '
    BEGIN {
        by_count = (nm > na) ? "mori" : (na > nm) ? "mandarina" : "tie"
        by_id    = (im > ia) ? "mori" : (ia > im) ? "mandarina" : "tie"
        gap = im - ia; if (gap < 0) gap = -gap

        if (by_count != by_id || by_count == "tie") call = "AMBIGUOUS"
        else if (gap < g)                          call = "AMBIGUOUS"
        else                                       call = by_count

        agree = (call == "AMBIGUOUS") ? "ambiguous" : (call == ann ? "agrees" : "CONTRADICTS")
        printf "%s %.4f %s\n", call, gap, agree
    }')

printf 'accession\tannotated\tcall\treads\tid_mori\tid_mand\tgap\tagreement\n' > "${RESULT}"
printf '%s\t%s\t%s\t%d\t%s\t%s\t%s\t%s\n' \
       "${acc}" "${species}" "${call}" "${n1}" "${id_mori}" "${id_mand}" "${gap}" "${agreement}" \
       >> "${RESULT}"

echo
echo "  identity gap : ${gap} points"
echo "  call         : ${call}"
echo "  annotated    : ${species}"
echo "  agreement    : ${agreement}"

if [[ "${agreement}" == "CONTRADICTS" ]]; then
    echo
    echo "  This sample's mitochondrial reads say it is ${call}, not ${species}."
    echo "  Mitochondria are maternally inherited, so this reflects the"
    echo "  maternal line. A hybrid or introgressed individual could carry one"
    echo "  species' mitogenome on the other's nuclear background, so this is"
    echo "  reason to look rather than a reason to relabel."
fi

# ---------------------------------------------------------------------------
# The insert, as the one-sided check it still is
# ---------------------------------------------------------------------------
if [[ -s "${ALN_DIR}/${species}/${acc}/${acc}.insert_coverage.txt" ]]; then
    ins=$(awk '/mean_depth_over_insert/ {print $2}' "${ALN_DIR}/${species}/${acc}/${acc}.insert_coverage.txt")
    echo
    echo "  depth over the mandarina insert: ${ins}"
    echo "  The insert segregates within mandarina, so low depth proves"
    echo "  nothing. Substantial depth, though, means mandarina, since the"
    echo "  insert is consistently absent from mori."
fi

rm -rf "${TMP}"
echo
echo "Result: ${RESULT}"
