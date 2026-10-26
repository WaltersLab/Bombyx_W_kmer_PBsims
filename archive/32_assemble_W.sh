#!/bin/bash
#SBATCH --job-name=asm_W
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=8:00:00
#SBATCH --output=logs/asmW_%A_%a.out
#SBATCH --error=logs/asmW_%A_%a.err
#
# 32_assemble_W.sh
#
# Assembles the extracted W reads and measures what the assembly recovers.
#
# ---------------------------------------------------------------------------
# Two read sets, deliberately
#
#   task 1, kmer       the 15,763 reads called by the k-mer method at a 2%
#                      cutoff, 245.9 Mb, 28.5-fold over an 8.62 Mb W
#   task 2, alignment  the 14,457 reads whose primary alignment lands on the
#                      assembled W
#
# The k-mer set contains about 1,700 reads the alignment did not place on the
# W, of which 233 have a confident full-length alignment elsewhere and are
# candidate errors while the rest are reads an alignment cannot place at all.
# Assembling both separately is the point: if the k-mer assembly recovers more
# of the W than the alignment one, those extra reads were real W sequence that
# alignment missed, which is the claim this whole project rests on. If it
# recovers the same and simply carries more junk contigs, they were not.
#
# ---------------------------------------------------------------------------
# Why -l0
#
# The W is hemizygous: one copy in a female, so there is no second haplotype to
# separate. hifiasm's purge-duplicate stage exists to resolve heterozygous
# diploid assemblies and on single-copy input it will remove real sequence it
# mistakes for a duplicate haplotype. -l0 disables it.
#
# hifiasm also estimates coverage from the read set and expects whole-genome
# input. Here it gets one chromosome's worth, so its own coverage reporting in
# the log will look odd. That is expected and not a fault.
#
# ---------------------------------------------------------------------------
# What is measured
#
#   contigs, total length, N50, longest
#   how much of the 8.62 Mb p50T W the contigs cover
#   how much of the assembly aligns somewhere other than the W, which is the
#   contamination estimate
#
# Coverage of the W is the honest headline. Contiguity will be limited by the
# W's transposable element content rather than by depth, so a set of long
# contigs is the realistic outcome and a single chromosome-length scaffold is
# not.
#
# ---------------------------------------------------------------------------
# Outputs, under Partition/<acc>_full/assembly_<tag>/
#
#   asm.p_ctg.fa     the primary contigs
#   stats.txt        contig statistics
#   evaluation.txt   W coverage and off-W alignment
#
# Submit from the project root:
#   sbatch --array=1-2 Kmer/scripts/32_assemble_W.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ACC="${ACC:-SRR23490963}"
TASK="${SLURM_ARRAY_TASK_ID:-1}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"
HIFIASM="${HIFIASM:-/scratch/y344n359/envs/hifiasm/bin/hifiasm}"
GFATOOLS="${GFATOOLS:-/scratch/y344n359/envs/hifiasm/bin/gfatools}"

BASE="${ROOT}/Partition/${ACC}_full"
FQ_ALL="${BASE}/${ACC}.fastq"
REF="${ROOT}/Assemblies/renamed/p50T_ASM2736675v1_chr.fas.gz"
W_FA="${ROOT}/Assemblies/subsets/p50T_ASM2736675v1_W.fas.gz"
W_NAME="${W_NAME:-ChrW}"
W_BP="${W_BP:-8618457}"

case "${TASK}" in
    1) TAG="kmer"      ; READS="${BASE}/W_reads.fastq.gz" ; IDS="" ;;
    2) TAG="alignment" ; READS="${BASE}/W_reads_alignment.fastq.gz"
       IDS="${BASE}/W_reads_alignment.txt" ;;
    *) echo "No such task ${TASK}. Use --array=1-2." >&2; exit 1 ;;
esac

OUT="${BASE}/assembly_${TAG}"
TMP="${OUT}/tmp"
mkdir -p "${OUT}" "${TMP}" "${ROOT}/logs"

LOCK="${OUT}/.running"
if ! mkdir "${LOCK}" 2>/dev/null; then
    echo "Another job holds ${LOCK}. Remove it if that job is dead." >&2
    exit 1
fi
trap 'rm -rf "${LOCK}" 2>/dev/null' EXIT

echo "=============================================================="
echo " ${ACC}, ${TAG} read set"
echo "=============================================================="
echo " reads  : ${READS}"
echo " output : ${OUT}"
echo

for t in "${HIFIASM}" "${GFATOOLS}"; do
    [[ -x "${t}" ]] || { echo "Not executable: ${t}" >&2; exit 1; }
done

module purge
module load minimap2/2.30 samtools/1.22.1 seqkit/2.13.0 2>/dev/null \
    || { module load minimap2; module load samtools; module load seqkit; }

# ---------------------------------------------------------------------------
# The alignment-derived read set has to be extracted from the full FASTQ
# ---------------------------------------------------------------------------
if [[ -n "${IDS}" && ! -s "${READS}" ]]; then
    [[ -s "${IDS}" ]]    || { echo "Missing ${IDS}" >&2; exit 1; }
    [[ -s "${FQ_ALL}" ]] || { echo "Missing ${FQ_ALL}" >&2; exit 1; }
    echo "Extracting $(wc -l < "${IDS}") alignment-derived reads ..."
    seqkit grep -f "${IDS}" -j "${THREADS}" "${FQ_ALL}" -o "${READS}" 2>/dev/null \
        || { echo "seqkit grep failed" >&2; exit 1; }
fi
[[ -s "${READS}" ]] || { echo "Missing ${READS}" >&2; exit 1; }

seqkit stats -a "${READS}" | sed 's/^/  /'
echo

# ---------------------------------------------------------------------------
# Assemble
# ---------------------------------------------------------------------------
CTG="${OUT}/asm.p_ctg.fa"
if [[ ! -s "${CTG}" ]]; then
    echo "Assembling with hifiasm -l0 ..."
    started=$(date +%s)
    "${HIFIASM}" -o "${OUT}/asm" -t "${THREADS}" -l0 "${READS}" \
        >"${OUT}/hifiasm.log" 2>&1 \
        || { echo "hifiasm failed, see ${OUT}/hifiasm.log" >&2; exit 1; }
    echo "  $(( ($(date +%s) - started) / 60 )) minutes"

    gfa=$(ls "${OUT}"/asm*.p_ctg.gfa 2>/dev/null | head -1)
    [[ -n "${gfa}" ]] || { echo "No primary contig graph produced" >&2
                           ls -la "${OUT}" >&2; exit 1; }
    echo "  converting ${gfa##*/}"
    "${GFATOOLS}" gfa2fa "${gfa}" > "${CTG}" || exit 1
fi

seqkit stats -a "${CTG}" | tee "${OUT}/stats.txt" | sed 's/^/  /'
echo

# ---------------------------------------------------------------------------
# Evaluate against the assembled W
# ---------------------------------------------------------------------------
echo "Aligning contigs to the p50T assembly ..."
minimap2 -ax asm20 -t "${THREADS}" "${REF}" "${CTG}" 2>"${OUT}/mm2_contigs.log" \
  | samtools sort -@ 4 -o "${OUT}/contigs.bam" - || exit 1
samtools index "${OUT}/contigs.bam"

{
    echo "=============================================================="
    echo " ${TAG} assembly, evaluated"
    echo "=============================================================="
    echo

    tot=$(awk '!/^>/ {s += length($0)} END {print s}' "${CTG}")
    n=$(grep -c '^>' "${CTG}")
    printf "  contigs                %10d\n" "${n}"
    printf "  total length           %10d bp\n" "${tot}"
    echo

    echo "  where the contigs align, by aligned bases:"
    samtools view -F 0x904 "${OUT}/contigs.bam" \
      | awk -F'\t' '
        { cig = $6; aln = 0
          while (match(cig, /[0-9]+M/)) {
              aln += substr(cig, RSTART, RLENGTH - 1) + 0
              cig = substr(cig, RSTART + RLENGTH) }
          b[$3] += aln; tb += aln }
        END {
          for (c in b) printf "    %-10s %12d bp  %6.2f%%\n", c, b[c], 100*b[c]/tb
        }' | sort -k2,2nr | head -12
    echo

    # How much of the W the contigs actually cover, from depth over ChrW
    cov=$(samtools depth -a -r "${W_NAME}" "${OUT}/contigs.bam" 2>/dev/null \
          | awk '$3 > 0 {c++} END {print c+0}')
    awk -v c="${cov}" -v w="${W_BP}" \
        'BEGIN {printf "  W positions covered    %10d of %d  %6.2f%%\n", c, w, 100*c/w}'

    off=$(samtools view -F 0x904 "${OUT}/contigs.bam" \
          | awk -F'\t' -v w="${W_NAME}" '
            { cig = $6; aln = 0
              while (match(cig, /[0-9]+M/)) {
                  aln += substr(cig, RSTART, RLENGTH - 1) + 0
                  cig = substr(cig, RSTART + RLENGTH) }
              if ($3 != w) o += aln; t += aln }
            END {printf "%.2f", (t ? 100*o/t : 0)}')
    printf "  aligned bases off the W %9s%%\n" "${off}"
    echo
    echo "  W coverage is the headline. Off-W aligned bases are the"
    echo "  contamination estimate, though some of it will be transposable"
    echo "  element sequence genuinely present on both the W and the autosomes,"
    echo "  which is not contamination in any meaningful sense."
} | tee "${OUT}/evaluation.txt"

echo
echo "Contigs    : ${CTG}"
echo "Evaluation : ${OUT}/evaluation.txt"
