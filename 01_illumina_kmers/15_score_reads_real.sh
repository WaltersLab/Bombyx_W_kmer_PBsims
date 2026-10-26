#!/bin/bash
#SBATCH --job-name=score_real
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=logs/scorereal_%j.out
#SBATCH --error=logs/scorereal_%j.err
#
# 15_score_reads_real.sh
#
# Assigns real PacBio HiFi reads to the W using the female-specific k-mer set
# from the real Illumina data, and measures the result against the alignment.
#
# ---------------------------------------------------------------------------
# What this answers
#
# Jamie asked for a standard method for mapping the k-mers onto PacBio reads
# and partitioning them. This is that method, applied and measured rather than
# proposed: score each read by the fraction of its 31-mers that appear in the
# female-specific set, call it W above a cutoff, and sweep the cutoff.
#
# kmc_tools filter does the scoring. Its read-side -ci takes a fraction in
# [0,1], so the whole sweep is one call per cutoff, compiled, streaming the
# reads rather than holding them.
#
# ---------------------------------------------------------------------------
# What the comparison is, and what it is not
#
# The comparison set is the reads whose primary alignment lands on the
# assembled W of the same strain, 879 of 100,000 for SRR23490963 against p50T.
# That is the best independent handle we have on which reads are really W, and
# it is not truth.
#
# W coverage in that alignment came to 89% of what the W's share of the genome
# predicts, so roughly a ninth of the genuinely W reads did not land on the W.
# Those reads, if the k-mer method calls them, are counted here as false
# positives while being correct. So the precision figure below is a floor and
# the recall figure is honest.
#
# This is why the script does not stop at a confusion matrix. The reads the two
# methods disagree about are classified by what the alignment did with them.
# A k-mer-called read that is unmapped, or mapped with low confidence, or whose
# alignment covers little of its length, is the population an alignment
# criterion misses by construction. A k-mer-called read sitting on an autosome
# at high MAPQ across most of its length is a real false positive. The two are
# different findings and should never be reported as one number.
#
# ---------------------------------------------------------------------------
# Which k-mer set
#
# The full female-specific set, not the W_only subset. W_only was defined by
# intersecting with an assembled W, so using it here would make the method
# depend on the very assembly it is meant to do without, and the measurement
# would be circular. Set KMER_SET to the W_only database to see the difference,
# but the headline number should come from the assembly-free set.
#
# ---------------------------------------------------------------------------
# Outputs, under Kmer/scoring/<accession>/
#
#   sweep.tsv            one row per cutoff: called, agreeing, recall,
#                        floor precision, disagreements
#   called_c<cut>.ids    the read names called at each cutoff
#   disagreements.tsv    at CUTOFF, every called read not on the W, with its
#                        alignment status
#   disagree_summary.txt how those disagreements break down
#
# Submit from the project root:
#   sbatch --export=ALL,ACC=SRR23490963 scripts/15_score_reads_real.sh
#   sbatch --export=ALL,ACC=SRR23490963,CUTOFF=0.02 scripts/15_score_reads_real.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_kmer"
SIM_ROOT="${SIM_ROOT:-/scratch/y344n359/Bombyx_W_chromosome}"
SPECIES="${SPECIES:-mori}"
ACC="${ACC:-SRR23490963}"
CUTOFF="${CUTOFF:-0.01}"
SWEEP="${SWEEP:-0.002 0.005 0.01 0.02 0.03 0.05 0.10}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"

KMER_SET="${KMER_SET:-${ROOT}/Kmer/criteria/${SPECIES}/female_specific}"
READS="${READS:-${SIM_ROOT}/real_reads/${ACC}_100k.fastq}"
BAM="${BAM:-${SIM_ROOT}/Validation/hifi_sex/${ACC}/${ACC}.bam}"
TRUTH="${TRUTH:-${SIM_ROOT}/Validation/hifi_sex/${ACC}/W_reads.txt}"
W_NAME="${W_NAME:-ChrW}"

OUT="${ROOT}/Kmer/scoring/${ACC}"
TMP="${OUT}/tmp"
mkdir -p "${OUT}" "${TMP}" "${ROOT}/logs"

# One job per output directory. Two jobs writing one path has cost this
# project a set of results before now.
LOCK="${OUT}/.running"
if ! mkdir "${LOCK}" 2>/dev/null; then
    echo "Another job holds ${LOCK}. Remove it if that job is dead." >&2
    exit 1
fi
trap 'rm -rf "${LOCK}" "${TMP}" 2>/dev/null' EXIT

module purge
module load kmc/3.2.4 samtools/1.22.1 2>/dev/null || module load kmc samtools
for t in kmc_tools samtools; do
    command -v "${t}" >/dev/null || { echo "${t} not on PATH" >&2; exit 1; }
done

echo "=============================================================="
echo " Scoring real HiFi reads against the real k-mer set"
echo "=============================================================="
echo " accession : ${ACC}"
echo " k-mer set : ${KMER_SET}"
echo " reads     : ${READS}"
echo " alignment : ${BAM}"
echo " W reads   : ${TRUTH}"
echo " sweep     : ${SWEEP}"
echo " cutoff    : ${CUTOFF} (for the disagreement breakdown)"
echo

for f in "${KMER_SET}.kmc_pre" "${READS}" "${BAM}" "${TRUTH}"; do
    [[ -s "${f}" ]] || { echo "Missing ${f}" >&2; exit 1; }
done

N_KMER=$(kmc_tools -t"${THREADS}" transform "${KMER_SET}" histogram "${TMP}/h.txt" \
             -cx1000000 >/dev/null 2>&1 && awk '{s += $2} END {print s+0}' "${TMP}/h.txt")
N_READS=$(( $(wc -l < "${READS}") / 4 ))
sort -u "${TRUTH}" > "${TMP}/truth.ids"
N_TRUE=$(wc -l < "${TMP}/truth.ids")

echo " k-mers in the set   : ${N_KMER}"
echo " reads               : ${N_READS}"
echo " reads on the W by alignment : ${N_TRUE}"
echo

# ---------------------------------------------------------------------------
# Alignment status of every read, from the primary records plus the unmapped.
#
# cover is the aligned length as a fraction of the read, computed from the CIGAR
# M, I and D operations against the sequence length. It is the quantity the
# published u50 criterion thresholds at 0.5, so it is worth carrying here: a
# called read whose best alignment covers little of it is precisely what that
# criterion throws away.
# ---------------------------------------------------------------------------
echo "Reading alignment status ..."
samtools view -@ 4 -F 0x900 "${BAM}" \
  | awk -F'\t' '
    {
        name = $1; chrom = $3; mapq = $5; cig = $6; len = length($10)
        aln = 0
        while (match(cig, /[0-9]+[MID]/)) {
            op = substr(cig, RSTART, RLENGTH)
            n  = substr(op, 1, length(op) - 1) + 0
            t  = substr(op, length(op), 1)
            if (t == "M") aln += n
            cig = substr(cig, RSTART + RLENGTH)
        }
        if (chrom == "*") { chrom = "unmapped"; mapq = 0 }
        cov = (len > 0) ? aln / len : 0
        printf "%s\t%s\t%s\t%.3f\n", name, chrom, mapq, cov
    }' | sort -u -k1,1 > "${OUT}/read_status.tsv"
echo "  $(wc -l < "${OUT}/read_status.tsv") primary records"
echo

# ---------------------------------------------------------------------------
# The sweep
# ---------------------------------------------------------------------------
printf 'cutoff\tcalled\tagreeing\tmissed\tdisagreeing\trecall_pct\tfloor_precision_pct\n' \
    > "${OUT}/sweep.tsv"

echo "=============================================================="
echo " Sweep"
echo "=============================================================="
printf '  %-8s %9s %9s %9s %9s %9s %9s\n' \
       cutoff called agree missed disagree recall floorprec

for cut in ${SWEEP}; do
    fa="${TMP}/called_${cut}.fa"
    rm -f "${fa}"

    # Read-side -ci as a fraction keeps reads with at least that share of their
    # k-mers in the database. FASTA out because only the names are wanted and
    # it halves what is written.
    kmc_tools -t"${THREADS}" filter "${KMER_SET}" "${READS}" -fq -ci"${cut}" \
              "${fa}" -fa >"${TMP}/filter_${cut}.log" 2>&1
    rc=$?
    if (( rc != 0 )); then
        echo "  cutoff ${cut}: kmc_tools filter failed, see ${TMP}/filter_${cut}.log" >&2
        sed 's/^/    /' "${TMP}/filter_${cut}.log" >&2
        continue
    fi

    ids="${OUT}/called_c${cut}.ids"
    grep '^>' "${fa}" 2>/dev/null | sed 's/^>//' | awk '{print $1}' | sort -u > "${ids}"
    rm -f "${fa}"

    n_call=$(wc -l < "${ids}")
    n_agree=$(comm -12 "${ids}" "${TMP}/truth.ids" | wc -l)
    n_miss=$(( N_TRUE - n_agree ))
    n_dis=$(( n_call - n_agree ))

    read -r recall prec <<< "$(awk -v a="${n_agree}" -v t="${N_TRUE}" -v c="${n_call}" \
        'BEGIN {printf "%.2f %.2f", (t ? 100*a/t : 0), (c ? 100*a/c : 0)}')"

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
           "${cut}" "${n_call}" "${n_agree}" "${n_miss}" "${n_dis}" "${recall}" "${prec}" \
           >> "${OUT}/sweep.tsv"
    printf '  %-8s %9d %9d %9d %9d %8s%% %8s%%\n' \
           "${cut}" "${n_call}" "${n_agree}" "${n_miss}" "${n_dis}" "${recall}" "${prec}"
done
echo

# ---------------------------------------------------------------------------
# What the disagreements actually are
# ---------------------------------------------------------------------------
CALLED="${OUT}/called_c${CUTOFF}.ids"
if [[ ! -s "${CALLED}" ]]; then
    echo "No called set at cutoff ${CUTOFF}; skipping the breakdown." >&2
else
    comm -23 "${CALLED}" "${TMP}/truth.ids" > "${TMP}/disagree.ids"
    join -t$'\t' -1 1 -2 1 "${TMP}/disagree.ids" "${OUT}/read_status.tsv" \
        > "${OUT}/disagreements.tsv" 2>/dev/null

    {
        echo "=============================================================="
        echo " Reads called W by k-mers but not placed on the W by alignment"
        echo "=============================================================="
        echo
        echo " cutoff ${CUTOFF}, $(wc -l < "${TMP}/disagree.ids") reads"
        echo
        echo " By where the alignment put them:"
        awk -F'\t' '{n[$2]++} END {for (c in n) printf "   %-12s %7d\n", c, n[c]}' \
            "${OUT}/disagreements.tsv" | sort -k2,2nr | head -35
        echo
        echo " By confidence and coverage of the best alignment:"
        awk -F'\t' '
            {
                if ($2 == "unmapped")                       b = "unmapped"
                else if ($3 < 20 && $4 < 0.5)               b = "low MAPQ, under half covered"
                else if ($3 < 20)                           b = "low MAPQ, mostly covered"
                else if ($4 < 0.5)                          b = "high MAPQ, under half covered"
                else                                        b = "high MAPQ, mostly covered"
                n[b]++
            }
            END {
                order[1] = "unmapped"
                order[2] = "low MAPQ, under half covered"
                order[3] = "low MAPQ, mostly covered"
                order[4] = "high MAPQ, under half covered"
                order[5] = "high MAPQ, mostly covered"
                for (i = 1; i <= 5; i++)
                    printf "   %-32s %7d\n", order[i], n[order[i]] + 0
            }' "${OUT}/disagreements.tsv"
        echo
        echo " The first four groups are reads an alignment criterion cannot place"
        echo " confidently, which is the population this whole project is about."
        echo " Under the published u50 rule, anything whose longest alignment covers"
        echo " under half the read is called W-linked, so the under-half-covered rows"
        echo " would have been called W by that rule too and are agreements in"
        echo " substance even though they are disagreements with the W-alignment list."
        echo
        echo " The last group is the one to worry about: a confident, nearly full"
        echo " length alignment somewhere that is not the W. Those are candidate"
        echo " false positives and are worth looking at individually if there are"
        echo " more than a handful."
    } | tee "${OUT}/disagree_summary.txt"
fi

echo
echo "=============================================================="
echo " Summary"
echo "=============================================================="
column -t "${OUT}/sweep.tsv" | sed 's/^/  /'
echo
echo " recall is against the ${N_TRUE} reads the alignment placed on the W and is"
echo " a fair measure. floor_precision treats every other called read as wrong,"
echo " which it is not, so it is a lower bound and the breakdown above is what"
echo " should be read instead."
echo
echo "Sweep         : ${OUT}/sweep.tsv"
echo "Disagreements : ${OUT}/disagreements.tsv"
echo "Breakdown     : ${OUT}/disagree_summary.txt"
