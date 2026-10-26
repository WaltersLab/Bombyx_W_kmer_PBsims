#!/bin/bash
#SBATCH --job-name=sim_ident
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=2:00:00
#SBATCH --output=logs/simident_%A_%a.out
#SBATCH --error=logs/simident_%A_%a.err
#
# 30_simulated_read_identity.sh
#
# Measures the true per-base accuracy of each simulated read set by aligning a
# sample of its reads back to the assembly they were generated from.
#
# ---------------------------------------------------------------------------
# Why this and not the quality strings
#
# Script 29 reads the FASTQ quality strings, and a simulator is free to write
# whatever it likes there. Badread's p50T male and female sets both report Q30
# at 98.26%, identical to two decimal places across two independent runs, which
# is the signature of a synthetic quality model rather than a measured one. So
# a Q30 figure does not establish that a read set is HiFi accuracy.
#
# Alignment identity cannot be faked. The reads were generated from a known
# assembly, so mapping them back to it and counting mismatches and indels gives
# the real divergence the simulator introduced.
#
# ---------------------------------------------------------------------------
# What this decides
#
# Script 28 found 893,999 k-mers in the p50T PBSIM3 female-specific table that
# are in neither the assembled W nor the rest of the assembly, and so can only
# be recurrent simulated error. That many does not fit HiFi accuracy. At Q30
# and this coverage the same error would have to land at the same position in
# five or more reads, which should yield hundreds of such k-mers rather than
# nearly a million. An error rate of a few percent would produce this many.
#
#   identity around 99.9%
#       The reads are genuinely HiFi, the CCS step did its job, and the error
#       k-mers need a different explanation. The read-level recall figures
#       stand as measured.
#
#   identity around 95% or worse
#       The tables were built on reads much noisier than the HiFi data they
#       model. The PBSIM3 recall figures then describe a harder problem than
#       the real one, and the 97.61% simulated against 97.50% observed
#       agreement is a coincidence rather than a validation. Those runs would
#       need redoing on consensus reads.
#
# Identity is also reported as its 31st power, which is the probability that a
# 31-mer drawn from a read survives intact and is the only thing that matters
# for an exact k-mer method.
#
# ---------------------------------------------------------------------------
# Outputs, under Kmer/results/read_identity/<set>/
#
#   identity.tsv     per read: aligned length, NM, identity
#   summary.txt      the distribution and the verdict
#
# Submit from the project root. The array covers every combined read set, in
# sorted order, so task N always means the same file:
#   sbatch --array=1-8 Kmer/scripts/30_simulated_read_identity.sh
#
# Run it with no array to list the sets and their task numbers:
#   bash Kmer/scripts/30_simulated_read_identity.sh --list
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
N_SAMPLE="${N_SAMPLE:-20000}"
SEED="${SEED:-42}"
K="${K:-31}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

mapfile -t FILES < <(find "${ROOT}/Simulation" -maxdepth 4 -name '*_hifi.fastq.gz' 2>/dev/null | sort)

if (( ${#FILES[@]} == 0 )); then
    echo "No combined read sets found under ${ROOT}/Simulation" >&2
    exit 1
fi

if [[ "${1:-}" == "--list" ]]; then
    echo "Read sets, in array order:"
    for i in "${!FILES[@]}"; do
        printf '  %2d  %s\n' "$(( i + 1 ))" "${FILES[$i]#${ROOT}/Simulation/}"
    done
    echo
    echo "Submit: sbatch --array=1-${#FILES[@]} Kmer/scripts/30_simulated_read_identity.sh"
    exit 0
fi

TASK="${SLURM_ARRAY_TASK_ID:-1}"
if (( TASK < 1 || TASK > ${#FILES[@]} )); then
    echo "Task ${TASK} out of range; there are ${#FILES[@]} read sets. Use --list." >&2
    exit 1
fi
FQ="${FILES[$(( TASK - 1 ))]}"

# The assembly is recoverable from the path: Simulation/<assembly>/<sim>/<sex>/
rel="${FQ#${ROOT}/Simulation/}"
ASSEMBLY="${rel%%/*}"
rest="${rel#*/}"
SIMULATOR="${rest%%/*}"
rest="${rest#*/}"
SEX="${rest%%/*}"

REF="${ROOT}/Assemblies/renamed/${ASSEMBLY}_chr.fas.gz"
TAG="${ASSEMBLY}_${SIMULATOR}_${SEX}"
OUT="${ROOT}/Kmer/results/read_identity/${TAG}"
TMP="${OUT}/tmp"

mkdir -p "${OUT}" "${TMP}" "${ROOT}/logs"

LOCK="${OUT}/.running"
if ! mkdir "${LOCK}" 2>/dev/null; then
    echo "Another job holds ${LOCK}. Remove it if that job is dead." >&2
    exit 1
fi
trap 'rm -rf "${LOCK}" "${TMP}" 2>/dev/null' EXIT

module purge
module load minimap2/2.30 samtools/1.22.1 seqkit/2.13.0 2>/dev/null \
    || { module load minimap2; module load samtools; module load seqkit; }
for t in minimap2 samtools seqkit; do
    command -v "${t}" >/dev/null || { echo "${t} not on PATH" >&2; exit 1; }
done

echo "=============================================================="
echo " ${TAG}"
echo "=============================================================="
echo " reads     : ${FQ}"
echo " assembly  : ${REF}"
echo " sample    : ${N_SAMPLE} reads, seed ${SEED}"
echo

[[ -s "${FQ}" ]]  || { echo "Missing ${FQ}" >&2; exit 1; }
[[ -s "${REF}" ]] || { echo "Missing ${REF}" >&2; exit 1; }

# ---------------------------------------------------------------------------
# A sample, taken with a fixed seed so the figure is reproducible
# ---------------------------------------------------------------------------
SUB="${TMP}/sample.fastq"
echo "Sampling ..."
seqkit sample -s "${SEED}" -n "${N_SAMPLE}" -j "${THREADS}" "${FQ}" -o "${SUB}" 2>/dev/null \
    || { echo "seqkit sample failed" >&2; exit 1; }
echo "  $(( $(wc -l < "${SUB}") / 4 )) reads sampled"
echo

# ---------------------------------------------------------------------------
# Align and measure
#
# Identity is counted over the aligned portion: matches, mismatches and indels
# all contribute to the denominator, so an indel-heavy simulator is not
# flattered. Only primary alignments are used, and NM carries mismatches plus
# inserted and deleted bases.
# ---------------------------------------------------------------------------
echo "Aligning with minimap2 -ax map-hifi ..."
minimap2 -ax map-hifi -t "${THREADS}" "${REF}" "${SUB}" 2>"${OUT}/minimap2.log" \
  | samtools view -@ 2 -F 0x904 - \
  | awk -F'\t' '
    {
        nm = -1
        for (i = 12; i <= NF; i++) if ($i ~ /^NM:i:/) { nm = substr($i, 6) + 0; break }
        if (nm < 0) next
        cig = $6; aln = 0
        while (match(cig, /[0-9]+[MIDNSHP=X]/)) {
            op = substr(cig, RSTART, RLENGTH)
            n  = substr(op, 1, length(op) - 1) + 0
            t  = substr(op, length(op), 1)
            if (t == "M" || t == "I" || t == "D" || t == "=" || t == "X") aln += n
            cig = substr(cig, RSTART + RLENGTH)
        }
        if (aln <= 0) next
        printf "%s\t%d\t%d\t%.6f\n", $1, aln, nm, (aln - nm) / aln
    }' > "${OUT}/identity.tsv"

n_aln=$(wc -l < "${OUT}/identity.tsv")
echo "  ${n_aln} primary alignments measured"
echo

if (( n_aln == 0 )); then
    echo "Nothing aligned. See ${OUT}/minimap2.log" >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------
{
    echo "=============================================================="
    echo " True read accuracy, ${TAG}"
    echo "=============================================================="
    echo
    sort -k4,4g "${OUT}/identity.tsv" \
      | awk -v k="${K}" -v tag="${TAG}" '
        { id[NR] = $4; s += $4; bases += $2; errs += $3 }
        END {
            mean = s / NR
            med  = id[int(NR/2) + 1]
            p10  = id[int(NR*0.10) + 1]
            p90  = id[int(NR*0.90) + 1]
            agg  = (bases - errs) / bases

            printf "  reads measured          %10d\n", NR
            printf "  aligned bases           %10d\n", bases
            printf "  mismatches and indels   %10d\n\n", errs

            printf "  identity, aggregate     %10.4f%%\n", 100*agg
            printf "  identity, mean per read %10.4f%%\n", 100*mean
            printf "  identity, median        %10.4f%%\n", 100*med
            printf "  identity, 10th pct      %10.4f%%\n", 100*p10
            printf "  identity, 90th pct      %10.4f%%\n\n", 100*p90

            printf "  implied P(a %d-mer survives a read intact)\n", k
            printf "    at the aggregate identity   %8.4f%%\n", 100*(agg^k)
            printf "    at the median identity      %8.4f%%\n", 100*(med^k)
            printf "\n"

            if (agg >= 0.998)
                print "  This is HiFi accuracy. The consensus step did its job, nearly\n" \
                      "  every k-mer in a read is clean, and the recurrent error k-mers\n" \
                      "  in the table need a different explanation than read noise."
            else if (agg >= 0.99)
                print "  Accuracy is good but short of HiFi. Most k-mers survive, but\n" \
                      "  enough do not that recurrent error k-mers become plausible.\n" \
                      "  Worth stating explicitly in the methods rather than calling\n" \
                      "  these HiFi reads."
            else
                print "  This is NOT HiFi accuracy. Tables built from these reads were\n" \
                      "  counted on data much noisier than the HiFi reads they model, so\n" \
                      "  the recall and precision figures from this combination describe\n" \
                      "  a harder problem than the real one. These runs need redoing on\n" \
                      "  consensus reads before anything is written up, and any agreement\n" \
                      "  with real data should be treated as coincidental until they are."
        }'
    echo
    echo "  Identity counts mismatches and indels over the aligned portion, so an"
    echo "  indel-heavy error model is not flattered by it. Reads are sampled with"
    echo "  a fixed seed, so this figure is reproducible."
} | tee "${OUT}/summary.txt"

echo
echo "Per read : ${OUT}/identity.tsv"
echo "Summary  : ${OUT}/summary.txt"
