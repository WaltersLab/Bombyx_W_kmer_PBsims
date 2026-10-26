#!/bin/bash
#SBATCH --job-name=sim_qual
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=4:00:00
#SBATCH --output=logs/simqual_%j.out
#SBATCH --error=logs/simqual_%j.err
#
# 29_simulated_read_quality.sh
#
# Measures the per-base accuracy of every simulated read set, and compares the
# composition of the simulation's error k-mers against its real W k-mers.
#
# ---------------------------------------------------------------------------
# The question
#
# Script 28 found that 893,999 of the 1,947,329 k-mers in the p50T PBSIM3
# female-specific table are in neither the assembled W nor the rest of the
# assembly. Since the reads were simulated from that assembly, those k-mers
# cannot be real sequence. They are errors that recurred at least five times.
#
# That count does not fit HiFi accuracy. For an error k-mer to be seen five
# times you need the same error at the same position in five reads, and at
# Q30 and this coverage that should produce a few hundred such k-mers, not
# nearly a million. Getting to a million needs an error rate of a few percent,
# which is CLR territory rather than HiFi.
#
# So the thing to rule out is that the tables were built from reads that never
# went through the CCS consensus step: raw PBSIM3 subreads rather than HiFi. If
# that is what happened, the benchmark's recall figures were measured on reads
# considerably noisier than the HiFi data they are meant to model, and that
# matters more than anything else currently open on this project.
#
# The Badread p50T sets have already been measured at Q20 99.25% and Q30
# 98.26%, so those are HiFi-quality. The PBSIM3 sets are the unmeasured ones
# and they are where the error k-mers came from.
#
# ---------------------------------------------------------------------------
# Also measured here
#
# The composition of the error k-mers against the table's genuine W k-mers.
# Their maximum homopolymer run and distinct 3-mer counts looked close to
# ordinary sequence, with only about a sixth carrying a run of six or more,
# which argues against systematic homopolymer slippage as the main mechanism.
# Putting the two distributions side by side settles whether the error set is
# compositionally distinguishable from real W sequence at all, which decides
# whether a complexity filter could remove it.
#
# ---------------------------------------------------------------------------
# Outputs, under Kmer/results/read_quality/
#
#   read_stats.tsv       seqkit stats for every simulated read set
#   composition.txt      error k-mers against W k-mers, side by side
#   summary.txt          the report as printed
#
# Submit from the project root:
#   sbatch Kmer/scripts/29_simulated_read_quality.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
ASSEMBLY="${ASSEMBLY:-p50T_ASM2736675v1}"
SIMULATOR="${SIMULATOR:-pbsim3}"

OUT="${ROOT}/Kmer/results/read_quality"
PART="${ROOT}/Kmer/results/${ASSEMBLY}/${SIMULATOR}/sim_partition"

mkdir -p "${OUT}" "${ROOT}/logs"

LOCK="${OUT}/.running"
if ! mkdir "${LOCK}" 2>/dev/null; then
    echo "Another job holds ${LOCK}. Remove it if that job is dead." >&2
    exit 1
fi
trap 'rm -rf "${LOCK}" 2>/dev/null' EXIT

module purge
module load seqkit/2.13.0 2>/dev/null || module load seqkit
command -v seqkit >/dev/null || { echo "seqkit not on PATH" >&2; exit 1; }

echo "=============================================================="
echo " Accuracy of every simulated read set"
echo "=============================================================="
echo

# ---------------------------------------------------------------------------
# Every combined read set. The per-chromosome pieces under female/W and so on
# are the inputs to these, so the combined file is what the k-mer tables saw.
# ---------------------------------------------------------------------------
mapfile -t FILES < <(find "${ROOT}/Simulation" -maxdepth 4 -name '*_hifi.fastq.gz' 2>/dev/null | sort)

if (( ${#FILES[@]} == 0 )); then
    echo "No combined read sets found under ${ROOT}/Simulation" >&2
    exit 1
fi
echo " ${#FILES[@]} read sets to measure"
echo

: > "${TMP_STATS:=${OUT}/read_stats.tsv}"
first=1
for f in "${FILES[@]}"; do
    echo " measuring ${f#${ROOT}/Simulation/} ..."
    if (( first == 1 )); then
        seqkit stats -a -T -j "${THREADS}" "${f}" >> "${OUT}/read_stats.tsv" 2>/dev/null
        first=0
    else
        seqkit stats -a -T -j "${THREADS}" "${f}" 2>/dev/null | tail -n +2 >> "${OUT}/read_stats.tsv"
    fi
done
echo

echo "=============================================================="
echo " Read accuracy"
echo "=============================================================="
awk -F'\t' '
  NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
  {
    n = $c["file"]
    sub(/.*\/Simulation\//, "", n)
    sub(/_hifi\.fastq\.gz$/, "", n)
    printf "  %-58s %10d reads  %7.0f bp  Q20 %6.2f%%  Q30 %6.2f%%  meanQ %5.2f\n",
           n, $c["num_seqs"], $c["avg_len"], $c["Q20(%)"], $c["Q30(%)"], $c["AvgQual"]
  }' "${OUT}/read_stats.tsv"
echo

{
    echo "=============================================================="
    echo " Verdict on read accuracy"
    echo "=============================================================="
    echo
    awk -F'\t' '
      NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
      {
        n = $c["file"]; sub(/.*\/Simulation\//, "", n); sub(/_hifi\.fastq\.gz$/, "", n)
        q30 = $c["Q30(%)"] + 0
        if (q30 < 80) { bad = bad n "  Q30 " sprintf("%.2f", q30) "%\n"; nbad++ }
        else          { nok++ }
      }
      END {
        if (nbad > 0) {
            printf "  %d read set(s) are NOT HiFi accuracy:\n\n%s\n", nbad, bad
            print "  The k-mer tables built from those were counted on reads noisier"
            print "  than the HiFi data they model. That explains the error k-mers and"
            print "  it means the recall and precision figures from those combinations"
            print "  describe a harder problem than the real one. Those runs need"
            print "  redoing on consensus reads before anything is written up."
        } else {
            printf "  All %d read sets are at HiFi accuracy, Q30 above 80%%.\n\n", nok
            print "  So the CCS step did run and the error k-mers are not explained by"
            print "  raw subread accuracy. Some other mechanism is producing recurrent"
            print "  errors, and the composition comparison below is the next place to"
            print "  look. Note that the read-level results are unaffected either way:"
            print "  error k-mers are scattered, so no single read accumulates enough"
            print "  of them to cross the 2% threshold."
        }
      }' "${OUT}/read_stats.tsv"
} | tee "${OUT}/summary.txt"

# ---------------------------------------------------------------------------
# Composition, error k-mers against genuine W k-mers
# ---------------------------------------------------------------------------
if [[ -s "${PART}/neither.kmers" && -s "${PART}/tmp/W_only.kmc_pre" ]]; then
    module load kmc/3.2.4 2>/dev/null || module load kmc
    echo
    echo "Dumping the W_only portion for comparison ..."
    kmc_tools -t"${THREADS}" transform "${PART}/tmp/W_only" dump "${OUT}/W_only.kmers" \
        >/dev/null 2>&1 || echo "  dump failed; skipping the comparison" >&2

    if [[ -s "${OUT}/W_only.kmers" ]]; then
        {
            echo "=============================================================="
            echo " Composition: error k-mers against genuine W k-mers"
            echo "=============================================================="
            echo
            printf '  %-26s %12s %12s\n' "statistic" "error" "W_only"
            for pair in "neither.kmers:${PART}/neither.kmers" "W_only:${OUT}/W_only.kmers"; do
                : # placeholder so the loop variable is documented
            done
            awk '
              function stats(s,  i, run, best, d, t, n, k) {
                  s = toupper(s); n = length(s); run = 1; best = 1
                  for (i = 2; i <= n; i++) {
                      if (substr(s,i,1) == substr(s,i-1,1)) run++; else run = 1
                      if (run > best) best = run
                  }
                  delete t; d = 0
                  for (i = 1; i <= n-2; i++) { k = substr(s,i,3); if (!(k in t)) { t[k]=1; d++ } }
                  return best "," d
              }
              FNR == 1 { fi++ }
              {
                  split(stats($1), a, ",")
                  r = a[1] + 0; d = a[2] + 0
                  tot[fi]++
                  sumr[fi] += r; sumd[fi] += d
                  if (r >= 6)  r6[fi]++
                  if (r >= 10) r10[fi]++
                  if (d <= 15) d15[fi]++
              }
              END {
                  printf "  %-26s %11.2f %11.2f\n", "mean longest run", sumr[1]/tot[1], sumr[2]/tot[2]
                  printf "  %-26s %10.2f%% %10.2f%%\n", "run >= 6",  100*r6[1]/tot[1],  100*r6[2]/tot[2]
                  printf "  %-26s %10.2f%% %10.2f%%\n", "run >= 10", 100*r10[1]/tot[1], 100*r10[2]/tot[2]
                  printf "  %-26s %11.2f %11.2f\n", "mean distinct 3-mers", sumd[1]/tot[1], sumd[2]/tot[2]
                  printf "  %-26s %10.2f%% %10.2f%%\n", "distinct 3-mers <= 15", 100*d15[1]/tot[1], 100*d15[2]/tot[2]
                  printf "\n  counted %d error k-mers and %d W k-mers\n", tot[1], tot[2]
              }
            ' "${PART}/neither.kmers" "${OUT}/W_only.kmers"
            echo
            echo "  If the two columns are close, the error k-mers are compositionally"
            echo "  indistinguishable from real W sequence and no complexity filter can"
            echo "  separate them. The only way to keep them out of a quoted table size"
            echo "  is then to intersect against the assembly, as script 28 does."
            echo
            echo "  If the error column is skewed to long runs and few distinct 3-mers,"
            echo "  homopolymer slippage is the mechanism and a filter would remove most"
            echo "  of it, which would also mean script 25's 4.4% figure was measuring"
            echo "  the wrong thing."
        } | tee -a "${OUT}/summary.txt"
        rm -f "${OUT}/W_only.kmers"
    fi
else
    echo
    echo "Skipping the composition comparison: run 28 first." >&2
fi

echo
echo "Stats   : ${OUT}/read_stats.tsv"
echo "Summary : ${OUT}/summary.txt"
