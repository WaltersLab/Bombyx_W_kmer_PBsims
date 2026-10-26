#!/bin/bash
#SBATCH --job-name=diag_calls
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=6:00:00
#SBATCH --output=logs/diagcalls_%j.out
#SBATCH --error=logs/diagcalls_%j.err
#
# 37_diagnose_calls.sh
#
# Asks why a read set returned W calls, when it should not have.
#
# ---------------------------------------------------------------------------
# What prompted this
#
# DRR092736 is recorded as Bombyx mandarina, strain Bma_Sakado, male, PacBio
# RS II. A male carries no W, so the female-specific set should match nothing
# in it. It returned 3,355 calls from 210,491 reads at the 2% cutoff, which is
# 1.59%, against 0.92% from the female HiFi run SRR23490963.
#
# My prediction was zero. Two things could produce a non-zero rate from a male,
# and they are distinguishable:
#
#   Length. The cutoff is a FRACTION of a read's 31-mers, and this run spans
#   11 bp to 162 kb with a first quartile of 3,680 bp. A 60 bp read holds 30
#   k-mers, so one match clears 2%. A 15 kb read needs about 300. The same
#   threshold is a different test at the two ends of that distribution. If this
#   is the cause, the calls are concentrated in short reads and the call rate
#   falls away sharply with length.
#
#   Repeats. The W is repeat-rich, so a set defined as present-in-females and
#   absent-from-males is enriched for repeat families, and some of those exist
#   elsewhere in the genome and in mandarina. A read inside such a family can
#   match many set k-mers while carrying no W. If this is the cause, the call
#   rate is flat in length and the called reads map off the W.
#
# A genuine W would put the called reads on ChrW. Nothing else does.
#
# ---------------------------------------------------------------------------
# Why this matters beyond the p50T question
#
# If the cutoff is length-dependent then it is not a transferable parameter,
# and the 2% figure we validated on SRR23490963 is specific to that read length
# distribution. The same script therefore re-checks the p50ma calls for the
# same skew, so the finding is either confined to this run or caught in ours.
#
# ---------------------------------------------------------------------------
# Submit from the project root:
#   sbatch --export=ALL,ACC=DRR092736 Kmer/scripts/37_diagnose_calls.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ACC="${ACC:-DRR092736}"
CUTOFF="${CUTOFF:-0.02}"
THREADS="${SLURM_CPUS_PER_TASK:-12}"

# An assembly that carries a W, so "did it land on the W" is answerable.
REF="${REF:-${ROOT}/Assemblies/renamed/p50T_ASM2736675v1_chr.fas.gz}"
# RS II subreads are CLR, not HiFi, so the preset has to match.
PRESET="${PRESET:-map-pb}"

SRC="${ROOT}/real_reads/${ACC}"
CALLED="${CALLED:-${SRC}/called_${CUTOFF}.fa}"
FQ=$(ls "${SRC}"/*.fastq.gz 2>/dev/null | head -1)

OUT="${ROOT}/Validation/call_diagnosis/${ACC}"
mkdir -p "${OUT}" "${ROOT}/logs"

LOCK="${OUT}/.running"
if ! mkdir "${LOCK}" 2>/dev/null; then
    echo "Another job is working in ${OUT}. Remove ${LOCK} if it is dead." >&2
    exit 1
fi
trap 'rm -rf "${LOCK}" 2>/dev/null' EXIT

module purge
module load seqkit/2.13.0 minimap2/2.30 samtools/1.22.1 2>/dev/null \
  || { module load seqkit; module load minimap2; module load samtools; }

echo "=============================================================="
echo " Why did ${ACC} return W calls"
echo "=============================================================="
echo " called reads : ${CALLED}"
echo " source       : ${FQ:-NOT FOUND}"
echo " reference    : $(basename "${REF}")"
echo " preset       : ${PRESET}"
echo

for f in "${CALLED}" "${REF}"; do
    [[ -s "${f}" ]] || { echo "Missing ${f}" >&2; exit 1; }
done
[[ -n "${FQ}" && -s "${FQ}" ]] || { echo "No source FASTQ in ${SRC}" >&2; exit 1; }

# Confirm the reference really has a W rather than trusting the filename.
WNAME=$(seqkit seq -n -i "${REF}" 2>/dev/null | grep -ix 'ChrW' | head -1)
if [[ -z "${WNAME}" ]]; then
    echo "No sequence named ChrW in ${REF}." >&2
    echo "Pass REF= an assembly that carries a W, or this test is meaningless." >&2
    exit 1
fi
echo " reference carries ${WNAME}"
echo

# ---------------------------------------------------------------------------
# 1. Is the call rate a function of read length
# ---------------------------------------------------------------------------
echo "=============================================================="
echo " 1. Call rate by read length"
echo "=============================================================="

ALL_LEN="${OUT}/all.len"
CALL_LEN="${OUT}/called.len"

[[ -s "${ALL_LEN}" ]]  || seqkit fx2tab -nil "${FQ}"     | awk '{print $NF}' > "${ALL_LEN}"
[[ -s "${CALL_LEN}" ]] || seqkit fx2tab -nil "${CALLED}" | awk '{print $NF}' > "${CALL_LEN}"

echo "  reads in the run    $(wc -l < "${ALL_LEN}")"
echo "  reads called W      $(wc -l < "${CALL_LEN}")"
echo

# The minimum length at which the cutoff needs more than one matching k-mer:
#   one match clears the cutoff while (L - 30) <= 1/cutoff
awk -v c="${CUTOFF}" 'BEGIN {
    printf "  At a %.3f cutoff a single matching 31-mer is enough for any read\n", c
    printf "  up to %d bp, and two are enough up to %d bp.\n", 1/c + 30, 2/c + 30 }'
echo

awk -v callf="${CALL_LEN}" '
  function bin(L) {
      if (L <  200)   return "1|      < 200 bp"
      if (L < 1000)   return "2|  200 - 1 kb"
      if (L < 5000)   return "3|   1 - 5 kb"
      if (L < 20000)  return "4|   5 - 20 kb"
      if (L < 50000)  return "5|  20 - 50 kb"
                      return "6|     > 50 kb" }
  BEGIN { while ((getline L < callf) > 0) { c[bin(L)]++; ctot++ } }
  { a[bin(L = $1)]++; atot++ }
  END {
      printf "  %-16s %10s %10s %9s %9s\n", "length", "reads", "called", "rate", "of calls"
      n = split("1|      < 200 bp,2|  200 - 1 kb,3|   1 - 5 kb,4|   5 - 20 kb,5|  20 - 50 kb,6|     > 50 kb", k, ",")
      for (i = 1; i <= n; i++) {
          b = k[i]; lab = substr(b, index(b, "|") + 1)
          if (!a[b] && !c[b]) continue
          printf "  %-16s %10d %10d %8.2f%% %8.1f%%\n", lab, a[b], c[b],
                 (a[b] ? 100*c[b]/a[b] : 0), (ctot ? 100*c[b]/ctot : 0) }
      printf "  %-16s %10d %10d %8.2f%%\n", "all", atot, ctot, (atot ? 100*ctot/atot : 0)
      print ""
      print "  A rate that collapses with length means the cutoff is being cleared"
      print "  by one or two chance matches in short reads, and the calls are an"
      print "  artefact of expressing the threshold as a fraction."
      print "  A flat rate means something is matching the set across the whole"
      print "  length range, which is not a length artefact and needs the test"
      print "  below to interpret." }' "${ALL_LEN}"
echo

# ---------------------------------------------------------------------------
# 2. Where do the called reads actually go
# ---------------------------------------------------------------------------
echo "=============================================================="
echo " 2. Where the called reads map"
echo "=============================================================="

BAM="${OUT}/called_vs_W.bam"
if [[ ! -s "${BAM}" ]]; then
    minimap2 -t "${THREADS}" -ax "${PRESET}" --secondary=no "${REF}" "${CALLED}" 2>"${OUT}/minimap2.log" \
      | samtools sort -@ 4 -o "${BAM}" - 2>>"${OUT}/minimap2.log" \
      || { echo "alignment failed, see ${OUT}/minimap2.log" >&2; exit 1; }
    samtools index "${BAM}"
fi

# Primary alignments only: one row per read.
samtools view -@ 4 -F 0x900 "${BAM}" \
  | awk -F'\t' -v w="${WNAME}" '
      { if ($3 == "*") { un++; next }
        tot++
        if ($3 == w) onw++; else { off++; chr[$3]++ } }
      END {
        n = tot + un
        printf "  reads examined          %8d\n", n
        printf "  unmapped                %8d  %6.2f%%\n", un, (n ? 100*un/n : 0)
        printf "  mapped to %-14s%8d  %6.2f%%\n", w, onw, (n ? 100*onw/n : 0)
        printf "  mapped elsewhere        %8d  %6.2f%%\n", off, (n ? 100*off/n : 0)
        print  ""
        print  "  where the off-W calls went, top 8:"
        m = 0
        for (c in chr) { ord[++m] = c }
        for (i = 1; i <= m; i++) for (j = i+1; j <= m; j++)
            if (chr[ord[j]] > chr[ord[i]]) { t = ord[i]; ord[i] = ord[j]; ord[j] = t }
        for (i = 1; i <= m && i <= 8; i++)
            printf "    %-16s %8d  %6.2f%%\n", ord[i], chr[ord[i]], (off ? 100*chr[ord[i]]/off : 0)
      }'
echo
echo "  For a true female, the great majority of called reads land on the W."
echo "  SRR23490963 gives 89.0% of its 15,763 calls on the W of this assembly."
echo "  A male returning calls spread across the autosomes is matching shared"
echo "  repeat content, not W sequence."
echo

# ---------------------------------------------------------------------------
# 3. The same length check on our own p50ma calls
# ---------------------------------------------------------------------------
echo "=============================================================="
echo " 3. Is the p50ma call set skewed the same way"
echo "=============================================================="
P50MA="${ROOT}/Deliverables/p50ma_W_reads.fasta"
if [[ -s "${P50MA}" ]]; then
    grep '^>' "${P50MA}" \
      | sed 's/.*[[:space:]]len=\([0-9]*\).*/\1/' \
      | awk '
          $1 ~ /^[0-9]+$/ {
            L = $1; n++; s += L
            if (L < 200) a++; else if (L < 1000) b++; else if (L < 5000) c++
            else if (L < 20000) d++; else e++ }
          END {
            if (!n) { print "  could not parse len= from the headers"; exit }
            printf "  called reads            %8d, mean %.0f bp\n", n, s/n
            printf "    < 200 bp             %8d  %6.2f%%\n", a, 100*a/n
            printf "    200 bp - 1 kb        %8d  %6.2f%%\n", b, 100*b/n
            printf "    1 - 5 kb             %8d  %6.2f%%\n", c, 100*c/n
            printf "    5 - 20 kb            %8d  %6.2f%%\n", d, 100*d/n
            printf "    > 20 kb              %8d  %6.2f%%\n", e, 100*e/n
            print  ""
            if ((a + b) / n > 0.02)
                print "  WARNING: more than 2% of our calls are under 1 kb, which is where"
                print "  one or two chance matches clear the cutoff. Those calls need"
                print "  re-checking against the W before the deliverable is trusted."
            else
                print "  Under 2% of our calls are short enough for the fractional cutoff"
                print "  to be cleared by chance, so the p50ma set is not affected by this." }'
else
    echo "  ${P50MA} not found; skipping."
fi

echo
echo "Done. Outputs under ${OUT}"
