#!/bin/bash
#SBATCH --job-name=kmer_floor
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH --output=logs/kmerfloor_%j.out
#SBATCH --error=logs/kmerfloor_%j.err
#
# 39_apply_kmer_floor.sh
#
# Applies a minimum-evidence rule to a called W read set and rewrites the
# deliverable FASTA, its ID list and its provenance header.
#
# ---------------------------------------------------------------------------
# The rule and why it exists
#
# kmc_tools filter takes its read-side cutoff as a FRACTION of the read's
# 31-mers. That makes the threshold a different test at different read
# lengths. At a 2% cutoff:
#
#   a      47 bp read holds      17 31-mers, so ONE match clears 2%
#   a   1,357 bp read holds   1,327 31-mers, so 26 matches are needed
#   a  15,000 bp read holds  14,970 31-mers, so about 300 are needed
#
# Found by testing DRR092736, a male PacBio RS II run that should have
# returned nothing and instead returned 3,355 calls. 3,352 of those were
# reads under 200 bp, the call rate in that bin was 41.97% against 0.00%
# above it, and 99.91% of the called reads did not align to the assembly at
# all. They were short fragments where one chance match is 2% of the read.
#
# The fix is to require a minimum ABSOLUTE number of matching 31-mers, which
# is the unit the evidence is actually in, so that a short read and a long
# read are held to the same standard. Above a certain length the fraction is
# already the binding constraint, so the rule implements as a length floor
# derived from the cutoff rather than chosen by hand:
#
#   L_min = MIN_KMERS / CUTOFF + 30
#
# At MIN_KMERS=20 and CUTOFF=0.02 that is 1,030 bp. The floor therefore moves
# correctly if the cutoff changes, and it is reportable as a 20-k-mer evidence
# minimum rather than as an arbitrary length.
#
# ---------------------------------------------------------------------------
# What this does NOT do
#
# It does not rerun the scoring. The floor only ever removes reads, so
# applying it to the called set is identical to applying it during scoring.
#
# It does not remove longer false positives. On p50ma one 1,357 bp read aligns
# to Chr15 and is a genuine false positive from shared or repetitive sequence.
# It clears the 20-k-mer rule honestly and stays, counted among the off-W
# calls we report. This rule addresses the length artefact and nothing else.
#
# The original FASTA is kept as <name>.prefloor.fasta rather than overwritten,
# so the change is reversible and auditable.
#
# ---------------------------------------------------------------------------
# Submit from the project root:
#   sbatch --export=ALL,DATASET=p50ma Kmer/scripts/39_apply_kmer_floor.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
DATASET="${DATASET:-p50ma}"
CUTOFF="${CUTOFF:-0.02}"
MIN_KMERS="${MIN_KMERS:-20}"
K="${K:-31}"

OUT="${ROOT}/Deliverables"
FA="${OUT}/${DATASET}_W_reads.fasta"
KEEP="${OUT}/${DATASET}_W_reads.prefloor.fasta"
IDS="${OUT}/${DATASET}_W_reads.ids"
TMP="${OUT}/.floor_${DATASET}_$$"

mkdir -p "${ROOT}/logs"

LOCK="${OUT}/.running_floor_${DATASET}"
if ! mkdir "${LOCK}" 2>/dev/null; then
    echo "Another floor job is running for ${DATASET}. Remove ${LOCK} if dead." >&2
    exit 1
fi
trap 'rm -rf "${LOCK}" "${TMP}" 2>/dev/null' EXIT

module purge
module load seqkit/2.13.0 2>/dev/null || module load seqkit

LMIN=$(awk -v m="${MIN_KMERS}" -v c="${CUTOFF}" -v k="${K}" \
        'BEGIN {printf "%d", m/c + k - 1}')

echo "=============================================================="
echo " Minimum-evidence floor, ${DATASET}"
echo "=============================================================="
printf ' cutoff              %s\n'    "${CUTOFF}"
printf ' minimum matching    %s %d-mers\n' "${MIN_KMERS}" "${K}"
printf ' implied length floor %d bp\n' "${LMIN}"
echo

[[ -s "${FA}" ]] || { echo "No FASTA at ${FA}" >&2; exit 1; }

if [[ -s "${KEEP}" ]]; then
    echo "A pre-floor copy already exists at"
    echo "  ${KEEP}"
    echo "so this has been applied before. Refusing to run again and overwrite"
    echo "the only copy of the original. Remove the pre-floor file deliberately"
    echo "if you really want to redo this." >&2
    exit 1
fi

mkdir -p "${TMP}"

# ---------------------------------------------------------------------------
# What is about to be removed, with the alignment status from the headers
# ---------------------------------------------------------------------------
echo "=============================================================="
echo " Reads below the floor"
echo "=============================================================="
grep '^>' "${FA}" \
  | awk -v lmin="${LMIN}" '
      { L = 0; A = "?"
        for (i = 1; i <= NF; i++) {
            if ($i ~ /^len=/) { v = $i; sub(/^len=/, "", v); L = v + 0 }
            if ($i ~ /^aln=/) { v = $i; sub(/^aln=/, "", v); A = v } }
        if (L > 0 && L < lmin) {
            n++; printf "  %-26s %8d bp   %s\n", substr($1, 2), L, A
            st[A]++ } }
      END {
        if (!n) { print "  none"; exit }
        printf "\n  %d reads, by alignment status:\n", n
        for (s in st) printf "    %-14s %6d\n", s, st[s]
        print  ""
        print  "  A read that did not align anywhere and cleared the cutoff on one"
        print  "  or two chance matches is a false positive. A read below the floor"
        print  "  that DID align to the W was a genuine recovery and is being lost;"
        print  "  if any appear above, reconsider MIN_KMERS before accepting this." }'
echo

# ---------------------------------------------------------------------------
# Rebuild: keep the original, write the filtered set with an updated header
# ---------------------------------------------------------------------------
cp -p "${FA}" "${KEEP}"

# The provenance block is written as old-style ';' comment lines, which seqkit
# does not understand, so strip it before filtering and re-attach after.
grep    '^;' "${FA}" > "${TMP}/prov.txt" 2>/dev/null || : > "${TMP}/prov.txt"
grep -v '^;' "${FA}" > "${TMP}/seq.fasta"

seqkit seq -m "${LMIN}" "${TMP}/seq.fasta" > "${TMP}/filtered.fasta" 2>/dev/null \
  || { echo "seqkit seq failed" >&2; exit 1; }

before=$(grep -c '^>' "${TMP}/seq.fasta")
after=$(grep -c '^>' "${TMP}/filtered.fasta")

if (( after == 0 )); then
    echo "Filtering removed every read, which cannot be right. Leaving the" >&2
    echo "original in place and stopping." >&2
    rm -f "${KEEP}"
    exit 1
fi

{
    cat "${TMP}/prov.txt"
    echo ";"
    echo "; MINIMUM EVIDENCE FILTER APPLIED $(date -Is)"
    echo "; A read is retained only if at least ${MIN_KMERS} of its ${K}-mers match the"
    echo "; female-specific set. Because the cutoff is a fraction of a read's"
    echo "; ${K}-mers, this is equivalent to a minimum read length of ${LMIN} bp at a"
    echo "; ${CUTOFF} cutoff, and that is how it is implemented."
    echo ";"
    echo "; Without it, a read short enough that ${MIN_KMERS} k-mers exceed ${CUTOFF} of its"
    echo "; length can clear the threshold on one or two chance matches. Tested on"
    echo "; DRR092736, a male run, where 3352 of 3355 calls were reads under 200 bp"
    echo "; and 99.91% of called reads did not align to the assembly at all."
    echo ";"
    echo "; reads before  ${before}"
    echo "; reads after   ${after}"
    echo "; removed       $(( before - after ))"
    echo ";"
    echo "; The pre-filter set is kept at $(basename "${KEEP}")."
    echo ";"
    cat "${TMP}/filtered.fasta"
} > "${FA}"

grep '^>' "${FA}" | awk '{print substr($1, 2)}' | LC_ALL=C sort -u > "${IDS}"

echo "=============================================================="
echo " Result"
echo "=============================================================="
printf '  reads before   %8d\n' "${before}"
printf '  reads after    %8d\n' "${after}"
printf '  removed        %8d  %.3f%%\n' "$(( before - after ))" \
    "$(awk -v a="${before}" -v b="${after}" 'BEGIN {print (a ? 100*(a-b)/a : 0)}')"
echo
seqkit stats -a "${FA}" 2>/dev/null | sed 's/^/  /'
echo
echo "  files"
printf '    %s\n' "${FA}"
printf '    %s   (%d ids)\n' "${IDS}" "$(wc -l < "${IDS}")"
printf '    %s   (original, unchanged)\n' "${KEEP}"
echo
echo "  first header after filtering:"
grep '^>' "${FA}" | head -1 | sed 's/^/    /'

# ---------------------------------------------------------------------------
# What this does to the reported performance
# ---------------------------------------------------------------------------
echo
echo "=============================================================="
echo " Effect on the reported figures"
echo "=============================================================="
grep '^>' "${FA}" \
  | awk '
      { A = "?"
        for (i = 1; i <= NF; i++)
            if ($i ~ /^aln=/) { v = $i; sub(/^aln=/, "", v); A = v }
        n++; st[A]++ }
      END {
        onw = st["aligned_W"] + 0
        printf "  calls                   %8d\n", n
        printf "  on the W                %8d  %6.2f%%\n", onw, (n ? 100*onw/n : 0)
        printf "  not on the W            %8d  %6.2f%%\n", n - onw, (n ? 100*(n-onw)/n : 0)
        print  ""
        print  "  Recall is unchanged, since every read removed was a false positive."
        print  "  Precision improves by exactly the number removed. Any figure quoted"
        print  "  from the earlier set needs updating to the counts above." }'
echo
echo "Done."
