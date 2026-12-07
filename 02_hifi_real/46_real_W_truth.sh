#!/bin/bash
#SBATCH --job-name=W_truth
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=36:00:00
#SBATCH --output=logs/W_truth_%j.out
#SBATCH --error=logs/W_truth_%j.err
#
# 46_real_W_truth.sh
#
# Counts the reads of a whole real HiFi dataset whose primary alignment is on
# the assembled W.
#
# Why. The real-read sweeps (41, STEP=sweep) align only the reads already
# called at 20 or more female-specific k-mers. That gives precision against the
# assembled W but not recall: a read that aligns to the W but carries fewer
# than 20 of the k-mers is never looked at. On 7 Dec Jamie asked for recall,
# precision, F1 and total errors on the real reads, with alignment to the W
# standing in for the truth the simulations have. Recall needs the number of
# reads in the whole dataset that align to the W, and this script counts it.
#
# The alignment and the placement rule are exactly those of 41, STEP=align, so
# the count can be set beside the sweeps: minimap2 -ax map-hifi against the
# dataset's own assembly, and each read placed by its primary alignment (flags
# 0x100 and 0x800 excluded), on the W when that is ChrW, with no mapping-quality
# filter. Every read the sweeps placed is placed again here, and the script
# stops if any lands somewhere different, because recall would then mix two
# alignments. The read file is found the way 41 finds it, so the reads counted
# are the reads that were scored.
#
# Submit from the project root, once per dataset:
#   sbatch --export=ALL,DATASET=p50T  Kmer/scripts/46_real_W_truth.sh
#   sbatch --export=ALL,DATASET=p50ma Kmer/scripts/46_real_W_truth.sh
#
# Writes, in Partition/<dataset>_W_truth/:
#   read_status_all.tsv.gz   every read: name, where its primary alignment is,
#                            and the share of the read in aligned blocks
#   W_aligned.ids            the reads whose primary alignment is on the W
#   W_truth.tsv              one row: dataset, accession, assembly, W sequence,
#                            reads, on_W, elsewhere, unmapped. Written last, and
#                            only once every check has passed.
#
set -uo pipefail

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

ROOT="${ROOT:-/scratch/y344n359/Bombyx_W_chromosome}"
DATASET="${DATASET:?set DATASET=p50T or p50ma}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"

# The same fixed pairing as 41, with no override: the truth must come from the
# run and the assembly the calls came from.
case "${DATASET}" in
    p50T)  ACCS="SRR23490963"; ASM="p50T_ASM2736675v1" ;;
    p50ma) ACCS="DRR452101";   ASM="p50ma_ASM3026992v2" ;;
    *)     die "DATASET must be p50T or p50ma, got ${DATASET}" ;;
esac
REF="${ROOT}/Assemblies/renamed/${ASM}_chr.fas.gz"
WORK="${ROOT}/Partition/${DATASET}_W_truth"
mkdir -p "${WORK}" "${ROOT}/logs"
LOCK="${WORK}/.running"
mkdir "${LOCK}" 2>/dev/null || die "another run holds ${LOCK}; remove it if that run is dead"
trap 'rm -rf "${LOCK}" 2>/dev/null' EXIT
# The results of any earlier run go first, so a run that stops on a check
# never leaves an older W_truth.tsv looking like its own.
rm -f "${WORK}/W_truth.tsv" "${WORK}/W_aligned.ids"

module purge
module load seqkit/2.13.0 minimap2/2.30 samtools/1.22.1 2>/dev/null \
  || { module load seqkit; module load minimap2; module load samtools; }

# 41 scores the first .fastq or .fastq.gz under the accession's folder.
mapfile -t found < <(ls "${ROOT}/real_reads/${ACCS}"/*.fastq "${ROOT}/real_reads/${ACCS}"/*.fastq.gz 2>/dev/null)
(( ${#found[@]} )) || die "no reads under ${ROOT}/real_reads/${ACCS}/"
READS="${found[0]}"
[[ -s "${REF}" ]] || die "missing ${REF}"
WNAME=$(seqkit seq -n -i "${REF}" | grep -ix 'ChrW' | head -1)
[[ -n "${WNAME}" ]] || die "no ChrW in ${REF}"

echo "=============================================================="
echo " ${DATASET}: reads with their primary alignment on the assembled W"
echo "=============================================================="
echo " reads      : ${READS}"
(( ${#found[@]} > 1 )) && echo "              (${#found[@]} read files there; 41 scores only this one, so only it is counted)"
echo " assembly   : ${REF}, W sequence ${WNAME}"
echo " minimap2   : $(minimap2 --version)"
echo " samtools   : $(samtools --version | head -1)"
echo " output     : ${WORK}"
echo

STATUS="${WORK}/read_status_all.tsv.gz"
MM2LOG="${WORK}/minimap2.log"
if [[ ! -s "${STATUS}" || "${READS}" -nt "${STATUS}" || "${REF}" -nt "${STATUS}" ]]; then
    echo "  aligning every read ..."
    rm -f "${STATUS}" "${WORK}/W_truth.tsv"
    # The placement awk is 41's, character for character.
    minimap2 -t "${THREADS}" -ax map-hifi "${REF}" "${READS}" 2>"${MM2LOG}" \
      | samtools view -@ 4 -F 0x900 - 2>>"${MM2LOG}" \
      | awk -F'\t' '
          { name = $1; cig = $6; len = length($10); aln = 0
            if ($3 == "*" || cig == "*") { print name "\tunmapped\t0.000"; next }
            while (match(cig, /[0-9]+M/)) {
                aln += substr(cig, RSTART, RLENGTH - 1) + 0
                cig  = substr(cig, RSTART + RLENGTH) }
            printf "%s\t%s\t%.3f\n", name, $3, (len ? aln/len : 0) }' \
      | LC_ALL=C sort -k1,1 -S 8G -T "${WORK}" \
      | gzip > "${STATUS}.part" \
      || die "alignment failed, see ${MM2LOG}"
    mv "${STATUS}.part" "${STATUS}"
else
    echo "  reusing ${STATUS}, which is newer than the reads and the assembly"
fi
echo

# Every read once, and every read accounted for.
nreads=$(seqkit stats -T "${READS}" | awk 'NR == 2 { print $4 }')
nrec=$(zcat "${STATUS}" | wc -l)
nuniq=$(zcat "${STATUS}" | cut -f1 | uniq | wc -l)
[[ "${nreads}" =~ ^[0-9]+$ ]] || die "could not count the reads in ${READS}"
(( nrec == nreads )) || die "the read file holds ${nreads} reads but there are ${nrec} primary records"
(( nuniq == nrec ))  || die "${nrec} primary records but ${nuniq} distinct read names"

read -r on_w elsewhere unmapped <<<"$(zcat "${STATUS}" | awk -F'\t' -v w="${WNAME}" '
    $2 == w { a++; next } $2 == "unmapped" { u++; next } { o++ }
    END { print a + 0, o + 0, u + 0 }')"
(( on_w + elsewhere + unmapped == nrec )) || die "the placements do not add up to the reads"
(( on_w > 0 )) || die "no read has its primary alignment on ${WNAME}"
awk -v n="${nrec}" -v a="${on_w}" -v o="${elsewhere}" -v u="${unmapped}" -v w="${WNAME}" 'BEGIN {
    printf "  reads               %9d\n", n
    printf "  on %-16s %9d  %6.2f%%\n", w, a, 100 * a / n
    printf "  elsewhere           %9d  %6.2f%%\n", o, 100 * o / n
    printf "  unmapped            %9d  %6.2f%%\n", u, 100 * u / n }'
echo

# The sweeps' own alignments, for every set called on this dataset. Each of
# their reads must be placed here exactly as it was there.
echo "  the reads the sweeps placed, placed again:"
nchk=0
for set in mori_f3 mori_f6 mandarina_7M_f6; do
    d="${ROOT}/Partition/${DATASET}_call"; [[ "${set}" != "mori_f3" ]] && d+="_${set}"
    for st in "${d}"/read_status_k*.tsv; do
        [[ -s "${st}" ]] || continue
        read -r n same diff missing <<<"$(LC_ALL=C join -t $'\t' -a 1 -e NA -o 1.1,1.2,1.3,2.2,2.3 \
                                              "${st}" <(zcat "${STATUS}") \
            | awk -F'\t' '{ n++; if ($4 == "NA") m++; else if ($2 == $4 && $3 == $5) s++; else d++ }
                          END { print n + 0, s + 0, d + 0, m + 0 }')"
        printf '    %-58s %7d reads, %7d the same, %d different, %d not found\n' \
               "${st#${ROOT}/}" "${n}" "${same}" "${diff}" "${missing}"
        (( n > 0 && diff == 0 && missing == 0 )) \
            || die "${st} places reads differently, or holds reads this alignment does not"
        nchk=$((nchk + 1))
    done
done
(( nchk > 0 )) || die "found none of the sweeps' alignments to check against"
echo

base="${ROOT}/Partition/${DATASET}_call/read_status_k20.tsv"
if [[ -s "${base}" ]]; then
    at20=$(awk -F'\t' -v w="${WNAME}" '$2 == w' "${base}" | wc -l)
    echo "  ${at20} of the ${on_w} reads on the W are called at 20 by mori_f3; the other"
    echo "  $((on_w - at20)) carry fewer than 20 of its k-mers, so no threshold on the ladder"
    echo "  calls them, and they count as missed at every rung."
    echo
fi

zcat "${STATUS}" | awk -F'\t' -v w="${WNAME}" '$2 == w { print $1 }' > "${WORK}/W_aligned.ids"
(( $(wc -l < "${WORK}/W_aligned.ids") == on_w )) || die "W_aligned.ids does not hold ${on_w} reads"
printf 'dataset\taccession\tassembly\tW_sequence\treads\ton_W\telsewhere\tunmapped\n%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\n' \
    "${DATASET}" "${ACCS}" "${ASM}" "${WNAME}" "${nrec}" "${on_w}" "${elsewhere}" "${unmapped}" \
    > "${WORK}/W_truth.tsv"
echo "  wrote ${WORK}/W_truth.tsv"
cat "${WORK}/W_truth.tsv" | sed 's/^/    /'
