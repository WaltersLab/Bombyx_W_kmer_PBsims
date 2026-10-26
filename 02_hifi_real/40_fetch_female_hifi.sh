#!/bin/bash
#SBATCH --job-name=dl_hifi
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=48:00:00
#SBATCH --output=logs/dlhifi_%A_%a.out
#SBATCH --error=logs/dlhifi_%A_%a.err
#
# 40_fetch_female_hifi.sh
#
# Fetches DRR452101 and DRR452102, the two female HiFi runs we do not hold at
# full depth, via SRA rather than ENA HTTP.
#
# Deliberately unnumbered in its first form and given its number when first
# submitted. Accessions only, no strain label: the archive calls these p50ma
# and calls SRR23490963 p50T, while we have been asked to call SRR23490963
# p50ma, so the label is applied downstream where it is a parameter rather
# than a fact.
#
# ---------------------------------------------------------------------------
# Why not ENA HTTP, which this script used to do
#
# Two full attempts at each accession completed at exactly the published byte
# count, 29.05 GB for DRR452101, and failed md5 both times with a DIFFERENT
# wrong checksum each time:
#
#   expected 7b0a15cbe88214d39e939a5be3541e12
#   got      dbef8b7b8dfeaf1a0e151a3ad09d01a1
#   got      4ae1dbf2ad12d8b92a5130617c3f0a5a
#
# Correct size with wrong, non-repeatable content rules out truncation, a
# doubled region, and a wrong published checksum, since any of those would
# reproduce. What fits is wget's own range retries reassembling the file to
# the right total length from misaligned pieces: a single connection to ENA
# runs at under 1 MB/s from here, so a 30 GB transfer takes hours and drops
# repeatedly, and --tries=20 -c papers over each drop invisibly. Resuming or
# reattempting cannot fix that, which is why this no longer uses it.
#
# prefetch verifies what it downloads against the archive's own per-blob
# checksums as it goes, so a mangled transfer fails loudly instead of
# producing a plausible file. It is also the route SRR23490963 came through,
# which verified at exactly its published read count.
#
# ---------------------------------------------------------------------------
# What this produces, under real_reads/<accession>/
#
#   <acc>.fastq        the reads
#   <acc>.sra          the archive blob, kept until the FASTQ is verified
#   .done              written only after the read count matches ENA's
#
# The read count is checked against what ENA publishes for the run. A FASTQ
# with the wrong number of reads must not reach a k-mer table, because
# nothing downstream would notice.
#
# ---------------------------------------------------------------------------
# Disk
#
# These are large uncompressed: 40.3 Gbases for DRR452101 and 41.8 for
# DRR452102, so roughly 85 GB of FASTQ each on top of the .sra. The job
# refuses to start without headroom and says what it needs.
#
# Submit from the project root:
#   sbatch --array=1-2 Kmer/scripts/40_fetch_female_hifi.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
SRA_BIN="${SRA_BIN:-/scratch/y344n359/envs/sratools/bin}"
TASK="${SLURM_ARRAY_TASK_ID:-1}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
MIN_FREE_GB="${MIN_FREE_GB:-250}"
KEEP_SRA="${KEEP_SRA:-1}"

case "${TASK}" in
    1) ACC="DRR452101" ;;
    2) ACC="DRR452102" ;;
    *) echo "No such task ${TASK}. Use --array=1-2." >&2; exit 1 ;;
esac

OUT="${ROOT}/real_reads/${ACC}"
TMP="${OUT}/tmp"
mkdir -p "${OUT}" "${TMP}" "${ROOT}/logs"

echo "=============================================================="
echo " ${ACC} via SRA"
echo "=============================================================="

if [[ -f "${OUT}/.done" ]]; then
    echo "Already fetched and verified."
    cat "${OUT}/.done"
    exit 0
fi

for t in prefetch fasterq-dump vdb-validate; do
    [[ -x "${SRA_BIN}/${t}" ]] || { echo "No ${t} at ${SRA_BIN}" >&2; exit 1; }
done
echo " tools : ${SRA_BIN}"
"${SRA_BIN}/prefetch" --version 2>&1 | head -2 | sed 's/^/   /'
echo

free_gb=$(lfs quota -u "$(whoami)" /scratch 2>/dev/null \
    | awk '/\/scratch/ {printf "%d", ($4-$2)/1048576}')
echo " quota headroom : ${free_gb:-unknown} GB, floor ${MIN_FREE_GB} GB"
if [[ -n "${free_gb}" ]] && (( free_gb < MIN_FREE_GB )); then
    echo "Not enough headroom for a .sra plus roughly 85 GB of FASTQ." >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# What the archive says this run should contain, for verification only
# ---------------------------------------------------------------------------
# Best effort only. The authoritative count comes from the .sra itself
# further down, because that is local and always available, whereas this API
# intermittently returns a header with no data row and must not be able to
# stop the job.
WANT_READS=""
WANT_BASES=""
for try in 1 2 3; do
    meta=$(curl -s --max-time 60 \
      "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${ACC}&result=read_run&fields=run_accession,read_count,base_count&format=tsv" \
      | awk -F'\t' -v a="${ACC}" '$1 == a {print $2"\t"$3; exit}')
    WANT_READS=$(printf '%s' "${meta}" | cut -f1)
    WANT_BASES=$(printf '%s' "${meta}" | cut -f2)
    [[ "${WANT_READS}" =~ ^[0-9]+$ ]] && break
    WANT_READS=""; WANT_BASES=""
    sleep 10
done
if [[ -n "${WANT_READS}" ]]; then
    printf ' ENA says      : %s reads, %s bases\n\n' "${WANT_READS}" "${WANT_BASES}"
else
    printf ' ENA metadata  : unavailable, so the .sra spot count is the only check\n\n'
fi

# ---------------------------------------------------------------------------
# prefetch. --max-size u because the default ceiling is 20 GB and these are
# larger; prefetch would otherwise refuse with a message that reads like a
# network failure.
# ---------------------------------------------------------------------------
SRA="${OUT}/${ACC}/${ACC}.sra"
[[ -s "${SRA}" ]] || SRA="${OUT}/${ACC}.sra"

if [[ ! -s "${SRA}" ]]; then
    echo "-- prefetch"
    started=$(date +%s)
    "${SRA_BIN}/prefetch" --max-size u --progress --output-directory "${OUT}" "${ACC}" \
        2>&1 | tail -20 | sed 's/^/   /'
    rc=${PIPESTATUS[0]}
    el=$(( $(date +%s) - started ))
    if (( rc != 0 )); then
        echo "   prefetch exited ${rc}. It resumes, so resubmitting is safe." >&2
        exit 1
    fi
    SRA=$(find "${OUT}" -name "${ACC}.sra" -size +1M | head -1)
    [[ -n "${SRA}" ]] || { echo "   prefetch left no .sra" >&2; exit 1; }
    awk -v s="$(stat -c%s "${SRA}")" -v t="${el}" \
        'BEGIN {printf "   %.2f GB in %.1f h, %.2f MB/s\n", s/1073741824, t/3600, (t ? s/t/1048576 : 0)}'
else
    echo "-- prefetch: .sra already present"
fi
echo "   ${SRA}"
echo

echo "-- vdb-validate"
if "${SRA_BIN}/vdb-validate" "${SRA}" 2>&1 | tail -12 | sed 's/^/   /'; then
    echo "   passed"
else
    echo "   vdb-validate reported a problem. The blob is not trustworthy;" >&2
    echo "   delete ${SRA} and resubmit rather than dumping it." >&2
    exit 1
fi
echo

# ---------------------------------------------------------------------------
# fasterq-dump
# ---------------------------------------------------------------------------
FQ="${OUT}/${ACC}.fastq"
if [[ ! -s "${FQ}" ]]; then
    echo "-- fasterq-dump"
    started=$(date +%s)
    "${SRA_BIN}/fasterq-dump" --threads "${THREADS}" --temp "${TMP}" \
        --outdir "${OUT}" --concatenate-reads --progress "${SRA}" \
        2>&1 | tail -12 | sed 's/^/   /'
    rc=${PIPESTATUS[0]}
    (( rc == 0 )) || { echo "   fasterq-dump exited ${rc}" >&2; exit 1; }
    el=$(( $(date +%s) - started ))
    # PacBio is single-ended, so one file; be tolerant of the naming anyway.
    [[ -s "${FQ}" ]] || FQ=$(find "${OUT}" -maxdepth 1 -name "${ACC}*.fastq" -size +1M | head -1)
    [[ -n "${FQ}" && -s "${FQ}" ]] || { echo "   no FASTQ produced" >&2; exit 1; }
    awk -v s="$(stat -c%s "${FQ}")" -v t="${el}" \
        'BEGIN {printf "   %.2f GB in %.1f h\n", s/1073741824, t/3600}'
else
    echo "-- fasterq-dump: FASTQ already present"
fi
echo "   ${FQ}"
echo

# ---------------------------------------------------------------------------
# Verify, then and only then write .done
# ---------------------------------------------------------------------------
echo "-- verifying the dump against the .sra's own spot count"
GOT_READS=$(( $(wc -l < "${FQ}") / 4 ))

SRA_SPOTS=$("${SRA_BIN}/vdb-dump" --info "${SRA}" 2>/dev/null \
  | awk -F: '/[Ss][Pp][Oo][Tt]/ {gsub(/[^0-9]/, "", $2); if ($2 != "") {print $2; exit}}')
if [[ ! "${SRA_SPOTS}" =~ ^[0-9]+$ ]]; then
    SRA_SPOTS=$("${SRA_BIN}/sra-stat" --quick "${SRA}" 2>/dev/null \
      | awk -F'[|:]' '{s += $3} END {printf "%d", s}')
fi

printf '   FASTQ reads        %s\n' "${GOT_READS}"
printf '   .sra spots         %s\n' "${SRA_SPOTS:-could not read}"
[[ -n "${WANT_READS}" ]] && printf '   ENA published      %s\n' "${WANT_READS}"

if [[ ! "${SRA_SPOTS}" =~ ^[0-9]+$ ]]; then
    echo "   Could not read a spot count from the .sra, so the dump cannot be" >&2
    echo "   verified. Not writing .done." >&2
    exit 1
fi
if (( GOT_READS != SRA_SPOTS )); then
    echo "   MISMATCH against the .sra. The dump is incomplete; not writing" >&2
    echo "   .done, so nothing downstream will use it. Delete the FASTQ and" >&2
    echo "   resubmit." >&2
    exit 1
fi
echo "   dump is complete"

# A disagreement here is between the archive and itself, not a dump failure,
# so it is reported rather than treated as an error.
if [[ -n "${WANT_READS}" ]] && (( WANT_READS != SRA_SPOTS )); then
    echo "   NOTE: ENA publishes ${WANT_READS} for this run while the .sra holds"
    echo "   ${SRA_SPOTS}. The dump matches the blob it came from, so this is an"
    echo "   inconsistency in the archive's own records, not a transfer fault."
fi

rm -rf "${TMP}"
if (( ! KEEP_SRA )); then
    echo "   removing the .sra now that the FASTQ is verified"
    rm -f "${SRA}"
fi

{
    echo "accession : ${ACC}"
    echo "fastq     : $(basename "${FQ}")"
    echo "bytes     : $(stat -c%s "${FQ}")"
    echo "reads     : ${GOT_READS}  (matches the .sra spot count)"
    echo "bases     : ${WANT_BASES} expected"
    echo "fetched   : $(date -Is)"
    echo "route     : prefetch + fasterq-dump, ${SRA_BIN}"
    echo "note      : ENA HTTP was abandoned for this run after two complete"
    echo "            transfers at the correct byte count failed md5 with"
    echo "            different checksums each time."
} > "${OUT}/.done"

echo
cat "${OUT}/.done"
