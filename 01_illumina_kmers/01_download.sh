#!/bin/bash
#SBATCH --job-name=dl_Bmk
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=logs/download_%A_%a.out
#SBATCH --error=logs/download_%A_%a.err
#
# 01_download.sh
#
# Downloads the Illumina resequencing FASTQs listed in config/samples.tsv from
# ENA, one sample per array task.
#
# ENA rather than sra-tools: it serves gzipped FASTQ directly, so there is no
# .sra intermediate and no conversion step, and this cluster's vdb-dump
# segfaults.
#
# ---------------------------------------------------------------------------
# Why this version exists
#
# A single connection to ENA runs at roughly 0.9 MB/s from here, which is a
# property of their servers and the distance, not of this machine. At that rate
# a 10 GB file is a three-hour transfer and a 24 GB file is most of a day, and
# transfers that long drop. Eight of the first thirty-two samples failed on the
# second file of the pair after the first had already completed and verified:
# five lost the connection, three came back with a bad checksum.
#
# Neither is a reason to fail the job, so this version handles both.
#
#   Dropped connections are retried inside a single wget invocation
#   (--tries, --waitretry, --read-timeout), which resumes against its own
#   partial file and is therefore safe.
#
#   A file that completes but fails its checksum is deleted and fetched again
#   FROM ZERO, not resumed. This matters: ENA has at times ignored a Range
#   request and served the whole file from the start, which appends a second
#   copy onto the partial. The result has a plausible size and a correct-looking
#   download log, and will not decompress. Resuming such a file cannot repair
#   it, so every attempt after the first starts clean.
#
#   Before each attempt the job checks how much wall time it has left and stops
#   rather than beginning a transfer it cannot finish. A task that stops this
#   way exits non-zero and is safe to resubmit: completed files resume
#   instantly, so a resubmitted task starts almost straight onto the file that
#   failed.
#
# Allocating more cores or memory changes nothing, since the job sits idle
# waiting on the network. Concurrency across samples, set by the array limit,
# is the only lever that helps. If ENA starts refusing connections or the rate
# collapses, lower it rather than raising it: being throttled is slower than
# being patient.
# ---------------------------------------------------------------------------
#
# Every file is checked against ENA's published md5. A checksum that is not 32
# hex characters is treated as a failed lookup, not as a mismatch, so a parsing
# problem can never again destroy a good download. Verified samples write a
# .done marker and are skipped, so the array is always safe to resubmit.
#
# Submit from the project root:
#   sbatch --array=1 scripts/01_download.sh          # one sample, to test
#   sbatch --array=2-32%8 scripts/01_download.sh     # the rest
#
# If compute nodes have no outbound route, the same script runs on the login
# node:
#   for i in $(seq 1 32); do SLURM_ARRAY_TASK_ID=$i bash scripts/01_download.sh; done
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_kmer"
MANIFEST="${ROOT}/config/samples.tsv"
RAW_DIR="${ROOT}/Raw_seq"
MIN_FREE_GB="${MIN_FREE_GB:-150}"
MAX_ATTEMPTS="${MAX_ATTEMPTS:-3}"
MIN_HOURS_LEFT="${MIN_HOURS_LEFT:-3}"   # do not start a transfer with less than this remaining
TASK="${SLURM_ARRAY_TASK_ID:-1}"

mkdir -p "${RAW_DIR}" "${ROOT}/logs"

if [[ ! -s "${MANIFEST}" ]]; then
    echo "No manifest at ${MANIFEST}. Run scripts/00_build_manifest.sh first." >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# This task's sample. Row 1 is the header, so task N is row N+1.
# ---------------------------------------------------------------------------
row=$(sed -n "$((TASK + 1))p" "${MANIFEST}")
if [[ -z "${row// /}" ]]; then
    echo "No manifest row for array task ${TASK}." >&2
    exit 1
fi

IFS=$'\t' read -r species acc sex layout platform strategy reads bases cov bytes ftp1 ftp2 <<< "${row}"

echo "=============================================================="
echo " accession    : ${acc}"
echo " species      : ${species}"
echo " expected sex : ${sex}  (Martina's annotation, not yet measured)"
echo " layout       : ${layout}   platform: ${platform}   strategy: ${strategy}"
echo " coverage     : ${cov}x    size: $(awk -v b="${bytes}" 'BEGIN {printf "%.2f GB", b/1073741824}')"
echo "=============================================================="
echo

if [[ "${ftp1}" == "NO_ENA_RECORD" || "${ftp1}" == "NO_FASTQ_ON_ENA" ]]; then
    echo "Nothing to download for ${acc}: ${ftp1}"
    exit 0
fi

OUT="${RAW_DIR}/${species}/${acc}"
mkdir -p "${OUT}"

if [[ -f "${OUT}/.done" ]]; then
    echo "${acc} already downloaded and verified. Nothing to do."
    cat "${OUT}/.done"
    exit 0
fi

# ---------------------------------------------------------------------------
# Quota guard. Stopping early beats filling the filesystem unattended.
# ---------------------------------------------------------------------------
free_gb=$(lfs quota -u "$(whoami)" /scratch 2>/dev/null \
    | awk '/\/scratch/ {used=$2; limit=$4; printf "%d", (limit-used)/1048576}')

if [[ -n "${free_gb}" ]] && (( free_gb < MIN_FREE_GB )); then
    echo "Only ${free_gb} GB left against a ${MIN_FREE_GB} GB floor. Stopping." >&2
    echo "Free space, then resubmit: verified samples are skipped." >&2
    exit 1
fi
echo "Quota headroom : ${free_gb:-unknown} GB"
echo "Downloader     : wget, 1 connection, up to ${MAX_ATTEMPTS} attempts per file"

# ---------------------------------------------------------------------------
# Wall-time remaining, in hours.
#
# Returns a large number when it cannot be determined, so an interactive run
# outside SLURM is never blocked by this check.
# ---------------------------------------------------------------------------
hours_left() {
    local left
    [[ -n "${SLURM_JOB_ID:-}" ]] || { echo 999; return; }
    left=$(squeue -h -j "${SLURM_JOB_ID}" -o '%L' 2>/dev/null | tr -d ' ')
    [[ -n "${left}" && "${left}" != "UNLIMITED" && "${left}" != "NOT_SET" ]] || { echo 999; return; }
    # %L is [[days-]hours:]minutes:seconds
    awk -v s="${left}" 'BEGIN {
        d = 0
        if (s ~ /-/) { split(s, a, "-"); d = a[1]; s = a[2] }
        n = split(s, p, ":")
        if (n == 3)      { h = p[1]; m = p[2] }
        else if (n == 2) { h = 0;    m = p[1] }
        else             { h = 0;    m = 0 }
        printf "%d", d*24 + h + (m >= 30 ? 1 : 0)
    }'
}

# ---------------------------------------------------------------------------
# Checksums
#
# ENA's filereport always returns run_accession as the first column, whether or
# not it was requested, so fastq_md5 is column 2 here. Getting this wrong once
# cost a complete 2.7 GB download, hence the explicit field list and the
# validation below.
# ---------------------------------------------------------------------------
is_md5() { [[ "${1:-}" =~ ^[0-9a-f]{32}$ ]]; }

md5_field=$(curl -s --max-time 120 --retry 2 \
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${acc}&result=read_run&fields=run_accession,fastq_md5&format=tsv" \
    | tail -n +2 | head -1 | tr -d '\r' | cut -f2)

md5_1=$(printf '%s' "${md5_field}" | cut -d';' -f1)
md5_2=$(printf '%s' "${md5_field}" | cut -d';' -f2)
[[ "${md5_2}" == "${md5_1}" ]] && md5_2=""

is_md5 "${md5_1}" || { echo "WARNING: no usable checksum for read 1 (got '${md5_1}')" >&2; md5_1=""; }
if [[ "${ftp2}" != "NA" ]]; then
    is_md5 "${md5_2}" || { echo "WARNING: no usable checksum for read 2 (got '${md5_2}')" >&2; md5_2=""; }
fi
echo

# ---------------------------------------------------------------------------
# Fetch and verify
# ---------------------------------------------------------------------------
fetch() {
    local url="$1" expect="$2" dest="$3"
    [[ -n "${url// /}" && "${url}" != "NA" ]] || return 0

    local name attempt started elapsed size got rc left
    name=$(basename "${dest}")

    for (( attempt = 1; attempt <= MAX_ATTEMPTS; attempt++ )); do

        left=$(hours_left)
        if (( left < MIN_HOURS_LEFT )); then
            echo "-- ${name}: ${left} h of wall time left, below the ${MIN_HOURS_LEFT} h floor." >&2
            echo "   Stopping rather than starting a transfer that cannot finish." >&2
            echo "   Resubmit this task: completed files resume instantly." >&2
            return 1
        fi

        echo "-- ${name} (attempt ${attempt} of ${MAX_ATTEMPTS}, ${left} h wall time left)"

        # Attempt 1 resumes whatever an earlier job left behind. Every later
        # attempt starts from zero, because a file that completed and then
        # failed its checksum cannot be repaired by resuming it, and may be a
        # partial with a second full copy appended.
        if (( attempt > 1 )); then
            echo "   starting from zero rather than resuming"
            rm -f "${dest}"
        fi

        started=$(date +%s)
        wget -q -c \
             --tries=20 --waitretry=30 --timeout=60 --read-timeout=300 \
             -O "${dest}" "https://${url}"
        rc=$?

        elapsed=$(( $(date +%s) - started ))
        size=$(stat -c%s "${dest}" 2>/dev/null || echo 0)
        (( elapsed > 0 )) && awk -v s="${size}" -v t="${elapsed}" \
            'BEGIN {printf "   %.2f GB in %d s, %.1f MB/s\n", s/1073741824, t, s/t/1048576}'

        if (( rc != 0 )); then
            echo "   transfer did not finish (wget exit ${rc})" >&2
            continue
        fi

        if [[ -z "${expect// /}" ]]; then
            echo "   NOT VERIFIED: no checksum was available. Check this file before use."
            return 0
        fi

        got=$(md5sum "${dest}" | cut -d' ' -f1)
        if [[ "${got}" == "${expect}" ]]; then
            echo "   md5 ok"
            return 0
        fi

        echo "   md5 MISMATCH on ${name}" >&2
        echo "     expected ${expect}" >&2
        echo "     got      ${got}" >&2
        echo "   Deleting it: a truncated or doubled FASTQ corrupts every k-mer" >&2
        echo "   table built from it, silently." >&2
        rm -f "${dest}"
    done

    echo "   gave up on ${name} after ${MAX_ATTEMPTS} attempts" >&2
    return 1
}

ok=1
fetch "${ftp1}" "${md5_1}" "${OUT}/${acc}_1.fastq.gz" || ok=0
if [[ "${ftp2}" != "NA" ]]; then
    fetch "${ftp2}" "${md5_2}" "${OUT}/${acc}_2.fastq.gz" || ok=0
fi

echo
if (( ok == 0 )); then
    echo "${acc} did not complete. Resubmit this task: completed files resume" >&2
    echo "instantly and verified samples are skipped entirely." >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# Record what landed
# ---------------------------------------------------------------------------
{
    echo "accession   : ${acc}"
    echo "species     : ${species}"
    echo "expected_sex: ${sex}"
    echo "downloaded  : $(date -Is)"
    echo "source      : ENA (wget)"
    for f in "${OUT}/${acc}"_[12].fastq.gz; do
        [[ -f "${f}" ]] || continue
        echo "file        : $(basename "${f}")  $(du -h "${f}" | cut -f1)  md5=$(md5sum "${f}" | cut -d' ' -f1)"
    done
} > "${OUT}/.done"

echo "Done. ${acc} in ${OUT}"
cat "${OUT}/.done"
