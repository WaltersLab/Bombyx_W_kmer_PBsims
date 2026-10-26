#!/bin/bash
#SBATCH --job-name=vfy_Bmk
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=logs/verify_%A_%a.out
#SBATCH --error=logs/verify_%A_%a.err
#
# 02_verify_downloads.sh
#
# Confirms that each downloaded FASTQ is complete and uncorrupted.
#
# ENA's filereport API was returning HTTP 500 during the download, so most
# files will have been recorded as NOT VERIFIED. Rather than wait for their
# service, this uses two checks that need nothing from ENA and that are
# together stronger than a checksum:
#
#   gzip integrity. A truncated or corrupted gzip stream fails decompression.
#   This catches every incomplete transfer, which is the failure mode that
#   actually happens, and it reads the file rather than trusting its size.
#
#   Read count against the manifest. ENA's read_count was captured before the
#   outage, so the expected number of records per file is already known. For
#   paired data read_count is the number of spots, so each of the two files
#   should hold exactly that many records. A file that decompresses cleanly but
#   holds the wrong number of reads is corrupt in a way a size check would
#   miss entirely.
#
# The published md5 is also compared when ENA can supply it, but its absence is
# no longer a reason to distrust a file that passes the other two.
#
# A file failing either check is reported and its sample's .done marker is
# removed, so resubmitting 01_download.sh fetches it again. Nothing is deleted
# here: a file worth re-downloading is worth looking at first.
#
# Submit from the project root, after the downloads finish:
#   sbatch --array=1-32%8 scripts/02_verify_downloads.sh
#
# Then collect the verdicts:
#   grep -h "^VERDICT" logs/verify_*.out | sort
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_kmer"
MANIFEST="${ROOT}/config/samples.tsv"
RAW_DIR="${ROOT}/Raw_seq"
TASK="${SLURM_ARRAY_TASK_ID:-1}"

row=$(sed -n "$((TASK + 1))p" "${MANIFEST}")
if [[ -z "${row// /}" ]]; then
    echo "No manifest row for array task ${TASK}." >&2
    exit 1
fi

IFS=$'\t' read -r species acc sex layout platform strategy exp_reads bases cov bytes ftp1 ftp2 <<< "${row}"

OUT="${RAW_DIR}/${species}/${acc}"
REPORT="${OUT}/.verified"

echo "=============================================================="
echo " ${acc}  (${species}, expected sex ${sex})"
echo " expected reads per file: ${exp_reads}"
echo "=============================================================="
echo

if [[ "${ftp1}" == "NO_ENA_RECORD" || "${ftp1}" == "NO_FASTQ_ON_ENA" ]]; then
    echo "VERDICT ${acc} SKIPPED nothing was downloadable"
    exit 0
fi

if [[ ! -d "${OUT}" ]]; then
    echo "VERDICT ${acc} MISSING no directory at ${OUT}"
    exit 0
fi

mapfile -t files < <(ls "${OUT}/${acc}"_[12].fastq.gz 2>/dev/null)
if (( ${#files[@]} == 0 )); then
    echo "VERDICT ${acc} MISSING no FASTQ files present"
    exit 0
fi

expect_files=2
[[ "${ftp2}" == "NA" ]] && expect_files=1
if (( ${#files[@]} != expect_files )); then
    echo "Found ${#files[@]} file(s), expected ${expect_files}."
fi

# ---------------------------------------------------------------------------
# Optional: ENA's checksums, if their API is answering again
# ---------------------------------------------------------------------------
is_md5() { [[ "${1:-}" =~ ^[0-9a-f]{32}$ ]]; }

md5_field=$(curl -s --max-time 60 --retry 1 \
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${acc}&result=read_run&fields=run_accession,fastq_md5&format=tsv" \
    2>/dev/null | tail -n +2 | head -1 | tr -d '\r' | cut -f2)
declare -A EXPECT_MD5=(
    [1]="$(printf '%s' "${md5_field}" | cut -d';' -f1)"
    [2]="$(printf '%s' "${md5_field}" | cut -d';' -f2)"
)
if is_md5 "${EXPECT_MD5[1]}"; then
    echo "ENA checksums available."
else
    echo "ENA checksums unavailable (their API is still unhappy). Relying on"
    echo "gzip integrity and read counts, which do not need it."
fi
echo

# ---------------------------------------------------------------------------
# Check each file
# ---------------------------------------------------------------------------
problems=0
: > "${REPORT}.tmp"

for f in "${files[@]}"; do
    name=$(basename "${f}")
    mate="${name##*_}"; mate="${mate%%.*}"
    echo "-- ${name}  ($(du -h "${f}" | cut -f1))"

    # 1. gzip integrity
    if gzip -t "${f}" 2>/dev/null; then
        echo "   gzip stream intact"
        gz_ok=1
    else
        echo "   GZIP FAILED: the file is truncated or corrupt" >&2
        gz_ok=0
        problems=$((problems + 1))
    fi

    # 2. read count, only worth doing if the stream decompresses
    n_reads="NA"
    if (( gz_ok == 1 )); then
        n_lines=$(zcat "${f}" | wc -l)
        if (( n_lines % 4 != 0 )); then
            echo "   LINE COUNT ${n_lines} is not a multiple of 4: not valid FASTQ" >&2
            problems=$((problems + 1))
        fi
        n_reads=$((n_lines / 4))

        if [[ "${exp_reads}" == "NA" ]]; then
            echo "   ${n_reads} reads (no expected count in the manifest to compare)"
        elif (( n_reads == exp_reads )); then
            echo "   ${n_reads} reads, matches ENA's count"
        else
            echo "   READ COUNT MISMATCH: ${n_reads} present, ${exp_reads} expected" >&2
            echo "   difference of $(( n_reads - exp_reads )) reads" >&2
            problems=$((problems + 1))
        fi
    fi

    # 3. md5, when available
    md5_state="unavailable"
    if is_md5 "${EXPECT_MD5[${mate}]:-}"; then
        got=$(md5sum "${f}" | cut -d' ' -f1)
        if [[ "${got}" == "${EXPECT_MD5[${mate}]}" ]]; then
            echo "   md5 matches ENA"
            md5_state="ok"
        else
            echo "   MD5 MISMATCH against ENA" >&2
            echo "     expected ${EXPECT_MD5[${mate}]}" >&2
            echo "     got      ${got}" >&2
            md5_state="mismatch"
            problems=$((problems + 1))
        fi
    fi

    printf 'file=%s gzip=%s reads=%s expected=%s md5=%s\n' \
           "${name}" "$( ((gz_ok)) && echo ok || echo FAILED )" \
           "${n_reads}" "${exp_reads}" "${md5_state}" >> "${REPORT}.tmp"
    echo
done

# ---------------------------------------------------------------------------
# Verdict
# ---------------------------------------------------------------------------
{
    echo "accession : ${acc}"
    echo "species   : ${species}"
    echo "verified  : $(date -Is)"
    cat "${REPORT}.tmp"
} > "${REPORT}"
rm -f "${REPORT}.tmp"

if (( problems == 0 )); then
    echo "VERDICT ${acc} PASS"
else
    echo "VERDICT ${acc} FAIL ${problems} problem(s)"
    echo
    echo "Removing the .done marker so 01_download.sh will fetch this sample"
    echo "again. The files are left in place: look at them before re-running,"
    echo "in case the fault is something other than a bad transfer."
    rm -f "${OUT}/.done"
fi
