#!/bin/bash
#SBATCH --job-name=ccs_Bm
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=72:00:00
#SBATCH --output=logs/ccs_%A_%a.out
#SBATCH --error=logs/ccs_%A_%a.err
#
# 03_ccs.sh
#
# Converts PBSIM3 multi-pass output into HiFi reads using the ccs settings
# reported for the real silkworm HiFi data: --min-passes 3 --min-rq 0.99.
#
# ccs runs once per PBSIM3 output set rather than on a merged BAM. Merging
# first risks ZMW name collisions between sets, and running per set keeps every
# read traceable to its source chromosome without touching PacBio read naming.
#
# Read names are tagged with compartment and chromosome after consensus
# calling, as  <compartment>|<chromosome>|<original_id>. The tag travels
# through alignment, so scoring is a string split rather than a table join.
#
# Full order of a run, from the project root:
#   1. sbatch --export=ALL,ASSEMBLY=<id> scripts/02_simulate.sh
#   2. ASSEMBLY=<id> bash scripts/03_ccs.sh --build-list
#   3. sbatch --array=1-<N>%6 --export=ALL,ASSEMBLY=<id> scripts/03_ccs.sh
#   4. sbatch --export=ALL,ASSEMBLY=<id> scripts/filter_N_reads.sh
#   5. combine, ideally as a job since it reads the whole read set:
#        sbatch --cpus-per-task=2 --mem=8G --time=04:00:00 \
#          --output=logs/combine_%j.out --error=logs/combine_%j.err \
#          --wrap="cd $PWD && ASSEMBLY=<id> bash scripts/03_ccs.sh --combine"
#
# The combine step refuses to run until the N filter has been applied.
# Set SKIP_N_CHECK=1 only if you deliberately want an unfiltered set.
#
# For the negative control, add SET=negative to steps 2 to 5.
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ASSEMBLY="${ASSEMBLY:?Set ASSEMBLY, e.g. ASSEMBLY=p50ma_ASM3026992v2}"
SET="${SET:-female}"                 # female | negative
SIM_DIR="${ROOT}/Simulation/${ASSEMBLY}/pbsim3/${SET}"
TASKS="${SIM_DIR}/ccs_tasks.txt"

# ---------------------------------------------------------------------------
# --build-list: one task per PBSIM3 output BAM, with its chromosome label
# ---------------------------------------------------------------------------
if [[ "${1:-}" == "--build-list" ]]; then
    [[ -d "${SIM_DIR}" ]] || { echo "No simulation output at ${SIM_DIR}" >&2; exit 1; }
    : > "${TASKS}"
    for comp_dir in "${SIM_DIR}"/*/; do
        idx="${comp_dir}record_index.tsv"
        [[ -f "${idx}" ]] || continue
        while IFS=$'\t' read -r setname contig compartment; do
            [[ "${setname}" == "set" ]] && continue
            bam="${comp_dir}${setname}.bam"
            [[ -f "${bam}" ]] || { echo "  missing ${bam}" >&2; continue; }
            printf '%s\t%s\t%s\n' "${bam}" "${contig}" "${compartment}" >> "${TASKS}"
        done < "${idx}"
    done
    n=$(wc -l < "${TASKS}")
    echo "Wrote ${n} tasks to ${TASKS}"
    echo "Submit: sbatch --array=1-${n}%6 --export=ALL,ASSEMBLY=${ASSEMBLY},SET=${SET} scripts/03_ccs.sh"
    exit 0
fi

# ---------------------------------------------------------------------------
# --combine: merge the filtered per-chromosome FASTQs into one labelled set
# ---------------------------------------------------------------------------
if [[ "${1:-}" == "--combine" ]]; then
    OUT="${SIM_DIR}/${ASSEMBLY}_${SET}_hifi.fastq.gz"
    TRUTH="${SIM_DIR}/${ASSEMBLY}_${SET}_read_truth.tsv"

    mapfile -t fqs < <(find "${SIM_DIR}" -name '*.hifi.fastq.gz' 2>/dev/null | sort)
    if [[ ${#fqs[@]} -eq 0 ]]; then
        echo "No per-chromosome HiFi FASTQs under ${SIM_DIR}." >&2
        echo "If they were cleaned up after an earlier combine, regenerate them from" >&2
        echo "the *.withN.fq.gz originals with scripts/filter_N_reads.sh." >&2
        exit 1
    fi

    # Every filtered file sits beside the original it was made from. A missing
    # original means the N filter was never run on that file.
    if [[ "${SKIP_N_CHECK:-0}" != "1" ]]; then
        unfiltered=0
        for f in "${fqs[@]}"; do
            if [[ ! -f "${f%.fastq.gz}.withN.fq.gz" ]]; then
                echo "  not N-filtered: ${f}" >&2
                unfiltered=$((unfiltered + 1))
            fi
        done
        if [[ ${unfiltered} -gt 0 ]]; then
            echo "${unfiltered} file(s) have not been through the N filter." >&2
            echo "Run: sbatch --export=ALL,ASSEMBLY=${ASSEMBLY},SET=${SET} scripts/filter_N_reads.sh" >&2
            exit 1
        fi
    fi

    echo "Combining ${#fqs[@]} files ..."
    cat "${fqs[@]}" > "${OUT}"

    printf 'read_id\tcompartment\tcontig\n' > "${TRUTH}"
    zcat "${OUT}" | awk 'NR%4==1 {
        id = substr($1, 2)
        split(id, a, "|")
        printf "%s\t%s\t%s\n", id, a[1], a[2]
    }' >> "${TRUTH}"

    n=$(( $(wc -l < "${TRUTH}") - 1 ))
    echo
    echo "Reads : ${n}"
    echo "FASTQ : ${OUT}"
    echo "Truth : ${TRUTH}"
    echo
    echo "Reads per compartment:"
    tail -n +2 "${TRUTH}" | cut -f2 | sort | uniq -c | sed 's/^/  /'
    echo
    echo "Yield (Gbp):"
    zcat "${OUT}" | awk 'NR%4==2 {s+=length($0)} END {printf "  %.2f\n", s/1e9}'
    exit 0
fi

# ---------------------------------------------------------------------------
# Array task: ccs on one output set
# ---------------------------------------------------------------------------
module purge
module load pbccs/6.4.0 samtools/1.22.1

[[ -f "${TASKS}" ]] || { echo "Run --build-list first" >&2; exit 1; }

line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${TASKS}")
BAM=$(cut -f1 <<< "${line}")
CONTIG=$(cut -f2 <<< "${line}")
COMP=$(cut -f3 <<< "${line}")

base="${BAM%.bam}"
CCS_BAM="${base}.ccs.bam"
FQ="${base}.hifi.fastq.gz"

echo "Set     : $(basename "${BAM}")"
echo "Contig  : ${CONTIG}"
echo "Compart : ${COMP}"

ccs "${BAM}" "${CCS_BAM}" \
    --num-threads "${SLURM_CPUS_PER_TASK}" \
    --min-passes 3 \
    --min-rq 0.99 \
    --report-file "${base}.ccs_report.txt"

samtools fastq -@ 4 "${CCS_BAM}" \
  | awk -v c="${CONTIG}" -v p="${COMP}" 'NR%4==1 {
        sub(/^@/, ""); print "@" p "|" c "|" $1; next
    } {print}' \
  | gzip > "${FQ}"

echo "Subreads: $(samtools view -c "${BAM}")"
echo "HiFi    : $(samtools view -c "${CCS_BAM}")"
echo
echo "Once every task has finished and the pass rates look right, the subread"
echo "BAMs can be deleted. Keep the .maf.gz files, which record where each read"
echo "came from, and the .ccs.bam files, which record passes per read:"
echo "  find ${SIM_DIR} -name '*_[0-9][0-9][0-9][0-9].bam' -delete"
