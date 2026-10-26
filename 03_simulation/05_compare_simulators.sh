#!/bin/bash
#SBATCH --job-name=cmp_sim
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/compare_%j.out
#SBATCH --error=logs/compare_%j.err
#
# 05_compare_simulators.sh
#
# Summarises the combined read set from each simulator for one assembly, so
# they can be compared with each other and with the real reads before any of
# them is used for benchmarking. Run after the combine steps of scripts 03
# and 04.
#
# If the simulators disagree on read length, yield or quality, any benchmark
# result that depends on those properties has to be reported for both. This
# matters for u50 in particular, which works as a proportion of read length.
#
# Folders under Simulation/<assembly>/ that do not contain simulator output
# for the chosen set are skipped.
#
# Submit:
#   sbatch --export=ALL,ASSEMBLY=p50ma_ASM3026992v2 scripts/05_compare_simulators.sh
#   sbatch --export=ALL,ASSEMBLY=p50ma_ASM3026992v2,SET=negative scripts/05_compare_simulators.sh
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ASSEMBLY="${ASSEMBLY:?Set ASSEMBLY, e.g. --export=ALL,ASSEMBLY=p50ma_ASM3026992v2}"
SET_NAME="${SET:-female}"
SIM_ROOT="${ROOT}/Simulation/${ASSEMBLY}"
REAL_STATS="${REAL_STATS:-${ROOT}/real_reads/DRR452102_stats.txt}"
THREADS="${SLURM_CPUS_PER_TASK:-4}"

[[ -d "${SIM_ROOT}" ]] || { echo "No simulation output at ${SIM_ROOT}" >&2; exit 1; }

module purge
module load seqkit/2.13.0

OUT="${SIM_ROOT}/comparison_${SET_NAME}.tsv"

# Simulator folders that actually hold output for this set
sims=()
for d in "${SIM_ROOT}"/*/; do
    [[ -d "${d}${SET_NAME}" ]] && sims+=("$(basename "${d%/}")")
done
[[ ${#sims[@]} -gt 0 ]] || { echo "No simulator output for set '${SET_NAME}' under ${SIM_ROOT}" >&2; exit 1; }

echo "Assembly   : ${ASSEMBLY}"
echo "Set        : ${SET_NAME}"
echo "Simulators : ${sims[*]}"
echo

# --- real reads, for reference ---------------------------------------------
if [[ -f "${REAL_STATS}" ]]; then
    echo "=== Real reads (reference) ==="
    sed 's/^/  /' "${REAL_STATS}"
    echo
fi

# --- read set statistics ---------------------------------------------------
# Q30(%) and AvgQual are meaningful for PBSIM3, where quality comes from the
# ccs consensus. For Badread they come from a separate model; see the note at
# the end.
fqs=()
for s in "${sims[@]}"; do
    f=$(find "${SIM_ROOT}/${s}/${SET_NAME}" -maxdepth 1 -name '*_hifi.fastq.gz' 2>/dev/null | head -1)
    [[ -n "${f}" ]] && fqs+=("${f}")
done
[[ ${#fqs[@]} -gt 0 ]] || {
    echo "No combined read sets found. Run the --combine steps of scripts 03 and 04 first." >&2
    exit 1
}

echo "=== Read set statistics ==="
seqkit stats -a -T -j "${THREADS}" "${fqs[@]}" > "${OUT}"
seqkit stats -a -j "${THREADS}" "${fqs[@]}"

# --- reads per compartment -------------------------------------------------
echo
echo "=== Reads per compartment ==="
for s in "${sims[@]}"; do
    truth=$(find "${SIM_ROOT}/${s}/${SET_NAME}" -maxdepth 1 -name '*_read_truth.tsv' 2>/dev/null | head -1)
    [[ -n "${truth}" ]] || continue
    echo "-- ${s}"
    awk -F'\t' 'NR>1 {c[$2]++; n++} END {for (k in c) printf "   %-12s %10d  (%.2f%%)\n", k, c[k], 100*c[k]/n}' \
        "${truth}" | sort
    na=$(awk -F'\t' 'NR>1 && ($3=="" || $3=="NA")' "${truth}" | wc -l)
    [[ "${na}" -gt 0 ]] && echo "   (no source chromosome: ${na})"
done

# --- N filter --------------------------------------------------------------
NLOG="${SIM_ROOT}/N_filter_${SET_NAME}.tsv"
echo
echo "=== N filter ==="
if [[ -f "${NLOG}" ]]; then
    awk -F'\t' 'NR>1 {b[$1]+=$3; r[$1]+=$4; a[$1]+=$5}
        END {for (s in b) printf "   %-8s before=%-9d removed=%-6d after=%-9d (%.3f%% removed)\n",
                                   s, b[s], r[s], a[s], 100*r[s]/b[s]}' "${NLOG}" | sort
else
    echo "   no filter log found at ${NLOG}"
fi

# --- parameters used -------------------------------------------------------
echo
echo "=== Parameters ==="
find "${SIM_ROOT}" -name run_params.txt -path "*/${SET_NAME}/*" | sort | while read -r f; do
    echo "-- ${f#"${SIM_ROOT}"/}"
    sed 's/^/   /' "${f}"
done

# --- ccs filtering, PBSIM3 only --------------------------------------------
if [[ -d "${SIM_ROOT}/pbsim3/${SET_NAME}" ]]; then
    echo
    echo "=== ccs filtering (pbsim3) ==="
    find "${SIM_ROOT}/pbsim3/${SET_NAME}" -name '*.ccs_report.txt' 2>/dev/null | sort | while read -r r; do
        inp=$(awk -F: '/ZMWs input/ {gsub(/ /,"",$2); print $2}' "${r}")
        pass=$(awk -F: '/ZMWs pass filters/ {print $2}' "${r}" | xargs)
        printf '   %-28s in=%-10s pass=%s\n' "$(basename "${r}" .ccs_report.txt)" "${inp}" "${pass}"
    done
fi

echo
echo "Notes:"
echo "  - PBSIM3 reads are filtered by ccs at --min-passes 3 --min-rq 0.99. Badread"
echo "    has no equivalent step, so the yields are not directly comparable."
echo "  - Badread's quality scores come from a separate model, not from the errors"
echo "    it introduced, so its Q30(%) and AvgQual do not reflect its real accuracy"
echo "    and should not be compared with PBSIM3's."
echo
echo "Table written to ${OUT}"
