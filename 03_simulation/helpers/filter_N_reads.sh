#!/bin/bash
#SBATCH --job-name=filterN
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=logs/filterN_%j.out
#SBATCH --error=logs/filterN_%j.err
#
# filter_N_reads.sh
#
# Removes every read containing an N from both simulators' output, using one
# rule for both. Run after the ccs and Badread array jobs have finished, and
# before the --combine step of scripts 03 and 04.
#
# Originals are kept, renamed *.withN.fq.gz, so the combine step does not pick
# them up. Rerunning always filters from the originals, so it is safe to repeat.
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ASSEMBLY="${ASSEMBLY:?Set ASSEMBLY, e.g. --export=ALL,ASSEMBLY=p50ma_ASM3026992v2}"
SET="${SET:-female}"
SIM="${ROOT}/Simulation/${ASSEMBLY}"
THREADS="${SLURM_CPUS_PER_TASK:-4}"
LOG="${SIM}/N_filter_${SET}.tsv"

module purge
module load seqkit/2.13.0

mapfile -t files < <(
    { find "${SIM}/pbsim3/${SET}"  -name '*.hifi.fastq.gz'     2>/dev/null
      find "${SIM}/pbsim3/${SET}"  -name '*.hifi.withN.fq.gz'  2>/dev/null | sed 's/\.withN\.fq\.gz$/.fastq.gz/'
      find "${SIM}/badread/${SET}" -name '*.labelled.fastq.gz' 2>/dev/null
      find "${SIM}/badread/${SET}" -name '*.labelled.withN.fq.gz' 2>/dev/null | sed 's/\.withN\.fq\.gz$/.fastq.gz/'
    } | sort -u
)

[[ ${#files[@]} -gt 0 ]] || { echo "No read files found under ${SIM}" >&2; exit 1; }

count() { seqkit stats -T -j "${THREADS}" "$1" | awk 'NR==2 {print $4}'; }

printf 'simulator\tfile\tbefore\tremoved\tafter\n' > "${LOG}"

for f in "${files[@]}"; do
    orig="${f%.fastq.gz}.withN.fq.gz"
    [[ -f "${orig}" ]] || mv "${f}" "${orig}"

    seqkit grep -s -i -r -v -p N -j "${THREADS}" "${orig}" -o "${f}"

    before=$(count "${orig}")
    after=$(count "${f}")
    sim=$(echo "${f}" | sed -E 's|.*/Simulation/[^/]+/([^/]+)/.*|\1|')
    printf '%s\t%s\t%s\t%s\t%s\n' "${sim}" "$(basename "${f}")" \
        "${before}" "$((before - after))" "${after}" >> "${LOG}"
done

echo "Per-file results: ${LOG}"
echo
column -t -s $'\t' "${LOG}"
echo
echo "Totals by simulator:"
awk -F'\t' 'NR>1 {b[$1]+=$3; r[$1]+=$4; a[$1]+=$5}
    END {for (s in b) printf "  %-8s before=%-9d removed=%-6d after=%-9d (%.3f%% removed)\n",
                                s, b[s], r[s], a[s], 100*r[s]/b[s]}' "${LOG}"
