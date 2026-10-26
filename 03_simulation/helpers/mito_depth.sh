#!/bin/bash
#SBATCH --job-name=mitodepth
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/mitodepth_%j.out
#SBATCH --error=logs/mitodepth_%j.err
#
# mito_depth.sh
#
# Estimates how many mitogenome copies there are per nuclear genome in a real
# HiFi library, by aligning a sample of reads to the mitogenome and comparing
# its depth with the nuclear depth of the same sample. The result sets the
# depth for simulating mitochondrial reads.
#
# The reads must already be downloaded (compute nodes cannot reach the
# internet). For DRR452102 use the sratoolkit/3.0.0 module to extract them;
# the containerised sra-tools/3.4.1 build segfaults.
#
# Caveat: the mitogenome is a 15.6 kb circle and the reads are longer, so a
# linear reference catches only part of each wrapping read. The estimate is
# therefore a slight underestimate, which is fine for setting a depth.
#
# Submit from the project root:
#   sbatch scripts/mito_depth.sh
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
FQ="${FQ:-${ROOT}/real_reads/DRR452102_100k.fastq}"
MITO="${MITO:-${ROOT}/config/mitoDNA.fa}"
GENOME_BP="${GENOME_BP:-461688958}"      # nuclear assembly size, p50ma
PAF="${ROOT}/real_reads/$(basename "${FQ}" .fastq)_vs_mito.paf"

[[ -s "${FQ}" ]]   || { echo "Reads missing or empty: ${FQ}" >&2; exit 1; }
[[ -s "${MITO}" ]] || { echo "Mitogenome missing: ${MITO}" >&2; exit 1; }

module purge
module load minimap2/2.30

MITO_BP=$(awk '!/^>/ {s+=length($0)} END {print s}' "${MITO}")
read -r NREADS TOTAL < <(awk 'NR%4==2 {n++; s+=length($0)} END {print n, s}' "${FQ}")

minimap2 -t "${SLURM_CPUS_PER_TASK:-4}" -x map-hifi "${MITO}" "${FQ}" > "${PAF}" 2>/dev/null

awk -v n="${NREADS}" -v t="${TOTAL}" -v m="${MITO_BP}" -v g="${GENOME_BP}" '
    $0 ~ /tp:A:P/ {b += $9 - $8; r[$1] = 1}
    END {
        hits = 0; for (k in r) hits++
        md = b / m; nd = t / g
        printf "reads in sample:      %d\n", n
        printf "bases in sample:      %d\n", t
        printf "reads hitting mito:   %d (%.2f%%)\n", hits, 100 * hits / n
        printf "mito depth:           %.1fx\n", md
        printf "nuclear depth:        %.2fx\n", nd
        printf "mito copies per haploid nuclear genome: %.0f\n", md / nd
    }' "${PAF}"

echo
echo "Alignments kept at ${PAF}"
