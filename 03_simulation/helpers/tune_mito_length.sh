#!/bin/bash
#SBATCH --job-name=tune_mito
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/tune_mito_%j.out
#SBATCH --error=logs/tune_mito_%j.err
#
# tune_mito_length.sh
#
# Finds PBSIM3 read-length settings that reproduce the real mitochondrial read
# lengths after ccs. Real mito reads pile up at the full circle length (most
# circles break once), with a tail of shorter reads, so the requested gamma
# mean usually needs to sit above the circle length: PBSIM3 rejects reads
# longer than the cap, leaving a distribution rising towards it.
#
# Each candidate "mean:sd" is simulated at the production depth, run through
# ccs with the production filter, and summarised. Everything is written to
# Simulation/tune_mito_<assembly>/, separate from the real simulation output.
#
# Submit from the project root:
#   sbatch --export=ALL,ASSEMBLY=p50ma_ASM3026992v2 scripts/tune_mito_length.sh
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ASSEMBLY="${ASSEMBLY:?Set ASSEMBLY}"
CANDIDATES="${CANDIDATES:-14150:2418 16000:3000 17000:4000 18000:5000 20000:6000 22000:7000}"
REAL="${REAL:-${ROOT}/real_reads/mito_read_lengths.txt}"
PASS_NUM="${PASS_NUM:-12}"
DEPTH="${DEPTH:-211.5}"          # production depth on the doubled reference at HAP_DEPTH=15
THREADS="${SLURM_CPUS_PER_TASK:-4}"

SUBSET="${ROOT}/Assemblies/subsets/${ASSEMBLY}_mito.fas.gz"
CIRCLE=$(cat "${ROOT}/Assemblies/subsets/${ASSEMBLY}_mito.circle_length")
WORK="${ROOT}/Simulation/tune_mito_${ASSEMBLY}"
mkdir -p "${WORK}"
cd "${WORK}"
zcat "${SUBSET}" > mito.fa

module purge
module load pbsim3/3.0.5 pbccs/6.4.0 samtools/1.22.1
ERRHMM="/nfs/sw/el9-x86_64/conmods/containers/pbsim3/3.0.5/data/ERRHMM-SEQUEL.model"

stats() {
    sort -n | awk '{a[NR]=$1; s+=$1; ss+=$1*$1}
        END {m=s/NR; printf "%5d %7.0f %6.0f %7d %7d %7d %7d %7d\n",
             NR, m, sqrt(ss/NR-m*m), a[1], a[int(NR*0.25)+1], a[int(NR*0.5)+1], a[int(NR*0.75)+1], a[NR]}'
}

echo "Circle length: ${CIRCLE} bp    passes: ${PASS_NUM}    depth on doubled reference: ${DEPTH}"
echo
printf '%-16s %5s %7s %6s %7s %7s %7s %7s %7s\n' "requested" "n" "mean" "sd" "min" "Q1" "median" "Q3" "max"
printf '%-16s ' "REAL"
stats < "${REAL}"

for c in ${CANDIDATES}; do
    m="${c%%:*}"; s="${c##*:}"
    p="t_${m}_${s}"
    pbsim --strategy wgs --method errhmm --errhmm "${ERRHMM}" \
          --genome mito.fa --depth "${DEPTH}" \
          --length-mean "${m}" --length-sd "${s}" \
          --length-min 100 --length-max "${CIRCLE}" \
          --pass-num "${PASS_NUM}" --prefix "${p}" --id-prefix m --seed 1004 \
          > "${p}.pbsim.log" 2>&1
    ccs "${p}_0001.bam" "${p}.ccs.bam" --num-threads "${THREADS}" \
        --min-passes 3 --min-rq 0.99 --report-file "${p}.ccs_report.txt" > /dev/null 2>&1
    printf '%-16s ' "${m} +/- ${s}"
    samtools view "${p}.ccs.bam" | awk '{print length($10)}' | stats
    rm -f "${p}_0001.bam" "${p}"_0001.maf.gz "${p}"_0001.ref
done

echo
echo "Aim for the candidate whose median, mean and spread best match REAL."
echo "Scratch files kept in ${WORK}; delete when done."
