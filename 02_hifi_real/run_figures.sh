#!/bin/bash
#
# run_figures.sh
#
# Reruns the real-read sweeps on the simulation rungs (20, 30, 40, 50, 60, 70,
# 80, 100, 150, 200, 300, 500, 1000), so every delivered threshold is a rung,
# then repackages the deliverables with the write-up's figures drawn per set.
# Run it from the project root, on the login node:
#
#   cd /scratch/y344n359/Bombyx_W_chromosome
#   bash Kmer/scripts/run_figures.sh
#
# A sweep runs over the reads called at 20 and their alignments. Where those
# exist (the mori_f3 and mandarina runs) only the sweep is submitted; where they
# do not (mori_f6, swept from 50 until now) score and align at 20 come first.
# Every sweep replaces the sweep.tsv already there, which is what FORCE=1 allows.
#
set -euo pipefail

S41=Kmer/scripts/41_hifi_deliverables.sh
S43=Kmer/scripts/43_package_deliverables.sh
for f in "${S41}" "${S43}" Kmer/scripts/plot_{pipeline,threshold,accuracy,placement}.py; do
    [[ -s "${f}" ]] || { echo "missing ${f}; run this from the project root" >&2; exit 1; }
done
grep -q 'REAL_LADDER="20 30 40 50 60 70 80 100 150 200 300 500 1000"' "${S41}" \
    || { echo "${S41} is the old version; copy in the one with the new ladder" >&2; exit 1; }
mkdir -p logs

workdir() { if [[ "$2" == "mori_f3" ]]; then echo "Partition/$1_call"; else echo "Partition/$1_call_$2"; fi; }
ALL=()
sweep() {   # dataset species set
    local ds=$1 sp=$2 set=$3 w a b c ex
    ex="ALL,DATASET=${ds},SPECIES=${sp},CRIT=${set},MIN_KMERS=20"
    w=$(workdir "${ds}" "${set}")
    if [[ -s "${w}/called_k20.fa" && -s "${w}/read_status_k20.tsv" && "${w}/read_status_k20.tsv" -nt "${w}/called_k20.fa" ]]; then
        c=$(sbatch --parsable --export="${ex},STEP=sweep,FORCE=1" "${S41}")
        printf '  %-6s %-16s sweep %s  (called and aligned at 20 before)\n' "${ds}" "${set}" "${c}"
    else
        a=$(sbatch --parsable --export="${ex},STEP=score" "${S41}")
        b=$(sbatch --parsable --dependency=afterok:"${a}" --export="${ex},STEP=align" "${S41}")
        c=$(sbatch --parsable --dependency=afterok:"${b}" --export="${ex},STEP=sweep,FORCE=1" "${S41}")
        printf '  %-6s %-16s score %s, align %s, sweep %s\n' "${ds}" "${set}" "${a}" "${b}" "${c}"
    fi
    ALL+=("${c}")
}

echo "41, real-read sweeps from 20:"
sweep p50T  mori      mori_f3
sweep p50ma mori      mori_f3
sweep p50T  mori      mori_f6
sweep p50ma mori      mori_f6
sweep p50ma mandarina mandarina_7M_f6

dep=$(IFS=:; echo "${ALL[*]}")
p=$(sbatch --parsable --dependency=afterok:"${dep}" "${S43}")
echo "43, packaging with the figures: ${p}  (after all of the above)"
echo
echo "If a job fails, 43 never starts. Its log names the problem; once fixed,"
echo "cancel ${p} and submit 43 on its own:  sbatch ${S43}"
