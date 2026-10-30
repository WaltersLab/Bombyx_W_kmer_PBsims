#!/bin/bash
#
# run_deliverables.sh
#
# Submits everything the deliverable set needs, in order, and prints the job
# ids. Run it from the project root, on the login node:
#
#   cd /scratch/y344n359/Bombyx_W_chromosome
#   bash Kmer/scripts/run_deliverables.sh
#
# 41  the nine read calls. A call whose reads were already scored and aligned
#     at that threshold only needs the deliver step; the others get score,
#     align and deliver as a chain.
# 36  the five pairs of k-mer tables, with male columns recounted at -ci 1.
#     The mori_f3 jobs fill the B. mori male cache one after the other, and the
#     mori_f6 jobs read it once it is full.
# 43  the packaging, README, manifest and figures, once all of the above have
#     finished. It writes into Bombyx_W_kmer/Deliverables and copies nothing to
#     the shared folder.
#
# Set PLOT_PY to a python with matplotlib if it is not the default below.
#
set -euo pipefail

S41=Kmer/scripts/41_hifi_deliverables.sh
S36=Kmer/scripts/36_kmer_sample_matrix.sh
S43=Kmer/scripts/43_package_deliverables.sh
export PLOT_PY="${PLOT_PY:-/scratch/y344n359/envs/plotting/bin/python}"

for f in "${S41}" "${S36}" "${S43}" Kmer/scripts/plot_results.py; do
    [[ -s "${f}" ]] || { echo "missing ${f}; run this from the project root" >&2; exit 1; }
done
"${PLOT_PY}" -c 'import matplotlib' 2>/dev/null \
    || { echo "${PLOT_PY} cannot import matplotlib; set PLOT_PY" >&2; exit 1; }
mkdir -p logs

ALL=()
sub() { sbatch --parsable "$@"; }

# ---------------------------------------------------------------- 41, calls
workdir() {   # dataset set
    if [[ "$2" == "mori_f3" ]]; then echo "Partition/$1_call"; else echo "Partition/$1_call_$2"; fi
}
call() {      # dataset species set threshold
    local ds=$1 sp=$2 set=$3 k=$4 w a b c
    local ex="ALL,DATASET=${ds},SPECIES=${sp},CRIT=${set},MIN_KMERS=${k}"
    w=$(workdir "${ds}" "${set}")
    if [[ -s "${w}/called_k${k}.fa" && -s "${w}/read_status_k${k}.tsv" && "${w}/read_status_k${k}.tsv" -nt "${w}/called_k${k}.fa" ]]; then
        c=$(sub --export="${ex},STEP=deliver" "${S41}")
        printf '  %-6s %-16s k%-3s deliver %s  (scored and aligned before)\n' "${ds}" "${set}" "${k}" "${c}"
    else
        a=$(sub --export="${ex},STEP=score" "${S41}")
        b=$(sub --dependency=afterok:"${a}" --export="${ex},STEP=align" "${S41}")
        c=$(sub --dependency=afterok:"${b}" --export="${ex},STEP=deliver" "${S41}")
        printf '  %-6s %-16s k%-3s score %s, align %s, deliver %s\n' "${ds}" "${set}" "${k}" "${a}" "${b}" "${c}"
    fi
    ALL+=("${c}")
}
echo "41, read calls:"
call p50T  mori      mori_f3         50
call p50ma mori      mori_f3         30
call p50ma mori      mori_f3         50
call p50T  mori      mori_f6         50
call p50ma mori      mori_f6         30
call p50ma mori      mori_f6         50
call p50ma mandarina mandarina_7M_f6 30
call p50ma mandarina mandarina_7M_f6 50
call p50ma mandarina mandarina_7M_f6 70

# ---------------------------------------------------------------- 36, tables
echo "36, k-mer tables:"
t1=$(sub --export=ALL,DATASET=p50T,SPECIES=mori,CRIT=mori_f3,MALE_CI=1 "${S36}")
t2=$(sub --dependency=afterok:"${t1}" --export=ALL,DATASET=p50ma,SPECIES=mori,CRIT=mori_f3,MALE_CI=1 "${S36}")
t3=$(sub --dependency=afterok:"${t1}" --export=ALL,DATASET=p50T,SPECIES=mori,CRIT=mori_f6,MALE_CI=1,MALE_CACHE_FROM=mori_f3 "${S36}")
t4=$(sub --dependency=afterok:"${t1}" --export=ALL,DATASET=p50ma,SPECIES=mori,CRIT=mori_f6,MALE_CI=1,MALE_CACHE_FROM=mori_f3 "${S36}")
t5=$(sub --export=ALL,DATASET=p50ma,SPECIES=mandarina,CRIT=mandarina_7M_f6,MALE_CI=1 "${S36}")
printf '  p50T  mori_f3          %s\n  p50ma mori_f3          %s  (after %s)\n' "${t1}" "${t2}" "${t1}"
printf '  p50T  mori_f6          %s  (after %s)\n  p50ma mori_f6          %s  (after %s)\n' "${t3}" "${t1}" "${t4}" "${t1}"
printf '  p50ma mandarina_7M_f6  %s\n' "${t5}"
ALL+=("${t1}" "${t2}" "${t3}" "${t4}" "${t5}")

# ---------------------------------------------------------------- 43, package
dep=$(IFS=:; echo "${ALL[*]}")
p=$(sub --dependency=afterok:"${dep}" --export=ALL,PLOT_PY="${PLOT_PY}" "${S43}")
echo "43, packaging: ${p}  (after all of the above)"
echo
echo "If a job fails, 43 never starts (afterok). Its log names the problem; fix it,"
echo "resubmit that step, then submit 43 on its own:  sbatch ${S43}"
