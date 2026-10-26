#!/bin/bash
#SBATCH --job-name=pbsim_male
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=72:00:00
#SBATCH --array=1-3
#SBATCH --output=logs/pbsimmale_%A_%a.out
#SBATCH --error=logs/pbsimmale_%A_%a.err
#
# 20_simulate_male.sh
#
# Simulates a male read set, needed as the contrast for the k-mer approach.
#
# This is 02_simulate.sh with the sex changed. A male carries two copies of
# every autosome, two copies of the Z, no W, and mitochondria as a female
# does. The existing negative control is not a substitute: it is a female
# with the W removed, so its Z sits at one copy, and using it would make
# every Z locus look female-specific.
#
# Array tasks and depth, from HAP_DEPTH (depth per haplotype):
#   1 autosomes  2 x HAP_DEPTH
#   2 Z          2 x HAP_DEPTH   (two copies in a male; this is the change)
#   3 mito       MITO_COPIES x 2 x HAP_DEPTH on the circle
#
# Output goes to Simulation/<assembly>/pbsim3/male/, alongside the female and
# negative sets, so scripts 03 and the N filter work on it unchanged with
# SET=male.
#
# All other settings match the female runs, which matters: a k-mer contrast
# between read sets made with different read lengths or error rates would
# find differences that are artefacts of the simulation rather than of sex.
#
# Submit from the project root:
#   sbatch --export=ALL,ASSEMBLY=p50ma_ASM3026992v2 Kmer/scripts/20_simulate_male.sh
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
SUBSET_DIR="${ROOT}/Assemblies/subsets"
OUT_ROOT="${ROOT}/Simulation"

ASSEMBLY="${ASSEMBLY:?Set ASSEMBLY, e.g. p50ma_ASM3026992v2}"
HAP_DEPTH="${HAP_DEPTH:-15}"
PASS_NUM="${PASS_NUM:-12}"
LENGTH_MEAN="${LENGTH_MEAN:-15700}"
LENGTH_SD="${LENGTH_SD:-4000}"
LENGTH_MIN="${LENGTH_MIN:-100}"
LENGTH_MAX="${LENGTH_MAX:-1000000}"
MITO_COPIES="${MITO_COPIES:-14.1}"
MITO_LENGTH_MEAN="${MITO_LENGTH_MEAN:-16000}"
MITO_LENGTH_SD="${MITO_LENGTH_SD:-3000}"
ACCURACY_MEAN="${ACCURACY_MEAN:-}"
# Seeds differ from the female runs (1000) so the two sets are independent.
SEED_BASE="${SEED_BASE:-5000}"

module purge
module load pbsim3/3.0.5

MODELS="/nfs/sw/el9-x86_64/conmods/containers/pbsim3/3.0.5/data"
ERRHMM="${MODELS}/ERRHMM-SEQUEL.model"
[[ -f "${ERRHMM}" ]] || { echo "Model not found: ${ERRHMM}" >&2; exit 1; }

LEN_MEAN="${LENGTH_MEAN}"; LEN_SD="${LENGTH_SD}"; LEN_MAX="${LENGTH_MAX}"; CIRCLE=""
case "${SLURM_ARRAY_TASK_ID}" in
    1) COMP="autosomes"; MULT=2 ;;
    2) COMP="Z";         MULT=2 ;;   # two copies in a male
    3) COMP="mito"
       LEN_FILE="${SUBSET_DIR}/${ASSEMBLY}_mito.circle_length"
       if [[ ! -s "${LEN_FILE}" ]]; then
           echo "No mito compartment for ${ASSEMBLY}; nothing to do."
           exit 0
       fi
       CIRCLE=$(cat "${LEN_FILE}")
       MULT="${MITO_COPIES}"
       LEN_MEAN="${MITO_LENGTH_MEAN}"; LEN_SD="${MITO_LENGTH_SD}"; LEN_MAX="${CIRCLE}"
       ;;
    *) echo "Unexpected array index ${SLURM_ARRAY_TASK_ID}" >&2; exit 1 ;;
esac

OUT_DIR="${OUT_ROOT}/${ASSEMBLY}/pbsim3/male/${COMP}"
GENOME="${SUBSET_DIR}/${ASSEMBLY}_${COMP}.fas.gz"
[[ -f "${GENOME}" ]] || { echo "Missing ${GENOME}; run 01_prep_assembly.sh first" >&2; exit 1; }

DEPTH=$(awk -v d="${HAP_DEPTH}" -v m="${MULT}" 'BEGIN {print d*m}')

mkdir -p "${OUT_DIR}"
cd "${OUT_DIR}"
LOCAL_FA="${OUT_DIR}/${COMP}.fa"
[[ -s "${LOCAL_FA}" ]] || zcat "${GENOME}" > "${LOCAL_FA}"

echo "=============================================="
echo " assembly    : ${ASSEMBLY}"
echo " sex         : male"
echo " compartment : ${COMP}"
if [[ "${COMP}" == "mito" ]]; then
    echo " copies      : ${MITO_COPIES} per haploid nuclear genome"
    echo " depth       : ${DEPTH} on the doubled reference = $(awk -v d="${DEPTH}" 'BEGIN {print 2*d}') on the ${CIRCLE} bp circle"
else
    echo " copies      : ${MULT}"
    echo " depth       : ${DEPTH}  (${HAP_DEPTH} per haplotype)"
fi
echo " passes      : ${PASS_NUM}"
echo " read length : ${LEN_MEAN} +/- ${LEN_SD}  [${LENGTH_MIN}, ${LEN_MAX}]"
echo " output      : ${OUT_DIR}"
echo "=============================================="

ACC_ARG=()
[[ -n "${ACCURACY_MEAN}" ]] && ACC_ARG=(--accuracy-mean "${ACCURACY_MEAN}")

pbsim --strategy wgs \
      --method errhmm \
      --errhmm "${ERRHMM}" \
      --genome "${LOCAL_FA}" \
      --depth "${DEPTH}" \
      --length-mean "${LEN_MEAN}" \
      --length-sd "${LEN_SD}" \
      --length-min "${LENGTH_MIN}" \
      --length-max "${LEN_MAX}" \
      "${ACC_ARG[@]}" \
      --pass-num "${PASS_NUM}" \
      --prefix "${COMP}" \
      --id-prefix "m${COMP:0:1}" \
      --seed $((SEED_BASE + SLURM_ARRAY_TASK_ID))

{
    printf 'set\tcontig\tcompartment\n'
    i=0
    while read -r contig; do
        i=$((i + 1))
        printf '%s_%04d\t%s\t%s\n' "${COMP}" "${i}" "${contig}" "${COMP}"
    done < <(grep '^>' "${LOCAL_FA}" | sed 's/^>//' | awk '{print $1}')
} > "${OUT_DIR}/record_index.tsv"

{
    echo "assembly=${ASSEMBLY}"
    echo "sex=male"
    echo "compartment=${COMP}"
    echo "hap_depth=${HAP_DEPTH}"
    if [[ "${COMP}" == "mito" ]]; then
        echo "mito_copies=${MITO_COPIES}"
        echo "circle_length=${CIRCLE}"
        echo "depth_on_doubled_reference=${DEPTH}"
    else
        echo "copies=${MULT}"
        echo "depth=${DEPTH}"
    fi
    echo "pass_num=${PASS_NUM}"
    echo "length_mean=${LEN_MEAN}"
    echo "length_sd=${LEN_SD}"
    echo "length_min=${LENGTH_MIN}"
    echo "length_max=${LEN_MAX}"
    echo "accuracy_mean=${ACCURACY_MEAN:-model_default}"
    echo "model=${ERRHMM}"
    echo "seed=$((SEED_BASE + SLURM_ARRAY_TASK_ID))"
    echo "pbsim=3.0.5"
} > "${OUT_DIR}/run_params.txt"

rm -f "${LOCAL_FA}"

echo
echo "Output sets: $(ls -1 "${OUT_DIR}"/${COMP}_*.bam 2>/dev/null | wc -l)"
echo "Index rows : $(( $(wc -l < "${OUT_DIR}/record_index.tsv") - 1 ))"
du -sh "${OUT_DIR}"
