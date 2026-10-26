#!/bin/bash
#SBATCH --job-name=pbsim_Bm
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=72:00:00
#SBATCH --array=1-4
#SBATCH --output=logs/pbsim_%A_%a.out
#SBATCH --error=logs/pbsim_%A_%a.err
#
# 02_simulate.sh
#
# Simulates multi-pass PacBio sequencing from each compartment at the copy
# number a ZW female carries. PBSIM3 does not produce HiFi reads directly; the
# output here is subread data for ccs in script 03.
#
# Array tasks and depth, from HAP_DEPTH (depth per haplotype):
#   1 autosomes  2 x HAP_DEPTH   (two copies)
#   2 Z          1 x HAP_DEPTH   (one copy in a female)
#   3 W          1 x HAP_DEPTH   (one copy)
#   4 mito       MITO_COPIES x 2 x HAP_DEPTH on the circle
#                (skipped if 01_prep_assembly.sh made no mito compartment)
#
# The mito reference is two copies of the circle joined end to end, so reads
# can span the point where it was opened. PBSIM3's depth applies to the whole
# doubled sequence, so it is halved here to give the intended coverage of the
# circle itself. Mito reads are capped at the circle length, since a read
# cannot be longer than the molecule it came from.
#
# The nuclear defaults are the settings validated against the real p50ma HiFi
# reads (DRR452102): 12 passes and 15,700 +/- 4,000 bp reads. The finished
# read set matched the real data within 5 bp on mean length and N50 and within
# 0.3 on mean quality. The mito defaults come from the 53 genuine
# mitochondrial reads in a 100,000-read sample of the same data: 14.1 copies
# per haploid nuclear genome, reads 14,150 +/- 2,418 bp.
#
# HAP_DEPTH=15 simulates 30-fold on autosomes before ccs. ccs keeps about 95%
# of reads, so the finished HiFi set is about 27-fold.
#
# Submit from the project root:
#   sbatch --export=ALL,ASSEMBLY=p50ma_ASM3026992v2 scripts/02_simulate.sh
#
# One compartment only, e.g. the mitogenome:
#   sbatch --array=4 --export=ALL,ASSEMBLY=p50ma_ASM3026992v2 scripts/02_simulate.sh
#
# Negative control (no W; the W task exits by itself):
#   sbatch --export=ALL,ASSEMBLY=p50ma_ASM3026992v2,NEGATIVE=1 scripts/02_simulate.sh
#
# Any parameter can be overridden the same way. Do not pass values containing
# commas through --export; SLURM splits on them.
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
SUBSET_DIR="${ROOT}/Assemblies/subsets"
OUT_ROOT="${ROOT}/Simulation"

# --- parameters ------------------------------------------------------------
ASSEMBLY="${ASSEMBLY:?Set ASSEMBLY, e.g. --export=ALL,ASSEMBLY=p50ma_ASM3026992v2}"
HAP_DEPTH="${HAP_DEPTH:-15}"        # per haplotype; see header note on depth after ccs
PASS_NUM="${PASS_NUM:-12}"          # validated against DRR452102; must be >=3 for the ccs filter
LENGTH_MEAN="${LENGTH_MEAN:-15700}" # validated against DRR452102
LENGTH_SD="${LENGTH_SD:-4000}"      # validated against DRR452102
LENGTH_MIN="${LENGTH_MIN:-100}"
LENGTH_MAX="${LENGTH_MAX:-1000000}"
MITO_COPIES="${MITO_COPIES:-14.1}"  # per haploid nuclear genome, measured in DRR452102
MITO_LENGTH_MEAN="${MITO_LENGTH_MEAN:-16000}"  # tuned with tune_mito_length.sh; see note below
MITO_LENGTH_SD="${MITO_LENGTH_SD:-3000}"         # gives ccs mean 13,603, Q1 12,506 (real 14,150, 12,510)
ACCURACY_MEAN="${ACCURACY_MEAN:-}"  # blank uses the model default (0.85 per pass)
SEED_BASE="${SEED_BASE:-1000}"
NEGATIVE="${NEGATIVE:-0}"
# ---------------------------------------------------------------------------
# PBSIM3 draws read lengths from a gamma distribution, and LENGTH_MIN is not
# strictly enforced. The run log records what was actually produced; use that,
# not the requested values, when describing a run.

module purge
module load pbsim3/3.0.5

MODELS="/nfs/sw/el9-x86_64/conmods/containers/pbsim3/3.0.5/data"
ERRHMM="${MODELS}/ERRHMM-SEQUEL.model"
[[ -f "${ERRHMM}" ]] || { echo "Model not found: ${ERRHMM}" >&2; exit 1; }

LEN_MEAN="${LENGTH_MEAN}"; LEN_SD="${LENGTH_SD}"; LEN_MAX="${LENGTH_MAX}"
case "${SLURM_ARRAY_TASK_ID}" in
    1) COMP="autosomes"; MULT=2 ;;
    2) COMP="Z";         MULT=1 ;;
    3) COMP="W";         MULT=1 ;;
    4) COMP="mito"
       LEN_FILE="${SUBSET_DIR}/${ASSEMBLY}_mito.circle_length"
       if [[ ! -s "${LEN_FILE}" ]]; then
           echo "No mito compartment for ${ASSEMBLY}; nothing to do."
           echo "Put the sample's own mitogenome in config/${ASSEMBLY}_mito.fa and rerun 01_prep_assembly.sh."
           exit 0
       fi
       CIRCLE=$(cat "${LEN_FILE}")
       # 2 x MITO_COPIES gives circle coverage relative to HAP_DEPTH; halving
       # for the doubled reference leaves MITO_COPIES.
       MULT="${MITO_COPIES}"
       LEN_MEAN="${MITO_LENGTH_MEAN}"; LEN_SD="${MITO_LENGTH_SD}"; LEN_MAX="${CIRCLE}"
       ;;
    *) echo "Unexpected array index ${SLURM_ARRAY_TASK_ID}" >&2; exit 1 ;;
esac

if [[ "${NEGATIVE}" == "1" ]]; then
    [[ "${COMP}" == "W" ]] && { echo "Negative control excludes W; nothing to do."; exit 0; }
    OUT_DIR="${OUT_ROOT}/${ASSEMBLY}/pbsim3/negative/${COMP}"
else
    OUT_DIR="${OUT_ROOT}/${ASSEMBLY}/pbsim3/female/${COMP}"
fi

GENOME="${SUBSET_DIR}/${ASSEMBLY}_${COMP}.fas.gz"
[[ -f "${GENOME}" ]] || { echo "Missing ${GENOME}; run 01_prep_assembly.sh first" >&2; exit 1; }

DEPTH=$(awk -v d="${HAP_DEPTH}" -v m="${MULT}" 'BEGIN {print d*m}')

mkdir -p "${OUT_DIR}"
cd "${OUT_DIR}"

# PBSIM3 will not read a bgzipped FASTA.
LOCAL_FA="${OUT_DIR}/${COMP}.fa"
[[ -s "${LOCAL_FA}" ]] || zcat "${GENOME}" > "${LOCAL_FA}"

echo "=============================================="
echo " assembly    : ${ASSEMBLY}"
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
echo " model       : ${ERRHMM}"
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
      --id-prefix "${COMP:0:1}" \
      --seed $((SEED_BASE + SLURM_ARRAY_TASK_ID))

# PBSIM3 writes one output set per FASTA record, numbered in record order
# (verified on the 27-record autosome set). This index maps each set back to
# its source sequence.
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
