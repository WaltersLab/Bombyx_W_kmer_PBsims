#!/bin/bash
#SBATCH --job-name=badread_Bm
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=72:00:00
#SBATCH --array=1-4
#SBATCH --output=logs/badread_%A_%a.out
#SBATCH --error=logs/badread_%A_%a.err
#
# 04_simulate_badread.sh
#
# Second simulator, run alongside PBSIM3 so the benchmark does not depend on a
# single error model. Badread generates HiFi reads in one step with no
# consensus stage, using models trained on PacBio Sequel IIe HiFi data.
#
# Output matches script 03 exactly: the same directory layout, the same read
# names (<compartment>|<chromosome>|<original_id>) and the same truth table, so
# anything downstream can use either.
#
# Array tasks, as in script 02: 1 autosomes, 2 Z, 3 W, 4 mito. Task 4 is
# skipped if 01_prep_assembly.sh made no mito compartment.
#
# Defaults are the settings used for the validated p50ma run:
#   - 5 per haplotype, a third of PBSIM3's depth. Badread is single-threaded
#     and is here as a cross-check, not as a second full dataset.
#   - nuclear reads of 15,700 +/- 4,000 bp, as for PBSIM3.
#   - identity 28,3, which sets Badread's actual accuracy near the real reads'
#     Q28. Its reported quality scores come from a separate model and read
#     higher, about Q30, so they do not reflect its real accuracy and should
#     not be compared with PBSIM3's.
#
# Mitogenome: simulated from MITO_TILES copies of the circle joined into one
# linear sequence. Badread cuts a read short if it runs off the end of a
# linear reference; on the two-copy reference used by script 02 that
# truncated nearly half the reads (mean about 10 kb), and Badread's own
# circular mode failed to generate any reads at all. With 50 copies only reads
# starting in the last circle length can be cut short, about 2%. Badread has no
# maximum read length, so reads longer than the circle are removed afterwards,
# since no real read can be longer than the molecule. Badread's read lengths
# are not inflated by errors the way PBSIM3's raw subreads are, so the real
# mito read statistics (14,150 +/- 2,418 bp, n=53) are used directly. Removing
# over-long reads takes away about 30% of the bases, so the depth is raised by
# MITO_OVERSAMPLE (1.44, measured on p50ma) to compensate. The log records how
# many reads were removed and the coverage actually achieved.
#
# Full order of a run, from the project root:
#   1. sbatch --export=ALL,ASSEMBLY=<id> scripts/04_simulate_badread.sh
#   2. sbatch --export=ALL,ASSEMBLY=<id> scripts/filter_N_reads.sh
#   3. combine, ideally as a job since it reads the whole read set:
#        sbatch --cpus-per-task=2 --mem=8G --time=04:00:00 \
#          --output=logs/combine_%j.out --error=logs/combine_%j.err \
#          --wrap="cd $PWD && ASSEMBLY=<id> bash scripts/04_simulate_badread.sh --combine"
#
# The combine step refuses to run until the N filter has been applied.
# Set SKIP_N_CHECK=1 only if you deliberately want an unfiltered set.
#
# One compartment only, e.g. the mitogenome:
#   sbatch --array=4 --export=ALL,ASSEMBLY=<id> scripts/04_simulate_badread.sh
#
# Negative control (no W; the W task exits by itself). SET=negative and
# NEGATIVE=1 are equivalent here, to match scripts 02, 03 and the N filter:
#   sbatch --export=ALL,ASSEMBLY=<id>,SET=negative scripts/04_simulate_badread.sh
#
# Robustness run with Badread's library artefacts switched on:
#   sbatch --export=ALL,ASSEMBLY=<id>,ARTEFACTS=1 scripts/04_simulate_badread.sh
#
# Do not pass values containing commas through --export; SLURM splits on them.
# That is why IDENTITY is set here rather than on the command line.
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
SUBSET_DIR="${ROOT}/Assemblies/subsets"
ASSEMBLY="${ASSEMBLY:?Set ASSEMBLY, e.g. --export=ALL,ASSEMBLY=p50ma_ASM3026992v2}"

# SET and NEGATIVE both select the negative control; accept either.
NEGATIVE="${NEGATIVE:-0}"
SET="${SET:-}"
if [[ -z "${SET}" ]]; then
    SET=$([[ "${NEGATIVE}" == "1" ]] && echo negative || echo female)
fi
[[ "${SET}" == negative* ]] && NEGATIVE=1

# A male has no W and carries the Z at two copies rather than one. Matched by
# prefix so a depth-tagged set such as male_d15 behaves identically and writes
# to its own directory instead of overwriting an existing run.
MALE=0
[[ "${SET}" == male* ]] && MALE=1
SIM_DIR="${ROOT}/Simulation/${ASSEMBLY}/badread/${SET}"

# --- parameters ------------------------------------------------------------
HAP_DEPTH="${HAP_DEPTH:-5}"         # a third of PBSIM3's; cross-check only
LENGTH_MEAN="${LENGTH_MEAN:-15700}" # as PBSIM3, validated against DRR452102
LENGTH_SD="${LENGTH_SD:-4000}"      # as PBSIM3, validated against DRR452102
MITO_COPIES="${MITO_COPIES:-14.1}"  # per haploid nuclear genome, measured in DRR452102
MITO_LENGTH_MEAN="${MITO_LENGTH_MEAN:-14150}"  # real mito reads, n=53
MITO_LENGTH_SD="${MITO_LENGTH_SD:-2418}"       # real mito reads, n=53
MITO_TILES="${MITO_TILES:-50}"                 # copies of the circle in the linear reference
MITO_OVERSAMPLE="${MITO_OVERSAMPLE:-1.44}"     # offsets bases lost to the over-long filter (141x / 98x on p50ma)
IDENTITY="${IDENTITY:-28,3}"        # qscore mean,sd; sets actual accuracy, not reported quality
SEED_BASE="${SEED_BASE:-2000}"
ARTEFACTS="${ARTEFACTS:-0}"
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# --combine: merge the filtered per-compartment FASTQs into one labelled set
# ---------------------------------------------------------------------------
if [[ "${1:-}" == "--combine" ]]; then
    OUT="${SIM_DIR}/${ASSEMBLY}_${SET}_hifi.fastq.gz"
    TRUTH="${SIM_DIR}/${ASSEMBLY}_${SET}_read_truth.tsv"

    mapfile -t fqs < <(find "${SIM_DIR}" -name '*.labelled.fastq.gz' 2>/dev/null | sort)
    if [[ ${#fqs[@]} -eq 0 ]]; then
        echo "No labelled FASTQs under ${SIM_DIR}." >&2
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
    echo "Reads with no source chromosome (junk or random reads, if enabled):"
    awk -F'\t' 'NR>1 && ($3=="" || $3=="NA")' "${TRUTH}" | wc -l | sed 's/^/  /'
    echo
    echo "Yield (Gbp):"
    zcat "${OUT}" | awk 'NR%4==2 {s+=length($0)} END {printf "  %.2f\n", s/1e9}'
    exit 0
fi

# ---------------------------------------------------------------------------
# Array task: one compartment
# ---------------------------------------------------------------------------
module purge
module load badread/0.4.2

LEN_MEAN="${LENGTH_MEAN}"; LEN_SD="${LENGTH_SD}"; CIRCLE=""
case "${SLURM_ARRAY_TASK_ID}" in
    1) COMP="autosomes"; MULT=2 ;;
    2) COMP="Z";         MULT=1; if [[ "${MALE}" == "1" ]]; then MULT=2; fi ;;
    3) COMP="W";         MULT=1 ;;
    4) COMP="mito"
       LEN_FILE="${SUBSET_DIR}/${ASSEMBLY}_mito.circle_length"
       if [[ ! -s "${LEN_FILE}" ]]; then
           echo "No mito compartment for ${ASSEMBLY}; nothing to do."
           echo "Put the sample's own mitogenome in config/${ASSEMBLY}_mito.fa and rerun 01_prep_assembly.sh."
           exit 0
       fi
       CIRCLE=$(cat "${LEN_FILE}")
       # Circle coverage is 2 x MITO_COPIES x HAP_DEPTH; divided across the
       # tiled copies.
       MULT=$(awk -v m="${MITO_COPIES}" -v t="${MITO_TILES}" -v o="${MITO_OVERSAMPLE}" 'BEGIN {print 2*m*o/t}')
       LEN_MEAN="${MITO_LENGTH_MEAN}"; LEN_SD="${MITO_LENGTH_SD}"
       ;;
    *) echo "Unexpected array index ${SLURM_ARRAY_TASK_ID}" >&2; exit 1 ;;
esac

if [[ ( "${NEGATIVE}" == "1" || "${MALE}" == "1" ) && "${COMP}" == "W" ]]; then
    if [[ "${MALE}" == "1" ]]; then
        echo "A male has no W; nothing to do."
    else
        echo "Negative control excludes W; nothing to do."
    fi
    exit 0
fi

GENOME="${SUBSET_DIR}/${ASSEMBLY}_${COMP}.fas.gz"
[[ -f "${GENOME}" ]] || { echo "Missing ${GENOME}; run 01_prep_assembly.sh first" >&2; exit 1; }

OUT_DIR="${SIM_DIR}/${COMP}"
mkdir -p "${OUT_DIR}"
DEPTH=$(awk -v d="${HAP_DEPTH}" -v m="${MULT}" 'BEGIN {print d*m}')

if [[ "${COMP}" == "mito" ]]; then
    GENOME="${OUT_DIR}/mito_tiled.fa"
    zcat "${SUBSET_DIR}/${ASSEMBLY}_mito.fas.gz" \
      | awk -v c="${CIRCLE}" -v n="${MITO_TILES}" '!/^>/ {s = s $0}
            END {x = substr(s, 1, c); t = ""; for (k = 1; k <= n; k++) t = t x
                 print ">mito"; for (i = 1; i <= length(t); i += 60) print substr(t, i, 60)}' > "${GENOME}"
fi

# Artefacts are off by default. Junk and random reads have no true source, so
# they would enter the truth table unlabelled and distort the scoring.
if [[ "${ARTEFACTS}" == "1" ]]; then
    ART=(--junk_reads 1 --random_reads 1 --chimeras 1)
else
    ART=(--junk_reads 0 --random_reads 0 --chimeras 0 --glitches 0,0,0)
fi

echo "=============================================="
echo " assembly    : ${ASSEMBLY}"
echo " simulator   : badread 0.4.2"
echo " set         : ${SET}"
echo " compartment : ${COMP}"
if [[ "${COMP}" == "mito" ]]; then
    echo " copies      : ${MITO_COPIES} per haploid nuclear genome"
    echo " depth       : ${DEPTH}x on ${MITO_TILES} tiled copies = $(awk -v d="${DEPTH}" -v t="${MITO_TILES}" 'BEGIN {print d*t}')x on the ${CIRCLE} bp circle, including x${MITO_OVERSAMPLE} to offset the over-long filter"
else
    echo " copies      : ${MULT}"
    echo " depth       : ${DEPTH}x  (${HAP_DEPTH} per haplotype)"
fi
echo " read length : ${LEN_MEAN},${LEN_SD}"
echo " identity    : ${IDENTITY} (qscore mean,sd)"
echo " artefacts   : ${ARTEFACTS}"
echo " output      : ${OUT_DIR}"
echo "=============================================="

RAW_FQ="${OUT_DIR}/${COMP}.raw.fastq.gz"
LAB_FQ="${OUT_DIR}/${COMP}.labelled.fastq.gz"

badread simulate \
    --reference "${GENOME}" \
    --quantity "${DEPTH}x" \
    --error_model pacbio2021 \
    --qscore_model pacbio2021 \
    --length "${LEN_MEAN},${LEN_SD}" \
    --identity "${IDENTITY}" \
    --start_adapter_seq "" \
    --end_adapter_seq "" \
    "${ART[@]}" \
    --seed $((SEED_BASE + SLURM_ARRAY_TASK_ID)) \
  2> "${OUT_DIR}/badread.log" \
  | gzip > "${RAW_FQ}"

# Mito only: remove reads longer than the circle.
DROPPED=0
if [[ "${COMP}" == "mito" ]]; then
    before=$(( $(zcat "${RAW_FQ}" | wc -l) / 4 ))
    zcat "${RAW_FQ}" | awk -v c="${CIRCLE}" '
        NR%4==1 {h=$0} NR%4==2 {s=$0} NR%4==3 {p=$0}
        NR%4==0 {if (length(s) <= c) printf "%s\n%s\n%s\n%s\n", h, s, p, $0}' \
      | gzip > "${RAW_FQ}.tmp"
    mv "${RAW_FQ}.tmp" "${RAW_FQ}"
    after=$(( $(zcat "${RAW_FQ}" | wc -l) / 4 ))
    DROPPED=$((before - after))
fi

# Badread writes the source as the first comma-separated field of the header
# description, e.g.  @1 ChrW,+strand,12345-27890  (verified on single- and
# multi-chromosome compartments). Reads with no source are labelled NA so they
# stay countable rather than being silently dropped.
zcat "${RAW_FQ}" | awk -v p="${COMP}" 'NR%4==1 {
        id = substr($1, 2)
        src = "NA"
        if (NF >= 2) { split($2, a, ","); if (a[1] != "") src = a[1] }
        print "@" p "|" src "|" id
        next
    } {print}' \
  | gzip > "${LAB_FQ}"

{
    echo "assembly=${ASSEMBLY}"
    echo "simulator=badread-0.4.2"
    echo "set=${SET}"
    echo "compartment=${COMP}"
    echo "hap_depth=${HAP_DEPTH}"
    if [[ "${COMP}" == "mito" ]]; then
        echo "mito_copies=${MITO_COPIES}"
        echo "circle_length=${CIRCLE}"
        echo "mito_tiles=${MITO_TILES}"
        echo "mito_oversample=${MITO_OVERSAMPLE}"
        echo "depth_on_tiled_reference=${DEPTH}"
        echo "reads_removed_longer_than_circle=${DROPPED}"
    else
        echo "copies=${MULT}"
        echo "depth=${DEPTH}"
    fi
    echo "length_mean=${LEN_MEAN}"
    echo "length_sd=${LEN_SD}"
    echo "identity=${IDENTITY}"
    echo "error_model=pacbio2021"
    echo "qscore_model=pacbio2021"
    echo "artefacts=${ARTEFACTS}"
    echo "seed=$((SEED_BASE + SLURM_ARRAY_TASK_ID))"
} > "${OUT_DIR}/run_params.txt"

n=$(( $(zcat "${LAB_FQ}" | wc -l) / 4 ))
echo
echo "Reads: ${n}"
zcat "${LAB_FQ}" | awk -v c="${CIRCLE}" 'NR%4==2 {s+=length($0); n++}
    END {
        printf "Mean read length: %.0f\nYield: %.4f Gbp\n", s/n, s/1e9
        if (c != "") printf "Mito coverage achieved on the circle: %.0fx\n", s/c
    }'
if [[ "${COMP}" == "mito" ]]; then
    echo "Reads removed as longer than the circle: ${DROPPED}"
fi
echo
echo "Source chromosomes seen:"
zcat "${LAB_FQ}" | awk 'NR%4==1 {split(substr($1,2), a, "|"); print a[2]}' \
  | sort | uniq -c | sort -k1,1nr | head -10 | sed 's/^/  /'
