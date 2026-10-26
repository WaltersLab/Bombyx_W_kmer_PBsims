#!/bin/bash
#SBATCH --job-name=W_reads
#SBATCH --cpus-per-task=24
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=logs/Wreads_%j.out
#SBATCH --error=logs/Wreads_%j.err
#
# 31_full_run_W_reads.sh
#
# Extracts the W-derived HiFi reads from the complete SRR23490963 run, using
# the female-specific k-mer set built from the real Illumina data.
#
# ---------------------------------------------------------------------------
# What this is for
#
# This is the deliverable: long reads of the W, pulled out of a whole-genome
# HiFi run by k-mer content rather than by alignment. Everything up to now has
# been done on a 100,000-read subset, which gave 879 W reads, enough to measure
# performance and not enough to assemble from. The full run holds 1,708,715
# reads, so the same 0.8% should yield roughly 15,000 W reads, about 235 Mb at
# a mean 15.7 kb, which is on the order of 27-fold coverage of an 8.6 Mb W.
#
# Contiguity will be limited by the W's repeat content rather than by depth,
# but that is the chromosome's problem, not the method's.
#
# ---------------------------------------------------------------------------
# Why the local sra-tools build
#
# The cluster's sra-tools/3.4.1 module segfaults on startup in vdb-validate,
# fastq-dump and sra-stat alike. A bioconda build of the same version reads the
# same archive without complaint and reports 1,708,715 spots and 26,810,318,925
# bases, matching ENA exactly. So the module is broken, the archive is sound,
# and SRA_BIN points at the working copy.
#
# Note that loading a conda environment puts its own python and perl ahead of
# the module-provided ones, which has caused trouble here before. This script
# therefore calls the sra-tools binaries by absolute path and never activates
# the environment.
#
# ---------------------------------------------------------------------------
# Steps
#
#   convert   .sra to FASTQ. Verifies the spot count against 1,708,715.
#   align     minimap2 to the p50T assembly, which carries an assembled W.
#             Produces the alignment-derived W read list used for comparison.
#   score     kmc_tools filter across a cutoff sweep, compared against that
#             list, with disagreements classified by what the alignment did.
#   extract   writes the called reads at CUTOFF as FASTQ, which is the thing
#             to assemble.
#
# Each step skips itself if its output is already present, so the script is
# safe to resubmit.
#
# Submit from the project root:
#   sbatch --export=ALL,STEP=convert Kmer/scripts/31_full_run_W_reads.sh
#   sbatch --export=ALL,STEP=align   Kmer/scripts/31_full_run_W_reads.sh
#   sbatch --export=ALL,STEP=score   Kmer/scripts/31_full_run_W_reads.sh
#   sbatch --export=ALL,STEP=extract Kmer/scripts/31_full_run_W_reads.sh
#
# Or chain them, which is what the companion submit block does.
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
KMER_ROOT="${KMER_ROOT:-/scratch/y344n359/Bombyx_W_kmer}"
ACC="${ACC:-SRR23490963}"
STEP="${STEP:-convert}"
CUTOFF="${CUTOFF:-0.02}"
SWEEP="${SWEEP:-0.005 0.01 0.02 0.03 0.05}"
THREADS="${SLURM_CPUS_PER_TASK:-24}"
EXPECT_SPOTS="${EXPECT_SPOTS:-1708715}"

SRA_BIN="${SRA_BIN:-/scratch/y344n359/envs/sratools/bin}"
SRA="${ROOT}/real_reads/${ACC}/${ACC}.sra"
REF="${REF:-${ROOT}/Assemblies/renamed/p50T_ASM2736675v1_chr.fas.gz}"
W_NAME="${W_NAME:-ChrW}"
KMER_SET="${KMER_SET:-${KMER_ROOT}/Kmer/criteria/mori/female_specific}"

OUT="${ROOT}/Partition/${ACC}_full"
TMP="${OUT}/tmp"
FQ="${OUT}/${ACC}.fastq"
BAM="${OUT}/${ACC}.bam"
TRUTH="${OUT}/W_reads_alignment.txt"

mkdir -p "${OUT}" "${TMP}" "${ROOT}/logs"

LOCK="${OUT}/.running_${STEP}"
if ! mkdir "${LOCK}" 2>/dev/null; then
    echo "Another job is already running step ${STEP} here." >&2
    echo "Remove ${LOCK} if that job is dead." >&2
    exit 1
fi
trap 'rmdir "${LOCK}" 2>/dev/null' EXIT

echo "=============================================================="
echo " ${ACC}, full run, step ${STEP}"
echo "=============================================================="
echo " output : ${OUT}"
echo

case "${STEP}" in

# ---------------------------------------------------------------------------
convert)
    if [[ -s "${FQ}" ]]; then
        echo "FASTQ already present, $(( $(wc -l < "${FQ}") / 4 )) reads. Nothing to do."
        exit 0
    fi
    [[ -s "${SRA}" ]] || { echo "Missing ${SRA}" >&2; exit 1; }
    [[ -x "${SRA_BIN}/fasterq-dump" ]] || { echo "No fasterq-dump at ${SRA_BIN}" >&2; exit 1; }

    echo "Converting with the local build ..."
    "${SRA_BIN}/fasterq-dump" --version 2>&1 | head -2 | sed 's/^/  /'
    started=$(date +%s)
    "${SRA_BIN}/fasterq-dump" \
        --threads "${THREADS}" \
        --outdir "${OUT}" \
        --temp "${TMP}" \
        --concatenate-reads \
        --skip-technical \
        "${SRA}" || { echo "fasterq-dump failed" >&2; exit 1; }
    echo "  $(( ($(date +%s) - started) / 60 )) minutes"

    # fasterq-dump names the output after the accession, but the exact name
    # depends on layout, so find it rather than assume it.
    if [[ ! -s "${FQ}" ]]; then
        cand=$(find "${OUT}" -maxdepth 1 -name "${ACC}*.fastq" | head -1)
        [[ -n "${cand}" ]] && mv "${cand}" "${FQ}"
    fi
    [[ -s "${FQ}" ]] || { echo "No FASTQ produced" >&2; ls -la "${OUT}" >&2; exit 1; }

    got=$(( $(wc -l < "${FQ}") / 4 ))
    printf '  %d reads written, %d expected\n' "${got}" "${EXPECT_SPOTS}"
    if (( got != EXPECT_SPOTS )); then
        echo "  SPOT COUNT MISMATCH. Not deleting anything, but do not build on" >&2
        echo "  this until the difference is understood." >&2
        exit 1
    fi
    echo "  spot count matches the archive"
    du -sh "${FQ}"
    ;;

# ---------------------------------------------------------------------------
align)
    [[ -s "${FQ}" ]] || { echo "No FASTQ. Run STEP=convert first." >&2; exit 1; }
    if [[ -s "${BAM}.bai" ]]; then
        echo "Alignment already present. Nothing to do."
    else
        module purge
        module load minimap2/2.30 samtools/1.22.1 2>/dev/null \
            || { module load minimap2; module load samtools; }
        echo "Aligning ..."
        started=$(date +%s)
        minimap2 -ax map-hifi -t "${THREADS}" "${REF}" "${FQ}" 2>"${OUT}/minimap2.log" \
          | samtools sort -@ 6 -m 3G -T "${TMP}/sort" -o "${BAM}" - \
          || { echo "alignment failed, see ${OUT}/minimap2.log" >&2; rm -f "${BAM}"; exit 1; }
        samtools index -@ 6 "${BAM}" || exit 1
        echo "  $(( ($(date +%s) - started) / 60 )) minutes"
    fi

    module purge; module load samtools/1.22.1 2>/dev/null || module load samtools
    samtools view -@ 6 -F 0x900 "${BAM}" "${W_NAME}" 2>/dev/null \
      | cut -f1 | sort -u > "${TRUTH}"
    samtools idxstats "${BAM}" > "${OUT}/idxstats.txt"
    n_w=$(wc -l < "${TRUTH}")
    n_tot=$(awk '{s += $3} END {print s+0}' "${OUT}/idxstats.txt")
    awk -v w="${n_w}" -v t="${n_tot}" \
        'BEGIN {printf "  %d reads on the W by alignment, %.3f%% of %d mapped\n", w, 100*w/t, t}'

    # Per chromosome, so the sex and W coverage can be confirmed at full depth
    samtools view -@ 6 -F 0x900 "${BAM}" | awk -F'\t' '{n[$3]++} END {for (c in n) print c"\t"n[c]}' \
      | sort > "${OUT}/reads_per_chrom.txt"
    echo "  per chromosome counts in ${OUT}/reads_per_chrom.txt"
    ;;

# ---------------------------------------------------------------------------
score)
    [[ -s "${FQ}" ]]    || { echo "No FASTQ. Run STEP=convert." >&2; exit 1; }
    [[ -s "${TRUTH}" ]] || { echo "No W read list. Run STEP=align." >&2; exit 1; }
    for e in kmc_pre kmc_suf; do
        [[ -s "${KMER_SET}.${e}" ]] || { echo "Missing ${KMER_SET}.${e}" >&2; exit 1; }
    done

    module purge
    module load kmc/3.2.4 samtools/1.22.1 2>/dev/null || { module load kmc; module load samtools; }

    # Alignment status per read, for classifying the disagreements. cover is
    # the aligned length over the read length, which is the quantity the
    # published u50 rule thresholds at 0.5.
    if [[ ! -s "${OUT}/read_status.tsv" ]]; then
        echo "Reading alignment status ..."
        samtools view -@ 6 -F 0x900 "${BAM}" \
          | awk -F'\t' '
            { nm = 0; cig = $6; len = length($10); aln = 0
              while (match(cig, /[0-9]+[MID]/)) {
                  op = substr(cig, RSTART, RLENGTH); n = substr(op,1,length(op)-1)+0
                  if (substr(op,length(op),1) == "M") aln += n
                  cig = substr(cig, RSTART+RLENGTH) }
              c = $3; q = $5
              if (c == "*") { c = "unmapped"; q = 0 }
              printf "%s\t%s\t%s\t%.3f\n", $1, c, q, (len > 0 ? aln/len : 0) }' \
          | sort -u -k1,1 > "${OUT}/read_status.tsv"
    fi

    N_TRUE=$(wc -l < "${TRUTH}")
    printf 'cutoff\tcalled\tagreeing\trecall_pct\tunmapped\tlowQ_u50\tlowQ_full\thiQ_u50\thiQ_FULL\n' \
        > "${OUT}/sweep.tsv"
    printf '  %-8s %9s %9s %9s %9s %9s %9s %9s %9s\n' \
           cutoff called agree recall unmapped lowQ_u50 lowQ_full hiQ_u50 hiQ_FULL

    for cut in ${SWEEP}; do
        fa="${TMP}/called_${cut}.fa"
        rm -f "${fa}"
        kmc_tools -t"${THREADS}" filter "${KMER_SET}" "${FQ}" -fq -ci"${cut}" "${fa}" -fa \
            >"${TMP}/filter_${cut}.log" 2>&1
        if (( $? != 0 )); then
            echo "  cutoff ${cut}: filter failed, see ${TMP}/filter_${cut}.log" >&2
            continue
        fi
        ids="${OUT}/called_c${cut}.ids"
        grep '^>' "${fa}" | sed 's/^>//' | awk '{print $1}' | sort -u > "${ids}"
        rm -f "${fa}"

        n_call=$(wc -l < "${ids}")
        n_agree=$(comm -12 "${ids}" "${TRUTH}" | wc -l)
        comm -23 "${ids}" "${TRUTH}" | join -t$'\t' - "${OUT}/read_status.tsv" \
            > "${TMP}/dis_${cut}.tsv" 2>/dev/null

        awk -F'\t' -v cut="${cut}" -v nc="${n_call}" -v na="${n_agree}" -v nt="${N_TRUE}" '
          { if ($2 == "unmapped") u++
            else if ($3 < 20 && $4 < 0.5) a++
            else if ($3 < 20) b++
            else if ($4 < 0.5) c++
            else d++ }
          END {
            printf "  %-8s %9d %9d %8.2f%% %9d %9d %9d %9d %9d\n",
                   cut, nc, na, 100*na/nt, u+0, a+0, b+0, c+0, d+0
            printf "%s\t%d\t%d\t%.2f\t%d\t%d\t%d\t%d\t%d\n",
                   cut, nc, na, 100*na/nt, u+0, a+0, b+0, c+0, d+0 >> "'"${OUT}/sweep.tsv"'" }
        ' "${TMP}/dis_${cut}.tsv"
    done
    echo
    echo "  hiQ_FULL is the only column that is unambiguously wrong: a confident,"
    echo "  nearly full length alignment somewhere that is not the W. The other"
    echo "  disagreement columns are reads an alignment cannot place, and the"
    echo "  under-half-covered ones would be called W by the u50 rule itself."
    ;;

# ---------------------------------------------------------------------------
extract)
    ids="${OUT}/called_c${CUTOFF}.ids"
    [[ -s "${ids}" ]] || { echo "No called set at ${CUTOFF}. Run STEP=score." >&2; exit 1; }
    module purge
    module load seqkit/2.13.0 2>/dev/null || module load seqkit

    echo "Extracting $(wc -l < "${ids}") reads called at cutoff ${CUTOFF} ..."
    seqkit grep -f "${ids}" -j "${THREADS}" "${FQ}" -o "${OUT}/W_reads.fastq.gz" 2>/dev/null \
        || { echo "seqkit grep failed" >&2; exit 1; }
    seqkit stats -a "${OUT}/W_reads.fastq.gz" | sed 's/^/  /'
    echo
    echo "  These are the W reads. Coverage of an 8.6 Mb W is the sum_len figure"
    echo "  above divided by 8,618,457."
    awk '{print}' /dev/null
    ;;

*)
    echo "Unknown STEP '${STEP}'. One of: convert, align, score, extract." >&2
    exit 1
    ;;
esac

echo
echo "Done: ${STEP}"
