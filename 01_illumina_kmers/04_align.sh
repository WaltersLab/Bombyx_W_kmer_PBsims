#!/bin/bash
#SBATCH --job-name=aln_Bmk
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=36:00:00
#SBATCH --output=logs/align_%A_%a.out
#SBATCH --error=logs/align_%A_%a.err
#
# 04_align.sh
#
# Aligns one sample's reads to Martina's reference and records its per-scaffold
# coverage, which is what the sex call is built from.
#
# ---------------------------------------------------------------------------
# Why the BAM does not survive
#
# A 25-fold Illumina BAM for this genome runs to roughly 10 GB, and there are
# 32 samples. Keeping them all would be some 350 GB on top of the 414 GB of
# FASTQ, which does not fit in the quota alongside everything else.
#
# So each BAM is converted to CRAM and deleted. CRAM stores differences against
# the reference rather than the sequence itself, so it is several times
# smaller, it is still a complete alignment that can be read like a BAM, and
# indexcov accepts its index directly. Nothing is lost except disk.
#
# Coverage is measured before the conversion, while the BAM is still there,
# because mosdepth on a BAM needs no reference lookup and is quicker for it.
# ---------------------------------------------------------------------------
#
# What this produces per sample, under Alignment/<species>/<accession>/:
#   <acc>.cram, <acc>.cram.crai        the alignment, kept
#   <acc>.mosdepth.summary.txt         mean depth per scaffold
#   <acc>.idxstats                     mapped reads per scaffold
#   <acc>.flagstat                     mapping rate, duplicates, pairing
#   <acc>.insert_coverage.txt          depth over the mandarina insert
#   .done                              written only on success
#
# Two coverage measures are taken rather than one. mosdepth gives mean depth,
# which is what the ratio should properly be built from; idxstats gives mapped
# read counts, which is cruder but comes from the index alone and so is a free
# independent check. If the two disagree about which samples are female,
# something is wrong and it is better to find out from two numbers than to
# trust one.
#
# Duplicates are marked but not removed. Marking lets the mapping rate be read
# honestly; removing them would change coverage in a way that varies with
# library depth, and the ratio is safer without that.
#
# Submit from the project root, after 03_prep_reference.sh and the downloads:
#   sbatch --array=1-32%4 scripts/04_align.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_kmer"
MANIFEST="${ROOT}/config/samples.tsv"
REF="${ROOT}/Reference/Bmandarina_GCA_030267445.2_ASM3026744v2_genomic_mtDNAincluded.fna"
RAW_DIR="${ROOT}/Raw_seq"
ALN_DIR="${ROOT}/Alignment"
CFG="${ROOT}/config"
MIN_FREE_GB="${MIN_FREE_GB:-100}"
THREADS="${SLURM_CPUS_PER_TASK:-12}"
SORT_MEM="${SORT_MEM:-2G}"          # per sorting thread
TASK="${SLURM_ARRAY_TASK_ID:-1}"

mkdir -p "${ALN_DIR}" "${ROOT}/logs"
module purge
module load samtools/1.22.1 bwa/0.7.19 mosdepth/0.3.11

row=$(sed -n "$((TASK + 1))p" "${MANIFEST}")
if [[ -z "${row// /}" ]]; then
    echo "No manifest row for array task ${TASK}." >&2
    exit 1
fi
IFS=$'\t' read -r species acc sex layout platform strategy reads bases cov bytes ftp1 ftp2 <<< "${row}"

IN="${RAW_DIR}/${species}/${acc}"
OUT="${ALN_DIR}/${species}/${acc}"
R1="${IN}/${acc}_1.fastq.gz"
R2="${IN}/${acc}_2.fastq.gz"

echo "=============================================================="
echo " ${acc}  (${species}, expected sex ${sex}, ${cov}x)"
echo "=============================================================="
echo

for f in "${REF}" "${REF}.bwt" "${MANIFEST}"; do
    [[ -s "${f}" ]] || { echo "Missing: ${f}. Run 03_prep_reference.sh first." >&2; exit 1; }
done

if [[ ! -f "${IN}/.done" ]]; then
    echo "${acc} has not finished downloading (no .done marker). Skipping." >&2
    exit 1
fi
[[ -s "${R1}" ]] || { echo "Missing reads: ${R1}" >&2; exit 1; }

mkdir -p "${OUT}"
if [[ -f "${OUT}/.done" ]]; then
    echo "Already aligned. Nothing to do."
    cat "${OUT}/.done"
    exit 0
fi

free_gb=$(lfs quota -u "$(whoami)" /scratch 2>/dev/null \
    | awk '/\/scratch/ {printf "%d", ($4 - $2) / 1048576}')
if [[ -n "${free_gb}" ]] && (( free_gb < MIN_FREE_GB )); then
    echo "Only ${free_gb} GB left against a ${MIN_FREE_GB} GB floor. Stopping." >&2
    exit 1
fi
echo "Quota headroom: ${free_gb:-unknown} GB"
echo

BAM="${OUT}/${acc}.sorted.bam"
CRAM="${OUT}/${acc}.cram"

# ---------------------------------------------------------------------------
# Align
#
# -R sets a read group naming the sample, which costs nothing now and saves
# confusion if these alignments are ever pooled.
# The pipeline is align | fixmate | sort, so that mate information is correct
# before duplicate marking sees it.
# ---------------------------------------------------------------------------
if [[ ! -s "${BAM}" && ! -s "${CRAM}" ]]; then
    echo "Aligning ..."
    RG="@RG\\tID:${acc}\\tSM:${acc}\\tLB:${acc}\\tPL:ILLUMINA"

    if [[ -s "${R2}" ]]; then
        bwa mem -t "${THREADS}" -R "${RG}" "${REF}" "${R1}" "${R2}"
    else
        echo "  (single-end)"
        bwa mem -t "${THREADS}" -R "${RG}" "${REF}" "${R1}"
    fi \
      | samtools fixmate -m -@ 2 - - \
      | samtools sort -@ 4 -m "${SORT_MEM}" -T "${OUT}/sort_tmp" -o "${OUT}/${acc}.pre.bam" -

    if [[ ! -s "${OUT}/${acc}.pre.bam" ]]; then
        echo "Alignment produced nothing." >&2
        exit 1
    fi

    echo "Marking duplicates ..."
    samtools markdup -@ "${THREADS}" -T "${OUT}/markdup_tmp" \
        "${OUT}/${acc}.pre.bam" "${BAM}"
    rm -f "${OUT}/${acc}.pre.bam"

    samtools index -@ "${THREADS}" "${BAM}"
fi

# ---------------------------------------------------------------------------
# Measure, while the BAM is still here
# ---------------------------------------------------------------------------
if [[ -s "${BAM}" ]]; then
    echo "Collecting statistics ..."
    samtools flagstat -@ "${THREADS}" "${BAM}" > "${OUT}/${acc}.flagstat"
    samtools idxstats "${BAM}" > "${OUT}/${acc}.idxstats"

    # -n skips the per-base output and keeps only the summary, which is all the
    # sex call needs and is far smaller.
    # -Q 20 ignores poorly placed reads: the Z-to-autosome ratio is sensitive
    # to multi-mapping, and this genome is repetitive.
    mosdepth -n -t 4 -Q 20 "${OUT}/${acc}" "${BAM}"

    if [[ -s "${CFG}/mtDNA_insertion.bed" ]]; then
        samtools depth -a -b "${CFG}/mtDNA_insertion.bed" "${BAM}" \
            | awk '{s += $3; n++} END {
                  if (n) printf "mean_depth_over_insert\t%.2f\nbases\t%d\n", s/n, n
                  else   printf "mean_depth_over_insert\tNA\nbases\t0\n" }' \
            > "${OUT}/${acc}.insert_coverage.txt"
    fi
fi

# ---------------------------------------------------------------------------
# Convert and reclaim
#
# The CRAM is verified against the BAM's own record count before the BAM goes.
# A conversion that silently drops reads would corrupt every number downstream,
# and the BAM is the only thing that can prove it did not.
# ---------------------------------------------------------------------------
if [[ -s "${BAM}" && ! -s "${CRAM}" ]]; then
    echo "Converting to CRAM ..."
    samtools view -@ "${THREADS}" -C -T "${REF}" -o "${CRAM}" "${BAM}"
    samtools index -@ "${THREADS}" "${CRAM}"

    n_bam=$(samtools view -@ 4 -c "${BAM}")
    n_cram=$(samtools view -@ 4 -c -T "${REF}" "${CRAM}")

    if [[ "${n_bam}" == "${n_cram}" ]]; then
        echo "  ${n_cram} records in both. Removing the BAM."
        bam_size=$(du -h "${BAM}" | cut -f1)
        cram_size=$(du -h "${CRAM}" | cut -f1)
        rm -f "${BAM}" "${BAM}.bai"
        echo "  ${bam_size} BAM replaced by ${cram_size} CRAM"
    else
        echo "RECORD COUNT MISMATCH: BAM ${n_bam}, CRAM ${n_cram}." >&2
        echo "Keeping both. Do not trust the CRAM until this is understood." >&2
        exit 1
    fi
fi

# ---------------------------------------------------------------------------
# Report this sample's ratio now, as an early warning
#
# The proper cohort-wide call comes from 05, but printing the ratio here means
# a sample whose annotation is wrong shows up as it is processed rather than at
# the end of the whole array.
# ---------------------------------------------------------------------------
SUMMARY="${OUT}/${acc}.mosdepth.summary.txt"
if [[ -s "${SUMMARY}" && -s "${CFG}/chrom_Z.txt" && -s "${CFG}/chrom_autosomes.txt" ]]; then
    echo
    echo "=============================================================="
    awk -v zf="${CFG}/chrom_Z.txt" -v af="${CFG}/chrom_autosomes.txt" -v expect="${sex}" '
        BEGIN {
            while ((getline line < zf) > 0) if (line != "") is_z[line] = 1
            while ((getline line < af) > 0) if (line != "") is_a[line] = 1
        }
        NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        {
            name = $col["chrom"]; len = $col["length"]; mean = $col["mean"]
            if (name in is_z) { z_bp += len; z_sum += mean * len }
            if (name in is_a) { a_bp += len; a_sum += mean * len }
        }
        END {
            if (z_bp == 0 || a_bp == 0) { print " could not compute a ratio"; exit }
            z = z_sum / z_bp; a = a_sum / a_bp; r = z / a
            printf " Z depth        : %.2f\n", z
            printf " autosome depth : %.2f\n", a
            printf " ratio          : %.3f\n", r
            call = (r < 0.75) ? "FEMALE" : (r > 0.85) ? "MALE" : "AMBIGUOUS"
            printf " call           : %s   (expected %s)\n", call, expect
            if (expect == "F" && call == "MALE")   print " MISMATCH against the annotation"
            if (expect == "M" && call == "FEMALE") print " MISMATCH against the annotation"
        }' "${SUMMARY}"
    echo "=============================================================="
    echo " Females are ZW and so carry one Z against two autosomes, giving a"
    echo " ratio near 0.5; males are ZZ and give a ratio near 1.0. Anything"
    echo " between is ambiguous and needs looking at rather than rounding."
fi

{
    echo "accession : ${acc}"
    echo "species   : ${species}"
    echo "expected  : ${sex}"
    echo "aligned   : $(date -Is)"
    echo "reference : $(basename "${REF}")"
    [[ -s "${CRAM}" ]] && echo "cram      : $(du -h "${CRAM}" | cut -f1)"
} > "${OUT}/.done"

echo
echo "Done. ${acc} in ${OUT}"
