#!/bin/bash
#
# config/paths.sh
#
# Every location outside this repository, in one place. Scripts source this
# rather than hardcoding a path, so moving the data means editing one file.
#
#   source "$(dirname "${BASH_SOURCE[0]}")/../config/paths.sh"
#
# Nothing here is created. The scripts that need a directory make it.

# ---------------------------------------------------------------- the data
# Working trees on scratch. These hold the reads, the alignments, the k-mer
# databases and everything else too large to version.
SIM_ROOT="${SIM_ROOT:-/scratch/y344n359/Bombyx_W_chromosome}"
KMER_ROOT="${KMER_ROOT:-/scratch/y344n359/Bombyx_W_kmer}"

# Where the six deliverables were handed over.
DELIVERABLES="${DELIVERABLES:-/nfs/work/jwalters/Bombyx_K_mer}"

# ------------------------------------------------------- the k-mer set
# The female-specific set built from the real Illumina resequencing: a KMC
# database of 1,144,328 31-mers. This is the set behind the deliverables and
# the one tested against the simulated reads. Everything downstream reads it
# and nothing rebuilds it.
FEMALE_SET_DB="${FEMALE_SET_DB:-${KMER_ROOT}/Kmer/criteria/mori/female_specific}"

# ------------------------------------------------------------- assemblies
# Renamed so that the W is ChrW in both, which several scripts rely on.
ASM_DIR="${ASM_DIR:-${SIM_ROOT}/Assemblies/renamed}"
ASM_P50T="${ASM_P50T:-${ASM_DIR}/p50T_ASM2736675v1_chr.fas.gz}"
ASM_P50MA="${ASM_P50MA:-${ASM_DIR}/p50ma_ASM3026992v2_chr.fas.gz}"
W_NAME="${W_NAME:-ChrW}"

# ------------------------------------------------------------------ reads
# Real HiFi. p50T is SRR23490963 and p50ma is DRR452101, following the
# corrected supplementary table; the labels do not follow the assembly names,
# which is worth remembering when reading older logs.
HIFI_P50T="${HIFI_P50T:-${SIM_ROOT}/real_reads/SRR23490963/SRR23490963.fastq}"
HIFI_P50MA="${HIFI_P50MA:-${SIM_ROOT}/real_reads/DRR452101/DRR452101.fastq}"

# Simulated HiFi, female sets. Male sets sit beside them.
SIM_READS_DIR="${SIM_READS_DIR:-${SIM_ROOT}/Simulation}"

# ---------------------------------------------------------------- settings
# The calling rule. K and MIN_KMERS are the two numbers the whole thing turns
# on; the reasoning for both is in doc/W_kmer_pipeline.docx.
K="${K:-31}"
MIN_KMERS="${MIN_KMERS:-50}"
WINDOW="${WINDOW:-5000}"
THREADS="${THREADS:-${SLURM_CPUS_PER_TASK:-16}}"

# Python with matplotlib, for the figures. Built once with:
#   module load python/3.11.9
#   python3 -m venv "${PLOT_ENV}"
#   "${PLOT_ENV}/bin/pip" install matplotlib
PLOT_ENV="${PLOT_ENV:-/scratch/y344n359/envs/plotting}"
PLOT_PY="${PLOT_PY:-${PLOT_ENV}/bin/python}"

# sra-tools, for prefetch and fasterq-dump.
SRA_ENV="${SRA_ENV:-/scratch/y344n359/envs/sratools}"

# --------------------------------------------------------------- modules
# Loaded by the scripts that need them. Kept here so a change of cluster or a
# version bump is one edit.
load_modules() {
    module purge 2>/dev/null || true
    module load seqkit/2.13.0 kmc/3.2.4 minimap2/2.30 samtools/1.22.1 2>/dev/null \
      || { module load seqkit 2>/dev/null; module load kmc 2>/dev/null
           module load minimap2 2>/dev/null; module load samtools 2>/dev/null; } \
      || true
}
