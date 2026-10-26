#!/bin/bash
#SBATCH --job-name=sim_asm
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=logs/simasm_%j.out
#SBATCH --error=logs/simasm_%j.err
#
# 38_sim_assembly_comparison.sh
#
# Assembles three read sets from the same simulated data and compares them
# against the same W: the reads that genuinely came from the W, the reads the
# k-mer criterion calls W, and the reads the u50 criterion calls W.
#
# ---------------------------------------------------------------------------
# Why this and not the real-data version we already have
#
# On real data we have 7 contigs with an N50 of 6.73 Mb from k-mer-selected
# reads against 26 contigs at 3.74 Mb from alignment-selected reads, which is
# the result the paper rests on. The weakness is in how the comparison is
# scored rather than in the result: the set we called "true W reads" on real
# data was defined by alignment to the W, and u50 is itself an alignment
# criterion, so u50 is being measured against a standard constructed the way
# it works. That is why u50 recovers 89.6% on real data and only 70% in
# simulation. A reviewer is entitled to call the real-data comparison circular.
#
# In the simulation each read's origin is recorded by the simulator and owes
# nothing to any alignment, so the same three-way comparison carries no such
# dependence. Adding the true-W assembly as a third arm also gives the ceiling,
# which neither criterion can beat and which tells us how much of the gap is
# the criterion and how much is simply the data.
#
# ---------------------------------------------------------------------------
# Steps
#
#   discover   reports what is actually in Simulation/: read sets, whatever
#              records each read's origin, and any existing call lists, with
#              the first few read names of each so the encoding is visible.
#              Changes nothing. Run this first and wire the next step from
#              what it prints rather than from an assumption about layout.
#
#   assemble   extracts the three sets and assembles each with hifiasm -l0.
#              -l0 disables purge-duplicates, which is right for a hemizygous
#              W: purging treats the single-copy W as redundant haplotype and
#              removes real sequence. It leaves roughly 10% redundancy, which
#              the evaluation accounts for rather than hides.
#
#   evaluate   maps all three contig sets to the same assembly and reports
#              contigs, N50, fraction of the W covered, and fraction of
#              aligned contig sequence landing off the W.
#
# Supplementary alignments are kept throughout (-F 0x104, not 0x904).
# Excluding them badly undercounts aligned bases for multi-megabase contigs,
# which is a mistake made earlier in this project and corrected.
#
# ---------------------------------------------------------------------------
# Submit from the project root:
#   sbatch --export=ALL,STEP=discover Kmer/scripts/38_sim_assembly_comparison.sh
#
# then, with the paths that step prints:
#   sbatch --export=ALL,STEP=assemble,ARM=<name>,READS=<fq>,\
# IDS_TRUTH=<f>,IDS_KMER=<f>,IDS_U50=<f> Kmer/scripts/38_sim_assembly_comparison.sh
#   sbatch --export=ALL,STEP=evaluate,ARM=<name> Kmer/scripts/38_sim_assembly_comparison.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
SIM="${SIM:-${ROOT}/Simulation}"
STEP="${STEP:-discover}"
ARM="${ARM:-}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"

REF="${REF:-${ROOT}/Assemblies/renamed/p50T_ASM2736675v1_chr.fas.gz}"
HIFIASM="${HIFIASM:-/scratch/y344n359/envs/hifiasm/bin/hifiasm}"
GFATOOLS="${GFATOOLS:-/scratch/y344n359/envs/hifiasm/bin/gfatools}"

OUT="${ROOT}/Simulation/assembly_comparison"
mkdir -p "${OUT}" "${ROOT}/logs"

module purge
module load seqkit/2.13.0 minimap2/2.30 samtools/1.22.1 2>/dev/null \
  || { module load seqkit; module load minimap2; module load samtools; }

# ===========================================================================
# discover
# ===========================================================================
if [[ "${STEP}" == "discover" ]]; then
    echo "=============================================================="
    echo " What is in ${SIM}"
    echo "=============================================================="
    [[ -d "${SIM}" ]] || { echo "No such directory." >&2; exit 1; }
    echo
    echo "-- directory tree, two levels"
    find "${SIM}" -maxdepth 2 -type d | sort | sed "s|^${SIM}|  .|"
    echo
    echo "-- read sets"
    find "${SIM}" -maxdepth 3 \( -name '*.fastq' -o -name '*.fastq.gz' \
         -o -name '*.fq' -o -name '*.fq.gz' -o -name '*.fasta' -o -name '*.fa' \) \
         -size +1M 2>/dev/null | sort | while read -r f; do
        printf '  %8s  %s\n' "$(du -h "$f" | cut -f1)" "${f#${SIM}/}"
    done
    echo
    echo "-- first two read names of each, so the origin encoding is visible"
    echo "   (simulators usually put the source sequence in the read name;"
    echo "    if they do, the truth list is derivable without a separate file)"
    find "${SIM}" -maxdepth 3 \( -name '*.fastq' -o -name '*.fastq.gz' \
         -o -name '*.fq' -o -name '*.fq.gz' \) -size +1M 2>/dev/null | sort | while read -r f; do
        echo "  ${f#${SIM}/}"
        seqkit head -n 2 "$f" 2>/dev/null | seqkit fx2tab -n 2>/dev/null | sed 's/^/      /'
    done
    echo
    echo "-- candidate truth and call lists"
    find "${SIM}" -maxdepth 4 \( -name '*.ids' -o -name '*truth*' -o -name '*W_reads*' \
         -o -name '*called*' -o -name '*u50*' -o -name '*maf*' -o -name '*.paf' \) \
         2>/dev/null | sort | while read -r f; do
        n=$(wc -l < "$f" 2>/dev/null || echo "?")
        printf '  %10s lines  %s\n' "$n" "${f#${SIM}/}"
    done
    echo
    echo "=============================================================="
    echo " Next"
    echo "=============================================================="
    echo "  Pick one arm and pass its read file and three ID lists to STEP=assemble."
    echo "  If no truth list exists but the read names carry the source sequence,"
    echo "  derive it first, for example:"
    echo "    seqkit fx2tab -n <reads> | grep -i 'ChrW' | cut -f1 > truth.ids"
    echo "  and check the count against the W read count recorded for that arm"
    echo "  before using it. A truth list that does not match a figure we have"
    echo "  already published for that arm is wrong, and silently assembling"
    echo "  from it would put a bad number in the paper."
    exit 0
fi

[[ -n "${ARM}" ]] || { echo "Set ARM to a name for this comparison." >&2; exit 1; }
WORK="${OUT}/${ARM}"
mkdir -p "${WORK}"

LOCK="${WORK}/.running_${STEP}"
if ! mkdir "${LOCK}" 2>/dev/null; then
    echo "Another ${STEP} job is in ${WORK}. Remove ${LOCK} if it is dead." >&2
    exit 1
fi
trap 'rm -rf "${LOCK}" 2>/dev/null' EXIT

# ===========================================================================
# assemble
# ===========================================================================
if [[ "${STEP}" == "assemble" ]]; then
    READS="${READS:?Set READS to the simulated read file}"
    [[ -s "${READS}" ]] || { echo "No reads at ${READS}" >&2; exit 1; }
    for v in IDS_TRUTH IDS_KMER IDS_U50; do
        [[ -n "${!v:-}" && -s "${!v}" ]] || { echo "Set ${v} to a non-empty ID list" >&2; exit 1; }
    done
    [[ -x "${HIFIASM}" ]] || { echo "No hifiasm at ${HIFIASM}" >&2; exit 1; }
    [[ -x "${GFATOOLS}" ]] || { echo "No gfatools at ${GFATOOLS}" >&2; exit 1; }

    echo "=============================================================="
    echo " Assembling three read sets, arm ${ARM}"
    echo "=============================================================="
    printf ' reads  : %s\n' "${READS}"
    printf ' truth  : %8d ids  %s\n' "$(wc -l < "${IDS_TRUTH}")" "${IDS_TRUTH}"
    printf ' kmer   : %8d ids  %s\n' "$(wc -l < "${IDS_KMER}")"  "${IDS_KMER}"
    printf ' u50    : %8d ids  %s\n' "$(wc -l < "${IDS_U50}")"   "${IDS_U50}"
    echo

    # How the two criteria relate to the truth, before any assembly. If these
    # do not match the recovery figures already recorded for this arm, the ID
    # lists are not what they are labelled and nothing below is meaningful.
    echo "-- agreement with the truth set"
    for pair in "kmer ${IDS_KMER}" "u50 ${IDS_U50}"; do
        set -- ${pair}
        lab="$1"; f="$2"
        tp=$(LC_ALL=C comm -12 <(LC_ALL=C sort -u "${IDS_TRUTH}") <(LC_ALL=C sort -u "${f}") | wc -l)
        fp=$(LC_ALL=C comm -13 <(LC_ALL=C sort -u "${IDS_TRUTH}") <(LC_ALL=C sort -u "${f}") | wc -l)
        nt=$(LC_ALL=C sort -u "${IDS_TRUTH}" | wc -l)
        awk -v l="${lab}" -v tp="${tp}" -v fp="${fp}" -v nt="${nt}" 'BEGIN {
            printf "   %-6s recovers %7d of %7d  %6.2f%%   with %7d off-target\n",
                   l, tp, nt, (nt ? 100*tp/nt : 0), fp }'
    done
    echo

    for set_name in truth kmer u50; do
        case "${set_name}" in
            truth) IDS="${IDS_TRUTH}" ;;
            kmer)  IDS="${IDS_KMER}"  ;;
            u50)   IDS="${IDS_U50}"   ;;
        esac
        sub="${WORK}/${set_name}.fastq.gz"
        asm="${WORK}/${set_name}"

        echo "-- ${set_name}"
        if [[ ! -s "${sub}" ]]; then
            seqkit grep -f <(LC_ALL=C sort -u "${IDS}") "${READS}" 2>/dev/null \
              | gzip -1 > "${sub}" || { echo "   extraction failed" >&2; exit 1; }
        fi
        got=$(seqkit stats -T "${sub}" 2>/dev/null | awk 'NR==2 {print $4}')
        want=$(LC_ALL=C sort -u "${IDS}" | wc -l)
        printf '   extracted %s of %s requested reads\n' "${got:-0}" "${want}"
        if [[ "${got:-0}" -eq 0 ]]; then
            echo "   nothing extracted: the ID list does not match the read names" >&2
            echo "   in ${READS}. Compare them before rerunning." >&2
            exit 1
        fi

        if [[ ! -s "${asm}.fa" ]]; then
            "${HIFIASM}" -o "${asm}" -t "${THREADS}" -l0 "${sub}" \
                > "${asm}.hifiasm.log" 2>&1 || { echo "   hifiasm failed, see ${asm}.hifiasm.log" >&2; exit 1; }
            gfa=$(ls "${asm}".*p_ctg.gfa 2>/dev/null | head -1)
            [[ -s "${gfa}" ]] || { echo "   no primary contig graph produced" >&2; exit 1; }
            "${GFATOOLS}" gfa2fa "${gfa}" > "${asm}.fa" 2>/dev/null
        fi
        seqkit stats -a "${asm}.fa" 2>/dev/null | sed 's/^/     /'
        echo
    done
    echo "Assembly done. Run STEP=evaluate with the same ARM."
    exit 0
fi

# ===========================================================================
# evaluate
# ===========================================================================
if [[ "${STEP}" == "evaluate" ]]; then
    [[ -s "${REF}" ]] || { echo "No reference at ${REF}" >&2; exit 1; }
    WNAME=$(seqkit seq -n -i "${REF}" 2>/dev/null | grep -ix 'ChrW' | head -1)
    [[ -n "${WNAME}" ]] || { echo "No ChrW in ${REF}; evaluation would be meaningless." >&2; exit 1; }
    WLEN=$(seqkit fx2tab -nil "${REF}" 2>/dev/null | awk -v w="${WNAME}" '$1 == w {print $NF}')

    echo "=============================================================="
    echo " Evaluation, arm ${ARM}"
    echo "=============================================================="
    echo " reference : $(basename "${REF}")"
    echo " W         : ${WNAME}, ${WLEN} bp"
    echo

    printf '%-8s %8s %12s %12s %10s %10s\n' \
        "set" "contigs" "total bp" "N50" "W covered" "off W"
    printf '%-8s %8s %12s %12s %10s %10s\n' \
        "--------" "--------" "------------" "------------" "----------" "----------"

    for set_name in truth kmer u50; do
        fa="${WORK}/${set_name}.fa"
        [[ -s "${fa}" ]] || { printf '%-8s %8s\n' "${set_name}" "missing"; continue; }

        bam="${WORK}/${set_name}_vs_ref.bam"
        if [[ ! -s "${bam}" ]]; then
            minimap2 -t "${THREADS}" -ax asm5 "${REF}" "${fa}" 2>"${WORK}/${set_name}.mm2.log" \
              | samtools sort -@ 4 -o "${bam}" - 2>>"${WORK}/${set_name}.mm2.log" \
              || { printf '%-8s %8s\n' "${set_name}" "aln-fail"; continue; }
            samtools index "${bam}"
        fi

        read -r nctg tot n50 < <(seqkit stats -aT "${fa}" 2>/dev/null \
            | awk 'NR==2 {print $4, $5, $13}')

        # Bases of the W with at least one contig over them.
        cov=$(samtools depth -@ 4 -r "${WNAME}" "${bam}" 2>/dev/null | awk '$3 > 0 {c++} END {print c+0}')

        # Aligned contig bases on the W against everywhere else. Supplementary
        # alignments kept, secondary excluded.
        read -r onw offw < <(samtools view -@ 4 -F 0x104 "${bam}" \
          | awk -F'\t' -v w="${WNAME}" '
              { cig = $6; m = 0
                while (match(cig, /[0-9]+M/)) {
                    m += substr(cig, RSTART, RLENGTH - 1) + 0
                    cig = substr(cig, RSTART + RLENGTH) }
                if ($3 == w) a += m; else if ($3 != "*") b += m }
              END { print a+0, b+0 }')

        awk -v s="${set_name}" -v n="${nctg}" -v t="${tot}" -v f="${n50}" \
            -v cov="${cov}" -v wl="${WLEN}" -v on="${onw}" -v off="${offw}" 'BEGIN {
            printf "%-8s %8d %12d %12d %9.2f%% %9.2f%%\n", s, n, t, f,
                   (wl ? 100*cov/wl : 0), (on + off ? 100*off/(on + off) : 0) }'
    done

    echo
    echo "  W covered is the fraction of the W with at least one contig over it,"
    echo "  so it measures completeness. Off W is the fraction of aligned contig"
    echo "  sequence that landed somewhere other than the W, so it measures"
    echo "  contamination. The truth row is the ceiling: no criterion applied to"
    echo "  these reads can do better, and the distance from it is what the"
    echo "  criterion costs."
    echo
    echo "  Read the contig count alongside the coverage. A set that covers"
    echo "  slightly more of the W in four times as many pieces is not the"
    echo "  better assembly, which is the point the real-data comparison makes"
    echo "  and which this arm tests without relying on an alignment-defined"
    echo "  truth set."
    exit 0
fi

echo "STEP must be discover, assemble or evaluate." >&2
exit 1
