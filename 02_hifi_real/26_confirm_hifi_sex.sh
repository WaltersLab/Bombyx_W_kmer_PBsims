#!/bin/bash
#SBATCH --job-name=hifi_sex
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=8:00:00
#SBATCH --output=logs/hifisex_%A_%a.out
#SBATCH --error=logs/hifisex_%A_%a.err
#
# 26_confirm_hifi_sex.sh
#
# Maps a PacBio HiFi read set to an assembly that carries an assembled W, and
# reports coverage on Z and W.
#
# ---------------------------------------------------------------------------
# Two purposes
#
# The first is to confirm sex from the reads rather than from the submitted
# metadata. The sample records say SRR23490963 is female P50T and that
# DRR452101 and DRR452102 are female p50ma, and that is consistent with the
# p50T assembly carrying an 8.62 Mb W, which cannot be assembled from male
# material. But the metadata has already been wrong once in this project:
# SRR10757943 in the Illumina set is annotated male and is unambiguously
# female on both coverage measures. So it is worth the few minutes.
#
# The second, and the reason this is worth running now that sex is settled, is
# to establish what fraction of a real female HiFi read set is W. That number
# is the baseline the k-mer read scoring has to be calibrated against, and it
# cannot be taken from the simulation, where we chose it ourselves.
#
# ---------------------------------------------------------------------------
# What the numbers mean
#
# Bombyx females are ZW, males ZZ. Against a reference holding one Z and one W:
#
#   female   Z:autosome about 0.5    W:autosome about 0.5
#   male     Z:autosome about 1.0    W:autosome near 0
#
# W never reaches zero in a male, because the W is largely transposable element
# sequence whose relatives sit on the autosomes, and those reads will find a
# home on it. So the Z ratio is the decisive measure and W is the corroborating
# one. Z is unambiguous: there is nothing else for Z reads to mismap to at this
# scale.
#
# Both a MAPQ filtered and an unfiltered depth are reported. The filter is not
# neutral here: discarding MAPQ below 20 removes proportionally more autosomal
# than Z sequence, because the autosomes are more repetitive, which inflates
# the Z ratio by roughly 20% in both sexes. That was measured on the Illumina
# data in the other arm of this project. The unfiltered figure is the one to
# read; the filtered one is printed so the two can be compared.
#
# ---------------------------------------------------------------------------
# The control
#
# Task 2 is DRR452102, a different strain and a different submitter, also
# stated female. If it does not come out female then the test itself is broken
# and task 1 means nothing. Read the two together, never one alone.
#
# ---------------------------------------------------------------------------
# Outputs, under Validation/hifi_sex/<accession>/
#
#   <acc>.bam                  the alignment, kept: the W read list comes from
#                              it and it is the ground truth for the real-data
#                              comparison against the k-mer scoring
#   q0.mosdepth.summary.txt    per chromosome depth, unfiltered
#   q20.mosdepth.summary.txt   per chromosome depth, MAPQ >= 20
#   idxstats.txt               reads per chromosome
#   flagstat.txt               mapping rate
#   W_reads.txt                names of reads whose primary alignment is on W
#
# Submit from the project root:
#   sbatch --array=1-2 Kmer/scripts/26_confirm_hifi_sex.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
TASK="${SLURM_ARRAY_TASK_ID:-1}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"
Z_NAME="${Z_NAME:-ChrZ}"
W_NAME="${W_NAME:-ChrW}"

# Accession, and the subset to use. Both subsets are 100,000 reads, so the two
# tasks are directly comparable.
case "${TASK}" in
    1) ACC="SRR23490963" ; NOTE="stated female, strain P50T; the run in question" ;;
    2) ACC="DRR452102"   ; NOTE="stated female, strain p50ma; the control" ;;
    *) echo "No such task ${TASK}. Use --array=1-2." >&2; exit 1 ;;
esac

FQ="${ROOT}/real_reads/${ACC}_100k.fastq"
OUT="${ROOT}/Validation/hifi_sex/${ACC}"
# A second reference for the same reads needs its own directory, or the
# existing BAM is reused and nothing is remapped.
[[ -n "${REF_TAG:-}" ]] && OUT="${OUT}_${REF_TAG}"
mkdir -p "${OUT}" "${ROOT}/logs"

# ---------------------------------------------------------------------------
# Refuse to run twice in the same directory.
#
# Two jobs writing one output path has already cost this project a set of
# results that had to be retracted. mkdir is atomic, so whichever job gets
# there first owns the directory and the second stops instead of interleaving.
# ---------------------------------------------------------------------------
LOCK="${OUT}/.running"
if ! mkdir "${LOCK}" 2>/dev/null; then
    echo "Another job already holds ${LOCK}." >&2
    echo "If that job is dead, remove the directory and resubmit." >&2
    exit 1
fi
printf 'job %s task %s started %s\n' "${SLURM_JOB_ID:-interactive}" "${TASK}" "$(date -Is)" \
    > "${LOCK}/owner"
cleanup() { rm -rf "${LOCK}" 2>/dev/null; }
trap cleanup EXIT

echo "=============================================================="
echo " ${ACC}"
echo "=============================================================="
echo " ${NOTE}"
echo " reads  : ${FQ}"
echo

[[ -s "${FQ}" ]] || { echo "Missing ${FQ}" >&2; exit 1; }

module purge
module load minimap2/2.30 samtools/1.22.1 mosdepth/0.3.11 2>/dev/null \
    || module load minimap2 samtools mosdepth

for t in minimap2 samtools mosdepth; do
    command -v "${t}" >/dev/null || { echo "${t} not on PATH after module load" >&2; exit 1; }
done

# ---------------------------------------------------------------------------
# The assembly must carry a W, otherwise the W measure is meaningless and only
# the Z measure survives. Resolved by looking for the sequence name, not by
# trusting a filename: picking a reference with ls | head -1 is what caused a
# good job to be cancelled on a bad hunch last week.
# ---------------------------------------------------------------------------
REF="${REF:-}"
if [[ -z "${REF}" ]]; then
    while IFS= read -r f; do
        if [[ -s "${f}.fai" ]]; then
            cut -f1 "${f}.fai" | grep -qx "${W_NAME}" && { REF="${f}"; break; }
        else
            grep -m1 -q "^>${W_NAME}\b" "${f}" && { REF="${f}"; break; }
        fi
    done < <(find "${ROOT}" -maxdepth 5 -type f \
                  \( -name '*p50T*.fa' -o -name '*p50T*.fna' -o -name '*p50T*.fasta' \) \
                  2>/dev/null | sort)
fi

if [[ -z "${REF}" ]]; then
    echo "No p50T assembly found containing a sequence named ${W_NAME}." >&2
    echo "Candidates seen:" >&2
    find "${ROOT}" -maxdepth 5 -type f \
         \( -name '*p50T*.fa' -o -name '*p50T*.fna' -o -name '*p50T*.fasta' \) 2>/dev/null >&2
    echo "Set REF explicitly and resubmit." >&2
    exit 1
fi

echo " reference : ${REF}"
[[ -s "${REF}.fai" ]] || samtools faidx "${REF}" || exit 1
echo " sequences : $(wc -l < "${REF}.fai")"
echo

if ! cut -f1 "${REF}.fai" | grep -qx "${Z_NAME}"; then
    echo "No sequence named ${Z_NAME} in the reference. Names are:" >&2
    cut -f1 "${REF}.fai" | head -40 >&2
    echo "Set Z_NAME and resubmit." >&2
    exit 1
fi
printf ' %s : %s bp\n' "${Z_NAME}" "$(awk -v z="${Z_NAME}" '$1 == z {print $2}' "${REF}.fai")"
printf ' %s : %s bp\n' "${W_NAME}" "$(awk -v w="${W_NAME}" '$1 == w {print $2}' "${REF}.fai")"
echo

# ---------------------------------------------------------------------------
# Map
# ---------------------------------------------------------------------------
BAM="${OUT}/${ACC}.bam"
if [[ ! -s "${BAM}.bai" ]]; then
    echo "Mapping with minimap2 -ax map-hifi ..."
    started=$(date +%s)
    minimap2 -ax map-hifi -t "${THREADS}" "${REF}" "${FQ}" 2> "${OUT}/minimap2.log" \
        | samtools sort -@ 4 -m 2G -o "${BAM}" - \
        || { echo "Mapping failed; see ${OUT}/minimap2.log" >&2; rm -f "${BAM}"; exit 1; }
    samtools index -@ 4 "${BAM}" || exit 1
    echo "  done in $(( ($(date +%s) - started) / 60 )) minutes"
else
    echo "Alignment already present, reusing it."
fi
echo

samtools flagstat -@ 4 "${BAM}" > "${OUT}/flagstat.txt" || exit 1
sed 's/^/  /' "${OUT}/flagstat.txt"
echo

samtools idxstats "${BAM}" > "${OUT}/idxstats.txt" || exit 1

# ---------------------------------------------------------------------------
# Depth, filtered and unfiltered
# ---------------------------------------------------------------------------
for q in 0 20; do
    pre="${OUT}/q${q}"
    [[ -s "${pre}.mosdepth.summary.txt" ]] && continue
    echo "mosdepth, MAPQ >= ${q} ..."
    mosdepth -t 4 -n -Q "${q}" "${pre}" "${BAM}" || exit 1
done
echo

# ---------------------------------------------------------------------------
# The reads whose primary alignment lands on W. This is the real-data list the
# k-mer scoring will be compared against, which is the whole reason the BAM is
# kept rather than discarded.
# ---------------------------------------------------------------------------
samtools view -F 0x900 "${BAM}" "${W_NAME}" 2>/dev/null \
    | cut -f1 | sort -u > "${OUT}/W_reads.txt"
n_w=$(wc -l < "${OUT}/W_reads.txt")
n_tot=$(awk '{s += $3} END {print s+0}' "${OUT}/idxstats.txt")
echo "reads with a primary alignment on ${W_NAME}: ${n_w}"
awk -v w="${n_w}" -v t="${n_tot}" \
    'BEGIN {if (t > 0) printf "  %.3f%% of %d mapped reads\n", 100*w/t, t}'
echo

# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------
report() {
    awk -F'\t' -v z="${Z_NAME}" -v w="${W_NAME}" -v q="$1" '
        NR == 1 { next }
        $1 == "total" || $1 ~ /_region$/ || $1 !~ /^Chr/ { next }
        {
            if ($1 == z)      { zl += $2; zb += $3 }
            else if ($1 == w) { wl += $2; wb += $3 }
            else              { al += $2; ab += $3 }
        }
        END {
            if (al == 0) { print "  no autosomes parsed"; exit }
            am = ab / al
            zm = (zl > 0) ? zb / zl : 0
            wm = (wl > 0) ? wb / wl : 0
            printf "  MAPQ >= %-3s  autosomes %6.2fx   %s %6.2fx (%.3f)   %s %6.2fx (%.3f)\n",
                   q, am, z, zm, zm/am, w, wm, wm/am
        }' "${OUT}/q$1.mosdepth.summary.txt"
}

echo "=============================================================="
echo " Coverage"
echo "=============================================================="
report 0
report 20
echo

echo " per chromosome, unfiltered:"
awk -F'\t' '
    NR == 1 { next }
    $1 == "total" || $1 ~ /_region$/ || $1 !~ /^Chr/ { next }
    { printf "    %-8s %12d bp  %7.2fx\n", $1, $2, $4 }
' "${OUT}/q0.mosdepth.summary.txt"
echo

awk -F'\t' -v z="${Z_NAME}" -v w="${W_NAME}" -v acc="${ACC}" '
    NR == 1 { next }
    $1 == "total" || $1 ~ /_region$/ || $1 !~ /^Chr/ { next }
    {
        if ($1 == z)      { zl += $2; zb += $3 }
        else if ($1 == w) { wl += $2; wb += $3 }
        else              { al += $2; ab += $3 }
    }
    END {
        if (al == 0) exit
        am = ab / al; zr = (zb / zl) / am; wr = (wl > 0) ? (wb / wl) / am : 0
        print "=============================================================="
        print " Call"
        print "=============================================================="
        printf "  Z:autosome %.3f   W:autosome %.3f\n\n", zr, wr
        if (zr < 0.75)      call = "FEMALE"
        else if (zr > 0.85) call = "MALE"
        else                call = "AMBIGUOUS"
        printf "  %s is %s on the Z ratio.\n", acc, call
        if (call == "AMBIGUOUS") {
            print "  The Z ratio sits between the bands. Do not act on this."
        } else if (call == "FEMALE" && wr < 0.15) {
            print "  W coverage is low for a female, which contradicts the Z call."
            print "  Do not act on this until it is understood."
        } else if (call == "MALE" && wr > 0.35) {
            print "  W coverage is high for a male. Repeat mismapping can do this;"
            print "  check how much of it sits in masked repeat."
        } else {
            print "  The W measure agrees."
        }
    }
' "${OUT}/q0.mosdepth.summary.txt"

echo
echo "Outputs  : ${OUT}"
echo "W reads  : ${OUT}/W_reads.txt"
echo
echo " The W read list is the point of keeping the BAM. Scoring these same"
echo " reads against the real Illumina derived k-mer set and comparing the two"
echo " lists is the real-data test, and it is what the read cutoff should be"
echo " calibrated on rather than on the simulation."
