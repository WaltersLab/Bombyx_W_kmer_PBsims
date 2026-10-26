#!/bin/bash
#SBATCH --job-name=real_land
#SBATCH --cpus-per-task=24
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=logs/realland_%j.out
#SBATCH --error=logs/realland_%j.err
#
# 33_real_landscape.sh
#
# Repeats prong 1's repeat-landscape comparison on real reads instead of
# simulated ones.
#
# ---------------------------------------------------------------------------
# What is being tested
#
# The benchmark's strongest claim is that a female-specific k-mer set recovers
# a read population whose repeat composition matches the true W, whereas the
# published u50 criterion recovers a biased subset: u50 misses the repeat-rich
# reads, so its set looks less repetitive than the W actually is. On simulated
# data the k-mer set came out about six times closer to the truth.
#
# That was measured entirely against simulated reads, where the truth was put
# in by hand. This runs the same comparison on the real SRR23490963 run, with
# the assembled p50T W standing in for the truth.
#
# ---------------------------------------------------------------------------
# The four read sets, and why u50 needs its own alignment
#
#   KMER    the 15,763 reads called by the k-mer method at a 2% cutoff
#   U50     the reads the published criterion would call, which is those whose
#           longest primary alignment covers under half the read
#   ALIGN   the 14,457 reads whose primary alignment lands on the assembled W
#   RANDOM  a random draw from the whole run, as a composition baseline
#
# u50 exists because the reference lacked a W: a W read then has nowhere to go
# and aligns only partially, which is what the criterion detects. Applying it
# against an assembly that contains a W would defeat it, because W reads would
# align properly and be called autosomal. So this aligns the full run a second
# time to the noW assembly and derives U50 from that, which is the only faithful
# way to reproduce it.
#
# ---------------------------------------------------------------------------
# Subsampling
#
# All four sets are cut to the same size, since RepeatMasker output depends on
# how much sequence it sees. The draw is seeded and the seed is recorded.
#
# A warning from experience on this project: shuf --random-source is
# positionally dependent, so a one-read change to an input list reshuffles the
# entire draw. Two different seeds are therefore run and reported separately,
# and any difference between them is the noise floor against which the
# between-set differences have to be judged. Conclusions were previously
# retracted on this project for being drawn from a single unreplicated draw.
#
# ---------------------------------------------------------------------------
# Steps
#
#   align_noW   align the full run to the assembly with the W removed, and
#               derive the u50 read list from it
#   landscape   subsample, RepeatMasker, and compare against the W
#
# Submit from the project root:
#   sbatch --export=ALL,STEP=align_noW Kmer/scripts/33_real_landscape.sh
#   sbatch --export=ALL,STEP=landscape,SEED=42 Kmer/scripts/33_real_landscape.sh
#   sbatch --export=ALL,STEP=landscape,SEED=99 Kmer/scripts/33_real_landscape.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ACC="${ACC:-SRR23490963}"
STEP="${STEP:-align_noW}"
SEED="${SEED:-42}"
SUBSAMPLE_N="${SUBSAMPLE_N:-1500}"
THREADS="${SLURM_CPUS_PER_TASK:-24}"
RM_LIB="${RM_LIB:-${ROOT}/config/repeat_library/Bombyx_repeat_library_v1.fasta}"

BASE="${ROOT}/Partition/${ACC}_full"
FQ="${BASE}/${ACC}.fastq"
NOW_REF="${ROOT}/Assemblies/subsets/p50T_ASM2736675v1_noW.fas.gz"
W_FA="${ROOT}/Assemblies/subsets/p50T_ASM2736675v1_W.fas.gz"
NOW_BAM="${BASE}/${ACC}.noW.bam"
U50_IDS="${BASE}/U50_reads.txt"
KMER_IDS="${BASE}/called_c0.02.ids"
ALIGN_IDS="${BASE}/W_reads_alignment.txt"

OUT="${ROOT}/Kmer/results/real_landscape/seed${SEED}"
TMP="${OUT}/tmp"
mkdir -p "${OUT}" "${TMP}" "${ROOT}/logs"

LOCK="${OUT}/.running_${STEP}"
if ! mkdir "${LOCK}" 2>/dev/null; then
    echo "Another job is running step ${STEP} here. Remove ${LOCK} if it is dead." >&2
    exit 1
fi
trap 'rmdir "${LOCK}" 2>/dev/null' EXIT

echo "=============================================================="
echo " Real repeat landscape, ${ACC}, step ${STEP}"
echo "=============================================================="
echo

case "${STEP}" in

# ---------------------------------------------------------------------------
align_noW)
    [[ -s "${FQ}" ]]      || { echo "Missing ${FQ}" >&2; exit 1; }
    [[ -s "${NOW_REF}" ]] || { echo "Missing ${NOW_REF}" >&2; exit 1; }

    module purge
    module load minimap2/2.30 samtools/1.22.1 2>/dev/null \
        || { module load minimap2; module load samtools; }

    if [[ ! -s "${NOW_BAM}.bai" ]]; then
        echo "Aligning the full run to the assembly with the W removed ..."
        started=$(date +%s)
        minimap2 -ax map-hifi -t "${THREADS}" "${NOW_REF}" "${FQ}" \
            2>"${BASE}/minimap2_noW.log" \
          | samtools sort -@ 6 -m 3G -T "${TMP}/sort" -o "${NOW_BAM}" - \
          || { echo "alignment failed" >&2; rm -f "${NOW_BAM}"; exit 1; }
        samtools index -@ 6 "${NOW_BAM}" || exit 1
        echo "  $(( ($(date +%s) - started) / 60 )) minutes"
    else
        echo "noW alignment already present."
    fi

    # The u50 rule: the longest primary alignment covers under half the read.
    # Unmapped reads have no alignment at all, so they satisfy it trivially.
    echo "Deriving the u50 read list ..."
    samtools view -@ 6 -F 0x900 "${NOW_BAM}" \
      | awk -F'\t' '
        { name = $1; cig = $6; len = length($10); aln = 0
          if ($3 == "*" || cig == "*") { print name; next }
          while (match(cig, /[0-9]+M/)) {
              aln += substr(cig, RSTART, RLENGTH - 1) + 0
              cig  = substr(cig, RSTART + RLENGTH) }
          if (len > 0 && aln / len < 0.5) print name }' \
      | sort -u > "${U50_IDS}"

    n_u50=$(wc -l < "${U50_IDS}")
    n_tot=$(( $(wc -l < "${FQ}") / 4 ))
    awk -v u="${n_u50}" -v t="${n_tot}" \
        'BEGIN {printf "  u50 calls %d of %d reads, %.3f%%\n", u, t, 100*u/t}'

    # How u50 and the k-mer method agree, which is the real-data version of
    # the reviewer's question.
    if [[ -s "${KMER_IDS}" && -s "${ALIGN_IDS}" ]]; then
        sort -u "${KMER_IDS}"  > "${TMP}/k.ids"
        sort -u "${ALIGN_IDS}" > "${TMP}/a.ids"
        printf '  %-38s %8d\n' "reads on the W by alignment"      "$(wc -l < "${TMP}/a.ids")"
        printf '  %-38s %8d\n' "called by k-mers"                 "$(wc -l < "${TMP}/k.ids")"
        printf '  %-38s %8d\n' "called by u50"                    "${n_u50}"
        printf '  %-38s %8d\n' "W reads recovered by k-mers"      "$(comm -12 "${TMP}/k.ids" "${TMP}/a.ids" | wc -l)"
        printf '  %-38s %8d\n' "W reads recovered by u50"         "$(comm -12 "${U50_IDS}" "${TMP}/a.ids" | wc -l)"
        printf '  %-38s %8d\n' "W reads u50 misses"               "$(comm -13 "${U50_IDS}" "${TMP}/a.ids" | wc -l)"
    fi
    ;;

# ---------------------------------------------------------------------------
landscape)
    for f in "${FQ}" "${U50_IDS}" "${KMER_IDS}" "${ALIGN_IDS}" "${W_FA}"; do
        [[ -s "${f}" ]] || { echo "Missing ${f}. Run STEP=align_noW first." >&2; exit 1; }
    done
    [[ -s "${RM_LIB}" ]] || { echo "Missing repeat library ${RM_LIB}" >&2; exit 1; }

    module purge
    module load seqkit/2.13.0 2>/dev/null || module load seqkit

    # The draw size cannot exceed the smallest set.
    smallest=$(for f in "${U50_IDS}" "${KMER_IDS}" "${ALIGN_IDS}"; do wc -l < "${f}"; done | sort -n | head -1)
    if (( SUBSAMPLE_N > smallest )); then
        echo "SUBSAMPLE_N ${SUBSAMPLE_N} exceeds the smallest set (${smallest})." >&2
        echo "Refusing rather than silently truncating one set and not the others." >&2
        exit 1
    fi
    echo " drawing ${SUBSAMPLE_N} reads per set, seed ${SEED}"
    echo " smallest set holds ${smallest}"
    echo

    # A random baseline drawn from the whole run
    seqkit sample -s "${SEED}" -n "${SUBSAMPLE_N}" -j "${THREADS}" "${FQ}" \
        -o "${TMP}/RANDOM.fastq" 2>/dev/null || exit 1

    for set in KMER U50 ALIGN; do
        case "${set}" in
            KMER)  ids="${KMER_IDS}"  ;;
            U50)   ids="${U50_IDS}"   ;;
            ALIGN) ids="${ALIGN_IDS}" ;;
        esac
        shuf -n "${SUBSAMPLE_N}" --random-source=<(yes "${SEED}") "${ids}" \
            | sort -u > "${TMP}/${set}.ids"
        seqkit grep -f "${TMP}/${set}.ids" -j "${THREADS}" "${FQ}" \
            -o "${TMP}/${set}.fastq" 2>/dev/null || exit 1
        printf '  %-8s %6d reads drawn\n' "${set}" "$(( $(wc -l < "${TMP}/${set}.fastq") / 4 ))"
    done
    echo

    for set in KMER U50 ALIGN RANDOM; do
        seqkit fq2fa "${TMP}/${set}.fastq" -o "${TMP}/${set}.fa" 2>/dev/null
    done
    zcat "${W_FA}" > "${TMP}/W.fa" 2>/dev/null || cp "${W_FA}" "${TMP}/W.fa"

    # ---------------------------------------------------------------------
    # RepeatMasker, one run per set plus the assembled W as the reference
    # landscape
    # ---------------------------------------------------------------------
    module purge
    module load repeatmasker 2>/dev/null || module load RepeatMasker 2>/dev/null
    command -v RepeatMasker >/dev/null \
        || { echo "RepeatMasker not on PATH after module load" >&2; exit 1; }

    for set in W KMER U50 ALIGN RANDOM; do
        d="${OUT}/rm_${set}"
        [[ -s "${d}/$(basename "${TMP}/${set}.fa").tbl" ]] && continue
        mkdir -p "${d}"
        echo "RepeatMasker on ${set} ..."
        RepeatMasker -pa "$(( THREADS / 4 ))" -lib "${RM_LIB}" -dir "${d}" \
                     -nolow -no_is -gff "${TMP}/${set}.fa" \
                     >"${d}/rm.log" 2>&1 \
            || { echo "  RepeatMasker failed on ${set}, see ${d}/rm.log" >&2; continue; }
    done
    echo

    # ---------------------------------------------------------------------
    # Report
    # ---------------------------------------------------------------------
    {
        echo "=============================================================="
        echo " Real repeat landscape, seed ${SEED}, ${SUBSAMPLE_N} reads per set"
        echo "=============================================================="
        echo
        printf '  %-8s %10s %10s %10s %10s %10s\n' \
               set bases masked% LINE% SINE% DNA%
        for set in W ALIGN KMER U50 RANDOM; do
            tbl=$(ls "${OUT}/rm_${set}"/*.tbl 2>/dev/null | head -1)
            [[ -n "${tbl}" ]] || { printf '  %-8s %s\n' "${set}" "no table"; continue; }
            awk -v s="${set}" '
              /total length:/        {gsub(/[^0-9]/, "", $3); tot = $3}
              /bases masked:/        {for (i=1;i<=NF;i++) if ($i ~ /%$/) {gsub("%","",$i); msk = $i}}
              /^LINEs/               {for (i=1;i<=NF;i++) if ($i ~ /%$/) {gsub("%","",$i); lin = $i}}
              /^SINEs/               {for (i=1;i<=NF;i++) if ($i ~ /%$/) {gsub("%","",$i); sin = $i}}
              /^DNA transposons|^DNA elements/ {for (i=1;i<=NF;i++) if ($i ~ /%$/) {gsub("%","",$i); dna = $i}}
              END {printf "  %-8s %10d %9s%% %9s%% %9s%% %9s%%\n", s, tot, msk, lin, sin, dna}
            ' "${tbl}"
        done
        echo
        echo "  W is the assembled chromosome and is the target. The set whose"
        echo "  composition sits closest to it is the one recovering an unbiased"
        echo "  sample of the W."
        echo
        echo "  The simulation predicted that U50 would come out less repetitive"
        echo "  than the W because it misses repeat-rich reads, and that the"
        echo "  k-mer set would track the W closely. RANDOM is the baseline: if"
        echo "  every set resembles RANDOM then the comparison has no power at"
        echo "  this subsample size."
        echo
        echo "  Run a second seed before reading anything into small differences."
        echo "  Seed-to-seed variation on this analysis has previously been large"
        echo "  enough to overturn conclusions."
    } | tee "${OUT}/landscape.txt"
    ;;

*)
    echo "Unknown STEP '${STEP}'. One of: align_noW, landscape." >&2
    exit 1
    ;;
esac

echo
echo "Done: ${STEP}"
