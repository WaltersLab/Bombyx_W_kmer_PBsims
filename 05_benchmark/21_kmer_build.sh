#!/bin/bash
#SBATCH --job-name=kmer_build
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=logs/kmerbuild_%j.out
#SBATCH --error=logs/kmerbuild_%j.err
#
# 21_kmer_build.sh
#
# Builds the female-specific k-mer set, the basis of the k-mer approach to
# finding W reads.
#
# The logic: the W is the only sequence a female has and a male does not, so
# k-mers present in female reads and absent from male reads should be W
# k-mers. This sees reads that alignment cannot, because it does not care how
# well a read aligns, only whether its sequence occurs in males.
#
# ---------------------------------------------------------------------------
# The minimum count, and why it is swept rather than guessed
#
# Every sequencing error invents around thirty k-mers that exist nowhere in the
# genome. Absent from the male set, they masquerade as female specific, and
# there are millions of them. The defence is counting: a real k-mer appears
# about as often as its sequence is covered, an error once or twice.
#
# A first run at a minimum count of 3 showed that is too permissive. In the
# female test data at 15-fold, the count histogram falls from its peak at 12 to
# a minimum at frequency 5 and then climbs again towards 3: that upturn is the
# error tail, and the valley is the boundary. In the male at 30-fold the peak
# sat near 24 and the valley near 10. So the right threshold tracks coverage
# and cannot be a fixed number across samples of different depth.
#
# In test mode this script therefore sweeps several thresholds and reports how
# the female-specific table changes. k-mers that vanish as the threshold rises
# were errors; the count where the table stops shrinking steeply is where the
# real sequence begins.
# ---------------------------------------------------------------------------
#
# What the test actually measures
#
# Test mode uses female Z plus W against male Z alone, so the subtraction
# should leave W sequence. Two things follow. The result is an UPPER bound on
# W-specific k-mers, because the male side has no autosomes, so W k-mers shared
# with autosomal repeat families are never offered for removal. And it is
# inflated by female error k-mers that cleared the threshold and happen not to
# occur in the male Z. The full run, with male autosomes included, gives the
# number that matters.
#
# Submit from the project root:
#   sbatch --export=ALL,ASSEMBLY=p50ma_ASM3026992v2,TEST=1 Kmer/scripts/21_kmer_build.sh
#   sbatch --export=ALL,ASSEMBLY=p50ma_ASM3026992v2,MINCOUNT=5 Kmer/scripts/21_kmer_build.sh
#
# Sweep a different set of thresholds:
#   sbatch --export=ALL,ASSEMBLY=p50ma_ASM3026992v2,TEST=1,SWEEP="3 5 7 10" Kmer/scripts/21_kmer_build.sh
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ASSEMBLY="${ASSEMBLY:?Set ASSEMBLY, e.g. p50ma_ASM3026992v2}"
SIMULATOR="${SIMULATOR:-pbsim3}"
K="${K:-31}"
MINCOUNT="${MINCOUNT:-5}"

# The two sides of a subtraction want opposite thresholds. The female table
# should hold only sequence we are confident is real, so it sits at the
# histogram valley. The male table is evidence that a k-mer occurs elsewhere
# in the genome, and any evidence at all should disqualify it, so it should
# sit as low as possible. Running both at the same value throws away male
# evidence: a k-mer seen twice in a male survives the subtraction and then
# marks every female read carrying it.
#
# The default preserves the old behaviour so existing tables stay valid.
# Pass MALE_MINCOUNT=1 to get the asymmetric version.
MALE_MINCOUNT="${MALE_MINCOUNT:-${MINCOUNT}}"
TEST="${TEST:-0}"
SWEEP="${SWEEP:-3 5 7}"          # test mode only
THREADS="${SLURM_CPUS_PER_TASK:-8}"
MEM_GB="${MEM_GB:-48}"

SIM="${ROOT}/Simulation/${ASSEMBLY}/${SIMULATOR}"
OUT="${ROOT}/Kmer/results/${ASSEMBLY}/${SIMULATOR}$([[ "${TEST}" == "1" ]] && echo /test || echo /full)"
TMP="${OUT}/tmp"

mkdir -p "${OUT}" "${TMP}"
module purge
module load fastk/1.2 seqkit/2.13.0

echo "assembly  : ${ASSEMBLY}"
echo "k         : ${K}"
if [[ "${TEST}" == "1" ]]; then
    echo "mode      : TEST (Z and W compartments only)"
    echo "thresholds: ${SWEEP}"
else
    echo "mode      : full read sets"
    echo "min count : ${MINCOUNT} female, ${MALE_MINCOUNT} male"
fi
echo "output    : ${OUT}"
echo

# ---------------------------------------------------------------------------
# Inputs
#
# Test mode uses the per-compartment FASTQs directly: female Z plus W against
# male Z, so a correct subtraction leaves W sequence and the answer is known in
# advance well enough to judge it.
# ---------------------------------------------------------------------------
if [[ "${TEST}" == "1" ]]; then
    FEM_IN="${OUT}/female_in.fastq"
    MAL_IN="${OUT}/male_in.fastq"
    # PBSIM3 writes one file per chunk (Z_0001.hifi.fastq.gz); Badread writes a
    # single file per compartment (Z.labelled.fastq.gz). Both are the
    # N-filtered, truth-labelled reads that the combine step concatenates, so
    # either is a valid test input. Taking whichever exists keeps TEST mode
    # working for both simulators rather than failing on one of them.
    comp_reads() {
        local sex="$1" comp="$2" f
        for f in "${SIM}/${sex}/${comp}/${comp}_0001.hifi.fastq.gz" \
                 "${SIM}/${sex}/${comp}/${comp}.labelled.fastq.gz"; do
            if [[ -s "${f}" ]]; then printf '%s' "${f}"; return 0; fi
        done
        echo "No test reads for ${sex}/${comp} under ${SIM}" >&2
        return 1
    }

    if [[ ! -s "${FEM_IN}" ]]; then
        echo "Preparing test inputs ..."
        fz=$(comp_reads female Z) || exit 1
        fw=$(comp_reads female W) || exit 1
        echo "  female Z: ${fz}"
        echo "  female W: ${fw}"
        zcat "${fz}" "${fw}" > "${FEM_IN}"
    fi
    if [[ ! -s "${MAL_IN}" ]]; then
        mz=$(comp_reads male Z) || exit 1
        echo "  male Z  : ${mz}"
        zcat "${mz}" > "${MAL_IN}"
    fi
else
    FEM_IN="${SIM}/female/${ASSEMBLY}_female_hifi.fastq.gz"
    MAL_IN="${SIM}/male/${ASSEMBLY}_male_hifi.fastq.gz"
fi

for f in "${FEM_IN}" "${MAL_IN}"; do
    [[ -s "${f}" ]] || { echo "Missing input: ${f}" >&2; exit 1; }
done
echo "female input: ${FEM_IN}"
echo "male input  : ${MAL_IN}"
echo

# ---------------------------------------------------------------------------
# Counting a table
#
# Histex reads the .hist that FastK writes alongside a table, and Logex writes
# one too when given -h. Its plain output puts the frequency in field one with
# a trailing colon, which is why an earlier version of this script reported
# zero for everything; -A gives tab-delimited ASCII instead, which parses
# without that trap.
#
# The sum over frequencies at or above the table's threshold is the number of
# distinct k-mers the table holds.
# ---------------------------------------------------------------------------
count_table() {
    local root="$1" from="${2:-1}"
    [[ -s "${root}.hist" ]] || { echo "NA"; return; }
    Histex -A -h"${from}:32767" "${root}" 2>/dev/null \
        | awk -v f="${from}" '
            { for (i = 1; i <= NF; i++) if ($i !~ /^[0-9.]+$/) next
              if (NF >= 2 && $1 + 0 >= f) s += $2 }
            END { if (s > 0) printf "%d", s; else print "NA" }'
}

# Shows the raw format once, so a future parsing problem is visible rather
# than silent.
show_hist_format() {
    local root="$1"
    echo "   (Histex -A output, first lines, for the record:)"
    Histex -A -h1:5 "${root}" 2>/dev/null | head -5 | sed 's/^/     /' || true
}

# ---------------------------------------------------------------------------
# One threshold: count both sides, subtract, measure
# ---------------------------------------------------------------------------
run_one() {
    local t="$1" tag="t${1}"
    local tm="${MALE_MINCOUNT}"
    local fem="${OUT}/female_${tag}" mal="${OUT}/male_t${tm}" spec="${OUT}/female_specific_${tag}"

    echo "=============================================================="
    echo " female min count ${t}, male min count ${tm}"
    echo "=============================================================="

    # A table left over from a run with different thresholds is not the one
    # this run is asking for. Say so loudly rather than reusing it silently.
    local want="k=${K} female=${t} male=${tm}"
    if [[ -s "${spec}.ktab" && -s "${spec}.params" \
          && "$(cat "${spec}.params")" != "${want}" ]]; then
        echo "WARNING: ${spec##*/} was built as [$(cat "${spec}.params")]," >&2
        echo "         this run wants [${want}]. Delete it to rebuild." >&2
    fi

    if [[ ! -s "${fem}.ktab" ]]; then
        echo "counting female at -t${t} ..."
        FastK -k"${K}" -t"${t}" -T"${THREADS}" -M"${MEM_GB}" -P"${TMP}" -N"${fem}" "${FEM_IN}"
    fi
    if [[ ! -s "${mal}.ktab" ]]; then
        echo "counting male at -t${tm} ..."
        FastK -k"${K}" -t"${tm}" -T"${THREADS}" -M"${MEM_GB}" -P"${TMP}" -N"${mal}" "${MAL_IN}"
    fi

    # -h makes Logex write a histogram for the output table, without which
    # there is no way to count what it produced.
    if [[ ! -s "${spec}.ktab" ]]; then
        echo "subtracting ..."
        if ! Logex -T"${THREADS}" -h1:32767 "${spec} = A-B" "${fem}" "${mal}" \
                   2> "${OUT}/logex_${tag}.err"; then
            echo "Logex failed. Its output:" >&2
            cat "${OUT}/logex_${tag}.err" >&2
            echo >&2
            Logex 2>&1 | head -25 >&2
            exit 1
        fi
        printf '%s\n' "${want}" > "${spec}.params"
    fi

    local n_fem n_mal n_spec
    n_fem=$(count_table "${fem}" "${t}")
    n_mal=$(count_table "${mal}" "${tm}")
    n_spec=$(count_table "${spec}" "${t}")

    printf '%s\t%s\t%s\t%s\t%s\n' "${t}" "${tm}" "${n_fem}" "${n_mal}" "${n_spec}" \
        >> "${OUT}/sweep.tsv"

    echo
    printf '  %-26s %16s\n' "female (count >= ${t})"  "${n_fem}"
    printf '  %-26s %16s\n' "male (count >= ${tm})"   "${n_mal}"
    printf '  %-26s %16s\n' 'female-specific'         "${n_spec}"
    echo
}

# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------
: > "${OUT}/sweep.tsv"

if [[ "${TEST}" == "1" ]]; then
    for t in ${SWEEP}; do
        run_one "${t}"
    done
else
    run_one "${MINCOUNT}"
fi

# ---------------------------------------------------------------------------
# Histograms, for choosing the threshold by eye as well as by the sweep
# ---------------------------------------------------------------------------
first_t=$(awk 'NR == 1 {print $1}' "${OUT}/sweep.tsv")
echo "=============================================================="
echo " count histograms at the lowest threshold tested (${first_t})"
echo "=============================================================="
for side in female male; do
    root="${OUT}/${side}_t${first_t}"
    echo "-- ${side}"
    Histex -h"${first_t}":40 "${root}" 2>/dev/null | head -45 || echo "   (Histex failed)"
    echo
done
show_hist_format "${OUT}/female_t${first_t}"
echo
echo "Read these for the valley: counts fall from the coverage peak, reach a"
echo "minimum, then climb again towards the lowest frequencies. That upturn is"
echo "the error tail and the minimum is the boundary. The threshold belongs at"
echo "the valley, and it moves with depth, so it is a per-sample question."

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
echo
echo "=============================================================="
printf '%-10s %16s %16s %18s\n' 'min count' 'female' 'male' 'female-specific'
awk -F'\t' '{ printf "%-10s %16s %16s %18s\n", $1, $2, $3, $4 }' "${OUT}/sweep.tsv"
echo "=============================================================="

if [[ "${TEST}" == "1" ]]; then
    W_BP=$(zcat "${SIM}/female/W/W_0001.hifi.fastq.gz" | awk 'NR%4==2 {s += length($0)} END {print s}')
    cat <<EOF

Test mode: female Z plus W against male Z alone.

How to read the female-specific column. k-mers that disappear as the threshold
rises were sequencing errors, since real sequence at 15-fold coverage is not
lost by requiring a handful of observations. Where the column stops falling
steeply is where the real W sequence begins, and that is the threshold to
carry into the full run.

What the remaining number is NOT. It is an upper bound on W-specific k-mers,
because the male side here holds no autosomes, so W k-mers shared with
autosomal repeat families were never offered for removal. The full run settles
that.

On magnitude: the W reads total ${W_BP} bp over an 11.2 Mb chromosome, but that
chromosome is about 96% repeats by our own landscape analysis, and repetitive
sequence collapses rather than contributing new k-mers. A few million distinct
k-mers is therefore the sensible expectation, not the ten to fifteen million a
naive length calculation suggests.
EOF
fi

echo
echo "Tables in ${OUT}"
echo "Sweep table: ${OUT}/sweep.tsv"
echo
echo "Next: score each female read by how many female-specific k-mers it"
echo "carries, then cross-tabulate against the truth table and against what"
echo "u50 found. The question that decides whether this approach is worth"
echo "pursuing is whether the W reads u50 misses carry these k-mers at all."
