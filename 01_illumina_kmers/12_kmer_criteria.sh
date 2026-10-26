#!/bin/bash
#SBATCH --job-name=kmer_crit
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/kmercrit_%j.out
#SBATCH --error=logs/kmercrit_%j.err
#
# 12_kmer_criteria.sh
#
# Applies the criteria for female-specific k-mers directly, using kmc_tools
# on the databases that 11_kmergo_run.sh built:
#
#     present in at least N females, and absent from every male
#
# ---------------------------------------------------------------------------
# Why not KmerGO2's own filtering step
#
# Two reasons, one principled and one practical.
#
# The principled one is that KmerGO2's filtering applies a single association
# score. A score cannot express "at least three of five on one side and zero
# of ten on the other": those are two separate conditions with different
# thresholds, and collapsing them into one number changes what is being asked.
# Jamie anticipated this and said a custom parse would probably be needed.
#
# The practical one is that its union step refuses our databases with "The
# number of k-mer database is error", the binary is compiled and the message
# is undocumented. Working out why would take longer than not needing it.
#
# ---------------------------------------------------------------------------
# How it works
#
# kmc_tools complex can combine many databases in one on-disk pass, so nothing
# has to be held in memory and no text matrix is ever written.
#
#   1. Each female database is reduced to k-mers she carries at FEM_MIN_COUNT
#      or more, and every surviving count is set to 1. The count is now a
#      presence flag rather than a depth.
#
#   2. Those flattened sets are summed. Each k-mer's counter is now the number
#      of females carrying it, between 1 and 5.
#
#   3. Every male set is subtracted. Subtraction here removes a k-mer if it
#      appears in the male database at all, which is what "absent from every
#      male" means.
#
#   4. The output keeps only k-mers whose counter reached MIN_FEMALES.
#
# The asymmetry in step 1 and step 3 is deliberate and is the thing most worth
# getting right. Presence in a female should require real evidence, so it is
# thresholded. Presence in a male is grounds for disqualification, so it is
# taken at the lowest count the database holds. Applying one threshold to both
# sides inflated the simulated tables roughly fivefold, and the same error
# here would manufacture female-specific k-mers out of male sequencing depth.
#
# The male databases were counted at -ci 2, so a k-mer seen once in a male and
# nowhere else does not disqualify it. That is the one concession to error,
# and with ten males at 25x a genuine male k-mer being seen at most once in
# every one of them is not a realistic outcome.
#
# ---------------------------------------------------------------------------
# Outputs, under Kmer/criteria/<species>/
#
#   female_specific            the KMC database meeting the criteria
#   female_specific.fa         FASTA, one record per k-mer, for cap3 or mapping
#   counts.tsv                 how many k-mers survive each stage
#   ops_*.txt                  the operations files, kept as a record of
#                              exactly what was computed
#
# Submit from the project root:
#   sbatch --export=ALL,SPECIES=mori scripts/12_kmer_criteria.sh
#   sbatch --export=ALL,SPECIES=mori,MIN_FEMALES=2 scripts/12_kmer_criteria.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_kmer"
SPECIES="${SPECIES:-mori}"
MIN_FEMALES="${MIN_FEMALES:-3}"
FEM_MIN_COUNT="${FEM_MIN_COUNT:-4}"
MALE_MIN_COUNT="${MALE_MIN_COUNT:-2}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"

DB_DIR="${ROOT}/Kmer/output/${SPECIES}"
TRAIT="${TRAIT:-${ROOT}/Kmer/meta/${SPECIES}_trait.csv}"
OUT="${ROOT}/Kmer/criteria/${SPECIES}${OUT_TAG:+_${OUT_TAG}}"
TMP="${OUT}/tmp"

mkdir -p "${OUT}" "${TMP}" "${ROOT}/logs"
module purge
module load kmc/3.2.4

echo "=============================================================="
echo " Female-specific k-mers by explicit criteria, ${SPECIES}"
echo "=============================================================="
echo " present in >= ${MIN_FEMALES} females at count >= ${FEM_MIN_COUNT}"
echo " absent from every male (present meaning count >= ${MALE_MIN_COUNT})"
echo " databases : ${DB_DIR}"
echo " output    : ${OUT}"
echo

[[ -s "${TRAIT}" ]] || { echo "No trait file ${TRAIT}" >&2; exit 1; }

# ---------------------------------------------------------------------------
# Which databases belong to which sex
# ---------------------------------------------------------------------------
females=(); males=()
while IFS=, read -r id trait; do
    [[ "${id}" == "id" ]] && continue
    db="${DB_DIR}/${id}"
    if [[ ! -s "${db}.kmc_pre" || ! -s "${db}.kmc_suf" ]]; then
        echo "Missing database for ${id}" >&2
        exit 1
    fi
    case "${trait}" in
        F) females+=("${db}") ;;
        M) males+=("${db}") ;;
        *) echo "Unexpected trait '${trait}' for ${id}" >&2; exit 1 ;;
    esac
done < "${TRAIT}"

echo " females : ${#females[@]}"
echo " males   : ${#males[@]}"
echo
(( ${#females[@]} >= MIN_FEMALES )) || { echo "Fewer females than MIN_FEMALES" >&2; exit 1; }
(( ${#males[@]} > 0 )) || { echo "No males; the subtraction would be meaningless" >&2; exit 1; }

# A per-call temporary file. A shared one means that if the transform fails
# for one database the awk silently reports the previous database's total,
# which looks like a number rather than an error.
count_db() {
    local db="$1"
    [[ -s "${db}.kmc_pre" ]] || { echo 0; return; }
    local h="${TMP}/h_$$_${RANDOM}.txt"
    if kmc_tools -t"${THREADS}" transform "${db}" histogram "${h}" -cx1000000 >/dev/null 2>&1; then
        awk '{s += $2} END {printf "%d", s}' "${h}"
    else
        echo "NA"
    fi
    rm -f "${h}"
}

: > "${OUT}/counts.tsv"
record() { printf '%s\t%s\n' "$1" "$2" >> "${OUT}/counts.tsv"; echo "  $1: $2"; }

# ---------------------------------------------------------------------------
# 1. Flatten each female to a presence set
# ---------------------------------------------------------------------------
echo "Reducing each female to presence at count >= ${FEM_MIN_COUNT} ..."
# Named by accession, not by position. Naming them fem1..femN and skipping
# any that already exist means that when the female set changes, a cached
# database built from a different animal is silently reused under the new
# name. That happened: the set grew from five females to six, fem5 still held
# the previous fifth female, and one animal was counted twice while another
# was never read.
flat=()
i=0
for db in "${females[@]}"; do
    i=$(( i + 1 ))
    out="${TMP}/fem_$(basename "${db}" .fastq.gz)"
    if [[ ! -s "${out}.kmc_pre" ]]; then
        kmc_tools -t"${THREADS}" transform "${db}" -ci"${FEM_MIN_COUNT}" \
                  set_counts 1 "${out}" || exit 1
    fi
    flat+=("${out}")
    record "female_${i}_$(basename "${db}" .fastq.gz)" "$(count_db "${out}")"
done
echo

# ---------------------------------------------------------------------------
# 2 and 3. Sum the females, subtract every male, keep those in >= MIN_FEMALES
#
# Written as one operations file so kmc_tools makes a single pass. The
# parentheses matter: + and - have equal precedence here, so without them the
# subtractions would interleave with the summation.
# ---------------------------------------------------------------------------

# The female sum alone, so we can see how much the males actually remove
# rather than only the final number. Same inputs, same threshold, no
# subtraction, so the difference between the two is attributable to the males
# and nothing else.
OPS_F="${OUT}/ops_females_only.txt"
{
    echo "INPUT:"
    for n in "${!flat[@]}"; do
        printf 'f%d = %s\n' "$(( n + 1 ))" "${flat[$n]}"
    done
    echo "OUTPUT:"
    expr="f1"
    for n in $(seq 2 "${#flat[@]}"); do expr="${expr} +sum f${n}"; done
    printf '%s/females_only = %s\n' "${TMP}" "${expr}"
    echo "OUTPUT_PARAMS:"
    printf -- '-ci%s\n' "${MIN_FEMALES}"
} > "${OPS_F}"

echo "Females only, before the male subtraction:"
sed 's/^/  /' "${OPS_F}"
kmc_tools -t"${THREADS}" complex "${OPS_F}" || exit 1
record "in_${MIN_FEMALES}_or_more_females" "$(count_db "${TMP}/females_only")"
echo

# The full criteria. The parentheses matter: + and - have equal precedence in
# kmc_tools, so without them the subtractions would interleave with the sum
# and the counter would no longer be a count of females.
OPS="${OUT}/ops_criteria.txt"
{
    echo "INPUT:"
    for n in "${!flat[@]}"; do
        printf 'f%d = %s\n' "$(( n + 1 ))" "${flat[$n]}"
    done
    for n in "${!males[@]}"; do
        printf 'm%d = %s -ci%s\n' "$(( n + 1 ))" "${males[$n]}" "${MALE_MIN_COUNT}"
    done
    echo "OUTPUT:"
    expr="(f1"
    for n in $(seq 2 "${#flat[@]}"); do expr="${expr} +sum f${n}"; done
    expr="${expr})"
    for n in $(seq 1 "${#males[@]}"); do expr="${expr} - m${n}"; done
    printf '%s/female_specific = %s\n' "${OUT}" "${expr}"
    echo "OUTPUT_PARAMS:"
    printf -- '-ci%s\n' "${MIN_FEMALES}"
} > "${OPS}"

echo "Full criteria:"
sed 's/^/  /' "${OPS}"
echo "Subtracting every male ..."
kmc_tools -t"${THREADS}" complex "${OPS}" || exit 1
n_final=$(count_db "${OUT}/female_specific")
record "female_specific_final" "${n_final}"
echo

# ---------------------------------------------------------------------------
# 4. Write the k-mers out
# ---------------------------------------------------------------------------
if (( n_final > 0 )); then
    echo "Writing FASTA ..."
    kmc_tools -t"${THREADS}" transform "${OUT}/female_specific" dump "${TMP}/kmers.txt" || exit 1
    awk '{printf ">%d\n%s\n", NR, $1}' "${TMP}/kmers.txt" > "${OUT}/female_specific.fa"
    echo "  $(grep -c '^>' "${OUT}/female_specific.fa") sequences"
else
    echo "Nothing survived the criteria. Check counts.tsv for where they were lost." >&2
fi

echo
echo "=============================================================="
echo " Summary"
echo "=============================================================="
column -t "${OUT}/counts.tsv" | sed 's/^/  /'
echo
echo " The number in >= ${MIN_FEMALES} females against the number surviving the"
echo " male subtraction is the informative pair. A small drop means the female"
echo " criterion was already doing the work; a large one means most of what"
echo " looked female-shared was ordinary sequence that happened to be thin in"
echo " some males."
echo
echo "Database : ${OUT}/female_specific"
echo "FASTA    : ${OUT}/female_specific.fa"
echo "Counts   : ${OUT}/counts.tsv"
