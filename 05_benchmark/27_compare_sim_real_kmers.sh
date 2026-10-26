#!/bin/bash
#SBATCH --job-name=sim_vs_real
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=logs/simvsreal_%j.out
#SBATCH --error=logs/simvsreal_%j.err
#
# 27_compare_sim_real_kmers.sh
#
# Compares the female-specific k-mer set built from simulated reads with the
# one built from real Illumina resequencing, k-mer by k-mer.
#
# ---------------------------------------------------------------------------
# Why
#
# The two sets agree on behaviour: the same 2% read cutoff, 97.6% predicted
# recall against 97.5% observed. That is agreement in aggregate and says the
# simulation is a fair model of the problem. It does not say the simulation
# contains the same sequence.
#
# This asks the sharper question. Both sets claim to be the W-specific portion
# of the mori genome. One was enumerated from an assembly through simulated
# reads, the other recovered from six real females against eleven real males.
# If the simulation is a faithful model, the real set's W-matching portion
# should sit largely inside it. Where they part company is the interesting
# part, and it separates into two quite different things.
#
#   real, in the W, not in the simulation
#       Population variation. The simulated reads come from one assembly, so
#       the simulation cannot produce a k-mer that strain does not carry.
#       This is the simulation's blind spot and it cannot be designed away.
#
#   simulation, not in the real set
#       W sequence the assembly has but that real data does not recover.
#       Either the six females do not carry it, or the count thresholds drop
#       it, or a real male carries it and it is subtracted. This is where the
#       simulation is optimistic, and it is the quantity a reviewer asking
#       "does your simulation overstate the achievable recall" is really after.
#
# ---------------------------------------------------------------------------
# Scope
#
# This reads the real k-mer database from the Bombyx_W_kmer project and writes
# nothing to it. The two workstreams stay separate; this is a validation of the
# simulation against an external set, and the external set is treated as a
# read-only input exactly like a reference assembly would be.
#
# ---------------------------------------------------------------------------
# Comparison is on canonical k-mers
#
# FastK and KMC both store the lexicographically smaller of each k-mer and its
# reverse complement, so the two dumps are directly comparable. The script
# checks this rather than assuming it: if the conventions differed, the
# intersection would collapse to near zero, and a near-zero intersection is
# reported as a probable format problem rather than as a biological result.
#
# ---------------------------------------------------------------------------
# Outputs, under Kmer/results/<assembly>/<simulator>/sim_vs_real/
#
#   comparison.tsv        every count, one per row
#   summary.txt           the report as printed
#   real_only_in_W.kmers  real W k-mers the simulation does not contain
#   sim_only.kmers        simulated k-mers absent from the real set
#
# Submit from the project root:
#   sbatch --export=ALL,ASSEMBLY=p50T_ASM2736675v1,SIMULATOR=pbsim3 \
#          Kmer/scripts/27_compare_sim_real_kmers.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
REAL_ROOT="${REAL_ROOT:-/scratch/y344n359/Bombyx_W_kmer}"
ASSEMBLY="${ASSEMBLY:-p50T_ASM2736675v1}"
SIMULATOR="${SIMULATOR:-pbsim3}"
MINCOUNT="${MINCOUNT:-5}"
K="${K:-31}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
REAL_SET="${REAL_SET:-${REAL_ROOT}/Kmer/criteria/mori/female_specific}"
W_FA="${W_FA:-${ROOT}/Assemblies/subsets/${ASSEMBLY}_W.fas.gz}"

SIM_TABLE="${ROOT}/Kmer/results/${ASSEMBLY}/${SIMULATOR}/full/female_specific_t${MINCOUNT}"
OUT="${ROOT}/Kmer/results/${ASSEMBLY}/${SIMULATOR}/sim_vs_real"
TMP="${OUT}/tmp"

mkdir -p "${OUT}" "${TMP}" "${ROOT}/logs"

LOCK="${OUT}/.running"
if ! mkdir "${LOCK}" 2>/dev/null; then
    echo "Another job holds ${LOCK}. Remove it if that job is dead." >&2
    exit 1
fi
trap 'rm -rf "${LOCK}" 2>/dev/null' EXIT

module purge
module load fastk/1.2 kmc/3.2.4 2>/dev/null || { module load fastk; module load kmc; }
for t in Tabex kmc kmc_tools; do
    command -v "${t}" >/dev/null || { echo "${t} not on PATH" >&2; exit 1; }
done

echo "=============================================================="
echo " Simulated against real female-specific k-mers"
echo "=============================================================="
echo " assembly   : ${ASSEMBLY}"
echo " simulator  : ${SIMULATOR}"
echo " simulated  : ${SIM_TABLE}"
echo " real       : ${REAL_SET}"
echo " W sequence : ${W_FA}"
echo " k          : ${K}"
echo

if [[ ! -s "${SIM_TABLE}.ktab" ]]; then
    echo "No simulated table at ${SIM_TABLE}.ktab" >&2
    echo "Tables present for this assembly and simulator:" >&2
    ls -la "${ROOT}/Kmer/results/${ASSEMBLY}/${SIMULATOR}/full/"*.ktab 2>/dev/null >&2 \
        || echo "  none" >&2
    echo "Set MINCOUNT, or ASSEMBLY and SIMULATOR, to match." >&2
    exit 1
fi
for f in "${REAL_SET}.kmc_pre" "${W_FA}"; do
    [[ -s "${f}" ]] || { echo "Missing ${f}" >&2; exit 1; }
done

# ---------------------------------------------------------------------------
# Dump all three to sorted, uppercase, one k-mer per line.
#
# Tabex writes lowercase and its column layout varies, so the k-mer is picked
# out by length rather than by field position.
# ---------------------------------------------------------------------------
dump_fastk() {
    local tab="$1" out="$2"
    [[ -s "${out}" ]] && return 0
    echo "  dumping simulated table ..."
    Tabex -A "${tab}" \
      | awk -v k="${K}" '{for (i = 1; i <= NF; i++) if (length($i) == k) {print toupper($i); break}}' \
      | LC_ALL=C sort -u > "${out}"
}

dump_kmc() {
    local db="$1" out="$2"
    [[ -s "${out}" ]] && return 0
    echo "  dumping ${db##*/} ..."
    kmc_tools -t"${THREADS}" transform "${db}" dump "${TMP}/raw_${2##*/}" >/dev/null 2>&1 \
        || return 1
    awk -v k="${K}" '{if (length($1) == k) print toupper($1)}' "${TMP}/raw_${2##*/}" \
      | LC_ALL=C sort -u > "${out}"
    rm -f "${TMP}/raw_${2##*/}"
}

SIM="${TMP}/sim.kmers"
REAL="${TMP}/real.kmers"
WK="${TMP}/W.kmers"

dump_fastk "${SIM_TABLE}" "${SIM}" || { echo "Tabex failed" >&2; exit 1; }
dump_kmc   "${REAL_SET}"  "${REAL}" || { echo "dump of the real set failed" >&2; exit 1; }

if [[ ! -s "${WK}" ]]; then
    echo "  counting the assembled W ..."
    mkdir -p "${TMP}/wkmc"
    kmc -k"${K}" -ci1 -cs255 -fm -t"${THREADS}" -m16 \
        "${W_FA}" "${TMP}/Wdb" "${TMP}/wkmc" >"${OUT}/kmc_W.log" 2>&1 \
        || { echo "kmc failed on ${W_FA}" >&2; exit 1; }
    rm -rf "${TMP}/wkmc"
    dump_kmc "${TMP}/Wdb" "${WK}" || exit 1
fi

n_sim=$(wc -l < "${SIM}")
n_real=$(wc -l < "${REAL}")
n_w=$(wc -l < "${WK}")

echo
echo " simulated set : ${n_sim}"
echo " real set      : ${n_real}"
echo " assembled W   : ${n_w}"
echo

# ---------------------------------------------------------------------------
# The intersections
# ---------------------------------------------------------------------------
echo "Intersecting ..."
LC_ALL=C comm -12 "${SIM}" "${REAL}" > "${TMP}/sim_and_real"
LC_ALL=C comm -23 "${SIM}" "${REAL}" > "${OUT}/sim_only.kmers"
LC_ALL=C comm -13 "${SIM}" "${REAL}" > "${TMP}/real_only"

LC_ALL=C comm -12 "${SIM}"  "${WK}" > "${TMP}/sim_in_W"
LC_ALL=C comm -12 "${REAL}" "${WK}" > "${TMP}/real_in_W"
LC_ALL=C comm -12 "${TMP}/real_only" "${WK}" > "${OUT}/real_only_in_W.kmers"
LC_ALL=C comm -12 "${TMP}/sim_and_real" "${WK}" > "${TMP}/both_in_W"

n_both=$(wc -l < "${TMP}/sim_and_real")
n_simonly=$(wc -l < "${OUT}/sim_only.kmers")
n_realonly=$(wc -l < "${TMP}/real_only")
n_simW=$(wc -l < "${TMP}/sim_in_W")
n_realW=$(wc -l < "${TMP}/real_in_W")
n_realonlyW=$(wc -l < "${OUT}/real_only_in_W.kmers")
n_bothW=$(wc -l < "${TMP}/both_in_W")

{
    printf 'quantity\tcount\n'
    printf 'simulated_set\t%s\n'            "${n_sim}"
    printf 'real_set\t%s\n'                 "${n_real}"
    printf 'assembled_W\t%s\n'              "${n_w}"
    printf 'in_both\t%s\n'                  "${n_both}"
    printf 'simulated_only\t%s\n'           "${n_simonly}"
    printf 'real_only\t%s\n'                "${n_realonly}"
    printf 'simulated_in_W\t%s\n'           "${n_simW}"
    printf 'real_in_W\t%s\n'                "${n_realW}"
    printf 'in_both_and_in_W\t%s\n'         "${n_bothW}"
    printf 'real_only_but_in_W\t%s\n'       "${n_realonlyW}"
} > "${OUT}/comparison.tsv"

{
    echo "=============================================================="
    echo " Simulated against real, ${ASSEMBLY} ${SIMULATOR}"
    echo "=============================================================="
    echo
    awk -v s="${n_sim}" -v r="${n_real}" -v b="${n_both}" \
        -v so="${n_simonly}" -v ro="${n_realonly}" \
        -v sw="${n_simW}" -v rw="${n_realW}" -v bw="${n_bothW}" -v row="${n_realonlyW}" '
      BEGIN {
        printf "  simulated set            %10d\n", s
        printf "  real set                 %10d\n", r
        printf "\n"
        printf "  shared                   %10d   %6.2f%% of the real set\n", b, 100*b/r
        printf "  simulated only           %10d   %6.2f%% of the simulated set\n", so, 100*so/s
        printf "  real only                %10d   %6.2f%% of the real set\n", ro, 100*ro/r
        printf "\n"
        printf "  simulated, in the W      %10d   %6.2f%%\n", sw, 100*sw/s
        printf "  real, in the W           %10d   %6.2f%%\n", rw, 100*rw/r
        printf "  shared, in the W         %10d\n", bw
        printf "  real only, in the W      %10d   %6.2f%% of the real W portion\n", row, (rw ? 100*row/rw : 0)
      }'
    echo
    echo "=============================================================="
    echo " How to read this"
    echo "=============================================================="
    echo
    echo "  The share of the real set that is shared is the fidelity measure."
    echo "  High means the simulation contains the sequence real data finds,"
    echo "  and the agreement on read recall is not a coincidence of two"
    echo "  different sets behaving alike."
    echo
    echo "  real only, in the W is the simulation's blind spot, and it cannot"
    echo "  be removed by a better simulator. Simulated reads come from one"
    echo "  assembly, so no amount of error modelling will produce a k-mer that"
    echo "  strain does not carry. If this is large it belongs in the paper as"
    echo "  a stated limit on what any read-level simulation can show."
    echo
    echo "  simulated only is where the simulation is optimistic: W sequence the"
    echo "  assembly has that real data does not recover, whether because the"
    echo "  females do not carry it, the thresholds drop it, or a real male"
    echo "  carries it and it is subtracted. This is the honest answer to"
    echo "  whether the benchmark overstates achievable recall."
    echo
    if (( n_both < n_real / 100 )); then
        echo "  WARNING: the intersection is under 1% of the real set. Before"
        echo "  reading anything biological into that, check the two dumps are"
        echo "  in the same canonical orientation and the same k. A formatting"
        echo "  mismatch produces exactly this result."
        echo
    fi
} | tee "${OUT}/summary.txt"

echo
echo "Comparison : ${OUT}/comparison.tsv"
echo "Summary    : ${OUT}/summary.txt"
echo "Real only, in the W : ${OUT}/real_only_in_W.kmers"
echo "Simulated only      : ${OUT}/sim_only.kmers"
