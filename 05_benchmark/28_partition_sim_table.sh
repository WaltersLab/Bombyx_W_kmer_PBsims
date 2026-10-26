#!/bin/bash
#SBATCH --job-name=sim_part
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=6:00:00
#SBATCH --output=logs/simpart_%j.out
#SBATCH --error=logs/simpart_%j.err
#
# 28_partition_sim_table.sh
#
# Works out where the simulated female-specific k-mers actually sit in the
# assembly they were simulated from.
#
# ---------------------------------------------------------------------------
# The question
#
# Script 27 found that the simulated table holds 1,947,329 k-mers of which only
# 54% are in the assembled W, against 82% for the set built from real Illumina
# data. That is backwards: the simulated reads come from the assembly, so the
# table should be close to pure W by construction. Roughly 894,000 simulated
# k-mers are not W sequence and there are two explanations with very different
# consequences.
#
#   in the rest of the assembly
#       The male subtraction leaked. These are autosomal or Z k-mers that
#       should have been removed by the male table and were not. That is a
#       fault in the benchmark and it has to be understood before any of the
#       simulation results are written up.
#
#   in neither the W nor the rest
#       Artefacts of simulated sequencing error that recurred often enough to
#       clear the count threshold. These inflate the table without necessarily
#       affecting read classification, which would fit the measured read-level
#       precision of 99.5% or better: error k-mers scattered thinly mean no
#       single read accumulates 2% of them.
#
# The split between those two is the whole point of this script.
#
# ---------------------------------------------------------------------------
# Why it is all done in KMC
#
# The obvious approach, dumping everything to text and using comm, means
# sorting the assembly's 331 million k-mers. That is tens of gigabytes of
# temporary files and it has no business running anywhere but a batch job, and
# it is unnecessary: kmc_tools does intersect and subtract on the databases
# directly, on disk, without materialising either side.
#
# Routing the simulated k-mers through KMC has a second benefit. FastK and KMC
# both store the lexicographically smaller of a k-mer and its reverse
# complement, but rebuilding the table from sequence makes KMC decide the
# orientation itself, so any disagreement between the two conventions is
# removed rather than assumed not to exist.
#
# ---------------------------------------------------------------------------
# Outputs, under Kmer/results/<assembly>/<simulator>/sim_partition/
#
#   partition.tsv    the four counts
#   summary.txt      the report as printed
#   neither.kmers    the simulated k-mers in neither part of the assembly,
#                    which is the set to look at if error artefacts are the
#                    explanation
#
# Submit from the project root:
#   sbatch --export=ALL,ASSEMBLY=p50T_ASM2736675v1,SIMULATOR=pbsim3 \
#          Kmer/scripts/28_partition_sim_table.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ASSEMBLY="${ASSEMBLY:-p50T_ASM2736675v1}"
SIMULATOR="${SIMULATOR:-pbsim3}"
MINCOUNT="${MINCOUNT:-5}"
K="${K:-31}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"
KMC_MEM="${KMC_MEM:-72}"

SIM_TABLE="${ROOT}/Kmer/results/${ASSEMBLY}/${SIMULATOR}/full/female_specific_t${MINCOUNT}"
W_FA="${ROOT}/Assemblies/subsets/${ASSEMBLY}_W.fas.gz"
R_FA="${ROOT}/Assemblies/subsets/${ASSEMBLY}_noW.fas.gz"
OUT="${ROOT}/Kmer/results/${ASSEMBLY}/${SIMULATOR}/sim_partition"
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
echo " Where the simulated k-mers sit in the assembly"
echo "=============================================================="
echo " assembly  : ${ASSEMBLY}"
echo " simulator : ${SIMULATOR}"
echo " table     : ${SIM_TABLE}"
echo " k         : ${K}"
echo

[[ -s "${SIM_TABLE}.ktab" ]] || { echo "No table at ${SIM_TABLE}.ktab" >&2; exit 1; }
for f in "${W_FA}" "${R_FA}"; do
    [[ -s "${f}" ]] || { echo "Missing ${f}" >&2; exit 1; }
done

count_db() {
    local db="$1" h
    [[ -s "${db}.kmc_pre" ]] || { printf '0'; return; }
    h=$(mktemp "${TMP}/hist.XXXXXX")
    if kmc_tools -t"${THREADS}" transform "${db}" histogram "${h}" -cx1000000 >/dev/null 2>&1; then
        awk '{s += $2} END {printf "%d", s}' "${h}"
    else
        printf 'NA'
    fi
    rm -f "${h}"
}

# ---------------------------------------------------------------------------
# 1. The simulated table, rebuilt as a KMC database.
#
# Each FASTA record is exactly one k-mer, so KMC sees each once and
# canonicalises it in its own convention.
# ---------------------------------------------------------------------------
SIM_DB="${TMP}/sim"
if [[ ! -s "${SIM_DB}.kmc_pre" ]]; then
    echo "Dumping the simulated table ..."
    Tabex -A "${SIM_TABLE}" \
      | awk -v k="${K}" '{for (i = 1; i <= NF; i++) if (length($i) == k) {printf ">%d\n%s\n", NR, toupper($i); break}}' \
      > "${TMP}/sim.fa" || exit 1
    echo "  $(( $(wc -l < "${TMP}/sim.fa") / 2 )) k-mers written as FASTA"

    echo "Rebuilding as a KMC database ..."
    mkdir -p "${TMP}/kmc_sim"
    kmc -k"${K}" -ci1 -cs255 -fm -t"${THREADS}" -m16 \
        "${TMP}/sim.fa" "${SIM_DB}" "${TMP}/kmc_sim" >"${OUT}/kmc_sim.log" 2>&1 \
        || { echo "kmc failed on the simulated k-mers; see ${OUT}/kmc_sim.log" >&2; exit 1; }
    rm -rf "${TMP}/kmc_sim" "${TMP}/sim.fa"
fi
N_SIM=$(count_db "${SIM_DB}")
echo "  simulated set: ${N_SIM}"
echo

# ---------------------------------------------------------------------------
# 2. The two halves of the assembly
# ---------------------------------------------------------------------------
for part in W noW; do
    db="${TMP}/${part}"
    [[ -s "${db}.kmc_pre" ]] && continue
    fa="${ROOT}/Assemblies/subsets/${ASSEMBLY}_${part}.fas.gz"
    echo "Counting ${part} ..."
    mkdir -p "${TMP}/kmc_${part}"
    kmc -k"${K}" -ci1 -cs255 -fm -t"${THREADS}" -m"${KMC_MEM}" \
        "${fa}" "${db}" "${TMP}/kmc_${part}" >"${OUT}/kmc_${part}.log" 2>&1 \
        || { echo "kmc failed on ${fa}; see ${OUT}/kmc_${part}.log" >&2; exit 1; }
    rm -rf "${TMP}/kmc_${part}"
done
echo "  W   : $(count_db "${TMP}/W") distinct ${K}-mers"
echo "  noW : $(count_db "${TMP}/noW") distinct ${K}-mers"
echo

# ---------------------------------------------------------------------------
# 3. The partition, as four disjoint sets
# ---------------------------------------------------------------------------
echo "Partitioning ..."
kmc_tools -t"${THREADS}" simple "${SIM_DB}" "${TMP}/W" intersect "${TMP}/inW" \
    >/dev/null 2>&1 || { echo "intersect with W failed" >&2; exit 1; }
kmc_tools -t"${THREADS}" simple "${SIM_DB}" "${TMP}/W" kmers_subtract "${TMP}/notW" \
    >/dev/null 2>&1 || { echo "subtract of W failed" >&2; exit 1; }

kmc_tools -t"${THREADS}" simple "${TMP}/inW" "${TMP}/noW" kmers_subtract "${TMP}/W_only" \
    >/dev/null 2>&1 || exit 1
kmc_tools -t"${THREADS}" simple "${TMP}/notW" "${TMP}/noW" intersect "${TMP}/rest_only" \
    >/dev/null 2>&1 || exit 1
kmc_tools -t"${THREADS}" simple "${TMP}/notW" "${TMP}/noW" kmers_subtract "${TMP}/neither" \
    >/dev/null 2>&1 || exit 1

N_INW=$(count_db "${TMP}/inW")
N_WONLY=$(count_db "${TMP}/W_only")
N_REST=$(count_db "${TMP}/rest_only")
N_NEITHER=$(count_db "${TMP}/neither")
N_BOTH=$(( N_INW - N_WONLY ))

{
    printf 'quantity\tcount\n'
    printf 'simulated_set\t%s\n'   "${N_SIM}"
    printf 'W_only\t%s\n'          "${N_WONLY}"
    printf 'W_and_rest\t%s\n'      "${N_BOTH}"
    printf 'rest_only\t%s\n'       "${N_REST}"
    printf 'neither\t%s\n'         "${N_NEITHER}"
} > "${OUT}/partition.tsv"

if (( N_NEITHER > 0 )); then
    kmc_tools -t"${THREADS}" transform "${TMP}/neither" dump "${OUT}/neither.kmers" \
        >/dev/null 2>&1 && echo "  wrote ${OUT}/neither.kmers"
fi

{
    echo
    echo "=============================================================="
    echo " ${ASSEMBLY} ${SIMULATOR}, simulated table against its own assembly"
    echo "=============================================================="
    echo
    awk -v t="${N_SIM}" -v a="${N_WONLY}" -v b="${N_BOTH}" \
        -v c="${N_REST}" -v d="${N_NEITHER}" '
      BEGIN {
        printf "  simulated set            %10d\n\n", t
        printf "  in the W only            %10d   %6.2f%%\n", a, 100*a/t
        printf "  in the W and elsewhere   %10d   %6.2f%%\n", b, 100*b/t
        printf "  outside the W only       %10d   %6.2f%%\n", c, 100*c/t
        printf "  in neither               %10d   %6.2f%%\n", d, 100*d/t
        printf "\n  sum %d against %d\n", a+b+c+d, t
      }'
    echo
    echo "=============================================================="
    echo " Verdict"
    echo "=============================================================="
    echo
    awk -v t="${N_SIM}" -v c="${N_REST}" -v d="${N_NEITHER}" '
      BEGIN {
        if (c > t/20)
            print "  The outside-the-W figure is large. The male subtraction in the\n" \
                  "  simulation is leaking assembly sequence into the table, and the\n" \
                  "  benchmark needs re-examining before anything is written up."
        else if (d > t/5)
            print "  Almost all of the non-W portion is in neither part of the\n" \
                  "  assembly, so it is simulated sequencing error that recurred\n" \
                  "  often enough to clear the count threshold rather than real\n" \
                  "  sequence. It inflates the table without implying the read\n" \
                  "  level results are wrong, but the table size should be quoted\n" \
                  "  after removing it, and the real comparison should be made on\n" \
                  "  the W_only portion."
        else
            print "  The table is largely W sequence and there is little to explain."
      }'
    echo
    echo "  Note that error artefacts and real sequence are separated here only"
    echo "  by whether the assembly contains them. A k-mer in neither part could"
    echo "  in principle be a real variant the assembly lacks, but these came"
    echo "  from reads simulated off that very assembly, so it cannot be."
} | tee "${OUT}/summary.txt"

echo
echo "Partition : ${OUT}/partition.tsv"
echo "Summary   : ${OUT}/summary.txt"
