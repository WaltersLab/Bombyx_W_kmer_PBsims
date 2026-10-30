#!/bin/bash
#SBATCH --job-name=kmer_mtx
#SBATCH --cpus-per-task=12
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=logs/kmermtx_%j.out
#SBATCH --error=logs/kmermtx_%j.err
#
# 36_kmer_sample_matrix.sh
#
# Builds the per-sample k-mer table: every female-specific k-mer against every
# panel sample with that sample's own count, plus where each k-mer sits in
# each assembly.
#
# ---------------------------------------------------------------------------
# Why the assembly is a column and not a filter
#
# In a ZW system, sequence present in females and absent from males is
# W-linked. The female-specific set IS the W set. The assembly verifies that;
# it does not define it.
#
# This script used to emit a second table filtered to the k-mers an assembly
# places on the W. That was wrong. For mori the filter drops 209,263 of
# 1,144,328, and those are not errors: a W is repeat-rich and assembles badly,
# so k-mers missing from the assembly are exactly what you would expect to be
# missing. Presenting the filtered file as "the W k-mers" implies the
# remainder is wrong, and it is not.
#
# So each assembly now contributes a status column and nothing is discarded:
#
#   W_only       on the W and nowhere else in that assembly. Diagnostic.
#   W_and_rest   on the W and also elsewhere, usually a repeat family with
#                copies on the autosomes.
#   rest_only    in the assembly but not on the W. The genuinely suspicious
#                group: called female-specific by the panel, placed off the W
#                by the assembly. For mori this is 330 of 1,144,328.
#   absent       not in that assembly at all. Either unassembled W sequence or
#                sequence the assembly's individual does not carry.
#
# A table filtered to W_only is still written, because two tables were asked
# for, but it is labelled as the conservative subset rather than as the truth.
#
# ---------------------------------------------------------------------------
# How
#
# For each sample, intersect the female-specific set with that sample's
# database taking the right operand's counter, which is the sample's own
# count. For each assembly, intersect with that assembly's W and non-W k-mer
# databases to place each k-mer. Then join every column onto the master list.
#
# Joining rather than loading into memory keeps this linear: one pass over two
# sorted files per column, which matters because the mandarina set at a loose
# threshold runs to tens of millions of rows.
#
# The assembly databases are cached under Assemblies/kmc_cache/ and built on
# first use, so counting an assembly is paid once rather than per dataset.
#
# ---------------------------------------------------------------------------
# Output, under Deliverables/
#
#   <dataset>_kmer_sample_matrix.tsv     everything, with status columns
#   <dataset>_kmer_sample_matrix_W.tsv   filtered to W_only in PRIMARY
#
# Submit from the Bombyx_W_chromosome project root. DATASET, SPECIES, CRIT and
# MALE_CI are required; PRIMARY follows from DATASET:
#   sbatch --export=ALL,DATASET=p50ma,SPECIES=mori,CRIT=mori_f6,MALE_CI=1,\
# MALE_CACHE_FROM=mori_f3 Kmer/scripts/36_kmer_sample_matrix.sh
#
# Sets are named for their female rule: mori_f3, mori_f6, mandarina_7M_f6.
# mori_f3 predates that naming and lives in Kmer/criteria/mori; the name is
# mapped to that directory here, and CRIT=mori is accepted as the same set.
# Tables are written as <dataset>_<set>_kmer_sample_matrix{,_W}.tsv. A table
# delivered under its earlier name (p50T_kmer_sample_matrix.tsv for mori_f3)
# is found and compared against, so the renamed table is checked to hold the
# same rows.
#
# A table that already exists is replaced only if its rows are unchanged, so
# rerunning to correct the header text is safe; FORCE=1 overrides that.
#
set -uo pipefail

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
KMER_ROOT="${KMER_ROOT:-/scratch/y344n359/Bombyx_W_kmer}"
DATASET="${DATASET:?set DATASET=p50T or p50ma}"
SPECIES="${SPECIES:?set SPECIES=mori or mandarina, the panel the k-mer set came from}"
CRIT="${CRIT:?set CRIT to a k-mer set, e.g. mori_f3, mori_f6 or mandarina_7M_f6}"
set_dir() { case "$1" in mori|mori_f3) echo mori ;; *) echo "$1" ;; esac; }
set_name() { case "$1" in mori|mori_f3) echo mori_f3 ;; *) echo "$1" ;; esac; }
SET_DIR=$(set_dir "${CRIT}"); SET_NAME=$(set_name "${CRIT}")
THREADS="${SLURM_CPUS_PER_TASK:-12}"
K="${K:-31}"
[[ "${CRIT}" == "${SPECIES}" || "${CRIT}" == "${SPECIES}_"* ]] \
    || die "CRIT=${CRIT} does not belong to the ${SPECIES} panel"

# Assemblies to place k-mers against. PRIMARY is the one the conservative
# table is filtered on: the dataset's own assembly, which carries the W its
# reads have. The default used to be the first assembly listed, which is
# p50T's, whatever the dataset.
case "${DATASET}" in
    p50T)  DEFAULT_PRIMARY="p50T_ASM2736675v1" ;;
    p50ma) DEFAULT_PRIMARY="p50ma_ASM3026992v2" ;;
    *)     die "DATASET must be p50T or p50ma, got ${DATASET}" ;;
esac

# Counting threshold for the MALE columns of this matrix, which is a
# separate choice from the one the criteria used.
#
#   2  the default and what the criteria used. A surviving k-mer is at 0 or 1
#      in every male, and a -ci 2 database stores neither, so every male
#      column is necessarily 0. The columns then show only that the criterion
#      was applied. The audit at the end verifies this rather than asserting
#      it.
#
#   1  recounts each male at -ci 1 so a single observation shows as 1. This
#      makes the columns informative: "absent from all eleven males" and
#      "seen once in four of them" are different strengths of evidence and
#      the default cannot distinguish them. It costs a full recount of every
#      male library, so each one is counted, immediately intersected down to
#      this k-mer set, and the large database deleted, keeping peak disk to
#      one library at a time. The small intersections are cached, so this is
#      paid once per panel and criteria set.
#
# Required rather than defaulted, because the tables already delivered were
# built one way and a new table built the other way would not be comparable.
MALE_CI="${MALE_CI:?set MALE_CI=1 or 2; see above}"
[[ "${MALE_CI}" == "1" || "${MALE_CI}" == "2" ]] || die "MALE_CI must be 1 or 2"

# MALE_CACHE_FROM lets a set reuse the -ci 1 male intersections already made
# for another set from the same panel, instead of recounting every male. That
# is only valid if this set is contained in the other one: the cached file for
# a male holds his count for every k-mer of the other set, so it holds his
# count for every k-mer of this one. f4, f5 and f6 are each contained in f3
# by construction (same females, same males, stricter female requirement),
# and the containment is checked below rather than assumed. A borrowed cache
# is only read, never written.
MALE_CACHE_FROM="${MALE_CACHE_FROM:-}"

ASSEMBLIES="${ASSEMBLIES:-p50T_ASM2736675v1 p50ma_ASM3026992v2}"
PRIMARY="${PRIMARY:-${DEFAULT_PRIMARY}}"
[[ " ${ASSEMBLIES} " == *" ${PRIMARY} "* ]] || die "PRIMARY=${PRIMARY} is not among ASSEMBLIES"

CRIT_DIR="${KMER_ROOT}/Kmer/criteria/${SET_DIR}"
SET_DB="${CRIT_DIR}/female_specific"
DB_DIR="${KMER_ROOT}/Kmer/output/${SPECIES}"
TRAIT="${KMER_ROOT}/Kmer/meta/${SPECIES}_trait.csv"
IN_DIR="${KMER_ROOT}/Kmer/input/${SPECIES}"
if [[ -n "${MALE_CACHE_FROM}" ]]; then
    [[ "${MALE_CACHE_FROM}" == "${SPECIES}" || "${MALE_CACHE_FROM}" == "${SPECIES}_"* ]] \
        || die "MALE_CACHE_FROM=${MALE_CACHE_FROM} is not from the ${SPECIES} panel"
    MALE_CACHE="${KMER_ROOT}/Kmer/criteria/$(set_dir "${MALE_CACHE_FROM}")/male_ci1"
    SUPER_DB="${KMER_ROOT}/Kmer/criteria/$(set_dir "${MALE_CACHE_FROM}")/female_specific"
    [[ "$(set_dir "${MALE_CACHE_FROM}")" != "${SET_DIR}" ]] || die "MALE_CACHE_FROM names this same set; leave it unset"
    [[ -d "${MALE_CACHE}" ]] || die "no cache at ${MALE_CACHE}"
else
    MALE_CACHE="${CRIT_DIR}/male_ci1"
fi
SUBSETS="${ROOT}/Assemblies/subsets"
CACHE="${ROOT}/Assemblies/kmc_cache"

OUT="${ROOT}/Deliverables"

# LABEL names the outputs. It must carry the criteria set whenever that is not
# the mori one, otherwise a run with a different set silently overwrites the
# delivered table for the same dataset. Script 41 had exactly this fault and a
# mandarina run replaced a delivered FASTA with its own calls on 28 Oct; the
# mori runs keep the plain names they were delivered under.
#
# The working directory and the lock follow LABEL too. They used to follow the
# dataset alone, so a run that failed for one set left columns behind that the
# next run, for a different set on the same dataset, would have picked up.
LABEL="${DATASET}_${SET_NAME}"
OLD_LABEL="${DATASET}_${SET_DIR}"
[[ "${SET_DIR}" == "mori" ]] && OLD_LABEL="${DATASET}"
TMP="${OUT}/tmp_matrix_${LABEL}"

LOCK="${OUT}/.running_matrix_${LABEL}"
mkdir -p "${OUT}" "${ROOT}/logs"
if ! mkdir "${LOCK}" 2>/dev/null; then
    die "another job is building ${LABEL}: $(cat "${LOCK}/owner" 2>/dev/null || echo 'owner unknown').
       Remove ${LOCK} if it is dead."
fi
printf 'pid %s on %s, job %s, started %s\n' "$$" "$(hostname)" "${SLURM_JOB_ID:-none}" \
    "$(date '+%F %T')" > "${LOCK}/owner"
trap 'rm -rf "${LOCK}" 2>/dev/null' EXIT

# Columns a failed run left in TMP are picked up by the next run, which is only
# right if they were built the same way. What they depend on is recorded there,
# and a working directory recorded differently, or not at all, is cleared.
settings=$(printf 'MALE_CI=%s\nassemblies=%s\nset=%s\nmale cache=%s' "${MALE_CI}" "${ASSEMBLIES}" \
           "$(stat -c '%n %s %Y' "${SET_DB}.kmc_pre" "${SET_DB}.kmc_suf" 2>/dev/null | tr '\n' ' ')" "${MALE_CACHE}")
if [[ -d "${TMP}" && "$(cat "${TMP}/settings" 2>/dev/null)" != "${settings}" ]]; then
    echo " clearing ${TMP}, left by a run with other settings or an older version of this script"
    rm -rf "${TMP}"
fi
mkdir -p "${TMP}" "${CACHE}"
printf '%s\n' "${settings}" > "${TMP}/settings"
[[ -n "${MALE_CACHE_FROM}" ]] || mkdir -p "${MALE_CACHE}"

# The male cache belongs to the set, not the dataset, so p50T and p50ma jobs
# for one set share it. Two jobs filling it at once would write the same KMC
# files together, so only one may hold it; a job that borrows a cache only
# reads it and needs no hold.
CACHE_LOCK=""
if [[ "${MALE_CI}" == "1" && -z "${MALE_CACHE_FROM}" ]]; then
    CACHE_LOCK="${MALE_CACHE}.filling"
    if ! mkdir "${CACHE_LOCK}" 2>/dev/null; then
        die "another job is filling ${MALE_CACHE}: $(cat "${CACHE_LOCK}/owner" 2>/dev/null || echo 'owner unknown').
       Submit this one after it (--dependency=afterok:<job>), or remove ${CACHE_LOCK} if that job is dead."
    fi
    cp "${LOCK}/owner" "${CACHE_LOCK}/owner"
    trap 'rm -rf "${LOCK}" "${CACHE_LOCK}" 2>/dev/null' EXIT
fi

module purge
module load kmc/3.2.4 2>/dev/null || module load kmc

# The rule, read from the set's own operations file rather than restated, so
# the table cannot describe a different rule from the one that built it. The
# per-female minimum count is applied when each female is flattened and is not
# written to that file; 4 is 12_kmer_criteria.sh's default and every set in
# this project was built with it.
OPS="${CRIT_DIR}/ops_criteria.txt"
[[ -s "${OPS}" ]] || die "no ${OPS}: this set was not built by 12_kmer_criteria.sh"
FEM_MIN_COUNT="${FEM_MIN_COUNT:-4}"
read -r N_FEM N_MALE MIN_FEM MALE_RULE_CI <<<"$(awk '
    /^f[0-9]+ = / { f++ }
    /^m[0-9]+ = / { m++; if (match($0, /-ci[0-9]+$/)) mci = substr($0, RSTART + 3) }
    /^OUTPUT_PARAMS:/ { p = 1; next }
    p && /^-ci[0-9]+$/ { req = substr($0, 4) }
    END { print f + 0, m + 0, req + 0, mci + 0 }' "${OPS}")"
(( N_FEM > 0 && N_MALE > 0 && MIN_FEM > 0 && MALE_RULE_CI > 0 )) \
    || die "could not read the rule from ${OPS}"
if (( MIN_FEM == N_FEM )); then FEM_WORDS="all ${N_FEM} of ${N_FEM}"
else FEM_WORDS="at least ${MIN_FEM} of ${N_FEM}"; fi

echo "=============================================================="
echo " Per-sample k-mer matrix, ${LABEL}"
echo "=============================================================="
echo " k-mer set  : ${SET_DB}"
echo " rule       : count >= ${FEM_MIN_COUNT} in ${FEM_WORDS} females, < ${MALE_RULE_CI} in all ${N_MALE} males"
echo " databases  : ${DB_DIR}"
echo " trait      : ${TRAIT}"
echo " assemblies : ${ASSEMBLIES}"
echo " primary    : ${PRIMARY}"
echo " male -ci   : ${MALE_CI}"
[[ "${MALE_CI}" == "1" ]] && echo " male cache : ${MALE_CACHE}${MALE_CACHE_FROM:+  (borrowed from ${MALE_CACHE_FROM}, read only)}"
echo " outputs    : ${OUT}/${LABEL}_kmer_sample_matrix{,_W}.tsv"
echo

for f in "${SET_DB}.kmc_pre" "${TRAIT}"; do
    [[ -s "${f}" ]] || die "missing ${f}"
done
tr_f=$(awk -F, 'NR > 1 && $2 == "F"' "${TRAIT}" | wc -l)
tr_m=$(awk -F, 'NR > 1 && $2 == "M"' "${TRAIT}" | wc -l)
(( tr_f == N_FEM && tr_m == N_MALE )) \
    || die "${TRAIT} lists ${tr_f} females and ${tr_m} males, but ${SET_NAME} was built from ${N_FEM} and ${N_MALE}"

# A borrowed cache is only valid if every k-mer of this set is in the set the
# cache was made for.
if [[ -n "${MALE_CACHE_FROM}" && "${MALE_CI}" == "1" ]]; then
    [[ -s "${SUPER_DB}.kmc_pre" ]] || die "no ${SUPER_DB}"
    kmc_tools -t"${THREADS}" simple "${SET_DB}" "${SUPER_DB}" kmers_subtract "${TMP}/not_in_super" \
        >/dev/null 2>&1 || die "containment check failed to run"
    kmc_tools -t"${THREADS}" transform "${TMP}/not_in_super" histogram "${TMP}/not_in_super.hist" \
        -cx1000000 >/dev/null 2>&1 || die "containment check failed to count"
    outside=$(awk '{ s += $2 } END { print s + 0 }' "${TMP}/not_in_super.hist")
    rm -f "${TMP}/not_in_super".*
    (( outside == 0 )) || die "${outside} k-mers of ${SET_NAME} are not in ${MALE_CACHE_FROM}; its cache cannot be used"
    echo " containment: every k-mer of ${SET_NAME} is in ${MALE_CACHE_FROM}, so its male cache applies"
    echo
fi

# ---------------------------------------------------------------------------
# The master key list, sorted
# ---------------------------------------------------------------------------
MASTER="${TMP}/master.keys"
if [[ ! -s "${MASTER}" ]]; then
    echo "Dumping the k-mer set ..."
    kmc_tools -t"${THREADS}" transform "${SET_DB}" dump "${TMP}/set.txt" \
        >/dev/null 2>&1 || { echo "dump failed" >&2; exit 1; }
    LC_ALL=C sort -k1,1 "${TMP}/set.txt" | cut -f1 > "${MASTER}"
    rm -f "${TMP}/set.txt"
fi
N=$(wc -l < "${MASTER}")
echo "  ${N} k-mers"
echo

# ---------------------------------------------------------------------------
# A cached k-mer database per assembly part, built once
# ---------------------------------------------------------------------------
build_cache() {
    local asm="$1" part="$2" fa db t rc
    fa="${SUBSETS}/${asm}_${part}.fas.gz"
    db="${CACHE}/${asm}_${part}"
    [[ -s "${db}.kmc_pre" ]] && return 0
    [[ -s "${fa}" ]] || { echo "  missing ${fa}" >&2; return 1; }
    echo "  counting ${K}-mers in ${asm} ${part}, first use then cached"
    t="${CACHE}/tmp_$$_${asm}_${part}"
    mkdir -p "${t}"
    kmc -k"${K}" -ci1 -t"${THREADS}" -m64 -fm "${fa}" "${db}" "${t}" \
        >"${CACHE}/${asm}_${part}.kmc.log" 2>&1
    rc=$?
    rm -rf "${t}"
    (( rc == 0 )) || { echo "  kmc failed on ${asm} ${part}, see the log" >&2; return 1; }
    return 0
}

# flag_against <db> <outfile>: a 1/0 column over MASTER, 1 where the k-mer
# is present in <db>. comm rather than join, so there is no -o portability
# question and the length is guaranteed by construction.
flag_against() {
    local db="$1" out="$2"
    kmc_tools -t"${THREADS}" simple "${SET_DB}" "${db}" -ci1 \
              intersect "${TMP}/hit" >/dev/null 2>&1 || return 1
    kmc_tools -t"${THREADS}" transform "${TMP}/hit" dump "${TMP}/hit.txt" \
        >/dev/null 2>&1 || return 1
    LC_ALL=C sort -k1,1 "${TMP}/hit.txt" | cut -f1 > "${TMP}/hit.keys"
    rm -f "${TMP}/hit.txt" "${TMP}/hit".kmc_*
    LC_ALL=C comm -12 "${MASTER}" "${TMP}/hit.keys" > "${TMP}/hit.both"
    # FILENAME rather than NR == FNR: when nothing matched, hit.both is empty,
    # NR == FNR is then true throughout MASTER, and the column came out empty.
    awk 'FILENAME == ARGV[1] { present[$0] = 1; next } { print ($0 in present) ? 1 : 0 }' \
        "${TMP}/hit.both" "${MASTER}" > "${out}"
    rm -f "${TMP}/hit.keys" "${TMP}/hit.both"
    return 0
}

echo "Placing k-mers in each assembly ..."
status_cols=()
status_names=()
for asm in ${ASSEMBLIES}; do
    col="${TMP}/status_${asm}.col"
    if [[ ! -s "${col}" ]]; then
        build_cache "${asm}" W   || exit 1
        build_cache "${asm}" noW || exit 1
        flag_against "${CACHE}/${asm}_W"   "${TMP}/${asm}.fW" \
            || { echo "  intersect against the W failed for ${asm}" >&2; exit 1; }
        flag_against "${CACHE}/${asm}_noW" "${TMP}/${asm}.fR" \
            || { echo "  intersect against the rest failed for ${asm}" >&2; exit 1; }
        for g in fW fR; do
            if (( $(wc -l < "${TMP}/${asm}.${g}") != N )); then
                echo "  flag column ${g} for ${asm} is the wrong length" >&2; exit 1
            fi
        done
        paste "${TMP}/${asm}.fW" "${TMP}/${asm}.fR" \
          | awk -F'\t' '{
                w = ($1 + 0 > 0); r = ($2 + 0 > 0)
                if (w && !r) s = "W_only"; else if (w && r) s = "W_and_rest"
                else if (r) s = "rest_only"; else s = "absent"
                print s }' > "${col}"
        rm -f "${TMP}/${asm}.fW" "${TMP}/${asm}.fR"
    fi
    (( $(wc -l < "${col}") == N )) \
        || { echo "  status column for ${asm} is the wrong length" >&2; exit 1; }
    status_cols+=("${col}")
    status_names+=("in_${asm}")
    awk -v a="${asm}" '{c[$1]++} END {
        printf "  %-22s", a
        split("W_only W_and_rest rest_only absent", k, " ")
        for (i = 1; i <= 4; i++) printf " %s=%d", k[i], c[k[i]] + 0
        print "" }' "${col}"
done
echo

# ---------------------------------------------------------------------------
# One count column per sample
# ---------------------------------------------------------------------------
cols=("${MASTER}" "${status_cols[@]}")
names=("kmer" "${status_names[@]}")

while IFS=, read -r id trait; do
    [[ "${id}" == "id" ]] && continue
    acc="${id%.fastq.gz}"
    db="${DB_DIR}/${id}"
    col="${TMP}/${acc}.col"

    # A male column at MALE_CI=1 comes from a dedicated recount, cached as a
    # small intersection so the expensive part happens once.
    if [[ "${trait}" == "M" && "${MALE_CI}" == "1" && ! -s "${col}" ]]; then
        hit="${MALE_CACHE}/${acc}"
        if [[ ! -s "${hit}.kmc_pre" && -n "${MALE_CACHE_FROM}" ]]; then
            die "the borrowed cache ${MALE_CACHE} has no entry for ${acc}"
        fi
        if [[ ! -s "${hit}.kmc_pre" ]]; then
            raw="${IN_DIR}/${id}"
            if [[ ! -s "${raw}" ]]; then
                echo "  no reads at ${raw}; cannot recount ${acc} at -ci 1" >&2
                exit 1
            fi
            echo "  ${acc} (M) recounting at -ci 1, then discarding the database"
            bigdb="${TMP}/ci1_${acc}"
            bigtmp="${TMP}/ci1_${acc}_tmp"; mkdir -p "${bigtmp}"
            kmc -k"${K}" -ci1 -cs10000 -t"${THREADS}" -m64 \
                "${raw}" "${bigdb}" "${bigtmp}" \
                >"${TMP}/ci1_${acc}.log" 2>&1
            rc=$?
            rm -rf "${bigtmp}"
            (( rc == 0 )) || { echo "   kmc failed, see ${TMP}/ci1_${acc}.log" >&2; exit 1; }
            kmc_tools -t"${THREADS}" simple "${SET_DB}" "${bigdb}" -ci1 \
                      intersect "${hit}" -ocright >/dev/null 2>&1 \
                || { echo "   intersect failed for ${acc}" >&2; exit 1; }
            rm -f "${bigdb}".kmc_*
        fi
        kmc_tools -t"${THREADS}" transform "${hit}" dump "${TMP}/${acc}.raw" \
            >/dev/null 2>&1 || exit 1
        LC_ALL=C sort -k1,1 "${TMP}/${acc}.raw" > "${TMP}/${acc}.srt"
        LC_ALL=C join -t$'\t' -a1 -e 0 -o 0,2.2 "${MASTER}" "${TMP}/${acc}.srt" \
          | cut -f2 > "${col}"
        rm -f "${TMP}/${acc}.raw" "${TMP}/${acc}.srt"
    fi

    if [[ ! -s "${col}" ]]; then
        if [[ ! -s "${db}.kmc_pre" ]]; then
            echo "  no database for ${acc}, filling zeros" >&2
            awk '{print 0}' "${MASTER}" > "${col}"
        else
            echo "  ${acc} (${trait}) ..."
            kmc_tools -t"${THREADS}" simple "${SET_DB}" "${db}" -ci1 \
                      intersect "${TMP}/${acc}.db" -ocright >/dev/null 2>&1 \
                || { echo "   intersect failed for ${acc}" >&2; exit 1; }
            kmc_tools -t"${THREADS}" transform "${TMP}/${acc}.db" dump "${TMP}/${acc}.raw" \
                >/dev/null 2>&1 || exit 1
            LC_ALL=C sort -k1,1 "${TMP}/${acc}.raw" > "${TMP}/${acc}.srt"
            LC_ALL=C join -t$'\t' -a1 -e 0 -o 2.2 "${MASTER}" "${TMP}/${acc}.srt" \
                > "${col}" 2>/dev/null
            if (( $(wc -l < "${col}") != N )); then
                LC_ALL=C join -t$'\t' -a1 -e 0 -o 0,2.2 "${MASTER}" "${TMP}/${acc}.srt" \
                  | cut -f2 > "${col}"
            fi
            rm -f "${TMP}/${acc}.raw" "${TMP}/${acc}.srt" "${TMP}/${acc}.db".kmc_*
        fi
    fi
    if (( $(wc -l < "${col}") != N )); then
        echo "  column for ${acc} has $(wc -l < "${col}") rows, expected ${N}" >&2
        exit 1
    fi
    cols+=("${col}")
    names+=("${acc}_${trait}")
done < "${TRAIT}"

echo
echo "  ${#cols[@]} columns: the k-mer, ${#status_names[@]} assembly columns, the rest samples"
echo

# ---------------------------------------------------------------------------
# Assemble, audit, then put in place
#
# The rows are built and audited before anything is written under Deliverables,
# so a table that fails its own criteria never replaces one that passed. Each
# table carries a checksum over its rows (every line not starting with #), and
# an existing table is only replaced if its rows are identical, which is what
# makes rerunning to correct the header text safe.
# ---------------------------------------------------------------------------
fmt_int() { echo "$1" | sed ':a;s/\B[0-9]\{3\}\>/,&/;ta'; }

provenance() {
    echo "# ${1}"
    echo "# dataset    ${DATASET} (rows placed against each assembly below; the"
    echo "#            conservative table is filtered on ${PRIMARY})"
    echo "# panel      ${SPECIES}, ${N_FEM} females and ${N_MALE} males"
    echo "# k-mer set  ${SET_NAME}"
    echo "# k          ${K}"
    echo "# generated  $(date -Is)"
    echo "# rows md5   ${2}"
    echo "#            over every line not starting with #. Two runs from the"
    echo "#            same inputs give the same value."
    echo "#"
    echo "# Criteria: seen at least ${FEM_MIN_COUNT} times in ${FEM_WORDS} panel females,"
    echo "# and fewer than ${MALE_RULE_CI} times in every one of the ${N_MALE} panel males."
    echo "#"
    echo "# In a ZW system the W is carried only by females, so sequence found in"
    echo "# females and not in males is candidate W sequence. The assembly columns"
    echo "# record where each k-mer sits; they were not used to select it."
    echo "#"
    echo "# Each in_<assembly> column places the k-mer in that assembly:"
    echo "#   W_only      on the W and nowhere else in that assembly."
    echo "#   W_and_rest  on the W and also elsewhere, usually a repeat family."
    echo "#   rest_only   in the assembly but not on the W."
    echo "#   absent      not in that assembly. The assembled W is incomplete, so"
    echo "#               W sequence the assembly lacks is counted here."
    echo "#"
    echo "# Every other column is one panel sample, named <accession>_<sex>,"
    echo "# holding that sample's own count."
    echo "#"
    echo "# Female columns come from databases counted at -ci 2, so a 0 means"
    echo "# not seen twice rather than never seen."
    echo "#"
    if [[ "${MALE_CI}" == "1" ]]; then
        echo "# Male columns were recounted at -ci 1 for this table, so a single"
        echo "# observation appears as a 1. The criteria excluded any k-mer seen"
        echo "# ${MALE_RULE_CI} or more times in a male, so these columns read 0 or 1, and a"
        echo "# k-mer absent from every male is stronger evidence than one seen"
        echo "# once in several."
    else
        echo "# Male columns come from the same -ci 2 databases the criteria used,"
        echo "# which do not store a single observation, so every male column is"
        echo "# 0 and only confirms that the criterion was applied."
    fi
    echo "#"
}

FULL="${OUT}/${LABEL}_kmer_sample_matrix.tsv"
WOUT="${OUT}/${LABEL}_kmer_sample_matrix_W.tsv"

{
    printf '%s' "${names[0]}"
    for ((i = 1; i < ${#names[@]}; i++)); do printf '\t%s' "${names[$i]}"; done
    printf '\n'
    paste "${cols[@]}"
} > "${TMP}/full.rows"
nrow=$(( $(wc -l < "${TMP}/full.rows") - 1 ))
(( nrow == N )) || die "assembled ${nrow} rows, expected ${N}"

PCOL=0
for ((i = 0; i < ${#status_names[@]}; i++)); do
    [[ "${status_names[$i]}" == "in_${PRIMARY}" ]] && PCOL=$(( i + 2 ))
done
(( PCOL > 0 )) || die "no in_${PRIMARY} column"
{
    head -1 "${TMP}/full.rows"
    tail -n +2 "${TMP}/full.rows" | awk -F'\t' -v c="${PCOL}" '$c == "W_only"'
} > "${TMP}/w.rows"

# ---------------------------------------------------------------------------
# Audit: the rows must satisfy the rule the header states, checked against the
# per-sample counts in the rows themselves. Any failure stops the script before
# a table is written.
# ---------------------------------------------------------------------------
echo
echo "=============================================================="
echo " Does the matrix satisfy the stated criteria"
echo "=============================================================="
awk -F'\t' -v mci="${MALE_CI}" -v fmin="${FEM_MIN_COUNT}" -v need="${MIN_FEM}" \
    -v mrule="${MALE_RULE_CI}" -v nfem="${N_FEM}" -v nmale="${N_MALE}" '
  NR == 1 { for (i = 2; i <= NF; i++) if ($i ~ /_[FM]$/) { sex[i] = ($i ~ /_F$/) ? "F" : "M"; if (sex[i] == "F") cf++; else cm++ }
            if (cf != nfem || cm != nmale) { printf "  FAIL: %d female and %d male columns, expected %d and %d\n", cf, cm, nfem, nmale; failed = 1 }
            next }
  { nf = 0; maxm = 0; nm1 = 0
    for (i in sex) {
        if (sex[i] == "F") { if ($i + 0 >= fmin) nf++ }
        else { v = $i + 0
               if (v > maxm) maxm = v
               if (v >= 1) nm1++ } }
    tot++
    if (nf >= need) ok++
    if (maxm >= mrule) bad++
    mh[maxm]++; nmh[nm1]++ }
  END {
    printf "  k-mers meeting the female rule (>= %d in >= %d of %d)  %9d of %d\n", fmin, need, nfem, ok, tot
    if (ok != tot) { printf "  FAIL: %d k-mers do not meet it\n", tot - ok; failed = 1 }
    printf "  k-mers at %d or more in any male  %9d   (must be 0)\n", mrule, bad + 0
    if (bad > 0) { print "  FAIL: the male rule was not applied as stated"; failed = 1 }
    print  ""
    print  "  highest count seen in any male:"
    for (k = 0; k <= 3; k++) if (mh[k]) printf "    %d  %9d  %6.2f%%\n", k, mh[k], 100*mh[k]/tot
    if (mci == "1") {
      print ""
      print "  number of males carrying the k-mer at least once:"
      for (k = 0; k <= nmale; k++) if (nmh[k]) printf "    %2d  %9d  %6.2f%%\n", k, nmh[k], 100*nmh[k]/tot
    } else if (mh[0] != tot) {
      printf "  FAIL: %d k-mers have a non-zero male count at MALE_CI=2, which a -ci 2\n", tot - mh[0]
      print  "  database cannot produce"
      failed = 1
    }
    exit failed ? 1 : 0
  }' "${TMP}/full.rows" || die "the audit failed; no table was written"

# ---------------------------------------------------------------------------
# Write, replacing an existing table only if its rows are unchanged
# ---------------------------------------------------------------------------
# md5 over every column except the male ones (headers ending _M), and the
# largest value in the male ones. A table whose male columns came from the -ci 2
# databases holds only zeros there, so recounting them at -ci 1 changes those
# columns and nothing else; these two measures are how that is told apart from
# any other difference.
nonmale_md5() {
    grep -v '^#' "$1" | awk -F'\t' '
        NR == 1 { for (i = 1; i <= NF; i++) if ($i !~ /_M$/) keep[++n] = i }
        { s = $keep[1]; for (j = 2; j <= n; j++) s = s "\t" $keep[j]; print s }' \
      | md5sum | awk '{ print $1 }'
}
male_max() {
    grep -v '^#' "$1" | awk -F'\t' '
        NR == 1 { for (i = 1; i <= NF; i++) if ($i ~ /_M$/) m[++n] = i; next }
        { for (j = 1; j <= n; j++) if ($m[j] + 0 > x) x = $m[j] + 0 }
        END { print x + 0 }'
}

put_table() {
    local rows="$1" dst="$2" title="$3" extra="$4" legacy="$5" md5 old prev=""
    md5=$(md5sum < "${rows}" | awk '{ print $1 }')
    if [[ -s "${dst}" ]]; then prev="${dst}"
    elif [[ -n "${legacy}" && -s "${legacy}" ]]; then prev="${legacy}"; fi
    if [[ -n "${prev}" ]]; then
        old=$(grep -v '^#' "${prev}" | md5sum | awk '{ print $1 }')
        if [[ "${old}" == "${md5}" ]]; then
            echo "  ${dst##*/}: rows identical to ${prev##*/}; only the header changed"
        elif [[ "${MALE_CI}" == "1" && "$(male_max "${prev}")" == "0" \
                && "$(nonmale_md5 "${prev}")" == "$(nonmale_md5 "${rows}")" ]]; then
            echo "  ${dst##*/}: differs from ${prev##*/} in the male columns only. Those"
            echo "    came from the -ci 2 databases and were all 0; they are now recounted"
            echo "    at -ci 1. Every k-mer, placement and female count is unchanged."
        elif [[ "${FORCE:-0}" == "1" ]]; then
            echo "  WARNING: ${dst##*/}: rows differ from ${prev##*/} (FORCE=1 given)" >&2
        else
            cp "${rows}" "${OUT}/$(basename "${dst}" .tsv).rows.new"
            die "the rows differ from those in ${prev} (old ${old}, new ${md5}).
       The new rows are in ${OUT}/$(basename "${dst}" .tsv).rows.new. Set FORCE=1 to replace."
        fi
    else
        echo "  ${dst##*/}: no earlier table for ${DATASET}, ${SET_NAME}; this is a new one"
    fi
    { provenance "${title}" "${md5}"; printf '%s' "${extra}"; cat "${rows}"; } > "${dst}.part"
    [[ "$(grep -v '^#' "${dst}.part" | md5sum | awk '{ print $1 }')" == "${md5}" ]] \
        || die "${dst}: rows changed while writing"
    mv "${dst}.part" "${dst}"
    rm -f "${OUT}/$(basename "${dst}" .tsv).rows.new"
    echo "  ${dst}  $(fmt_int $(( $(wc -l < "${rows}") - 1 ))) k-mers, rows md5 ${md5}"
}

echo
put_table "${TMP}/full.rows" "${FULL}" \
    "Female-specific ${K}-mers by sample, with assembly placement" "" \
    "${OUT}/${OLD_LABEL}_kmer_sample_matrix.tsv"
put_table "${TMP}/w.rows" "${WOUT}" \
    "W_only ${K}-mers by sample, conservative subset" \
    "# Filtered to the k-mers that ${PRIMARY} places on its W and nowhere
# else. This is a subset of the full table, not a correction to it: k-mers
# absent from that assembly are dropped here, and because the assembled W is
# incomplete, real W sequence is among them.
#
" "${OUT}/${OLD_LABEL}_kmer_sample_matrix_W.tsv"

# ---------------------------------------------------------------------------
# Are the two false-positive indicators measuring the same thing
#
# Two things independently suggest a k-mer is not W: how many males carry it
# at all, and where the assembly places it. They rest on different evidence,
# so this cross-tabulation says whether they agree.
#
# It is here rather than in a notebook because it is what justifies keeping
# the "absent" group in the table. If k-mers missing from the assembly were
# error, they should show a different male-count profile from the k-mers the
# assembly confirms on the W. On the mori panel they do not: W_only runs
# 83.2 / 11.3 / 4.5 / 0.9 per cent across 0, 1, 2-3 and 4+ males, and absent
# runs 83.5 / 10.7 / 4.8 / 1.1. Indistinguishable, which is what unassembled
# W sequence should look like and not what error should look like.
#
# Regenerated with every table so the argument can be checked rather than
# taken from a previous run's notes.
# ---------------------------------------------------------------------------
if [[ "${MALE_CI}" == "1" && "${PCOL}" -gt 0 ]]; then
    echo
    echo "=============================================================="
    echo " Male count against assembly placement, ${PRIMARY}"
    echo "=============================================================="
    awk -F'\t' -v pc="${PCOL}" '
      NR == 1 { for (i = 2; i <= NF; i++) if ($i ~ /_M$/) male[i] = 1; next }
      { n = 0; for (i in male) if ($i + 0 >= 1) n++
        b = (n == 0) ? 1 : (n == 1) ? 2 : (n <= 3) ? 3 : 4
        c[$pc, b]++; tot[$pc]++ }
      END {
        printf "  %-12s %9s %9s %9s %9s %11s\n", "placement", "0 males", "1", "2-3", "4+", "total"
        split("W_only W_and_rest rest_only absent", s, " ")
        for (j = 1; j <= 4; j++) {
          t = tot[s[j]] + 0
          printf "  %-12s", s[j]
          for (k = 1; k <= 4; k++)
            if (t > 0) printf " %8.1f%%", 100 * (c[s[j], k] + 0) / t
            else       printf " %9s", "-"
          printf " %11d\n", t }
        print ""
        print "  Rows with similar profiles are not being distinguished by male"
        print "  count. In particular, if W_only and absent match, then the"
        print "  k-mers missing from the assembly behave like the confirmed W"
        print "  ones by an independent measure, and dropping them would remove"
        print "  real W sequence rather than error."
        }' "${TMP}/full.rows"
fi

rm -rf "${TMP}"
echo
echo "Done."
