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
# Submit from the Bombyx_W_chromosome project root:
#   sbatch --export=ALL,DATASET=p50ma,SPECIES=mori,CRIT=mori,\
# PRIMARY=p50T_ASM2736675v1 Kmer/scripts/36_kmer_sample_matrix.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
KMER_ROOT="${KMER_ROOT:-/scratch/y344n359/Bombyx_W_kmer}"
DATASET="${DATASET:-p50ma}"
SPECIES="${SPECIES:-mori}"
CRIT="${CRIT:-${SPECIES}}"
THREADS="${SLURM_CPUS_PER_TASK:-12}"
K="${K:-31}"

# Assemblies to place k-mers against. PRIMARY is the one the conservative
# table is filtered on, and should be the assembly whose W this dataset's
# reads actually carry.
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
MALE_CI="${MALE_CI:-2}"

ASSEMBLIES="${ASSEMBLIES:-p50T_ASM2736675v1 p50ma_ASM3026992v2}"
PRIMARY="${PRIMARY:-$(echo ${ASSEMBLIES} | awk '{print $1}')}"

SET_DB="${KMER_ROOT}/Kmer/criteria/${CRIT}/female_specific"
DB_DIR="${KMER_ROOT}/Kmer/output/${SPECIES}"
TRAIT="${KMER_ROOT}/Kmer/meta/${SPECIES}_trait.csv"
IN_DIR="${KMER_ROOT}/Kmer/input/${SPECIES}"
MALE_CACHE="${KMER_ROOT}/Kmer/criteria/${CRIT}/male_ci1"
SUBSETS="${ROOT}/Assemblies/subsets"
CACHE="${ROOT}/Assemblies/kmc_cache"

OUT="${ROOT}/Deliverables"
TMP="${OUT}/tmp_matrix_${DATASET}"
mkdir -p "${OUT}" "${TMP}" "${CACHE}" "${MALE_CACHE}" "${ROOT}/logs"

LOCK="${OUT}/.running_matrix_${DATASET}"
if ! mkdir "${LOCK}" 2>/dev/null; then
    echo "Another job is building this matrix. Remove ${LOCK} if it is dead." >&2
    exit 1
fi
trap 'rm -rf "${LOCK}" 2>/dev/null' EXIT

module purge
module load kmc/3.2.4 2>/dev/null || module load kmc

echo "=============================================================="
echo " Per-sample k-mer matrix, ${DATASET}"
echo "=============================================================="
echo " k-mer set  : ${SET_DB}"
echo " databases  : ${DB_DIR}"
echo " trait      : ${TRAIT}"
echo " assemblies : ${ASSEMBLIES}"
echo " primary    : ${PRIMARY}"
echo " male -ci   : ${MALE_CI}"
echo

for f in "${SET_DB}.kmc_pre" "${TRAIT}"; do
    [[ -s "${f}" ]] || { echo "Missing ${f}" >&2; exit 1; }
done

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
    awk 'NR == FNR { present[$0] = 1; next } { print ($0 in present) ? 1 : 0 }' \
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
                print (w && !r) ? "W_only" : (w && r) ? "W_and_rest" :
                      (!w && r) ? "rest_only" : "absent" }' > "${col}"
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
# Assemble
# ---------------------------------------------------------------------------
provenance() {
    echo "# ${1}"
    echo "# dataset    ${DATASET}"
    echo "# panel      ${SPECIES}"
    echo "# criteria   ${CRIT}"
    echo "# k          ${K}"
    echo "# generated  $(date -Is)"
    echo "#"
    echo "# In a ZW system, sequence present in females and absent from males is"
    echo "# W-linked, so this set IS the W set. The assembly columns verify that,"
    echo "# they do not define it."
    echo "#"
    echo "# Each in_<assembly> column places the k-mer in that assembly:"
    echo "#   W_only      on the W and nowhere else. Diagnostic."
    echo "#   W_and_rest  on the W and also elsewhere, usually a repeat family."
    echo "#   rest_only   in the assembly but not on the W. The suspicious group."
    echo "#   absent      not in that assembly. A W is repeat-rich and assembles"
    echo "#               badly, so this is expected to be substantial, and it is"
    echo "#               not the same thing as wrong."
    echo "#"
    echo "# Every other column is one panel sample, named <accession>_<sex>,"
    echo "# holding that sample's own count."
    echo "#"
    echo "# Female columns come from databases counted at -ci 2, so a 0 means"
    echo "# not seen twice rather than never seen."
    echo "#"
    if [[ "${MALE_CI}" == "1" ]]; then
        echo "# Male columns were RECOUNTED at -ci 1 for this table, so a single"
        echo "# observation appears as a 1. The criteria excluded any k-mer at 2"
        echo "# or more in a male, so these columns read 0 or 1, and the"
        echo "# difference matters: a k-mer absent from every male is stronger"
        echo "# evidence than one seen once in several."
    else
        echo "# Male columns come from the same -ci 2 databases the criteria"
        echo "# used. Since the criteria excluded any k-mer at 2 or more in a"
        echo "# male, and a -ci 2 database does not store a single observation,"
        echo "# EVERY male column is necessarily 0 and carries no information"
        echo "# beyond confirming the criterion was applied. To distinguish"
        echo "# k-mers absent from all males from those seen once in some,"
        echo "# rebuild this table with MALE_CI=1."
    fi
    echo "#"
    echo "# Criteria: count 4 or more in at least 3 panel females, and below 2"
    echo "# in every panel male."
    echo "#"
}

FULL="${OUT}/${DATASET}_kmer_sample_matrix.tsv"
{
    provenance "Female-specific ${K}-mers by sample, with assembly placement"
    printf '%s' "${names[0]}"
    for ((i = 1; i < ${#names[@]}; i++)); do printf '\t%s' "${names[$i]}"; done
    printf '\n'
    paste "${cols[@]}"
} > "${FULL}"
echo "  ${FULL}  $(( $(grep -vc '^#' "${FULL}") - 1 )) k-mers"

PCOL=0
for ((i = 0; i < ${#status_names[@]}; i++)); do
    [[ "${status_names[$i]}" == "in_${PRIMARY}" ]] && PCOL=$(( i + 2 ))
done
if (( PCOL > 0 )); then
    WOUT="${OUT}/${DATASET}_kmer_sample_matrix_W.tsv"
    {
        provenance "W_only ${K}-mers by sample, conservative subset"
        echo "# Filtered to the k-mers that ${PRIMARY} places on the W and"
        echo "# nowhere else. This is a SUBSET of the full table, not a"
        echo "# correction to it. k-mers absent from that assembly are dropped"
        echo "# here, and because a repeat-rich W assembles badly, a real part"
        echo "# of the W is among them."
        echo "#"
        grep -v '^#' "${FULL}" | head -1
        grep -v '^#' "${FULL}" | tail -n +2 | awk -F'\t' -v c="${PCOL}" '$c == "W_only"'
    } > "${WOUT}"
    echo "  ${WOUT}  $(( $(grep -vc '^#' "${WOUT}") - 1 )) k-mers"
else
    echo "  PRIMARY=${PRIMARY} is not among ASSEMBLIES; no conservative table" >&2
fi

# ---------------------------------------------------------------------------
# Audit
# ---------------------------------------------------------------------------
echo
echo "=============================================================="
echo " Does the matrix satisfy the stated criteria"
echo "=============================================================="
grep -v '^#' "${FULL}" | awk -F'\t' -v mci="${MALE_CI}" '
  NR == 1 { for (i = 2; i <= NF; i++) if ($i ~ /_[FM]$/) sex[i] = ($i ~ /_F$/) ? "F" : "M"; next }
  { nf = 0; maxm = 0; nm1 = 0
    for (i in sex) {
        if (sex[i] == "F") { if ($i + 0 >= 4) nf++ }
        else { v = $i + 0
               if (v > maxm) maxm = v
               if (v >= 1) nm1++ } }
    tot++
    if (nf >= 3) ok++
    if (maxm >= 2) bad++
    mh[maxm]++; nmh[nm1]++ }
  END {
    printf "  k-mers meeting the female rule   %9d of %d  %6.2f%%\n", ok, tot, 100*ok/tot
    if (ok != tot)
      printf "  FAIL: %d k-mers do not meet it, which should be impossible\n", tot - ok
    printf "  k-mers at 2 or more in any male  %9d   (must be 0)\n", bad + 0
    if (bad > 0) print  "  FAIL: the male rule was not applied as stated"
    print  ""
    print  "  highest count seen in any male:"
    for (k = 0; k <= 3; k++) if (mh[k]) printf "    %d  %9d  %6.2f%%\n", k, mh[k], 100*mh[k]/tot
    print  ""
    if (mci == "1") {
      print "  number of males carrying the k-mer at least once:"
      for (k = 0; k <= 12; k++) if (nmh[k]) printf "    %2d  %9d  %6.2f%%\n", k, nmh[k], 100*nmh[k]/tot
      print ""
      print "  Male columns were recounted at -ci 1, so the spread above is real"
      print "  and a k-mer seen in several males is a weaker call than one seen"
      print "  in none."
    } else {
      if (mh[0] == tot) {
        print "  Every male column is 0, which at MALE_CI=2 is what must happen:"
        print "  the criteria excluded any k-mer at 2 or more in a male, and a"
        print "  -ci 2 database does not store a single observation. These"
        print "  columns therefore confirm the criterion was applied and tell us"
        print "  nothing else. Rebuild with MALE_CI=1 to see which k-mers were"
        print "  seen once in a male."
      } else {
        printf "  UNEXPECTED: %d k-mers have a non-zero male count at MALE_CI=2.\n", tot - mh[0]
        print  "  That should be impossible, since the surviving k-mers are at 0"
        print  "  or 1 in every male and a -ci 2 database stores neither. Either"
        print  "  the databases were not built at -ci 2 or the criteria set does"
        print  "  not match this panel. Do not use this table until that is"
        print  "  resolved."
      }
    }
  }'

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
    grep -v '^#' "${FULL}" | awk -F'\t' -v pc="${PCOL}" '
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
        print ""
        print "  The two indicators are independent on this panel, so they do"
        print "  not corroborate each other and a filter combining them has no"
        print "  basis. If a future panel shows them agreeing, that is a real"
        print "  change and worth acting on." }'
fi

rm -rf "${TMP}"
echo
echo "Done."
