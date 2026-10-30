#!/bin/bash
#SBATCH --job-name=panel_sum
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=2:00:00
#SBATCH --output=logs/panelsum_%j.out
#SBATCH --error=logs/panelsum_%j.err
#
# 16_panel_summary.sh
#
# One table describing both Illumina panels: a summary block, then a row per
# library. Everything is read from files the pipeline already wrote, so this
# can be regenerated whenever a set is rebuilt and never needs editing.
#
# ---------------------------------------------------------------------------
# What it is for
#
# The headline numbers for the two panels are not comparable as they stand,
# because the B. mori set uses the original rule (a k-mer in at least three of
# the six females) and the delivered B. mandarina set uses a stricter one (all
# six). Quoting 1,144,328 against 532,912 without saying so invites the reading
# that the wild panel yielded less sequence, which is the opposite of what
# happened: each wild female carries more distinct k-mers than each inbred one,
# and it is the intersection that is smaller.
#
# So this table gives the set size at every female threshold for both panels,
# the pool each was drawn from, and the per-library counts the spread is
# visible in.
#
# ---------------------------------------------------------------------------
# The per-library k-mer counts
#
# Taken from each library's own KMC database, counted at the same minimum of 4
# observations the criteria used, so a female's number here should reproduce
# the one the criteria step recorded. The script checks that it does.
#
# Males are counted too. If the spread across males matches the spread across
# females then it is a property of the panel rather than of how the females
# were chosen, which is worth being able to say.
#
#   bash 16_panel_summary.sh                       # writes and prints
#   OUT=/path/panels.tsv bash 16_panel_summary.sh  # elsewhere
#
# ---------------------------------------------------------------------------
# Changed on 29 Oct, in place
#
# Two B. mori sets are now delivered, mori_f3 (at least 3 of 6 females) and
# mori_f6 (all 6), beside the B. mandarina set mandarina_7M_f6. So:
#
#   The delivered_rule and delivered_set rows list every delivered set. The
#   delivered_set_kmers, delivered_W_only_* and delivered_not_in_* rows, which
#   could only hold one set per panel, are replaced by not_in_<assembly>_f3..f6
#   rows beside the W_only ones, so every number is given under every rule.
#
#   A RESULTS block follows the per-library one: a row for every delivered
#   FASTA, with recall and precision under each simulator in separate columns
#   and the real reads called. Its rows are found from the delivered files
#   themselves, and each is checked against its read-name list and against the
#   threshold written in its headers.
#
#   The last per-library column was headed Median Depth, the name in Jamie's
#   Table S, but holds the mean autosomal depth that mosdepth reports. It is now
#   headed Mean Depth.
#
set -uo pipefail

KMER_ROOT="${KMER_ROOT:-/scratch/y344n359/Bombyx_W_kmer}"
CRIT_DIR="${CRIT_DIR:-${KMER_ROOT}/Kmer/criteria}"
DB_DIR="${DB_DIR:-${KMER_ROOT}/Kmer/output}"
VALID="${VALID:-${KMER_ROOT}/Validation/validated.tsv}"
SEXCALLS="${SEXCALLS:-${KMER_ROOT}/Validation/sex_calls.tsv}"
AUDIT="${AUDIT:-${KMER_ROOT}/Taxon/taxon_audit.tsv}"
OUT="${OUT:-${KMER_ROOT}/Deliverables/panel_summary.tsv}"
CHROM_ROOT="${CHROM_ROOT:-/scratch/y344n359/Bombyx_W_chromosome}"
CALLS_DIR="${CALLS_DIR:-${CHROM_ROOT}/Deliverables}"       # the delivered FASTAs, as 41 wrote them
SIM_DIR="${SIM_DIR:-${CHROM_ROOT}/Simulation/partition}"   # the simulated sweeps, as 44 wrote them
CACHE="${CACHE:-${KMER_ROOT}/Kmer/criteria/.kmer_counts}"
MIN_COUNT="${MIN_COUNT:-4}"

# The counter ceiling for the histogram. kmc_tools transform histogram has a
# low default and silently omits every k-mer above it, which are the high-copy
# repeats. That made every library's count short by 0.006 to 0.016%, always in
# the same direction, and the verification at the end of this script is what
# caught it. Raising it to a million recovers the criteria step's figures
# exactly. The cache filenames carry this value, so changing it invalidates
# the cache rather than silently reusing counts made under a different ceiling.
MAX_COUNT="${MAX_COUNT:-1000000}"

# Which criteria directory holds each panel's set at each female threshold.
# The names are historical: the delivered mori set predates the ladder and the
# mandarina ladder carries the male count in its name.
declare -A SET_mori=( [3]=mori [4]=mori_f4 [5]=mori_f5 [6]=mori_f6 )
declare -A SET_mandarina=( [3]=mandarina [4]=mandarina_7M_f4
                           [5]=mandarina_7M_f5 [6]=mandarina_7M_f6 )
# The names the sets are delivered under. mori_f3 lives in criteria/mori.
declare -A NAME_mori=( [3]=mori_f3 [4]=mori_f4 [5]=mori_f5 [6]=mori_f6 )
declare -A NAME_mandarina=( [3]=mandarina [4]=mandarina_7M_f4
                            [5]=mandarina_7M_f5 [6]=mandarina_7M_f6 )
DELIVERED_mori="3 6"
DELIVERED_mandarina="6"

mkdir -p "$(dirname "${OUT}")" "${CACHE}"

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
have() { [[ -s "$1" ]]; }

module purge 2>/dev/null || true
module load kmc/3.2.4 2>/dev/null || module load kmc 2>/dev/null || true

[[ -s "${VALID}" ]] || die "no ${VALID}"

# --------------------------------------------------------------- helpers

# A value from a criteria counts.tsv, by its label.
count_of() {
    local dir="$1" label="$2"
    local f="${CRIT_DIR}/${dir}/counts.tsv"
    have "${f}" || { printf 'NA'; return; }
    awk -F'\t' -v l="${label}" '$1 == l { print $2; found = 1; exit }
                                END { if (!found) print "NA" }' "${f}"
}

# The pool line, whose label embeds the threshold that was used.
pool_of() {
    local dir="$1"
    local f="${CRIT_DIR}/${dir}/counts.tsv"
    have "${f}" || { printf 'NA'; return; }
    awk -F'\t' '$1 ~ /^in_[0-9]+_or_more_females$/ { print $2; found = 1; exit }
                END { if (!found) print "NA" }' "${f}"
}

# A column of a set's placement against a named assembly. The summary table
# is: assembly, W_bp, W_only, W_and_rest, rest_only, neither, total.
place_of() {
    local dir="$1" asm="$2" col="${3:-3}"
    local f="${CRIT_DIR}/${dir}/W_validation/summary.txt"
    have "${f}" || { printf 'NA'; return; }
    awk -v a="${asm}" -v c="${col}" '$1 ~ "^" a { print $c; found = 1; exit }
                                     END { if (!found) print "NA" }' "${f}"
}
w_only_of() { place_of "$1" "$2" 3; }

# Distinct k-mers in a library's own database at >= MIN_COUNT. Cached: a
# histogram is cheap but not free and these never change.
kmers_of() {
    local species="$1" acc="$2"
    local c="${CACHE}/${species}.${acc}.ci${MIN_COUNT}.cx${MAX_COUNT}"
    if have "${c}"; then cat "${c}"; return; fi
    local db="${DB_DIR}/${species}/${acc}.fastq.gz"
    have "${db}.kmc_pre" || { printf 'NA'; return; }
    local h="${CACHE}/${species}.${acc}.cx${MAX_COUNT}.hist"
    have "${h}" || kmc_tools transform "${db}" histogram "${h}" -cx"${MAX_COUNT}" \
        >/dev/null 2>&1 || { printf 'NA'; return; }
    awk -v m="${MIN_COUNT}" '$1 >= m { n += $2 } END { print n + 0 }' "${h}" \
      | tee "${c}"
}

# F, M and X are how the sexing step records a call. Jamie's Table S spells
# them out, so this table does too and can be pasted in as it stands.
sexword() {
    case "${1:-}" in
        F) printf 'Female'  ;;
        M) printf 'Male'    ;;
        X) printf 'Unknown' ;;
        "") printf 'NA'     ;;
        *) printf '%s' "$1" ;;
    esac
}

rule_words() {   # females required, females in the panel
    if (( $1 == $2 )); then printf 'all %s of %s females' "$1" "$2"
    else printf 'at least %s of %s females' "$1" "$2"; fi
}

# min / median / max of a whitespace-separated list of numbers
spread() {
    tr ' ' '\n' <<< "$*" | grep -v '^$' | grep -v NA | sort -n | awk '
        { v[NR] = $1 }
        END {
            if (!NR) { print "NA NA NA NA"; exit }
            med = (NR % 2) ? v[int(NR/2) + 1] : int((v[NR/2] + v[NR/2 + 1]) / 2)
            printf "%d %d %d %.1f", v[1], med, v[NR],
                   (v[1] > 0 ? 100 * (v[NR] - v[1]) / v[1] : 0)
        }'
}

# --------------------------------------------------------------- gather

declare -A F_LIST M_LIST
for sp in mori mandarina; do
    F_LIST[$sp]=$(awk -F'\t' -v s="${sp}" 'NR > 1 && $1 == s && $3 == "F" { printf "%s ", $2 }' "${VALID}")
    M_LIST[$sp]=$(awk -F'\t' -v s="${sp}" 'NR > 1 && $1 == s && $3 == "M" { printf "%s ", $2 }' "${VALID}")
done

echo "counting k-mers per library at >= ${MIN_COUNT} (cached)" >&2
declare -A KM
for sp in mori mandarina; do
    for acc in ${F_LIST[$sp]} ${M_LIST[$sp]}; do
        KM["${sp}:${acc}"]=$(kmers_of "${sp}" "${acc}")
        printf '  %-10s %-12s %s\n' "${sp}" "${acc}" "${KM[${sp}:${acc}]}" >&2
    done
done

# --------------------------------------------------------------- results
nf_mori_res=$(wc -w <<< "${F_LIST[mori]}"); nf_mand_res=$(wc -w <<< "${F_LIST[mandarina]}")
#
# Every delivered FASTA in CALLS_DIR, named <dataset>_<set>_k<threshold>_W_reads.
# The set's female rule comes from its name, recall and precision from the
# simulated sweep at that threshold, and the real counts from the file itself.

sim_val() {   # sweep file, threshold, column name
    awk -F'\t' -v t="$2" -v c="$3" '
        NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
        $1 == t && (c in h) { printf "%.1f", 100 * $h[c]; found = 1; exit }
        END { if (!found) print "NA" }' "$1" 2>/dev/null
}
echo "collecting the delivered calls from ${CALLS_DIR}" >&2
declare -a RESULT_ROWS=()
declare -A RANK=( [mori_f3]=1 [mori_f6]=2 [mandarina_7M_f6]=3 [p50T]=1 [p50ma]=2 )
mapfile -t CALL_FILES < <(ls "${CALLS_DIR}"/*_k[0-9]*_W_reads.fasta 2>/dev/null)
(( ${#CALL_FILES[@]} )) || die "no delivered FASTAs in ${CALLS_DIR}"
while IFS=$'\t' read -r _ _ _ fa; do
    base=$(basename "${fa}")
    [[ "${base}" =~ ^(p50T|p50ma)_(.+)_k([0-9]+)_W_reads\.fasta$ ]] || continue
    ds="${BASH_REMATCH[1]}"; set="${BASH_REMATCH[2]}"; thr="${BASH_REMATCH[3]}"
    case "${set}" in
        mandarina*) sp=mandarina; nf="${nf_mand_res}" ;;
        *)          sp=mori;      nf="${nf_mori_res}" ;;
    esac
    n=""
    for k in 3 4 5 6; do [[ "$(eval "echo \${NAME_${sp}[${k}]}")" == "${set}" ]] && n="${k}"; done
    [[ -n "${n}" ]] || die "${base}: set ${set} is not one of the ${sp} sets this script knows"
    # The file must be what its name says.
    got=$(grep -m1 '^>' "${fa}" | grep -o 'minkmers=[0-9]*' | cut -d= -f2)
    [[ "${got}" == "${thr}" ]] || die "${base} was called at ${got:-an unknown threshold}, not ${thr}"
    called=$(grep -c '^>' "${fa}")
    onw=$(grep '^>' "${fa}" | grep -c ' aln=aligned_W ')
    ids="${fa%.fasta}.ids"
    [[ -s "${ids}" && "$(grep -c '' "${ids}")" == "${called}" ]] \
        || die "${base} holds ${called} reads but ${ids} does not list the same number"
    simset="${set}"; [[ "${set}" == mori_f3 ]] && simset=female
    vals=()
    for sim in pbsim3 badread; do
        sw="${SIM_DIR}/${ds}_${sim}_${simset}/sweep.tsv"
        [[ -s "${sw}" ]] || die "no simulated sweep ${sw} for ${base}"
        for col in recall precision; do
            v=$(sim_val "${sw}" "${thr}" "${col}")
            [[ "${v}" != NA ]] || die "${sw} has no ${col} at ${thr}"
            vals+=("${v}")
        done
    done
    RESULT_ROWS+=("$(printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%.1f' "${ds}" "${set}" \
        "$(rule_words "${n}" "${nf}")" "${thr}" "${vals[@]}" "${called}" "${onw}" \
        "$(awk -v a="${onw}" -v b="${called}" 'BEGIN { print (b ? 100 * a / b : 0) }')")")
    printf '  %-6s %-16s k%-4s %8s reads, %s on the assembled W\n' "${ds}" "${set}" "${thr}" "${called}" "${onw}" >&2
done < <(for f in "${CALL_FILES[@]}"; do
             b=$(basename "${f}")
             [[ "${b}" =~ ^(p50T|p50ma)_(.+)_k([0-9]+)_W_reads\.fasta$ ]] || continue
             printf '%s\t%s\t%s\t%s\n' "${RANK[${BASH_REMATCH[2]}]:-9}" "${RANK[${BASH_REMATCH[1]}]:-9}" "${BASH_REMATCH[3]}" "${f}"
         done | sort -t$'\t' -k1,1n -k2,2n -k3,3n)
(( ${#RESULT_ROWS[@]} )) || die "no delivered FASTA in ${CALLS_DIR} matched <dataset>_<set>_k<threshold>_W_reads.fasta"

# --------------------------------------------------------------- write

{
printf '# Illumina panels: summary and per-library detail\n'
printf '# generated\t%s\n' "$(date -Is)"
printf '#\n'
printf '# Per-library k-mer counts are distinct %s-mers in that library at\n' "31"
printf '# >= %s observations, the same minimum the criteria used, counted with\n' "${MIN_COUNT}"
printf '# the histogram ceiling raised to %s so high-copy repeats are included.\n' "${MAX_COUNT}"
printf '#\n'
printf '# Two B. mori sets are delivered, requiring a k-mer in at least 3 of 6\n'
printf '# females (mori_f3) and in all 6 (mori_f6), and one B. mandarina set,\n'
printf '# requiring all 6 (mandarina_7M_f6). The female_specific, W_only and\n'
printf '# not_in rows give every number under every rule from 3 to 6, so the\n'
printf '# panels can be compared like with like.\n'
printf '#\n'
printf '# W_only is the part of a set that an assembly places on its own W and\n'
printf '# nowhere else in that assembly, so it is a lower bound on confirmation\n'
printf '# rather than a count of W k-mers: anything the assembly lacks is\n'
printf '# invisible to it. The not_in_assembly rows give that remainder.\n'
printf '#\n'
printf '# ============================================================\n'
printf '# SUMMARY\n'
printf '# ============================================================\n'
printf 'metric\tB_mori\tB_mandarina\n'

row() { printf '%s\t%s\t%s\n' "$1" "$2" "$3"; }

nf_mori=$(wc -w <<< "${F_LIST[mori]}");       nm_mori=$(wc -w <<< "${M_LIST[mori]}")
nf_mand=$(wc -w <<< "${F_LIST[mandarina]}");  nm_mand=$(wc -w <<< "${M_LIST[mandarina]}")

row libraries_used        "$(( nf_mori + nm_mori ))" "$(( nf_mand + nm_mand ))"
row confirmed_females     "${nf_mori}"               "${nf_mand}"
row confirmed_males       "${nm_mori}"               "${nm_mand}"

read -r a b c d <<< "$(spread $(for x in ${F_LIST[mori]}; do echo -n "${KM[mori:$x]} "; done))"
read -r e f g h <<< "$(spread $(for x in ${F_LIST[mandarina]}; do echo -n "${KM[mandarina:$x]} "; done))"
row female_kmers_min      "${a}" "${e}"
row female_kmers_median   "${b}" "${f}"
row female_kmers_max      "${c}" "${g}"
row female_kmers_spread_pct "${d}" "${h}"

read -r a b c d <<< "$(spread $(for x in ${M_LIST[mori]}; do echo -n "${KM[mori:$x]} "; done))"
read -r e f g h <<< "$(spread $(for x in ${M_LIST[mandarina]}; do echo -n "${KM[mandarina:$x]} "; done))"
row male_kmers_min        "${a}" "${e}"
row male_kmers_median     "${b}" "${f}"
row male_kmers_max        "${c}" "${g}"
row male_kmers_spread_pct "${d}" "${h}"

row pool_in_3_or_more_females "$(pool_of "${SET_mori[3]}")"  "$(pool_of "${SET_mandarina[3]}")"
row pool_in_all_females       "$(pool_of "${SET_mori[6]}")"  "$(pool_of "${SET_mandarina[6]}")"

for n in 3 4 5 6; do
    eval "dm=\${SET_mori[$n]}; da=\${SET_mandarina[$n]}"
    row "female_specific_f${n}" \
        "$(count_of "${dm}" female_specific_final)" \
        "$(count_of "${da}" female_specific_final)"
done

delivered() {   # panel, females in the panel, what: rule or set
    local sp=$1 nf=$2 what=$3 n out=""
    for n in $(eval "echo \${DELIVERED_${sp}}"); do
        [[ -n "${out}" ]] && out+="; "
        if [[ "${what}" == rule ]]; then out+=$(rule_words "${n}" "${nf}")
        else out+=$(eval "echo \${NAME_${sp}[${n}]}"); fi
    done
    printf '%s' "${out}"
}
row delivered_rule        "$(delivered mori "${nf_mori}" rule)" "$(delivered mandarina "${nf_mand}" rule)"
row delivered_set         "$(delivered mori "${nf_mori}" set)"  "$(delivered mandarina "${nf_mand}" set)"
# Placement at every rule, so the two panels can be compared at the same
# rule rather than only at whichever rule each happened to be delivered
# under. NA means that set has not had 14_validate_against_W.sh run on it.
for asm in p50T p50ma; do
    for n in 3 4 5 6; do
        eval "dm=\${SET_mori[$n]}; da=\${SET_mandarina[$n]}"
        row "W_only_${asm}_f${n}" \
            "$(w_only_of "${dm}" "${asm}")" "$(w_only_of "${da}" "${asm}")"
    done
done

# The complement. Most of a set is usually absent from any one assembly: the
# panel females are not the assembled strain and the W is the worst-assembled
# part of a genome. Without these rows, W_only reads as though the rest of the
# set were wrong.
for asm in p50T p50ma; do
    for n in 3 4 5 6; do
        eval "dm=\${SET_mori[$n]}; da=\${SET_mandarina[$n]}"
        row "not_in_${asm}_assembly_f${n}" \
            "$(place_of "${dm}" "${asm}" 6)" "$(place_of "${da}" "${asm}" 6)"
    done
done

printf '#\n'
printf '# ============================================================\n'
printf '# PER LIBRARY\n'
printf '# ============================================================\n'
# Our own columns first, unchanged, then the six Jamie's Table S uses under
# his exact names and in his order. The last six repeat values already in the
# row; that is deliberate, so the table can be pasted into his document
# (columns 11 to 16) without anyone having to translate a column name or work
# out that F means Female. The last is the one exception to his names: his
# table calls it Median Depth, but the value is mosdepth's mean.
printf 'species\taccession\tsex_annotated\tsex_called\tratio_Z_auto\tmean_depth\ttax_id\tscientific_name\tdistinct_31mers\tnote\tSRA accession\tTaxon\tSex:GenBank\tZ ratio\tSex:Coverage\tMean Depth\n'

for sp in mori mandarina; do
    for acc in ${F_LIST[$sp]} ${M_LIST[$sp]}; do
        sexc=$(awk -F'\t' -v a="${acc}" 'NR > 1 && $2 == a { print $3; exit }' "${VALID}")
        ratio=$(awk -F'\t' -v a="${acc}" 'NR > 1 && $2 == a { print $4; exit }' "${VALID}")
        depth=$(awk -F'\t' -v a="${acc}" 'NR > 1 && $2 == a { print $5; exit }' "${VALID}")
        sexa="NA"; note=""
        if have "${SEXCALLS}"; then
            sexa=$(awk -F'\t' -v a="${acc}" '
                NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
                $2 == a { print (("expected_sex" in h) ? $h["expected_sex"] : "NA"); exit }' "${SEXCALLS}")
            note=$(awk -F'\t' -v a="${acc}" '
                NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
                $2 == a { print (("annotation" in h) ? $h["annotation"] : ""); exit }' "${SEXCALLS}")
        fi
        tid="NA"; sn="NA"
        if have "${AUDIT}"; then
            tid=$(awk -F'\t' -v a="${acc}" 'NR > 1 && $1 == a { print $3; exit }' "${AUDIT}")
            sn=$(awk -F'\t' -v a="${acc}" 'NR > 1 && $1 == a { print $4; exit }' "${AUDIT}")
        fi
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "${sp}" "${acc}" "${sexa:-NA}" "${sexc:-NA}" "${ratio:-NA}" \
            "${depth:-NA}" "${tid:-NA}" "${sn:-NA}" "${KM[${sp}:${acc}]}" "${note}" \
            "${acc}" "${sp}" "$(sexword "${sexa}")" "${ratio:-NA}" \
            "$(sexword "${sexc}")" "${depth:-NA}"
    done
done

printf '#\n'
printf '# ============================================================\n'
printf '# RESULTS\n'
printf '# ============================================================\n'
printf '# One row per delivered FASTA of called HiFi reads. Recall and precision\n'
printf '# are measured on reads simulated from the dataset'"'"'s own assembly, against\n'
printf '# the assembled W, at the same threshold. The real reads carry no record of\n'
printf '# origin, so for them the table gives how many were called and how many of\n'
printf '# those have their primary alignment on the assembled W, which is\n'
printf '# agreement with an incomplete assembly rather than accuracy.\n'
printf 'dataset\tset\tfemale_rule\tthreshold\trecall_pbsim3_pct\tprecision_pbsim3_pct\trecall_badread_pct\tprecision_badread_pct\treal_reads_called\treal_reads_on_assembled_W\treal_on_assembled_W_pct\n'
for row_line in "${RESULT_ROWS[@]}"; do printf '%s\n' "${row_line}"; done
} > "${OUT}"

# --------------------------------------------------------------- verify
#
# The per-library counts we just computed must reproduce the per-female counts
# the criteria step recorded when it built each set. If they do not, one of the
# two is reading a different database and the table is not describing the sets
# that were delivered.
echo >&2
echo "checking our counts against what the criteria step recorded" >&2
bad=0
for sp in mori mandarina; do
    eval "d=\${SET_${sp}[3]}"
    f="${CRIT_DIR}/${d}/counts.tsv"
    have "${f}" || { echo "  no ${f}, cannot check ${sp}" >&2; continue; }
    while IFS=$'\t' read -r label n; do
        # female_specific_final also matches female_*_*, and was being read
        # as a sample called "final".
        [[ "${label}" =~ ^female_[0-9]+_ ]] || continue
        acc="${label##*_}"
        ours="${KM[${sp}:${acc}]:-NA}"
        if [[ "${ours}" == "${n}" ]]; then
            printf '  ok    %-10s %-12s %s\n' "${sp}" "${acc}" "${n}" >&2
        else
            printf '  BAD   %-10s %-12s criteria %s, ours %s\n' \
                "${sp}" "${acc}" "${n}" "${ours}" >&2
            bad=1
        fi
    done < "${f}"
done

echo >&2
column -t -s$'\t' "${OUT}" 2>/dev/null | sed 's/^/  /' || cat "${OUT}"
echo >&2
echo "written to ${OUT}" >&2
if (( bad )); then
    echo "counts disagree with the criteria step: see the BAD lines above" >&2
    exit 1
fi
echo "per-library counts reproduce the criteria step exactly" >&2
