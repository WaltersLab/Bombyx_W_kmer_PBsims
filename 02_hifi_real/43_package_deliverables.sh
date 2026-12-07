#!/bin/bash
#SBATCH --job-name=package
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=4:00:00
#SBATCH --output=logs/package_%j.out
#SBATCH --error=logs/package_%j.err
#
# 43_package_deliverables.sh
#
# Assembles the deliverable set for Jamie, with its figures, a README and a
# manifest, into Bombyx_W_kmer/Deliverables. Copying that folder to the shared
# one is a separate, deliberate step.
#
# ---------------------------------------------------------------------------
# What is delivered
#
# Two k-mer tables for each combination of PacBio dataset and k-mer set, and
# one FASTA of called reads for each combination and threshold:
#
#   tables  <dataset>_<set>_kmers_all.tsv, <dataset>_<set>_kmers_W.tsv
#   calls   <dataset>_<set>_k<threshold>_W_reads.fasta
#
# The combinations are listed in TABLES and CALLS below. Sets are named for
# their female rule: mori_f3 (B. mori, 3 of 6 females), mori_f6 (all 6) and
# mandarina_7M_f6 (B. mandarina, all 6). mori_f3 is the set delivered first; it
# lives in Kmer/criteria/mori and its simulations under *_female.
#
# Until 29 Oct the files had shorter names (p50T_W_reads.fasta and so on). 41
# and 36 checked that each renamed file holds the same reads or rows as the
# file it replaces, and the README gives the correspondence.
#
# ---------------------------------------------------------------------------
# Where the numbers come from
#
# Every number in the README, the manifest and the figures is read from the
# file that produced it when this script runs: set sizes and rules from each
# set's counts.tsv and ops_criteria.txt, assembly placement from W_validation,
# simulated accuracy from the sweep tables under Simulation/partition, real
# calls from the delivered FASTA, real sweeps from Partition, and the sexing
# from Validation. None is typed in.
#
# Sentences in the README that make a claim about the numbers are checked
# against them first, and the script stops if one no longer holds.
#
# ---------------------------------------------------------------------------
# Verification, all of which must pass or nothing is written
#
#   every expected source file exists
#   each FASTA's md5 matches its description file, and it reads back as FASTA
#   each FASTA's threshold (minkmers) is the one it is delivered under
#   each table's rows md5 matches the md5 its header states
#   every number the README needs was found, and every claim holds
#   every figure is written as PNG and PDF
#
#   cd /scratch/y344n359/Bombyx_W_chromosome
#   sbatch Kmer/scripts/43_package_deliverables.sh
#
# The figure scripts (plot_pipeline.py, plot_threshold.py, plot_accuracy.py,
# plot_placement.py) must be in Kmer/scripts, and PLOT_PY must name a python
# with matplotlib.
#
# Changed on 7 Dec, at Jamie's request. The figures mark the thresholds the
# write-up uses (SELECTED below: 70 for p50T and 50 for p50ma, 70 for the
# mandarina set) instead of every delivered one; the threshold figures carry no
# title, since they go into the write-up under its own caption; and the
# real-read figures give recall and precision, taking the reads whose primary
# alignment is on the assembled W as the W reads. How many such reads each
# whole dataset has is counted by 46_real_W_truth.sh, which has to have run.
# p50T is now also delivered at 70 with mori_f3, the call the write-up uses.
#
# The figures follow the design of the write-up (W_kmer_pipeline.docx): the
# pipeline, threshold calibration on the real reads, the same on the simulated
# reads, and recall and precision with u50 marked, drawn once per k-mer set,
# plus one figure of where each set sits on the two assembled Ws. Blue is p50T
# and orange is p50ma in every one of them.
#
set -uo pipefail

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

KROOT="${KROOT:-/scratch/y344n359/Bombyx_W_kmer}"
CROOT="${CROOT:-/scratch/y344n359/Bombyx_W_chromosome}"
DEL="${DEL:-${KROOT}/Deliverables}"
SRC="${CROOT}/Deliverables"
SIMP="${CROOT}/Simulation/partition"
PART="${CROOT}/Partition"
CRITD="${KROOT}/Kmer/criteria"
VAL="${KROOT}/Validation"
META="${KROOT}/Kmer/meta"
PLOT_PY="${PLOT_PY:-/scratch/y344n359/envs/plotting/bin/python}"
# Under sbatch this script runs from a copy in Slurm's spool directory, so its
# own location says nothing about where the figure scripts are. They are found
# where the scripts live instead.
PLOT_DIR="${PLOT_DIR:-${CROOT}/Kmer/scripts}"
PLOT_SCRIPTS=(plot_pipeline.py plot_threshold.py plot_accuracy.py plot_placement.py)
# 16_panel_summary.sh writes the panel summary into the delivered folder itself,
# so that is where it is taken from unless PANEL_SUMMARY names another file. It
# is left there and a copy goes under supporting/ beside the other panel files.
PANEL_SUMMARY="${PANEL_SUMMARY:-}"
[[ -z "${PANEL_SUMMARY}" && -s "${DEL}/panel_summary.tsv" ]] && PANEL_SUMMARY="${DEL}/panel_summary.tsv"
STAMP=$(date +%Y-%m-%d)

# dataset | set | panel
TABLES=(
    "p50T|mori_f3|mori"
    "p50ma|mori_f3|mori"
    "p50T|mori_f6|mori"
    "p50ma|mori_f6|mori"
    "p50ma|mandarina_7M_f6|mandarina"
)
# dataset | set | threshold
CALLS=(
    "p50T|mori_f3|50"
    "p50T|mori_f3|70"
    "p50ma|mori_f3|30"
    "p50ma|mori_f3|50"
    "p50T|mori_f6|50"
    "p50ma|mori_f6|30"
    "p50ma|mori_f6|50"
    "p50ma|mandarina_7M_f6|30"
    "p50ma|mandarina_7M_f6|50"
    "p50ma|mandarina_7M_f6|70"
    "p50ma|mandarina_7M_f6|200"
)
# 200 was added for mandarina_7M_f6 on 1 Dec: counting a missed W read and a
# false call the same, both simulators have the fewest misclassified reads
# there, and the README says so only after checking that they still do.
# 70 was added for p50T with mori_f3 on 7 Dec: it is the call the write-up uses.
#
# dataset | set | threshold the write-up uses, and the one the threshold and
# accuracy figures mark. mori_f6 is marked at the same threshold as mori_f3 on
# each dataset, so the two sets can be compared at the points the write-up
# uses, although mori_f6 is not delivered at 70 on p50T.
SELECTED=(
    "p50T|mori_f3|70"
    "p50ma|mori_f3|50"
    "p50T|mori_f6|70"
    "p50ma|mori_f6|50"
    "p50ma|mandarina_7M_f6|70"
)
SETS=(mori_f3 mori_f6 mandarina_7M_f6)
A_T=p50T_ASM2736675v1; A_M=p50ma_ASM3026992v2

mkdir -p "${DEL}/supporting/read_ids" "${DEL}/supporting/read_info" "${DEL}/figures" "${KROOT}/logs"
LOCK="${DEL}/.running_package"
mkdir "${LOCK}" 2>/dev/null || die "another packaging run holds ${LOCK}; remove it if that run is dead"
trap 'rm -rf "${LOCK}" 2>/dev/null' EXIT

module purge 2>/dev/null || true
module load seqkit/2.13.0 2>/dev/null || module load seqkit 2>/dev/null || true

fmt_int() { sed ':a;s/\B[0-9]\{3\}\>/,&/;ta' <<<"$1"; }
pct()     { awk -v a="$1" -v b="$2" 'BEGIN { if (b > 0) printf "%.1f", 100 * a / b; else print "NA" }'; }
p1()      { awk -v v="$1" 'BEGIN { printf "%.1f", 100 * v }'; }
f3d()     { awk -v v="$1" 'BEGIN { printf "%.3f", v }'; }

MISSING=()
need() { [[ -n "$2" && "$2" != "NA" ]] || MISSING+=("$1"); }

set_dir()  { case "$1" in mori_f3) echo mori ;; *) echo "$1" ;; esac; }
sim_dir()  { local d="$3"; [[ "${d}" == "mori_f3" ]] && d="female"; echo "${SIMP}/$1_$2_${d}"; }
real_dir() { if [[ "$2" == "mori_f3" ]]; then echo "${PART}/$1_call"; else echo "${PART}/$1_call_$2"; fi; }
panel_of() { case "$1" in mandarina*) echo mandarina ;; *) echo mori ;; esac; }

# ---------------------------------------------------------------------------
# Readers. Each returns an empty string when the value is not there, and the
# caller records it with need() so every gap is reported at once.
# ---------------------------------------------------------------------------
set_size() { awk -F'\t' '$1 == "female_specific_final" { print $2 }' "${CRITD}/$(set_dir "$1")/counts.tsv" 2>/dev/null; }
set_rule() {   # females required, females, males, male minimum
    awk '/^f[0-9]+ = / { f++ }
         /^m[0-9]+ = / { m++; if (match($0, /-ci[0-9]+$/)) mci = substr($0, RSTART + 3) }
         /^OUTPUT_PARAMS:/ { p = 1; next }
         p && /^-ci[0-9]+$/ { req = substr($0, 4) }
         END { if (f && m && req && mci) print req, f, m, mci }' "${CRITD}/$(set_dir "$1")/ops_criteria.txt" 2>/dev/null
}
rule_words() {
    local req nf
    read -r req nf _ _ <<<"$(set_rule "$1")"
    [[ -n "${req:-}" ]] || return
    if (( req == nf )); then echo "all ${nf} of ${nf} females"; else echo "at least ${req} of ${nf} females"; fi
}
# placement of a set's k-mers on one assembly, by column name. Older runs of 14
# wrote no rest_only column; it is the total less the other three.
placement() {
    awk -F'\t' -v a="$2" -v c="$3" '
        NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
        $1 == a {
            if (c in h) { print $h[c]; exit }
            if (c == "rest_only" && ("total" in h))
                { print $h["total"] - $h["W_only"] - $h["W_and_rest"] - $h["neither"]; exit }
        }' "${CRITD}/$(set_dir "$1")/W_validation/partition.tsv" 2>/dev/null
}
sim_val() {
    awk -F'\t' -v t="$4" -v c="$5" '
        NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
        $1 == t && (c in h) { print $h[c]; exit }' "$(sim_dir "$1" "$2" "$3")/sweep.tsv" 2>/dev/null
}
sim_best() {   # threshold and F1 of the best F1, over rungs up to 1000
    awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
                $1 <= 1000 && $h["F1"] + 0 > b { b = $h["F1"] + 0; t = $1 }
                END { if (t != "") print t, b }' "$(sim_dir "$1" "$2" "$3")/sweep.tsv" 2>/dev/null
}
sim_fewest() {   # the rung with the fewest misclassified reads, over rungs up to 1000
    # Misclassified is W reads missed plus false calls. The number of W reads
    # simulated is the same at every rung, so the fewest misclassified is the
    # lowest false_pos - true_W; ties go to the lower rung.
    awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
                $1 <= 1000 { e = $h["false_pos"] - $h["true_W"]
                             if (t == "" || e < b) { b = e; t = $1 } }
                END { if (t != "") print t }' "$(sim_dir "$1" "$2" "$3")/sweep.tsv" 2>/dev/null
}
real_trade() {   # off-W removed per on-W lost, from rung $3 to rung $4
    awk -F'\t' -v a="$3" -v b="$4" '
        $1 == a { ac = $2; aw = $3; fa = 1 }
        $1 == b { bc = $2; bw = $3; fb = 1 }
        END { if (fa && fb) { dc = ac - bc; dw = aw - bw
                              printf "%.2f %d %d\n", (dw > 0 ? (dc - dw) / dw : 0), dc - dw, dw } }' \
        "$(real_dir "$1" "$2")/sweep.tsv" 2>/dev/null
}
real_knee() {   # the last rung reached before a step first removes fewer off-W reads than on-W ones
    awk -F'\t' '
        NR > 1 && !done { dc = pc - $2; dw = pw - $3
                          if (dw > 0 && (dc - dw) / dw < 1) { done = 1 } else { knee = $1 } }
        { pc = $2; pw = $3 }
        NR == 1 { knee = $1 }
        END { print knee }' "$(real_dir "$1" "$2")/sweep.tsv" 2>/dev/null
}
fasta_minkmers() { grep -m1 '^>' "$1" 2>/dev/null | grep -o 'minkmers=[0-9]*' | cut -d= -f2; }
fasta_called()   { grep -c '^>' "$1" 2>/dev/null; }
fasta_onW()      { grep '^>' "$1" 2>/dev/null | grep -c ' aln=aligned_W '; }
header_md5()     { grep -m1 -E "^# *rows md5" "$1" 2>/dev/null | awk '{ print $NF }'; }

# ===========================================================================
# 1. Collect and verify the sources
# ===========================================================================
echo "=============================================================="
echo " Packaging into ${DEL}"
echo "=============================================================="

declare -A SRCF
for t in "${TABLES[@]}"; do
    IFS='|' read -r ds set _ <<<"${t}"
    SRCF["${ds}_${set}:all"]="${SRC}/${ds}_${set}_kmer_sample_matrix.tsv"
    SRCF["${ds}_${set}:W"]="${SRC}/${ds}_${set}_kmer_sample_matrix_W.tsv"
done
for c in "${CALLS[@]}"; do
    IFS='|' read -r ds set thr <<<"${c}"
    for x in fasta ids info.txt; do SRCF["${ds}_${set}_k${thr}:${x}"]="${SRC}/${ds}_${set}_k${thr}_W_reads.${x}"; done
done
for k in "${!SRCF[@]}"; do [[ -s "${SRCF[$k]}" ]] || MISSING+=("source ${SRCF[$k]}"); done
for f in "${VAL}/sex_calls.tsv" "${VAL}/validated.tsv" "${META}/mori_trait.csv" "${META}/mandarina_trait.csv"; do
    [[ -s "${f}" ]] || MISSING+=("source ${f}")
done
[[ -z "${PANEL_SUMMARY}" || -s "${PANEL_SUMMARY}" ]] || MISSING+=("source ${PANEL_SUMMARY}")
[[ -x "${PLOT_PY}" ]] || MISSING+=("python for the figures, ${PLOT_PY}")
for f in "${PLOT_SCRIPTS[@]}"; do [[ -s "${PLOT_DIR}/${f}" ]] || MISSING+=("figure script ${PLOT_DIR}/${f}"); done
# The u50 read sets and the simulation truth tables, from the benchmark's own
# configuration, so the u50 lines are drawn from the reads 44 measured against.
if [[ -s "${SIMP}/config.sh" ]]; then
    # shellcheck disable=SC1091
    source "${SIMP}/config.sh"
    for ds in p50T p50ma; do
        [[ -s "${U50_IDS[${ds}:pbsim3]:-}" ]] || MISSING+=("u50 ids for ${ds} pbsim3 (U50_IDS in ${SIMP}/config.sh)")
        [[ -s "${TRUTH[${ds}:pbsim3]:-}" ]]   || MISSING+=("truth table for ${ds} pbsim3 (TRUTH in ${SIMP}/config.sh)")
    done
else
    MISSING+=("benchmark configuration ${SIMP}/config.sh")
fi
if (( ${#MISSING[@]} )); then printf '  missing: %s\n' "${MISSING[@]}" >&2; die "sources incomplete; nothing written"; fi
"${PLOT_PY}" -c 'import matplotlib' 2>/dev/null || die "${PLOT_PY} cannot import matplotlib"

for c in "${CALLS[@]}"; do
    IFS='|' read -r ds set thr <<<"${c}"
    k="${ds}_${set}_k${thr}"; fa="${SRCF[${k}:fasta]}"
    ! grep -q -m1 '^;' "${fa}" || die "${fa} still has the ';' comment block; rerun 41 STEP=deliver"
    stated=$(awk '$1 == "md5" { print $2; exit }' "${SRCF[${k}:info.txt]}")
    [[ -n "${stated}" ]] || die "${SRCF[${k}:info.txt]} states no md5"
    actual=$(md5sum "${fa}" | awk '{ print $1 }')
    [[ "${stated}" == "${actual}" ]] || die "${fa}: md5 ${actual}, its description says ${stated}"
    nrec=$(seqkit seq -n "${fa}" 2>/dev/null | wc -l)
    (( nrec == $(grep -c '^>' "${fa}") )) || die "${fa} does not read back as FASTA"
    [[ "$(fasta_minkmers "${fa}")" == "${thr}" ]] || die "${fa} was called at $(fasta_minkmers "${fa}"), not ${thr}"
done
for t in "${TABLES[@]}"; do
    IFS='|' read -r ds set _ <<<"${t}"
    for w in all W; do
        tf="${SRCF[${ds}_${set}:${w}]}"
        stated=$(header_md5 "${tf}")
        [[ -n "${stated}" ]] || die "${tf} states no rows md5; rebuild it with 36"
        actual=$(grep -v '^#' "${tf}" | md5sum | awk '{ print $1 }')
        [[ "${stated}" == "${actual}" ]] || die "${tf}: rows hash to ${actual}, header says ${stated}"
    done
done
echo "  sources present, checksums agree"
echo

# ===========================================================================
# 2. Read every number the README, manifest and figures use
# ===========================================================================
declare -A V
for set in "${SETS[@]}"; do
    V[size:${set}]=$(set_size "${set}");     need "size ${set}" "${V[size:${set}]}"
    V[rule:${set}]=$(rule_words "${set}");   need "rule ${set}" "${V[rule:${set}]}"
    read -r _ _ _ "V[maleci_rule:${set}]" <<<"$(set_rule "${set}")"
    for asm in ${A_T} ${A_M}; do
        V[W_only:${set}:${asm}]=$(placement "${set}" "${asm}" W_only)
        need "W_only ${set} ${asm}" "${V[W_only:${set}:${asm}]}"
    done
done

for c in "${CALLS[@]}"; do
    IFS='|' read -r ds set thr <<<"${c}"
    k="${ds}_${set}_k${thr}"; fa="${SRCF[${k}:fasta]}"
    V[called:${k}]=$(fasta_called "${fa}");  need "called ${k}" "${V[called:${k}]}"
    V[onW:${k}]=$(fasta_onW "${fa}");        need "on-W ${k}" "${V[onW:${k}]}"
    for sim in pbsim3 badread; do
        for col in recall precision F1; do
            V[${col}:${sim}:${k}]=$(sim_val "${ds}" "${sim}" "${set}" "${thr}" "${col}")
            need "${col} ${sim} ${k}" "${V[${col}:${sim}:${k}]}"
        done
    done
done
for t in "${TABLES[@]}"; do
    IFS='|' read -r ds set _ <<<"${t}"
    for sim in pbsim3 badread; do
        read -r "V[bestt:${sim}:${ds}_${set}]" "V[bestf:${sim}:${ds}_${set}]" <<<"$(sim_best "${ds}" "${sim}" "${set}")"
        need "best F1 ${sim} ${ds} ${set}" "${V[bestf:${sim}:${ds}_${set}]:-}"
        V[fewest:${sim}:${ds}_${set}]=$(sim_fewest "${ds}" "${sim}" "${set}")
        need "fewest misclassified ${sim} ${ds} ${set}" "${V[fewest:${sim}:${ds}_${set}]}"
    done
    [[ -s "$(real_dir "${ds}" "${set}")/sweep.tsv" ]] || MISSING+=("real sweep $(real_dir "${ds}" "${set}")/sweep.tsv")
done
# 50 was chosen on the first real-read ladder, 20 50 100 and so on, from the
# step 50 to 100. Both rungs are on the current ladder, so that step is read
# from the table by name rather than as "the next rung", which is now 60.
for ds in p50T p50ma; do
    read -r "V[trade:${ds}]" _ _ <<<"$(real_trade "${ds}" mori_f3 50 100)"
    need "real trade ${ds} from 50 to 100" "${V[trade:${ds}]:-}"
done
# On the current ladder, the steps either side of 50 on p50ma, and for every
# combination the last rung a step up still pays to.
for set in mori_f3 mori_f6; do
    for st in "40 50" "50 60"; do
        read -r a b <<<"${st}"
        read -r "V[step:p50ma_${set}:${a}:${b}]" _ _ <<<"$(real_trade p50ma "${set}" "${a}" "${b}")"
        need "real trade p50ma ${set} ${a} to ${b}" "${V[step:p50ma_${set}:${a}:${b}]:-}"
    done
done
for t in "${TABLES[@]}"; do
    IFS='|' read -r ds set _ <<<"${t}"
    V[knee:${ds}_${set}]=$(real_knee "${ds}" "${set}")
    need "last paying rung ${ds} ${set}" "${V[knee:${ds}_${set}]}"
done
# How many reads of each whole dataset have their primary alignment on the
# assembled W, from 46_real_W_truth.sh: the W reads the real-read recall is
# measured against.
for ds in p50T p50ma; do
    tf="${PART}/${ds}_W_truth/W_truth.tsv"
    read -r "V[wtruth:${ds}]" "V[wtruth_reads:${ds}]" <<<"$(awk -F'\t' -v d="${ds}" '
        NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
        $h["dataset"] == d && $h["on_W"] + $h["elsewhere"] + $h["unmapped"] == $h["reads"] { print $h["on_W"], $h["reads"] }' "${tf}" 2>/dev/null)"
    need "reads aligned to the W in all of ${ds} (${tf}, from 46_real_W_truth.sh)" "${V[wtruth:${ds}]:-}"
done
sel_of() {   # dataset set -> the selected threshold
    local c d st thr
    for c in "${SELECTED[@]}"; do IFS='|' read -r d st thr <<<"${c}"; [[ "${d}" == "$1" && "${st}" == "$2" ]] && { echo "${thr}"; return; }; done
}
for t in "${TABLES[@]}"; do
    IFS='|' read -r ds set _ <<<"${t}"
    [[ -n "$(sel_of "${ds}" "${set}")" ]] || die "no selected threshold for ${ds} ${set} in SELECTED"
done
# The write-up's reads are mori_f3's at the selected thresholds, so those calls
# must be among the delivered ones.
for ds in p50T p50ma; do
    printf '%s\n' "${CALLS[@]}" | grep -qx "${ds}|mori_f3|$(sel_of "${ds}" mori_f3)" \
        || die "the selected mori_f3 call on ${ds}, at $(sel_of "${ds}" mori_f3), is not in CALLS"
done

for sp in mori mandarina; do
    V[nlib:${sp}]=$(awk -F'\t' -v s="${sp}" 'NR > 1 && $1 == s' "${VAL}/sex_calls.tsv" | wc -l)
    V[nf:${sp}]=$(awk -F, 'NR > 1 && $2 == "F"' "${META}/${sp}_trait.csv" | wc -l)
    V[nm:${sp}]=$(awk -F, 'NR > 1 && $2 == "M"' "${META}/${sp}_trait.csv" | wc -l)
    # ranges over the libraries that passed, from sex_calls.tsv at full precision
    for sx in F M; do
        read -r lo hi <<<"$(awk -F'\t' -v s="${sp}" -v x="${sx}" '
                              NR == FNR { if (FNR > 1) ok[$2] = $3; next }
                              FNR > 1 && $1 == s && ($2 in ok) && ok[$2] == x {
                                  if (n++ == 0 || $6 < lo) lo = $6; if ($6 > hi) hi = $6 }
                              END { if (n) printf "%.2f %.2f\n", lo, hi }' "${VAL}/validated.tsv" "${VAL}/sex_calls.tsv")"
        V[rlo:${sp}:${sx}]="${lo:-}"; V[rhi:${sp}:${sx}]="${hi:-}"; need "ratio range ${sp} ${sx}" "${lo:-}"
    done
    read -r lo hi <<<"$(awk -F'\t' -v s="${sp}" '
                          NR == FNR { if (FNR > 1) ok[$2] = 1; next }
                          FNR > 1 && $1 == s && ($2 in ok) {
                              if (n++ == 0 || $5 < lo) lo = $5; if ($5 > hi) hi = $5 }
                          END { if (n) printf "%.1f %.1f\n", lo, hi }' "${VAL}/validated.tsv" "${VAL}/sex_calls.tsv")"
    V[dlo:${sp}]="${lo:-}"; V[dhi:${sp}]="${hi:-}"; need "depth range ${sp}" "${lo:-}"
done
V[contra]=$(awk -F'\t' 'NR > 1 && $11 == "CONTRADICTS_ANNOTATION" { printf "%s %s %.3f", $2, $3, $6; exit }' "${VAL}/sex_calls.tsv")
V[ambig]=$(awk -F'\t' 'NR > 1 && $11 == "ambiguous" { printf "%s %.3f", $2, $6; exit }' "${VAL}/sex_calls.tsv")
V[lowdepth]=$(awk -F'\t' 'NR > 1 && $11 == "UNUSABLE_LOW_DEPTH" { printf "%s", $2; exit }' "${VAL}/sex_calls.tsv")
V[outlier]=$(awk -F'\t' 'NR > 1 && $1 == "mandarina" && $3 == "F" && $4 > 0.7 { printf "%s %.3f", $2, $4; exit }' "${VAL}/validated.tsv")
need "contradicting sample" "${V[contra]}"; need "ambiguous sample" "${V[ambig]}"; need "low-depth sample" "${V[lowdepth]}"

for t in "${TABLES[@]}"; do
    IFS='|' read -r ds set _ <<<"${t}"
    if grep -q -m1 -i '^# Male columns were recounted at -ci 1' "${SRCF[${ds}_${set}:all]}"; then
        V[maleci:${ds}_${set}]=1; else V[maleci:${ds}_${set}]=2; fi
    [[ "${V[maleci:${ds}_${set}]}" == "${V[maleci:p50T_mori_f3]:-${V[maleci:${ds}_${set}]}}" ]] \
        || die "the male columns of ${ds} ${set} were built differently from p50T mori_f3's; rebuild one with 36"
done

if (( ${#MISSING[@]} )); then printf '  not found: %s\n' "${MISSING[@]}" >&2; die "numbers incomplete; nothing written"; fi

# ---------------------------------------------------------------------------
# Files delivered before 29 October under shorter names. Each is compared with
# the file that replaces it, and the README says what the comparison found
# rather than asserting it. The earlier file is looked for in the delivered
# folder, then in the newest superseded folder that has it.
# ---------------------------------------------------------------------------
LEGACY=(
    "p50T_mori_f3_kmers_all.tsv|p50T_kmers_all.tsv"
    "p50T_mori_f3_kmers_W.tsv|p50T_kmers_W.tsv"
    "p50ma_mori_f3_kmers_all.tsv|p50ma_kmers_all.tsv"
    "p50ma_mori_f3_kmers_W.tsv|p50ma_kmers_W.tsv"
    "p50T_mori_f3_k50_W_reads.fasta|p50T_W_reads.fasta"
    "p50ma_mori_f3_k50_W_reads.fasta|p50ma_W_reads.fasta"
    "p50ma_mandarina_7M_f6_kmers_all.tsv|p50ma_mandarina_kmers_all.tsv"
    "p50ma_mandarina_7M_f6_kmers_W.tsv|p50ma_mandarina_kmers_W.tsv"
    "p50ma_mandarina_7M_f6_k70_W_reads.fasta|p50ma_mandarina_W_reads.fasta"
)
find_old() {
    local f
    [[ -s "${DEL}/$1" ]] && { echo "${DEL}/$1"; return; }
    for f in $(ls -1d "${KROOT}"/Deliverables_superseded/*/ 2>/dev/null | sort -r); do
        [[ -s "${f}$1" ]] && { echo "${f}$1"; return; }
    done
}
nonmale_md5() {
    grep -v '^#' "$1" | awk -F'\t' '
        NR == 1 { for (i = 1; i <= NF; i++) if ($i !~ /_M$/) keep[++n] = i }
        { s = $keep[1]; for (j = 2; j <= n; j++) s = s "\t" $keep[j]; print s }' | md5sum | awk '{ print $1 }'
}
male_max() {
    grep -v '^#' "$1" | awk -F'\t' '
        NR == 1 { for (i = 1; i <= NF; i++) if ($i ~ /_M$/) m[++n] = i; next }
        { for (j = 1; j <= n; j++) if ($m[j] + 0 > x) x = $m[j] + 0 }
        END { print x + 0 }'
}
fasta_norm_md5() { grep -v '^;' "$1" | seqkit sort -n -w 0 2>/dev/null | md5sum | awk '{ print $1 }'; }
declare -A NEWSRC
for t in "${TABLES[@]}"; do
    IFS='|' read -r ds set _ <<<"${t}"
    NEWSRC["${ds}_${set}_kmers_all.tsv"]="${SRCF[${ds}_${set}:all]}"
    NEWSRC["${ds}_${set}_kmers_W.tsv"]="${SRCF[${ds}_${set}:W]}"
done
for c in "${CALLS[@]}"; do
    IFS='|' read -r ds set thr <<<"${c}"; NEWSRC["${ds}_${set}_k${thr}_W_reads.fasta"]="${SRCF[${ds}_${set}_k${thr}:fasta]}"
done
echo "  comparing the renamed files with the ones they replace:"
LEGACY_ROWS=""
for pair in "${LEGACY[@]}"; do
    IFS='|' read -r new old <<<"${pair}"
    src="${NEWSRC[${new}]}"; prev=$(find_old "${old}")
    [[ -n "${prev}" ]] || die "cannot find the earlier ${old} to compare with ${new}"
    case "${new}" in
        *.fasta)
            [[ "$(fasta_norm_md5 "${prev}")" == "$(fasta_norm_md5 "${src}")" ]] \
                || die "${new} does not hold the same records as ${prev}"
            what="same reads and headers"
            grep -q -m1 '^;' "${prev}" && what+="; the comment block that opened the old file is now in supporting/read_info/" ;;
        *)
            if [[ "$(grep -v '^#' "${prev}" | md5sum | awk '{ print $1 }')" == "$(grep -v '^#' "${src}" | md5sum | awk '{ print $1 }')" ]]; then
                what="same rows; only the comment header was rewritten"
            elif [[ "$(male_max "${prev}")" == "0" && "$(nonmale_md5 "${prev}")" == "$(nonmale_md5 "${src}")" ]]; then
                what="male columns recounted keeping single observations (they were all 0); every k-mer, placement and female count unchanged"
            else
                die "${new} differs from ${prev} in more than its male columns"
            fi ;;
    esac
    printf '    %-42s %s\n' "${old}" "${what}"
    LEGACY_ROWS+="| ${old} | ${new} | ${what} |"$'\n'
done
echo

# ===========================================================================
# 3. Check the claims the README makes before writing them
# ===========================================================================
claim() { awk "BEGIN { exit !($2) }" || die "README claim no longer holds: $1
       Revisit the README text in this script before packaging."; }
v() { echo "${V[$1]}"; }

claim "every set excludes a k-mer seen twice or more in any male" \
    "$(v maleci_rule:mori_f3) == 2 && $(v maleci_rule:mori_f6) == 2 && $(v maleci_rule:mandarina_7M_f6) == 2"
claim "the mori sets recover nearly every simulated p50T W read at 50 (recall above 98%)" \
    "$(v recall:pbsim3:p50T_mori_f3_k50) > 0.98 && $(v recall:pbsim3:p50T_mori_f6_k50) > 0.98"
claim "f3 and f6 within 1 point of recall and precision on simulated p50T at 50" \
    "( $(v recall:pbsim3:p50T_mori_f3_k50) - $(v recall:pbsim3:p50T_mori_f6_k50) )^2 < 0.0001 && ( $(v precision:pbsim3:p50T_mori_f3_k50) - $(v precision:pbsim3:p50T_mori_f6_k50) )^2 < 0.0001"
claim "f6 lowers recall and raises precision on simulated p50ma at 50, under both simulators" \
    "$(v recall:pbsim3:p50ma_mori_f6_k50) < $(v recall:pbsim3:p50ma_mori_f3_k50) && $(v precision:pbsim3:p50ma_mori_f6_k50) > $(v precision:pbsim3:p50ma_mori_f3_k50) && $(v recall:badread:p50ma_mori_f6_k50) < $(v recall:badread:p50ma_mori_f3_k50) && $(v precision:badread:p50ma_mori_f6_k50) > $(v precision:badread:p50ma_mori_f3_k50)"
claim "requiring all six females removes more than 10% of the mori set" \
    "( $(v size:mori_f3) - $(v size:mori_f6) ) / $(v size:mori_f3) > 0.10"
claim "real-read trade from 50 to 100 is below 1 on p50ma and above 1 on p50T" \
    "$(v trade:p50ma) < 1 && $(v trade:p50T) > 1"
claim "on the real p50ma reads the step 40 to 50 still pays (ratio at least 1) and 50 to 60 does not, for both mori sets" \
    "$(v step:p50ma_mori_f3:40:50) >= 1 && $(v step:p50ma_mori_f3:50:60) < 1 && $(v step:p50ma_mori_f6:40:50) >= 1 && $(v step:p50ma_mori_f6:50:60) < 1"
claim "on the real p50T reads the mori_f3 steps pay up to the rung where PBSIM3 puts the best F1" \
    "$(v knee:p50T_mori_f3) == $(v bestt:pbsim3:p50T_mori_f3)"
claim "PBSIM3 puts the best F1 and the fewest misclassified reads for mori_f3 on p50T at 70, and the real-read steps pay up to 70" \
    "$(v bestt:pbsim3:p50T_mori_f3) == 70 && $(v fewest:pbsim3:p50T_mori_f3) == 70 && $(v knee:p50T_mori_f3) == 70"
claim "PBSIM3 puts the best F1 and the fewest misclassified reads for mori_f3 on p50ma at 50" \
    "$(v bestt:pbsim3:p50ma_mori_f3) == 50 && $(v fewest:pbsim3:p50ma_mori_f3) == 50"
claim "badread puts its best F1 for mori_f3 on p50T below 70" \
    "$(v bestt:badread:p50T_mori_f3) < 70"
claim "from 50 to 70 on p50T, mori_f3 loses recall and gains precision under PBSIM3" \
    "$(v recall:pbsim3:p50T_mori_f3_k70) < $(v recall:pbsim3:p50T_mori_f3_k50) && $(v precision:pbsim3:p50T_mori_f3_k70) > $(v precision:pbsim3:p50T_mori_f3_k50)"
claim "the selected thresholds are 70 for p50T and 50 for p50ma with mori_f3, and 70 for the mandarina set, as the README says" \
    "$(sel_of p50T mori_f3) == 70 && $(sel_of p50ma mori_f3) == 50 && $(sel_of p50T mori_f6) == 70 && $(sel_of p50ma mori_f6) == 50 && $(sel_of p50ma mandarina_7M_f6) == 70"
claim "on the real p50ma reads the mandarina steps keep paying past 200" \
    "$(v knee:p50ma_mandarina_7M_f6) > 200"
claim "both simulators have the fewest misclassified reads for the mandarina set on p50ma at 200" \
    "$(v fewest:pbsim3:p50ma_mandarina_7M_f6) == 200 && $(v fewest:badread:p50ma_mandarina_7M_f6) == 200"
claim "from 70 to 200 the mandarina set loses recall and gains precision, under PBSIM3" \
    "$(v recall:pbsim3:p50ma_mandarina_7M_f6_k200) < $(v recall:pbsim3:p50ma_mandarina_7M_f6_k70) && $(v precision:pbsim3:p50ma_mandarina_7M_f6_k200) > $(v precision:pbsim3:p50ma_mandarina_7M_f6_k70)"
claim "badread puts the best F1 for both mori sets on p50ma at 30, and PBSIM3 does not" \
    "$(v bestt:badread:p50ma_mori_f3) == 30 && $(v bestt:badread:p50ma_mori_f6) == 30 && $(v bestt:pbsim3:p50ma_mori_f3) != 30 && $(v bestt:pbsim3:p50ma_mori_f6) != 30"
claim "on p50ma, 30 raises recall and lowers precision against 50 for every set, under PBSIM3" \
    "$(v recall:pbsim3:p50ma_mori_f3_k30) > $(v recall:pbsim3:p50ma_mori_f3_k50) && $(v precision:pbsim3:p50ma_mori_f3_k30) < $(v precision:pbsim3:p50ma_mori_f3_k50) && $(v recall:pbsim3:p50ma_mandarina_7M_f6_k30) > $(v recall:pbsim3:p50ma_mandarina_7M_f6_k50) && $(v precision:pbsim3:p50ma_mandarina_7M_f6_k30) < $(v precision:pbsim3:p50ma_mandarina_7M_f6_k50)"
claim "70 is the best F1 for the mandarina set on p50ma under both simulators" \
    "$(v bestt:pbsim3:p50ma_mandarina_7M_f6) == 70 && $(v bestt:badread:p50ma_mandarina_7M_f6) == 70"
claim "the mandarina set recalls less than half what the all-females mori set does on p50ma at 50" \
    "$(v recall:pbsim3:p50ma_mandarina_7M_f6_k50) < 0.5 * $(v recall:pbsim3:p50ma_mori_f6_k50)"
claim "about half of what the mandarina set calls at 70 is not from the assembled W (precision 40 to 60%)" \
    "$(v precision:pbsim3:p50ma_mandarina_7M_f6_k70) > 0.4 && $(v precision:pbsim3:p50ma_mandarina_7M_f6_k70) < 0.6"
claim "the mandarina set has more W_only k-mers on p50T's W than on p50ma's" \
    "$(v W_only:mandarina_7M_f6:${A_T}) > $(v W_only:mandarina_7M_f6:${A_M})"
claim "the mandarina and mori sets lose the same share between p50T's W and p50ma's (within 2 points)" \
    "( $(v W_only:mandarina_7M_f6:${A_M}) / $(v W_only:mandarina_7M_f6:${A_T}) - $(v W_only:mori_f3:${A_M}) / $(v W_only:mori_f3:${A_T}) )^2 < 0.0004"
read -r _c_acc _c_ann _ <<<"$(v contra)"
claim "the library called against its annotation is annotated male" "\"${_c_ann}\" == \"M\""
echo "  every README claim checked against the numbers"
echo

# ===========================================================================
# 4. The figures, drawn from the same tables
#
# The write-up's four figures, once per k-mer set, and the placement figure.
# Every command is written to figures/inputs.txt and everything the scripts
# print, the numbers behind the bars and the u50 figures among them, to
# figures/figure_numbers.txt, so each figure can be checked against its tables.
# ===========================================================================
FIG="${DEL}/figures"
rm -rf "${FIG}"; mkdir -p "${FIG}"
: > "${FIG}/inputs.txt"; : > "${FIG}/figure_numbers.txt"
draw() {   # script, arguments...
    local script="$1"; shift
    printf '%q ' "${PLOT_PY}" "${PLOT_DIR}/${script}" "$@" >> "${FIG}/inputs.txt"; echo >> "${FIG}/inputs.txt"
    { echo "== ${script} $*"; "${PLOT_PY}" "${PLOT_DIR}/${script}" "$@" 2>&1; } >> "${FIG}/figure_numbers.txt" \
        || { tail -n 20 "${FIG}/figure_numbers.txt" >&2; die "${script} failed"; }
}
and_list() {   # 30 50 70 -> "30, 50 and 70"
    local n=$# i=0 out="" x
    for x in "$@"; do
        i=$((i + 1))
        if (( i == 1 )); then out="${x}"; elif (( i == n )); then out+=" and ${x}"; else out+=", ${x}"; fi
    done
    echo "${out}"
}
set_words() { echo "B. $(panel_of "$1") set, $(v rule:$1)"; }

echo "  drawing the figures:"
FIGS=()
for set in "${SETS[@]}"; do
    sp=$(panel_of "${set}")
    dsl=(); for t in "${TABLES[@]}"; do IFS='|' read -r ds st _ <<<"${t}"; [[ "${st}" == "${set}" ]] && dsl+=("${ds}"); done
    marks=(); thrwords=(); realargs=(); simargs=(); accargs=()
    for ds in "${dsl[@]}"; do
        # The pipeline figure lists every threshold a call is delivered at; the
        # other figures mark only the one the write-up uses.
        th=(); for c in "${CALLS[@]}"; do IFS='|' read -r d st thr <<<"${c}"; [[ "${d}" == "${ds}" && "${st}" == "${set}" ]] && th+=("${thr}"); done
        marks+=(--mark "${ds}=$(sel_of "${ds}" "${set}")")
        thrwords+=(--thresholds "${ds}: $(and_list "${th[@]}")")
        realargs+=(--sweep "${ds}=$(real_dir "${ds}" "${set}")/sweep.tsv" --w-total "${ds}=$(v wtruth:${ds})")
        for sm in badread pbsim3; do simargs+=(--sweep "${ds} ${sm}=$(sim_dir "${ds}" "${sm}" "${set}")/sweep.tsv"); done
        accargs+=(--sweep "${ds}=$(sim_dir "${ds}" pbsim3 "${set}")/sweep.tsv"
              --u50 "${ds}=${U50_IDS[${ds}:pbsim3]}" --truth "${ds}=${TRUTH[${ds}:pbsim3]}")
    done
    draw plot_pipeline.py --out "${FIG}/fig_pipeline_${set}" --panel "B. ${sp}" \
        --libraries "$(v nlib:${sp})" --females "$(v nf:${sp})" --males "$(v nm:${sp})" \
        --depth "$(v dlo:${sp}) to $(v dhi:${sp})" \
        --female-ratio "$(v rlo:${sp}:F) to $(v rhi:${sp}:F)" --male-ratio "$(v rlo:${sp}:M) to $(v rhi:${sp}:M)" \
        --rule "$(v rule:${set})" --size "$(v size:${set})" "${thrwords[@]}"
    # No title on the threshold figures since 7 Dec: they go into the write-up
    # under its own caption. The accuracy figure keeps its short title.
    draw plot_threshold.py --kind real "${realargs[@]}" "${marks[@]}" --panel 3.3x2.6 \
        --out "${FIG}/fig_threshold_real_${set}"
    draw plot_threshold.py --kind sim "${simargs[@]}" "${marks[@]}" --panel 3.3x2.6 \
        --out "${FIG}/fig_threshold_sim_${set}"
    draw plot_accuracy.py "${accargs[@]}" "${marks[@]}" \
        --title "Recall and precision on simulated reads: $(set_words "${set}")" --out "${FIG}/fig_accuracy_${set}"
    # The same three without point markers or threshold marks, beside the
    # marked versions rather than instead of them.
    draw plot_threshold.py --kind real "${realargs[@]}" --clean --panel 3.3x2.6 \
        --out "${FIG}/fig_threshold_real_${set}_clean"
    draw plot_threshold.py --kind sim "${simargs[@]}" --clean --panel 3.3x2.6 \
        --out "${FIG}/fig_threshold_sim_${set}_clean"
    draw plot_accuracy.py "${accargs[@]}" --clean \
        --title "Recall and precision on simulated reads: $(set_words "${set}")" --out "${FIG}/fig_accuracy_${set}_clean"
    FIGS+=("fig_pipeline_${set}" "fig_threshold_real_${set}" "fig_threshold_sim_${set}" "fig_accuracy_${set}"
           "fig_threshold_real_${set}_clean" "fig_threshold_sim_${set}_clean" "fig_accuracy_${set}_clean")
done
pl=(); for set in "${SETS[@]}"; do for asm in ${A_T} ${A_M}; do pl+=(--placement "${set}:${asm}:$(v W_only:${set}:${asm}):$(v size:${set})"); done; done
draw plot_placement.py "${pl[@]}" --out "${FIG}/fig_kmer_placement"
FIGS+=(fig_kmer_placement)
for stem in "${FIGS[@]}"; do
    for ext in png pdf; do [[ -s "${FIG}/${stem}.${ext}" ]] || die "no ${stem}.${ext}"; done
    echo "    ${stem}"
done
grep -A2 '^dataset  *W reads' "${FIG}/figure_numbers.txt" | sed 's/^/    /' | head -3

# The captions, kept off the images. One per kind of figure; the set a figure
# belongs to is in its name.
cat > "${FIG}/captions.md" <<EOF
# Figure captions

Blue is p50T and orange is p50ma throughout. Each of the first four figures is
drawn once per k-mer set, and its file name ends in the set: mori_f3, mori_f6 or
mandarina_7M_f6. Dashed vertical lines mark the threshold the write-up uses:
$(sel_of p50T mori_f3) for p50T and $(sel_of p50ma mori_f3) for p50ma with the *B. mori* sets, and $(sel_of p50ma mandarina_7M_f6) for the *B. mandarina* set.
Calls are also delivered at other thresholds; README.md lists them.

fig_threshold_real, fig_threshold_sim and fig_accuracy each come a second time
with _clean at the end of the name: the same curves without point markers and
without the selected threshold marked, so no bar is singled out either. The
hollow markers for exact zeros stay, because without them a zero on a log axis
reads as a small count, and so do the u50 lines.

**fig_pipeline.** The pipeline for one k-mer set, with each parameter as used.
Solid boxes on the left decide what reaches the output. Dashed boxes on the
right check and report but never filter, and the assembly appears only there.
In a ZW system, sequence present in females and absent from males is W-linked,
so the female-specific set is the W set by construction.

**fig_threshold_real.** Threshold calibration on the real HiFi reads, one
column per dataset. Top, reads classified W as the threshold rises, split by
where their primary alignment is. Middle, reads aligned off the W removed for
every W-aligned read lost at each step, with break-even marked; the coloured bar
is the step that ends on the selected threshold. Bottom, recall and precision,
with the reads whose primary alignment is on the assembled W taken as the W
reads: recall is the W-aligned reads classified W over all $(fmt_int "$(v wtruth:p50T)") such reads in
p50T or $(fmt_int "$(v wtruth:p50ma)") in p50ma, and precision the share of reads classified W that align
to the W. W reads from parts of the W the assembly lacks align elsewhere, so
both are measured against an incomplete assembly.

**fig_threshold_sim.** The same set applied to simulated HiFi reads, where the
origin of every read is known, for each dataset under both simulators. Top,
reads called as the threshold rises, split into those truly from the W and those
from elsewhere; hollow markers are exact zeros, which a log axis cannot
otherwise show. Middle, false positives removed for every true W read lost; the
infinity bars are steps that cost no W read at all, and the coloured bar is the
step that ends on the selected threshold. Bottom, recall and precision.

**fig_accuracy.** Recall, in the dataset's colour, and precision, in grey,
against known read origin on the PBSIM3 reads, with the u50 criterion on the
same reads marked by the dashed horizontal lines.

**fig_kmer_placement.** For each k-mer set, the share of its 31-mers that an
assembly places on its W and nowhere else in that assembly, for the p50T
assembly (B. mori W) and the p50ma assembly (B. mandarina W).
EOF
grep -q '—' "${FIG}/captions.md" && die "a caption contains an em-dash"
echo

# ===========================================================================
# 5. Place the files and write the manifest
# ===========================================================================
for d in mori mandarina validation; do
    [[ -d "${DEL}/${d}" ]] && rm -rf "${DEL:?}/${d}" && echo "  removed the stale ${d}/ layout"
done
# Files an earlier run placed under names no longer delivered are moved out of
# the folder, so copying it to the shared one cannot carry them along.
declare -A KEEP
KEEP["panel_summary.tsv"]=1
for t in "${TABLES[@]}"; do IFS='|' read -r ds set _ <<<"${t}"; KEEP["${ds}_${set}_kmers_all.tsv"]=1; KEEP["${ds}_${set}_kmers_W.tsv"]=1; done
for c in "${CALLS[@]}"; do
    IFS='|' read -r ds set thr <<<"${c}"; k="${ds}_${set}_k${thr}"
    KEEP["${k}_W_reads.fasta"]=1; KEEP["read_ids/${k}_W_reads.ids"]=1; KEEP["read_info/${k}_W_reads.info.txt"]=1
done
OLDDIR="${KROOT}/Deliverables_superseded/${STAMP}"
while IFS= read -r f; do
    rel="${f#${DEL}/}"; rel="${rel#supporting/}"
    [[ -n "${KEEP[${rel}]:-}" ]] && continue
    mkdir -p "${OLDDIR}/$(dirname "${f#${DEL}/}")"
    mv "${f}" "${OLDDIR}/${f#${DEL}/}" && echo "  moved ${f#${DEL}/} to ${OLDDIR}/"
done < <(find "${DEL}" -maxdepth 1 -type f \( -name '*.tsv' -o -name '*.fasta' \)
         find "${DEL}/supporting/read_ids" "${DEL}/supporting/read_info" -maxdepth 1 -type f 2>/dev/null)
MAN="${DEL}/MANIFEST.txt"
hsize() { stat -c%s "$1" | awk '{ if ($1 >= 1073741824) printf "%.1fG", $1/1073741824;
          else if ($1 >= 1048576) printf "%.0fM", $1/1048576; else if ($1 >= 1024) printf "%.0fK", $1/1024; else printf "%dB", $1 }'; }
{
    echo "MANIFEST"
    echo "generated ${STAMP}"
    echo
    echo "${#TABLES[@]} pairs of k-mer tables and ${#CALLS[@]} FASTA files of called reads at the"
    echo "top level; README.md says what each is. Figures are under figures/, and"
    echo "everything under supporting/ is there to check the rest. Each file was"
    echo "copied from the path shown beneath it. A FASTA's md5 is of the whole file;"
    echo "a table's is of its rows, every line not starting with #."
    echo
} > "${MAN}.part"
place() {   # destination, source, description, unit
    local dst="$1" src="$2" desc="$3" unit="$4" rows md5=""
    cp -p "${src}" "${dst}"
    case "${dst}" in
        *.fasta)     rows="$(fmt_int "$(grep -c '^>' "${dst}")") ${unit}"; md5=$(md5sum "${dst}" | awk '{ print $1 }') ;;
        *.ids|*.txt) rows="$(fmt_int "$(grep -c '' "${dst}")") ${unit}" ;;
        *)           rows="$(fmt_int $(( $(grep -vc '^#' "${dst}") - 1 ))) ${unit}"; md5=$(header_md5 "${dst}") ;;
    esac
    {
        printf '%-46s %6s  %-16s %s\n' "${dst#${DEL}/}" "$(hsize "${dst}")" "${rows}" "${desc}"
        printf '%-46s         from %s\n' "" "${src}"
        [[ -n "${md5}" ]] && printf '%-46s         md5 %s\n' "" "${md5}"
    } >> "${MAN}.part"
}
setdesc() { echo "B. $(panel_of "$1") set $1 ($(v rule:$1))"; }
for t in "${TABLES[@]}"; do
    IFS='|' read -r ds set _ <<<"${t}"
    place "${DEL}/${ds}_${set}_kmers_all.tsv" "${SRCF[${ds}_${set}:all]}" "${ds}, $(setdesc "${set}"): every k-mer, by library" "k-mers"
    place "${DEL}/${ds}_${set}_kmers_W.tsv"   "${SRCF[${ds}_${set}:W]}"   "${ds}, $(setdesc "${set}"): those ${ds}'s assembly places only on its W" "k-mers"
done
echo >> "${MAN}.part"
for c in "${CALLS[@]}"; do
    IFS='|' read -r ds set thr <<<"${c}"; k="${ds}_${set}_k${thr}"
    place "${DEL}/${k}_W_reads.fasta" "${SRCF[${k}:fasta]}" "${ds} HiFi reads called at >= ${thr}, $(setdesc "${set}")" "reads"
    place "${DEL}/supporting/read_ids/${k}_W_reads.ids" "${SRCF[${k}:ids]}" "the same, read names only" "ids"
    place "${DEL}/supporting/read_info/${k}_W_reads.info.txt" "${SRCF[${k}:info.txt]}" "how that FASTA was made" "lines"
done
echo >> "${MAN}.part"
for f in "${FIG}"/fig_*.png "${FIG}"/fig_*.pdf; do
    case "${f##*/}" in
        fig_pipeline_*)       by=plot_pipeline.py ;;
        fig_threshold_*)      by=plot_threshold.py ;;
        fig_accuracy_*)       by=plot_accuracy.py ;;
        fig_kmer_placement*)  by=plot_placement.py ;;
    esac
    printf '%-46s %6s  %s\n' "${f#${DEL}/}" "$(hsize "${f}")" "drawn by ${by}; its command is in figures/inputs.txt" >> "${MAN}.part"
done
printf '%-46s %6s  %s\n' "figures/captions.md" "$(hsize "${FIG}/captions.md")" "the captions, kept off the images" >> "${MAN}.part"
printf '%-46s %6s  %s\n' "figures/inputs.txt" "$(hsize "${FIG}/inputs.txt")" "every figure command, with the files it read" >> "${MAN}.part"
printf '%-46s %6s  %s\n' "figures/figure_numbers.txt" "$(hsize "${FIG}/figure_numbers.txt")" "what the figure scripts printed: the numbers behind each figure" >> "${MAN}.part"
echo >> "${MAN}.part"
{ head -1 "${PART}/p50T_W_truth/W_truth.tsv"
  for ds in p50T p50ma; do tail -n +2 "${PART}/${ds}_W_truth/W_truth.tsv"; done; } > "${DEL}/supporting/W_truth.tsv"
(( $(wc -l < "${DEL}/supporting/W_truth.tsv") == 3 )) || die "supporting/W_truth.tsv should hold a header and two datasets"
printf '%-46s %6s  %-16s %s\n' "supporting/W_truth.tsv" "$(hsize "${DEL}/supporting/W_truth.tsv")" "2 datasets" \
    "reads of each whole HiFi dataset with their primary alignment on the assembled W; written by 46_real_W_truth.sh" >> "${MAN}.part"
printf '%-46s         from %s\n' "" "${PART}/<dataset>_W_truth/W_truth.tsv" >> "${MAN}.part"
place "${DEL}/supporting/sex_calls.tsv"       "${VAL}/sex_calls.tsv"         "sexing of every library: depth ratio, read ratio, both calls" "libraries"
place "${DEL}/supporting/validated.tsv"       "${VAL}/validated.tsv"         "the libraries whose two measures agreed" "libraries"
place "${DEL}/supporting/mori_panel.csv"      "${META}/mori_trait.csv"       "the B. mori panel as used, with called sex" "libraries"
place "${DEL}/supporting/mandarina_panel.csv" "${META}/mandarina_trait.csv"  "the B. mandarina panel as used, with called sex" "libraries"
# The panel summary is delivered once, at the top level, where
# 16_panel_summary.sh writes it. The copy earlier runs put under supporting/
# went unlisted beside an unlisted original, so it is removed.
rm -f "${DEL}/supporting/panel_summary.tsv"
if [[ -n "${PANEL_SUMMARY}" ]]; then
    [[ "$(readlink -f "${PANEL_SUMMARY}")" == "$(readlink -f "${DEL}/panel_summary.tsv")" ]] \
        || cp -p "${PANEL_SUMMARY}" "${DEL}/panel_summary.tsv"
    printf '%-46s %6s  %-16s %s\n' "panel_summary.tsv" "$(hsize "${DEL}/panel_summary.tsv")" \
        "$(grep -vc '^#' "${DEL}/panel_summary.tsv") lines" "both panels summarised, with per-library detail; written by 16_panel_summary.sh" >> "${MAN}.part"
    printf '%-46s         from %s\n' "" "${PANEL_SUMMARY}" >> "${MAN}.part"
fi
if [[ -d "${VAL}/indexcov" ]]; then
    mkdir -p "${DEL}/supporting/indexcov"
    cp -p "${VAL}/indexcov"/*.html "${DEL}/supporting/indexcov/" 2>/dev/null
    printf '%-46s %6s  %-16s %s\n' "supporting/indexcov/" "-" "$(ls "${DEL}/supporting/indexcov"/*.html 2>/dev/null | wc -l) files" \
        "indexcov coverage plots across each panel" >> "${MAN}.part"
fi
mv "${MAN}.part" "${MAN}"

# ===========================================================================
# 6. The README
# ===========================================================================
row() {   # dataset set threshold
    local k="$1_$2_k$3"
    printf '| %s | %s | %s | %s%% | %s%% | %s%% | %s%% | %s | %s%% |\n' "$1" "$2" "$3" \
        "$(p1 "$(v recall:pbsim3:${k})")" "$(p1 "$(v precision:pbsim3:${k})")" \
        "$(p1 "$(v recall:badread:${k})")" "$(p1 "$(v precision:badread:${k})")" \
        "$(fmt_int "$(v called:${k})")" "$(pct "$(v onW:${k})" "$(v called:${k})")"
}
wfrac() { pct "$(v W_only:$1:$2)" "$(v size:$1)"; }
rows=$(for c in "${CALLS[@]}"; do IFS='|' read -r ds set thr <<<"${c}"; row "${ds}" "${set}" "${thr}"; done)
d_rec_ma=$(awk -v a="$(v recall:pbsim3:p50ma_mori_f3_k50)" -v b="$(v recall:pbsim3:p50ma_mori_f6_k50)" 'BEGIN { printf "%.1f", 100 * (a - b) }')
d_prec_ma=$(awk -v a="$(v precision:pbsim3:p50ma_mori_f3_k50)" -v b="$(v precision:pbsim3:p50ma_mori_f6_k50)" 'BEGIN { printf "%.1f", 100 * (b - a) }')
lost_f6=$(pct $(( V[size:mori_f3] - V[size:mori_f6] )) "$(v size:mori_f3)")
lost_f6_W=$(pct $(( V[W_only:mori_f3:${A_T}] - V[W_only:mori_f6:${A_T}] )) "$(v W_only:mori_f3:${A_T})")
ex_hdr=$(grep -m1 '^>' "${DEL}/p50T_mori_f3_k50_W_reads.fasta" | sed 's/^>//')
read -r c_acc c_ann c_ratio <<<"$(v contra)"
read -r a_acc a_ratio <<<"$(v ambig)"
read -r o_acc o_ratio <<<"${V[outlier]:-}"
if [[ "$(v maleci:p50T_mori_f3)" == "1" ]]; then
    male_cols="Male columns were recounted keeping single observations, so they read 0 or 1, and a k-mer absent from every male is stronger evidence than one seen once in several."
else
    male_cols="Male columns come from the same databases the selection used, which do not store a single observation, so every male column is 0."
fi
captions=$(sed '1{/^# /d}' "${DEL}/figures/captions.md" | sed '/./,$!d')
panel_para=""
if [[ -s "${DEL}/panel_summary.tsv" ]]; then
    # Described only as far as checked: the rows for every female rule are there.
    for f in 3 4 5 6; do
        grep -q "^female_specific_f${f}[[:space:]]" "${DEL}/panel_summary.tsv" \
            || die "panel_summary.tsv has no female_specific_f${f} row; the README describes it as having one"
    done
    grep -q "^dataset[[:space:]]set[[:space:]]female_rule[[:space:]]threshold" "${DEL}/panel_summary.tsv" \
        || die "panel_summary.tsv has no RESULTS block; rerun 16_panel_summary.sh"
    nres=$(awk '/^dataset\tset\tfemale_rule\tthreshold/ { on = 1; next } on && !/^#/ && NF' "${DEL}/panel_summary.tsv" | wc -l)
    (( nres == ${#CALLS[@]} )) || die "panel_summary.tsv has ${nres} result rows for ${#CALLS[@]} delivered FASTAs; rerun 16_panel_summary.sh"
    panel_para="\`panel_summary.tsv\` summarises both Illumina panels and every library in
them, as written by 16_panel_summary.sh on $(awk -F'\t' '/^# generated/ { print substr($2, 1, 10); exit }' "${DEL}/panel_summary.tsv"). It gives the size of each panel's set,
and the part of it each assembly places only on its W, under every female rule
from 3 of 6 to 6 of 6, and a row for each of the ${nres} FASTA files with recall and
precision under each simulator and the real reads called.
"
fi

cat > "${DEL}/README.md.part" <<EOF
# Female-specific k-mers and W-linked PacBio reads

${STAMP}

These files identify PacBio HiFi reads from the W chromosome, using 31-mers
present in female and absent from male Illumina resequencing. \`MANIFEST.txt\`
lists every file with its size, its row count, the path it came from and its
checksum.

## The two PacBio datasets

p50T is SRR23490963, annotated against p50T_ASM2736675v1, and is *B. mori*
throughout. p50ma is DRR452101, annotated against p50ma_ASM3026992v2, which is
a hybrid: its autosomes and Z are *B. mori*, and its W and mitochondrion are
*B. mandarina*. DRR452102 is a second run of the same p50ma library and is not
used; pooling it doubles every count and changes nothing else.

## The k-mer sets

Each set comes from one Illumina panel, sexed from Z coverage before any k-mer
was counted: *B. mori*, $(v nf:mori) female and $(v nm:mori) male, and *B. mandarina*,
$(v nf:mandarina) female and $(v nm:mandarina) male. A 31-mer is kept if it is seen at least 4 times
in enough of the panel's females and fewer than 2 times in every one of its
males. How many females is enough is what separates the sets, and their names
say it:

| set | panel | rule | k-mers |
|---|---|---|---|
| mori_f3 | *B. mori* | $(v rule:mori_f3) | $(fmt_int "$(v size:mori_f3)") |
| mori_f6 | *B. mori* | $(v rule:mori_f6) | $(fmt_int "$(v size:mori_f6)") |
| mandarina_7M_f6 | *B. mandarina* | $(v rule:mandarina_7M_f6) | $(fmt_int "$(v size:mandarina_7M_f6)") |

mori_f3 is the set delivered first. mori_f6 is added so that the *B. mori* and
*B. mandarina* results can be compared under the same female rule.

## The files

For each PacBio dataset and k-mer set, two tables:

    <dataset>_<set>_kmers_all.tsv   every k-mer in the set, one count column per library
    <dataset>_<set>_kmers_W.tsv     the subset the dataset's own assembly places only on its W

and for each threshold the calls were made at, the reads:

    <dataset>_<set>_k<threshold>_W_reads.fasta

The mori sets on p50T compare like with like. The mori sets on p50ma are
cross-species: *B. mori* k-mers against a *B. mandarina* W. The mandarina set on
p50ma matches the species of that W.

Files delivered before 29 October had shorter names. Each was compared with
the file that replaces it when this set was assembled:

| earlier name | now | what changed |
|---|---|---|
${LEGACY_ROWS}
${panel_para}
## Results

| reads | set | threshold | recall, PBSIM3 | precision, PBSIM3 | recall, badread | precision, badread | real reads called | on the assembled W |
|---|---|---|---|---|---|---|---|---|
${rows}

Recall and precision come from simulated HiFi reads, generated from each
dataset's own assembly with PBSIM3 and, separately, with badread, so the
chromosome every read came from is recorded. Recall is the share of reads
simulated from the assembled W that were called; precision is the share of
called reads that were simulated from it. Both are measured against the
assembled W. W sequence the assembly lacks is never simulated and so is not
tested, and W sequence the assembly has placed on another chromosome counts as
a false call.

The real reads carry no such record. The last column is the share of called
reads whose primary alignment lands on the assembled W, which is agreement with
an incomplete assembly rather than accuracy: a real W read from a part of the W
that was never assembled lands somewhere else. Taking those W-aligned reads as
the W reads anyway, the real reads can be scored the way the simulated ones
are, and \`results/threshold_table.md\` in the repository does so: of all the
reads, $(fmt_int "$(v wtruth:p50T)") of $(fmt_int "$(v wtruth_reads:p50T)") in p50T and $(fmt_int "$(v wtruth:p50ma)") of $(fmt_int "$(v wtruth_reads:p50ma)") in p50ma have their
primary alignment on the assembled W (\`supporting/W_truth.tsv\`), counted with
the same alignment the calls were checked against.

## What the results show

The mori sets recover nearly every simulated p50T W read. On p50ma they work
across the species boundary: only $(wfrac mori_f3 ${A_M})% of mori_f3 sits on p50ma's W, against
$(wfrac mori_f3 ${A_T})% on p50T's, yet at 50 it still recovers $(p1 "$(v recall:pbsim3:p50ma_mori_f3_k50)")% of the simulated W reads
at $(p1 "$(v precision:pbsim3:p50ma_mori_f3_k50)")% precision.

Requiring all six females makes little difference on p50T. On p50ma, at 50, it
costs ${d_rec_ma} points of recall for ${d_prec_ma} points of precision, and the real p50ma
calls fall from $(fmt_int "$(v called:p50ma_mori_f3_k50)") to $(fmt_int "$(v called:p50ma_mori_f6_k50)"). The two rules are not equivalent even
on this laboratory panel: requiring all six removes ${lost_f6}% of the set, and
${lost_f6_W}% of the k-mers it places on p50T's assembled W.

The mandarina set performs far worse on p50ma than either mori set, although
its species matches p50ma's W. At 70 it reaches $(p1 "$(v recall:pbsim3:p50ma_mandarina_7M_f6_k70)")% recall at
$(p1 "$(v precision:pbsim3:p50ma_mandarina_7M_f6_k70)")% precision, so about half of what it calls is not from the
assembled W. Its k-mers also sit on p50T's *B. mori* W far more than on p50ma's
*B. mandarina* one, $(wfrac mandarina_7M_f6 ${A_T})% of the set against $(wfrac mandarina_7M_f6 ${A_M})%, the same proportional loss
the mori set shows between the two Ws. We have not yet established why. One
possibility is that the six wild females and the p50ma W come from different
*B. mandarina* populations, which the panel's mitochondrial sequence can test.

## Thresholds

A read is called W-linked when at least the threshold number of its 31-mers are
in the set. There is no fraction and no length term, so the rule does not
depend on read length. Raising the threshold trades recall for precision, and
every threshold tested is scored, on both simulators and on the real reads, in
\`results/threshold_table.md\` in the repository.

The write-up uses mori_f3 at $(sel_of p50T mori_f3) on p50T and at $(sel_of p50ma mori_f3) on p50ma, and those are the
thresholds the figures mark. On p50T, PBSIM3 puts both its best F1 and its
fewest misclassified reads (W reads missed plus false calls) at $(v bestt:pbsim3:p50T_mori_f3), and on the
real reads every step up to $(v knee:p50T_mori_f3) removes more reads off the assembled W than on
it; badread puts its best F1 lower, at $(v bestt:badread:p50T_mori_f3). From 50 to 70 the p50T calls
go from $(p1 "$(v recall:pbsim3:p50T_mori_f3_k50)")% recall at $(p1 "$(v precision:pbsim3:p50T_mori_f3_k50)")% precision to $(p1 "$(v recall:pbsim3:p50T_mori_f3_k70)")% at $(p1 "$(v precision:pbsim3:p50T_mori_f3_k70)")% (PBSIM3). On
p50ma, PBSIM3 puts both at $(v bestt:pbsim3:p50ma_mori_f3) and badread its best F1 at $(v bestt:badread:p50ma_mori_f3), and the real reads side
with PBSIM3: from 40 to 50 each on-W read lost still removes
$(v step:p50ma_mori_f3:40:50) off-W reads, and from 50 to 60 only $(v step:p50ma_mori_f3:50:60).

The other thresholds are delivered for comparison. 50 on p50T was the first
choice, made on the real reads before the simulations existed: on the first
ladder, of 20, 50, 100 and up, the step from 50 to 100 still removed $(v trade:p50T) reads
off the W for every read on it lost on p50T, against $(v trade:p50ma) on p50ma. 30 is
delivered on p50ma because badread puts the best F1 for both mori sets there,
while PBSIM3 puts it at $(v bestt:pbsim3:p50ma_mori_f3) for mori_f3 and $(v bestt:pbsim3:p50ma_mori_f6) for mori_f6. At 30 the mori_f3 calls
recover $(p1 "$(v recall:pbsim3:p50ma_mori_f3_k30)")% of the simulated W reads at $(p1 "$(v precision:pbsim3:p50ma_mori_f3_k30)")% precision, against $(p1 "$(v recall:pbsim3:p50ma_mori_f3_k50)")% at
$(p1 "$(v precision:pbsim3:p50ma_mori_f3_k50)")% at 50 (PBSIM3). mori_f6 is delivered at 50 on p50T and at 30 and 50 on
p50ma; its figures mark $(sel_of p50T mori_f6) and $(sel_of p50ma mori_f6) like mori_f3's, so the two sets can be compared
at the thresholds the write-up uses. On the real reads the mori_f6 steps pay up
to $(v knee:p50T_mori_f6) on p50T, and from 40 to 50 on p50ma they still remove $(v step:p50ma_mori_f6:40:50) off-W reads per on-W
read lost, from 50 to 60 only $(v step:p50ma_mori_f6:50:60).

For the mandarina set, 70 is where F1 peaks under both simulators, and it is
the threshold its figures mark. 30 and 50 are delivered beside it to show the
trade: from 70 down to 30, recall rises from
$(p1 "$(v recall:pbsim3:p50ma_mandarina_7M_f6_k70)")% to $(p1 "$(v recall:pbsim3:p50ma_mandarina_7M_f6_k30)")% while precision falls from $(p1 "$(v precision:pbsim3:p50ma_mandarina_7M_f6_k70)")% to $(p1 "$(v precision:pbsim3:p50ma_mandarina_7M_f6_k30)")% (PBSIM3).
200 is delivered as well, because counting a missed W read and a false call the
same, both simulators have the fewest misclassified reads there: from 70 up to
200, recall falls from $(p1 "$(v recall:pbsim3:p50ma_mandarina_7M_f6_k70)")% to $(p1 "$(v recall:pbsim3:p50ma_mandarina_7M_f6_k200)")% while precision rises from
$(p1 "$(v precision:pbsim3:p50ma_mandarina_7M_f6_k70)")% to $(p1 "$(v precision:pbsim3:p50ma_mandarina_7M_f6_k200)")% (PBSIM3). F1 peaks lower because, with recall this low, it
weighs each W read lost more heavily than each false call removed. The real
reads would put it higher still: on them every step up to $(v knee:p50ma_mandarina_7M_f6) removes more reads
off the assembled W than on it.

## Figures

In \`figures/\`, each as PNG and PDF, in the design of the write-up. Every value
they show is read from the tables named in \`figures/inputs.txt\`, and the
numbers behind them are in \`figures/figure_numbers.txt\`. The real-read sweeps
were rerun on 29 October on the rungs of the simulated ones (20, 30, 40, 50, 60,
70, 80, 100, 150, 200, 300, 500, 1000), so every delivered threshold is a rung.

${captions}

## How the k-mers were produced

Every Illumina library was aligned with bwa mem 0.7.19 to the *B. mandarina*
reference GCA_030267445.2 (ASM3026744v2) with its mitogenome added. That
reference carries no W, which is deliberate: W repeats would distort coverage
elsewhere. Sex was called from the ratio of Z to autosomal coverage, measured
two ways that share no code, mosdepth 0.3.11 mean depth at mapping quality 20
or more, and samtools 1.22.1 idxstats mapped reads per base, and a library was
called only where the two agreed. goleft indexcov was run across each panel
for inspection; its plots are in \`supporting/indexcov/\`, and it was not part
of the call.

On the depth measure, females sit at $(v rlo:mori:F) to $(v rhi:mori:F) and males at
$(v rlo:mori:M) to $(v rhi:mori:M) in the *B. mori* panel, and at $(v rlo:mandarina:F) to $(v rhi:mandarina:F) and $(v rlo:mandarina:M) to $(v rhi:mandarina:M) in the
*B. mandarina* one. The male ratios sit above 1 because
the mapping-quality filter removes proportionally more depth from the more
repetitive autosomes. Mean autosomal depth runs $(v dlo:mori) to $(v dhi:mori)x across the
*B. mori* libraries and $(v dlo:mandarina) to $(v dhi:mandarina)x across the *B. mandarina* ones.

${c_acc} is annotated male but its ratio is ${c_ratio}, so it is female on
coverage and is counted as one. ${a_acc} was excluded because its two
measures disagree, at a depth ratio of ${a_ratio}. $(v lowdepth) was excluded because
almost nothing mapped. ${o_acc:+${o_acc} is kept as female, but at ${o_ratio} it sits well above every other female.}

Each library was counted at k = 31 with KMC, keeping k-mers seen at least
twice, and the sets were selected from those databases with kmc_tools 3.2.4.
The male requirement is fewer than 2 rather than none, because a single
observation in a male is as likely to be a sequencing error as real sequence.

## Reading the FASTA files

    >${ex_hdr}

\`aln\` is where the read's primary alignment landed on the dataset's assembly,
and \`aln_cov\` what fraction of the read it covered. Neither was used in the
call. The FASTA files are plain, one line per sequence, so any FASTA reader
takes them. What each one is, its set, rule, threshold, panel and md5, is in the
matching file under \`supporting/read_info/\`. The files delivered before
29 October began with a block of comment lines starting with \`;\`, which seqkit
and KMC both refuse; those comments are now in the description files.

## Reading the k-mer tables

One row per k-mer, then a placement column for each assembly, then one count
column per library named \`<accession>_<sex>\`. The placement columns say where
the k-mer sits in that assembly: on the W and nowhere else, on the W and also
elsewhere, elsewhere only, or absent. They are recorded, not applied. The
assembled W is incomplete, so k-mers absent from an assembly are expected and
are not the same thing as wrong.

Female columns come from databases that keep k-mers seen at least twice, so a 0
means not seen twice rather than never seen. ${male_cols}
EOF

grep -q '—' "${DEL}/README.md.part" && die "the README contains an em-dash"
# Numbers substituted into hand-wrapped text leave some lines far longer than
# others. Prose paragraphs are rewrapped; headings, tables and indented blocks
# are left exactly as written.
"${PLOT_PY}" - "${DEL}/README.md.part" <<'PY' || die "could not rewrap the README"
import sys, textwrap
path = sys.argv[1]
blocks = open(path).read().split("\n\n")
out = []
for b in blocks:
    lines = b.split("\n")
    if any(l.startswith(("|", "    ", "#")) for l in lines) or not b.strip():
        out.append(b)
    else:
        out.append(textwrap.fill(" ".join(l.strip() for l in lines), width=79,
                                 break_long_words=False, break_on_hyphens=False))
open(path, "w").write("\n\n".join(out))
PY
mv "${DEL}/README.md.part" "${DEL}/README.md"

# ===========================================================================
# 7. Report
# ===========================================================================
echo "=============================================================="
echo " Delivered"
echo "=============================================================="
for t in "${TABLES[@]}"; do
    IFS='|' read -r ds set _ <<<"${t}"
    for f in "${ds}_${set}_kmers_all.tsv" "${ds}_${set}_kmers_W.tsv"; do printf '  %-44s %7s\n' "${f}" "$(hsize "${DEL}/${f}")"; done
done
for c in "${CALLS[@]}"; do
    IFS='|' read -r ds set thr <<<"${c}"; f="${ds}_${set}_k${thr}_W_reads.fasta"
    printf '  %-44s %7s\n' "${f}" "$(hsize "${DEL}/${f}")"
done
echo
echo "  ${DEL}/README.md"
echo "  ${MAN}"
echo "  ${DEL}/figures/"
echo
echo "  Nothing has been copied to the shared folder. When this has been read:"
echo "    rsync -a ${DEL}/ /nfs/work/jwalters/Bombyx_K_mer/"
