#!/bin/bash
#
# 44_simulated_partition.sh
#
# Martina asked us to partition the simulated HiFi reads with the female-specific
# k-mer sets, so the method can be assessed the way the u50 criterion was
# assessed (reads which aligned to the male assembly over less than 50% of their
# length).
#
# The simulation is the only place where the true origin of every read is known.
# That changes how the threshold is set. On the real data we had no truth, so we
# calibrated by a marginal trade against an incomplete assembly, and the
# resulting percentages were agreement, not accuracy. Here recall and the false
# positive count are measured directly. The two numbers must not be conflated,
# and this script keeps them apart: the real-data threshold of 50 is carried in
# as a reference line only, and the simulated sweep is run from scratch because
# the error profiles differ (PBSIM3 99.52% aggregate identity against 99.62 to
# 99.67% for the real libraries) and a k-mer only survives if every base in it
# is right.
#
# Steps, in order. Each one is a separate invocation so the cheap ones can be
# checked before the expensive ones run.
#
#   check    locate every input, print what was found, change nothing
#   sweep    call at a ladder of thresholds, score each against truth
#   call     apply the chosen threshold and write the partition
#   density  how many of these k-mers each read carries, from the rungs the
#            sweep already wrote, to test whether they are evenly spread
#   u50      rebuild the published criterion on the same reads
#   windows  proportion of 5 kb windows along the W covered by each read set
#   report   assemble one table per dataset
#
# Usage:
#   STEP=check  bash 44_simulated_partition.sh
#   STEP=sweep  DATASET=p50T SIM=pbsim3 bash 44_simulated_partition.sh
#   STEP=call   DATASET=p50T SIM=pbsim3 MIN_KMERS=50 bash 44_simulated_partition.sh
#
# Submit the sweep, call, u50 and windows steps the same way script 41 was
# submitted. The check and report steps are light enough to run on the login
# node.

set -euo pipefail

STEP="${STEP:-check}"
ROOT="${ROOT:-/scratch/y344n359/Bombyx_W_chromosome}"
THREADS="${THREADS:-16}"
K="${K:-31}"
WINDOW="${WINDOW:-5000}"

# The real-data threshold, drawn on the sweep plot for comparison. It is not
# applied here and nothing in this script defaults to it.
REFERENCE_MIN="${REFERENCE_MIN:-50}"

# The truth tables in this project have a header line and three columns,
# read_id, compartment, contig. Recall is counted on the compartment, "W",
# not on the contig name, so a W split over more than one contig still
# counts once. W_NAME below is the sequence name in the assembly, which is
# a different string and is used only for the window metric.
TRUTH_COL="${TRUTH_COL:-2}"
TRUTH_W="${TRUTH_W:-W}"

# Threshold ladder for the sweep. Deliberately finer below 100 than the
# real-data sweep, because that is where both datasets elbowed.
LADDER="${LADDER:-10 20 30 40 50 60 70 80 100 150 200 300 500 1000}"

# Same module block as 41. Without it the check step reports kmc, minimap2 and
# samtools missing on a login node that has them, which is a false alarm.
module purge 2>/dev/null || true
module load seqkit/2.13.0 kmc/3.2.4 minimap2/2.30 samtools/1.22.1 2>/dev/null \
  || { module load seqkit 2>/dev/null; module load kmc 2>/dev/null
       module load minimap2 2>/dev/null; module load samtools 2>/dev/null; } \
  || true   # set -e is on: without this a shell with no modules exits silently

WORK="${ROOT}/Simulation/partition"
CFG="${WORK}/config.sh"
mkdir -p "${WORK}"

msg() { printf '%s  %s\n' "$(date '+%F %T')" "$*" >&2; }
# column(1) is not everywhere. Falling back to cat keeps the numbers readable
# rather than killing the step that just computed them.
tbl() {
    # Redirect rather than pass a filename: some column(1) builds ignore the
    # argument and read stdin, which under sbatch never closes.
    if command -v column >/dev/null 2>&1; then
        column -t < "$1"
    else
        cat "$1"
    fi
}
die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

# ---------------------------------------------------------------- configuration
#
# check writes a skeleton of this file from what it discovers. Fill in anything
# it could not work out, then rerun check until it passes. Every later step
# sources it, so there is one place where the paths live and no step can quietly
# disagree with another about which file it is reading.

# NOT a function. `declare -A` inside one is local to it, so sourcing the
# config from within a function leaves the arrays undefined to the caller, and
# the next subscript is then evaluated arithmetically: ${SIM_READS[p50T:badread]}
# fails with "p50T: unbound variable" rather than anything that points at the
# real cause. So this is a top-level block, included where it is needed.
load_config() {
    die "load_config must not be called: source the config at top level"
}

# Resolve one config value for a dataset/sim pair out of the arrays in config.sh.
cfg() {
    local name="$1" key="$2"
    declare -n arr="${name}"
    local v="${arr[${key}]:-}"
    [[ -n "${v}" ]] || die "config.sh has no ${name}[${key}]. Fill it in and rerun."
    printf '%s' "${v}"
}

# ---------------------------------------------------------------------- check

if [[ "${STEP}" == "check" ]]; then
    msg "looking under ${ROOT}"

    echo
    echo "=== 1. simulated read files ==="
    # The depth here is 7 on purpose. An earlier search in this project used
    # -maxdepth 3 and silently missed files one level deeper.
    find "${ROOT}" -maxdepth 7 -type f \
        \( -iname '*.fastq.gz' -o -iname '*.fq.gz' -o -iname '*.fastq' \
           -o -iname '*.fq' -o -iname '*.fasta' -o -iname '*.fa' \) \
        \( -ipath '*sim*' -o -iname '*badread*' -o -iname '*pbsim*' \) \
        -printf '%10s  %p\n' 2>/dev/null | sort -k2 || true

    echo
    echo "=== 2. candidate truth files ==="
    find "${ROOT}" -maxdepth 7 -type f \
        \( -iname '*truth*' -o -iname '*.maf' -o -iname '*.maf.gz' \
           -o -iname '*origin*' -o -iname '*provenance*' \) \
        -printf '%10s  %p\n' 2>/dev/null | sort -k2 || true

    echo
    echo "=== 3. k-mer set databases ==="
    find "${ROOT}" -maxdepth 7 -name '*.kmc_pre' \
        -printf '%10s  %p\n' 2>/dev/null | sed 's/\.kmc_pre$//' | sort -k2 || true

    echo
    echo "=== 4. dumped k-mer tables (fallback if a database is gone) ==="
    for d in /nfs/work/jwalters/Bombyx_K_mer "${ROOT}/../Bombyx_W_kmer/Deliverables"; do
        [[ -d "${d}" ]] && find "${d}" -maxdepth 1 -name '*_kmers_*.tsv' \
            -printf '%10s  %p\n' 2>/dev/null | sort -k2
    done || true

    echo
    echo "=== 5. assemblies ==="
    find "${ROOT}" -maxdepth 7 -type f \
        \( -iname '*.fna' -o -iname '*.fna.gz' -o -iname '*.fasta' -o -iname '*.fasta.gz' \
           -o -iname '*.fa' -o -iname '*.fa.gz' -o -iname '*.fas' -o -iname '*.fas.gz' \) \
        -ipath '*ssembl*' -printf '%10s  %p\n' 2>/dev/null | sort -k2 || true

    echo
    echo "=== 6. tools ==="
    for t in kmc kmc_tools seqkit minimap2 samtools; do
        if command -v "${t}" >/dev/null 2>&1; then
            printf '  %-10s %s\n' "${t}" "$(command -v "${t}")"
        else
            printf '  %-10s MISSING\n' "${t}"
        fi
    done

    if [[ ! -f "${CFG}" ]]; then
        msg "writing a config skeleton to ${CFG}"
        cat > "${CFG}" <<'EOF'
# Filled in by hand from the output of STEP=check. Keys are DATASET:SIM.
#
# SIM_READS       the simulated read file
# TRUTH           two columns, read id and true origin sequence, no header.
#                 If the simulator left a MAF or a name-encoded origin instead,
#                 build the tsv once and point here; every step reads only this.
# FEMALE_SET_DB   KMC database of the full female-specific set (1,144,328 31-mers)
# W_ONLY_SET_DB   KMC database of that dataset's W_only subset
# FEMALE_REF      assembly whose W the windows are measured along
# W_NAME          the W sequence name in FEMALE_REF, exactly as in the fasta
# MALE_REF        assembly used for the u50 criterion

declare -A SIM_READS=(
  [p50T:badread]=""
  [p50T:pbsim3]=""
  [p50ma:badread]=""
  [p50ma:pbsim3]=""
)

declare -A TRUTH=(
  [p50T:badread]=""
  [p50T:pbsim3]=""
  [p50ma:badread]=""
  [p50ma:pbsim3]=""
)

declare -A FEMALE_SET_DB=(
  [p50T]=""
  [p50ma]=""
)

declare -A W_ONLY_SET_DB=(
  [p50T]=""
  [p50ma]=""
)

declare -A FEMALE_REF=(
  [p50T]=""
  [p50ma]=""
)

declare -A W_NAME=(
  [p50T]=""
  [p50ma]=""
)

declare -A MALE_REF=(
  [p50T]=""
  [p50ma]=""
)
EOF
        echo
        msg "config skeleton written. Fill it in from the listings above, then rerun check."
        exit 0
    fi

    # Config exists: validate it rather than rediscovering.
    [[ -f "${CFG}" ]] || die "no config at ${CFG}. Run STEP=check first."
    # shellcheck disable=SC1090
    source "${CFG}"
    echo
    echo "=== 7. config validation ==="
    bad=0
    for ds in p50T p50ma; do
        for sim in badread pbsim3; do
            key="${ds}:${sim}"
            r="${SIM_READS[${key}]:-}"; t="${TRUTH[${key}]:-}"
            if [[ -z "${r}" ]]; then
                printf '  %-16s reads   NOT SET\n' "${key}"; bad=1
            elif [[ ! -s "${r}" ]]; then
                printf '  %-16s reads   MISSING %s\n' "${key}" "${r}"; bad=1
            else
                printf '  %-16s reads   ok\n' "${key}"
            fi
            if [[ -z "${t}" ]]; then
                printf '  %-16s truth   NOT SET\n' "${key}"; bad=1
            elif [[ ! -s "${t}" ]]; then
                printf '  %-16s truth   MISSING %s\n' "${key}" "${t}"; bad=1
            else
                # Truth must be two columns and must contain the W name, or the
                # recall denominator is zero and every later number is a lie.
                ncol=$(head -1 "${t}" | awk -F'\t' '{ print NF }')
                nw=$(awk -F'\t' -v c="${TRUTH_COL}" -v w="${TRUTH_W}" '
                        FNR == 1 && $1 == "read_id" { next }
                        $c == w { n++ } END { print n + 0 }' "${t}")
                printf '  %-16s truth   ok, %s columns, %s reads with %s=%s\n' \
                    "${key}" "${ncol}" "${nw}" "column ${TRUTH_COL}" "${TRUTH_W}"
                if (( ncol < TRUTH_COL )); then
                    printf '  %-16s truth   WRONG SHAPE, fewer than %s columns\n' \
                        "${key}" "${TRUTH_COL}"; bad=1
                fi
                if (( nw == 0 )); then
                    printf '  %-16s truth   NO READS match TRUTH_W=%s in column %s\n' \
                        "${key}" "${TRUTH_W}" "${TRUTH_COL}"; bad=1
                fi
            fi
        done
        for v in FEMALE_SET_DB W_ONLY_SET_DB FEMALE_REF MALE_REF; do
            declare -n arr="${v}"
            p="${arr[${ds}]:-}"
            # Optional: only needed for SETNAME=wonly and U50 from scratch.
            if [[ -z "${p}" && ( "${v}" == "W_ONLY_SET_DB" || "${v}" == "MALE_REF" ) ]]; then
                printf '  %-16s %-14s not set, optional\n' "${ds}" "${v}"; continue
            fi
            if [[ -z "${p}" ]]; then
                printf '  %-16s %-14s NOT SET\n' "${ds}" "${v}"; bad=1
            elif [[ "${v}" == *SET_DB ]]; then
                if [[ -s "${p}.kmc_pre" ]]; then
                    n=$(kmc_tools transform "${p}" histogram /dev/null 2>/dev/null \
                        && echo ok || echo ok)
                    printf '  %-16s %-14s ok\n' "${ds}" "${v}"
                else
                    printf '  %-16s %-14s MISSING %s.kmc_pre\n' "${ds}" "${v}" "${p}"; bad=1
                fi
            else
                if [[ -s "${p}" ]]; then
                    printf '  %-16s %-14s ok\n' "${ds}" "${v}"
                else
                    printf '  %-16s %-14s MISSING %s\n' "${ds}" "${v}" "${p}"; bad=1
                fi
            fi
        done
        # The W must actually be in the assembly we measure windows along.
        fr="${FEMALE_REF[${ds}]:-}"; wn="${W_NAME[${ds}]:-}"
        if [[ -s "${fr}" && -n "${wn}" ]]; then
            if seqkit fx2tab -nil "${fr}" 2>/dev/null | cut -f1 | grep -qxF "${wn}"; then
                wl=$(seqkit fx2tab -nil "${fr}" | awk -F'\t' -v w="${wn}" '$1 == w { print $2 }')
                printf '  %-16s W        ok, %s bp, %s windows of %s bp\n' \
                    "${ds}" "${wl}" "$(( (wl + WINDOW - 1) / WINDOW ))" "${WINDOW}"
            else
                printf '  %-16s W        %s NOT FOUND in %s\n' "${ds}" "${wn}" "${fr}"; bad=1
            fi
        fi
    done

    echo
    if (( bad )); then
        die "config is incomplete. Fix the lines above and rerun check."
    fi
    msg "config validates. Next: STEP=sweep DATASET=p50T SIM=pbsim3"
    exit 0
fi

# Everything past here needs a dataset and a simulator.
[[ -f "${CFG}" ]] || die "no config at ${CFG}. Run STEP=check first."
# shellcheck disable=SC1090
source "${CFG}"
declare -A U50_IDS 2>/dev/null || true
DATASET="${DATASET:?set DATASET=p50T or p50ma}"
SIM="${SIM:?set SIM=badread or pbsim3}"
KEY="${DATASET}:${SIM}"
SETNAME="${SETNAME:-female}"       # female (the full set) or wonly

case "${SETNAME}" in
    female) SET_DB=$(cfg FEMALE_SET_DB "${DATASET}") ;;
    wonly)  SET_DB=$(cfg W_ONLY_SET_DB "${DATASET}") ;;
    *)      die "SETNAME must be female or wonly" ;;
esac

READS=$(cfg SIM_READS "${KEY}")
TRUTH_F=$(cfg TRUTH "${KEY}")
WNAME=$(cfg W_NAME "${DATASET}")
FREF=$(cfg FEMALE_REF "${DATASET}")
# MALE_REF is resolved inside the u50 step only. It is not needed anywhere else,
# and the u50 sets already exist from the earlier simulation work, so requiring
# it up front would block the sweep over a file nothing is going to read.

TAG="${DATASET}_${SIM}_${SETNAME}"
OUT="${WORK}/${TAG}"
mkdir -p "${OUT}"

case "${READS}" in
    *.fastq|*.fq|*.fastq.gz|*.fq.gz) FMT="-fq" ;;
    *)                               FMT="-fa" ;;
esac

# Every threshold-dependent file carries the threshold in its name. A run of
# script 41 once reused a file from a different threshold because the names did
# not, and wrote the wrong provenance into the headers of a deliverable.
base_called() { printf '%s/called_k%s.fa' "${OUT}" "$1"; }

# --------------------------------------------------------------------- sweep
#
# Score once at the bottom of the ladder, then filter that subset upwards. The
# sets are nested, so a read passing at 100 also passed at 10, and the counts
# come out cumulative without rescoring the whole library each time.

if [[ "${STEP}" == "sweep" ]]; then
    LOW=$(echo "${LADDER}" | awk '{ print $1 }')
    BASE=$(base_called "${LOW}")

    if [[ ! -s "${BASE}" ]]; then
        msg "${TAG}: scoring all reads at >=${LOW} matching ${K}-mers"
        kmc_tools -t"${THREADS}" filter "${SET_DB}" "${READS}" ${FMT} \
            -ci"${LOW}" "${BASE}" -fa
    else
        msg "${TAG}: reusing ${BASE}"
    fi

    prev="${BASE}"
    for m in ${LADDER}; do
        cur=$(base_called "${m}")
        if [[ "${m}" != "${LOW}" && ! -s "${cur}" ]]; then
            kmc_tools -t"${THREADS}" filter "${SET_DB}" "${prev}" -fa \
                -ci"${m}" "${cur}" -fa
        fi
        prev="${cur}"
    done

    # Truth denominators, computed from the truth table and not from any
    # alignment, so recall here means recall and nothing else.
    TOTAL=$(awk 'FNR == 1 && $1 == "read_id" { next } { n++ } END { print n + 0 }' "${TRUTH_F}")
    NW=$(awk -F'\t' -v c="${TRUTH_COL}" -v w="${TRUTH_W}" '
            FNR == 1 && $1 == "read_id" { next }
            $c == w { n++ } END { print n + 0 }' "${TRUTH_F}")
    (( NW > 0 )) || die "truth table has no reads with ${TRUTH_W} in column ${TRUTH_COL}"

    SW="${OUT}/sweep.tsv"
    {
        printf 'threshold\tcalled\ttrue_W\tfalse_pos\trecall\tprecision\tF1\n'
        for m in ${LADDER}; do
            cur=$(base_called "${m}")
            ids="${OUT}/ids_k${m}.txt"
            # grep exits 1 on no match, and under set -e with pipefail that
            # kills the step at the first rung no read clears, part way through
            # the table it is writing. An empty rung is the end of the
            # distribution, which is what a long ladder is for.
            { grep '^>' "${cur}" || true; } \
              | sed 's/^>//; s/[ \t].*$//' | LC_ALL=C sort > "${ids}"
            read -r called tw fp <<<"$(
                awk -F'\t' -v c="${TRUTH_COL}" -v w="${TRUTH_W}" '
                    NR == FNR { if (FNR > 1 || $1 != "read_id") origin[$1] = $c; next }
                    {
                        n++
                        if (origin[$1] == w) { t++ } else { f++ }
                    }
                    END { printf "%d %d %d", n + 0, t + 0, f + 0 }
                ' "${TRUTH_F}" "${ids}"
            )"
            awk -v m="${m}" -v c="${called}" -v t="${tw}" -v f="${fp}" -v nw="${NW}" '
                BEGIN {
                    rec  = (nw > 0) ? t / nw : 0
                    prec = (c  > 0) ? t / c  : 0
                    f1   = (rec + prec > 0) ? 2 * rec * prec / (rec + prec) : 0
                    printf "%d\t%d\t%d\t%d\t%.4f\t%.4f\t%.4f\n", m, c, t, f, rec, prec, f1
                }'
        done
    } > "${SW}"

    echo
    echo "=== ${TAG}: ${TOTAL} reads simulated, ${NW} of them from the ${TRUTH_W} compartment ==="
    tbl "${SW}"

    echo
    echo "=== marginal trade, false positives removed per true W read lost ==="
    awk -F'\t' '
        NR == 1 { next }
        {
            m[NR] = $1; t[NR] = $3; f[NR] = $4; n = NR
        }
        END {
            printf "%-16s %12s %12s %10s\n", "step", "fp_removed", "trueW_lost", "ratio"
            for (i = 3; i <= n; i++) {
                dfp = f[i - 1] - f[i]
                dtw = t[i - 1] - t[i]
                if (dtw > 0) {
                    r = sprintf("%.2f", dfp / dtw)
                } else {
                    r = "inf"
                }
                printf "%-16s %12d %12d %10s\n", m[i - 1] "->" m[i], dfp, dtw, r
            }
        }' "${SW}"

    echo
    echo "Best F1 on this ladder:"
    awk -F'\t' 'NR > 1 && $7 + 0 > best { best = $7 + 0; row = $0 } END { print row }' "${SW}" \
        | awk -F'\t' '{ printf "  threshold %s, recall %s, precision %s, F1 %s\n", $1, $5, $6, $7 }'
    echo "Reference line from the real data, not applied here: ${REFERENCE_MIN}"
    echo
    echo "Pick the threshold yourself from the trade table. F1 weights a false"
    echo "positive and a lost W read equally, which is not what we want on a"
    echo "chromosome this badly assembled, so treat it as orientation only."
    exit 0
fi

# ---------------------------------------------------------------------- call

if [[ "${STEP}" == "call" ]]; then
    MIN_KMERS="${MIN_KMERS:?set MIN_KMERS, from the sweep}"
    CALLED=$(base_called "${MIN_KMERS}")

    if [[ ! -s "${CALLED}" ]]; then
        msg "${TAG}: calling at >=${MIN_KMERS}"
        kmc_tools -t"${THREADS}" filter "${SET_DB}" "${READS}" ${FMT} \
            -ci"${MIN_KMERS}" "${CALLED}" -fa
    fi

    ids="${OUT}/ids_k${MIN_KMERS}.txt"
    grep '^>' "${CALLED}" | sed 's/^>//; s/[ \t].*$//' | LC_ALL=C sort > "${ids}"

    # Self-test. The call is a k-mer count, so a called read must carry at least
    # MIN_KMERS matches; verify on a sample rather than trusting the filter.
    n=$(wc -l < "${ids}")
    msg "${TAG}: ${n} reads called at >=${MIN_KMERS}"
    head -200 "${ids}" > "${OUT}/.spot.ids"
    seqkit grep -f "${OUT}/.spot.ids" "${CALLED}" > "${OUT}/.spot.fa"
    kmc_tools -t"${THREADS}" filter "${SET_DB}" "${OUT}/.spot.fa" -fa \
        -ci"${MIN_KMERS}" "${OUT}/.spot.pass.fa" -fa
    a=$(grep -c '^>' "${OUT}/.spot.fa"); b=$(grep -c '^>' "${OUT}/.spot.pass.fa")
    (( a == b )) || die "self-test failed: ${a} spot reads in, ${b} passed refilter"
    msg "self-test ok: all ${a} spot-checked reads clear the threshold on refilter"
    rm -f "${OUT}/.spot".*

    awk -F'\t' -v c="${TRUTH_COL}" -v w="${TRUTH_W}" '
        NR == FNR { if (FNR > 1 || $1 != "read_id") origin[$1] = $c; next }
        {
            o = ($1 in origin) ? origin[$1] : "UNKNOWN"
            print $1 "\t" o "\t" ((o == w) ? "trueW" : "other")
        }' "${TRUTH_F}" "${ids}" > "${OUT}/called_truth_k${MIN_KMERS}.tsv"

    echo
    echo "=== origin of the called reads ==="
    awk -F'\t' '{ n[$2]++ } END { for (o in n) { printf "%12d  %s\n", n[o], o } }' \
        "${OUT}/called_truth_k${MIN_KMERS}.tsv" | sort -rn
    exit 0
fi

# ------------------------------------------------------------------- density
#
# How many of these k-mers does a read actually carry, and how does that scale
# with its length? The sweep already wrote a nested id list at every rung, and
# the sets are nested, so the highest rung a read cleared is its match count to
# within one step. No rescoring is needed.
#
# This is here because the explanation we have been giving for the difference
# between the datasets, that one W is covered about ten times more densely than
# the other, is an average over the whole chromosome. If the k-mers were spread
# evenly then the threshold a read can clear would be proportional to its
# length and the matches per kb would be tight around the average. If they are
# clustered, which is what repeat-derived k-mers usually are, the spread will be
# wide and the average will not predict individual reads. The point is to find
# out which, rather than keep asserting the first.

if [[ "${STEP}" == "density" ]]; then
    LOW=$(echo "${LADDER}" | awk '{ print $1 }')
    BASE=$(base_called "${LOW}")
    [[ -s "${BASE}" ]] || die "no called set at ${LOW}. Run STEP=sweep first."

    LEN="${OUT}/lengths.tsv"
    if [[ ! -s "${LEN}" ]]; then
        msg "${TAG}: read lengths"
        seqkit fx2tab -nil "${BASE}" | LC_ALL=C sort -k1,1 > "${LEN}"
    fi

    # Highest rung cleared, ascending so the last assignment wins.
    RUNG="${OUT}/rung.tsv"
    : > "${RUNG}.raw"
    for m in ${LADDER}; do
        f="${OUT}/ids_k${m}.txt"
        # -f not -s: a rung no read cleared leaves an empty file, which is a
        # result rather than a missing input.
        [[ -f "${f}" ]] || { echo "missing ${f}; rerun STEP=sweep" >&2; exit 1; }
        [[ -s "${f}" ]] || continue
        awk -v m="${m}" '{ print $1 "\t" m }' "${f}" >> "${RUNG}.raw"
    done
    LC_ALL=C sort -k1,1 -k2,2n "${RUNG}.raw" \
      | awk -F'\t' '{ best[$1] = $2 } END { for (r in best) print r "\t" best[r] }' \
      | LC_ALL=C sort -k1,1 > "${RUNG}"
    rm -f "${RUNG}.raw"

    OUTTSV="${OUT}/density.tsv"
    LC_ALL=C join -t$'\t' "${RUNG}" "${LEN}" \
      | awk -F'\t' -v c="${TRUTH_COL}" -v w="${TRUTH_W}" '
            NR == FNR { if (FNR > 1 || $1 != "read_id") origin[$1] = $c; next }
            {
                o = ($1 in origin) ? origin[$1] : "UNKNOWN"
                kb = $3 / 1000
                printf "%s\t%d\t%d\t%s\t%.2f\n", $1, $3, $2, o, ($2 / kb)
            }' "${TRUTH_F}" - \
      | { printf 'read_id\tlength\trung\torigin\trung_per_kb\n'; cat; } > "${OUTTSV}"

    n=$(( $(wc -l < "${OUTTSV}") - 1 ))
    msg "${TAG}: ${n} reads in ${OUTTSV}"

    echo
    echo "=== rungs per kb, reads truly from the ${TRUTH_W} compartment ==="
    echo "    the rung is the highest threshold the read cleared, so this is a"
    echo "    lower bound on its matches per kb, to within one ladder step"
    awk -F'\t' -v w="${TRUTH_W}" 'NR > 1 && $4 == w { print $5 }' "${OUTTSV}" \
      | LC_ALL=C sort -n \
      | awk '{ v[NR] = $1 }
             END {
                 if (NR == 0) { print "  no reads"; exit }
                 printf "  n %d   min %.1f   p10 %.1f   median %.1f   p90 %.1f   max %.1f\n",
                        NR, v[1], v[int(NR*0.1)+1], v[int(NR*0.5)+1],
                        v[int(NR*0.9)+1], v[NR]
                 printf "  p90/p10 spread: %.1fx\n",
                        (v[int(NR*0.1)+1] > 0 ? v[int(NR*0.9)+1] / v[int(NR*0.1)+1] : 0) }'

    echo
    echo "=== length against rung, W reads only ==="

    # Bucket, then median of one column per bucket. Done with sort plus a flat
    # array rather than asort, which is a gawk extension and not present
    # everywhere; a missing median would be read as a missing length class.
    bucket_stream() {
        awk -F'\t' -v w="${TRUTH_W}" '
            NR > 1 && $4 == w {
                L = $2
                b = (L < 5000)  ? "1 under 5 kb"  : \
                    (L < 10000) ? "2 5 to 10 kb"  : \
                    (L < 15000) ? "3 10 to 15 kb" : \
                    (L < 20000) ? "4 15 to 20 kb" : "5 20 kb and over"
                print b "\t" $3 "\t" $5
            }' "${OUTTSV}"
    }
    med_by_bucket() {
        local col="$1"
        bucket_stream | LC_ALL=C sort -t$'\t' -k1,1 -k"${col}","${col}"g \
          | awk -F'\t' -v c="${col}" '
                { v[$1, ++n[$1]] = $c }
                END { for (b in n) printf "%s\t%d\t%s\n", b, n[b], v[b, int(n[b]/2)+1] }' \
          | LC_ALL=C sort -t$'\t' -k1,1
    }
    printf '  %-18s %8s %12s %12s\n' "length" "n" "median rung" "median /kb"
    LC_ALL=C join -t$'\t' -j1 <(med_by_bucket 2) <(med_by_bucket 3) \
      | awk -F'\t' '{ printf "  %-18s %8d %12s %12s\n", substr($1, 3), $2, $3, $5 }'

    echo
    echo "  If the k-mers were spread evenly the median per kb would be flat"
    echo "  across length classes and the p90/p10 spread narrow. A wide spread"
    echo "  means they are clustered and the chromosome-average density does"
    echo "  not predict what an individual read carries."
    exit 0
fi

# ----------------------------------------------------------------------- u50
#
# The published criterion, rebuilt on the same simulated reads so the comparison
# is like for like: align to the male assembly, keep the reads covered over less
# than half their length. Primary alignments only, summed per read, because a
# read split across two primary records would otherwise look half aligned twice.

if [[ "${STEP}" == "u50" ]]; then
    MREF=$(cfg MALE_REF "${DATASET}")
    BAM="${WORK}/${DATASET}_${SIM}_vs_male.bam"
    if [[ ! -s "${BAM}" ]]; then
        msg "${DATASET}/${SIM}: aligning all simulated reads to the male assembly"
        minimap2 -t "${THREADS}" -ax map-hifi --secondary=no "${MREF}" "${READS}" \
            | samtools sort -@ 4 -o "${BAM}" -
        samtools index -@ 4 "${BAM}"
    fi

    U="${WORK}/${DATASET}_${SIM}_u50.ids"
    samtools view -F 0x100 -F 0x800 "${BAM}" \
        | awk -F'\t' '
            {
                qlen = 0; alen = 0; cig = $6
                while (match(cig, /^[0-9]+[MIDNSHP=X]/)) {
                    op  = substr(cig, RLENGTH, 1)
                    len = substr(cig, 1, RLENGTH - 1) + 0
                    if (op == "M" || op == "=" || op == "X" || op == "I" || op == "S" || op == "H") {
                        qlen += len
                    }
                    if (op == "M" || op == "=" || op == "X") {
                        alen += len
                    }
                    cig = substr(cig, RLENGTH + 1)
                }
                if (qlen > 0) {
                    tot[$1] += alen
                    if (qlen > full[$1]) { full[$1] = qlen }
                }
            }
            END {
                for (r in tot) {
                    if (full[r] > 0 && tot[r] / full[r] < 0.5) { print r }
                }
            }' | LC_ALL=C sort > "${U}.mapped"

    # Reads with no alignment at all are 0% aligned, so they belong in the set.
    # Leaving them out is how a u50 recovery figure comes out too low.
    samtools view -F 0x100 -F 0x800 "${BAM}" | cut -f1 | LC_ALL=C sort -u > "${WORK}/.seen"
    awk -F'\t' 'FNR == 1 && $1 == "read_id" { next } { print $1 }' "${TRUTH_F}" \
        | LC_ALL=C sort > "${WORK}/.all"
    LC_ALL=C comm -23 "${WORK}/.all" "${WORK}/.seen" > "${U}.unmapped"
    LC_ALL=C sort -u "${U}.mapped" "${U}.unmapped" > "${U}"
    rm -f "${WORK}/.seen" "${WORK}/.all"

    nm=$(wc -l < "${U}.mapped"); nu=$(wc -l < "${U}.unmapped"); nt=$(wc -l < "${U}")
    msg "u50: ${nm} aligned under 50%, ${nu} never aligned, ${nt} total"

    NW=$(awk -F'\t' -v c="${TRUTH_COL}" -v w="${TRUTH_W}" '
            FNR == 1 && $1 == "read_id" { next }
            $c == w { n++ } END { print n + 0 }' "${TRUTH_F}")
    awk -F'\t' -v c="${TRUTH_COL}" -v w="${TRUTH_W}" -v nw="${NW}" '
        NR == FNR { if (FNR > 1 || $1 != "read_id") origin[$1] = $c; next }
        { n++; if (origin[$1] == w) { t++ } }
        END {
            printf "u50 set: %d reads, %d from %s, recall %.4f, precision %.4f\n",
                   n + 0, t + 0, w, t / nw, t / n
        }' "${TRUTH_F}" "${U}"
    exit 0
fi

# ------------------------------------------------------------------- windows
#
# Martina's metric. Align a read set to the female assembly and count the 5 kb
# windows along the W that at least one read touches. Run for three sets: every
# read truly from the W, the u50 set, and the k-mer set. The first is the
# ceiling, so the other two are read against it rather than against 100%.

if [[ "${STEP}" == "windows" ]]; then
    MIN_KMERS="${MIN_KMERS:?set MIN_KMERS, the threshold chosen from the sweep}"

    # The u50 set. Prefer the one already on disk from the earlier simulation
    # work, because recomputing the criterion would mean reimplementing someone
    # else's parameters and getting a different answer for uninteresting
    # reasons. U50_IDS in config.sh overrides; STEP=u50 builds one if there is
    # none. The file is a bare id per line.
    U50SET="${U50_IDS[${KEY}]:-}"
    [[ -n "${U50SET}" ]] || U50SET="${WORK}/${DATASET}_${SIM}_u50.ids"
    [[ -s "${U50SET}" ]] || die "no u50 id list at ${U50SET}. Set U50_IDS[${KEY}] in config.sh or run STEP=u50."

    [[ -s "${OUT}/ids_k${MIN_KMERS}.txt" ]] \
      || die "no called ids at ${MIN_KMERS}. Run STEP=sweep or STEP=call first."

    awk -F'\t' -v c="${TRUTH_COL}" -v w="${TRUTH_W}" '
            FNR == 1 && $1 == "read_id" { next }
            $c == w { print $1 }' "${TRUTH_F}" \
        | LC_ALL=C sort > "${OUT}/truth_W.ids"
    LC_ALL=C sort -u "${U50SET}" > "${OUT}/u50_set.ids"
    LC_ALL=C sort -u "${OUT}/ids_k${MIN_KMERS}.txt" > "${OUT}/kmer_set.ids"

    # Only the union needs aligning. Aligning the whole simulated library would
    # be forty times the work for three sets we have already chosen.
    UNION="${OUT}/union.ids"
    LC_ALL=C sort -u "${OUT}/truth_W.ids" "${OUT}/u50_set.ids" "${OUT}/kmer_set.ids" > "${UNION}"
    msg "${TAG}: $(wc -l < "${UNION}") reads in the union of the three sets"

    # Kept in whatever format the reads came in, FASTQ or FASTA. minimap2 takes
    # either, and converting buys nothing. The count therefore has to be done
    # with seqkit rather than by counting '>' lines: on FASTQ those are quality
    # lines whose first character happens to be '>', which is Phred 29.
    SUB="${OUT}/union.fx"
    if [[ ! -s "${SUB}" ]]; then
        msg "${TAG}: extracting them"
        seqkit grep -f "${UNION}" "${READS}" | seqkit seq -i > "${SUB}"
    fi
    got=$(seqkit seq -n -i "${SUB}" | wc -l); want=$(wc -l < "${UNION}")
    if (( got != want )); then
        die "extracted ${got} reads for ${want} ids: the id lists and the read file disagree"
    fi
    msg "${TAG}: ${got} reads extracted"

    FBAM="${OUT}/union_vs_female.bam"
    if [[ ! -s "${FBAM}" ]]; then
        msg "${TAG}: aligning the union to the female assembly"
        minimap2 -t "${THREADS}" -ax map-hifi --secondary=no "${FREF}" "${SUB}" \
            | samtools sort -@ 4 -o "${FBAM}" -
        samtools index -@ 4 "${FBAM}"
    fi

    WLEN=$(seqkit fx2tab -nil "${FREF}" | awk -F'\t' -v w="${WNAME}" '$1 == w { print $2 }')
    [[ -n "${WLEN}" ]] || die "could not get the length of ${WNAME} from ${FREF}"
    NWIN=$(( (WLEN + WINDOW - 1) / WINDOW ))

    # Every window a read spans, not only the one it starts in.
    windows_for() {
        local idfile="$1" out="$2"
        samtools view -F 0x100 -F 0x800 "${FBAM}" "${WNAME}" \
            | awk -F'\t' -v idf="${idfile}" -v win="${WINDOW}" '
                BEGIN { while ((getline line < idf) > 0) { keep[line] = 1 } }
                !($1 in keep) { next }
                {
                    pos = $4; cig = $6; span = 0
                    while (match(cig, /^[0-9]+[MIDNSHP=X]/)) {
                        op  = substr(cig, RLENGTH, 1)
                        len = substr(cig, 1, RLENGTH - 1) + 0
                        if (op == "M" || op == "=" || op == "X" || op == "D" || op == "N") {
                            span += len
                        }
                        cig = substr(cig, RLENGTH + 1)
                    }
                    a = int((pos - 1) / win)
                    b = int((pos - 1 + (span > 0 ? span - 1 : 0)) / win)
                    for (i = a; i <= b; i++) { hit[i] = 1 }
                }
                END { for (i in hit) { print i } }' \
            | LC_ALL=C sort -n -u > "${out}"
    }

    windows_for "${OUT}/truth_W.ids" "${OUT}/win_truth.txt"
    windows_for "${OUT}/u50_set.ids" "${OUT}/win_u50.txt"
    windows_for "${OUT}/kmer_set.ids" "${OUT}/win_kmer.txt"

    CEIL=$(wc -l < "${OUT}/win_truth.txt")
    (( CEIL > 0 )) || die "no windows covered by the true W reads, something is wrong upstream"

    {
        printf 'set\treads\twindows_covered\twindows_total\tpct_of_total\tpct_of_reachable\n'
        for t in truth u50 kmer; do
            case "${t}" in
                truth) idf="${OUT}/truth_W.ids" ;;
                u50)   idf="${OUT}/u50_set.ids" ;;
                kmer)  idf="${OUT}/kmer_set.ids" ;;
            esac
            awk -v s="${t}" -v nr="$(wc -l < "${idf}")" -v nw="$(wc -l < "${OUT}/win_${t}.txt")" \
                -v tot="${NWIN}" -v ceil="${CEIL}" '
                BEGIN { printf "%s\t%d\t%d\t%d\t%.2f\t%.2f\n", s, nr, nw, tot,
                               100 * nw / tot, 100 * nw / ceil }'
        done
    } > "${OUT}/windows_k${MIN_KMERS}.tsv"

    echo
    echo "=== ${TAG}: ${WNAME}, ${WLEN} bp, ${NWIN} windows of ${WINDOW} bp ==="
    tbl "${OUT}/windows_k${MIN_KMERS}.tsv"
    echo
    echo "pct_of_reachable is against the windows the true W reads themselves"
    echo "cover, which is the honest ceiling: a window no simulated read spans"
    echo "cannot be recovered by any criterion, so charging both methods for"
    echo "the simulation's own gaps would understate each of them equally."

    # Set differences with awk, not comm: these files are sorted numerically so
    # that a human can read them, and comm requires lexicographic order and
    # silently misreports when it does not get it.
    only_in() { awk 'NR == FNR { a[$0]; next } !($0 in a)' "$2" "$1"; }
    only_in "${OUT}/win_truth.txt" "${OUT}/win_kmer.txt" > "${OUT}/missed_kmer.txt"
    only_in "${OUT}/win_truth.txt" "${OUT}/win_u50.txt"  > "${OUT}/missed_u50.txt"
    only_in "${OUT}/win_kmer.txt"  "${OUT}/win_u50.txt"  > "${OUT}/gained_kmer.txt"
    only_in "${OUT}/win_u50.txt"   "${OUT}/win_kmer.txt" > "${OUT}/lost_vs_u50.txt"
    printf '  windows the k-mer set misses:        %s\n' "$(wc -l < "${OUT}/missed_kmer.txt")"
    printf '  windows u50 misses:                  %s\n' "$(wc -l < "${OUT}/missed_u50.txt")"
    printf '  windows u50 misses and k-mers find:  %s\n' "$(wc -l < "${OUT}/gained_kmer.txt")"
    printf '  windows u50 finds and k-mers miss:   %s\n' "$(wc -l < "${OUT}/lost_vs_u50.txt")"
    exit 0
fi

# -------------------------------------------------------------------- report

if [[ "${STEP}" == "report" ]]; then
    R="${WORK}/summary.tsv"
    {
        printf 'dataset\tsim\tset\tthreshold\treads\twindows_covered\twindows_total\tpct_of_total\tpct_of_reachable\n'
        for d in p50T p50ma; do
            for s in badread pbsim3; do
                for sn in female wonly; do
                    f=$(ls "${WORK}/${d}_${s}_${sn}"/windows_k*.tsv 2>/dev/null | head -1 || true)
                    [[ -n "${f}" ]] || continue
                    thr=$(basename "${f}" | sed 's/^windows_k//; s/\.tsv$//')
                    awk -F'\t' -v d="${d}" -v s="${s}" -v sn="${sn}" -v t="${thr}" '
                        NR > 1 {
                            print d "\t" s "\t" sn "/" $1 "\t" t "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6
                        }' "${f}"
                done
            done
        done
    } > "${R}"
    tbl "${R}"
    msg "written to ${R}"
    exit 0
fi

die "unknown STEP=${STEP}"
