#!/bin/bash
#SBATCH --job-name=landscape_k
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=36:00:00
#SBATCH --output=logs/landscapek_%j.out
#SBATCH --error=logs/landscapek_%j.err
#
# 24_landscape_kmer.sh
#
# Asks whether the k-mer criterion gives a better repeat landscape than u50,
# which is the form the result has to take to be of any use to the paper.
#
# Recall and precision describe individual reads. The preprint's conclusions
# are about the W's repeat composition in aggregate, and 08_landscape_fidelity
# already showed u50's landscape tracks the true W closely despite losing a
# third of the reads. So a method with better recall is only worth adopting if
# its landscape is closer to the truth, and that is not guaranteed: a set of
# reads can be more complete and still be compositionally skewed.
#
# Four sets, all masked identically and at the same read count:
#
#   TRUE_W      every read that really comes from the W (the right answer)
#   U50_W       every read u50 calls W, including its false positives
#   KMER_W      every read the k-mer criterion calls W
#   KMER_W_FP   KMER_W with false positives injected at the upper bound of
#               their estimated rate (see below)
#
# ---------------------------------------------------------------------------
# Why KMER_W_FP exists
#
# KMER_W is built from the reads that 22_score_reads scored, which were all
# true W reads plus a sample of non-W reads. No sampled non-W read reached the
# cut-off, so KMER_W contains no false positives at all. U50_W, by contrast,
# carries every one of its real false positives.
#
# Comparing those two directly would flatter the k-mer method: one set has had
# its contamination measured at zero in a sample, the other has all of its.
# So KMER_W_FP injects random autosomal reads at FP_PCT, the upper bound on the
# false-positive rate implied by observing none in the sample, and that is the
# set to judge the method by. If both KMER sets beat u50 the conclusion is
# safe; if only the clean one does, the advantage is an artefact of how the set
# was constructed.
# ---------------------------------------------------------------------------
#
# Masking settings, repeat library, subsampling and divergence binning are
# taken verbatim from 08_landscape_fidelity.sh so the numbers can sit in the
# same table as the ones already produced. Divergence is RepeatMasker's own
# percentage rather than the Kimura-corrected value the preprint plots: the
# two are monotonically related so comparisons between sets hold, but the
# absolute values are not comparable with the published figures.
#
# Submit from the project root, after 22_score_reads.sh:
#   sbatch --export=ALL,ASSEMBLY=p50ma_ASM3026992v2 Kmer/scripts/24_landscape_kmer.sh
#
set -euo pipefail

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
ASSEMBLY="${ASSEMBLY:?Set ASSEMBLY, e.g. p50ma_ASM3026992v2}"
SIMULATOR="${SIMULATOR:-pbsim3}"
SET="${SET:-female}"
U50="${U50:-0.5}"
KMER_CUT="${KMER_CUT:-0.05}"
FP_PCT="${FP_PCT:-1.2}"
N="${SUBSAMPLE_N:-1500}"
LIB="${LIB:-${ROOT}/config/repeat_library/Bombyx_repeat_library_v1.fasta}"
SEED="${SEED:-42}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"

SIM_DIR="${ROOT}/Simulation/${ASSEMBLY}/${SIMULATOR}/${SET}"
READS="${SIM_DIR}/${ASSEMBLY}_${SET}_hifi.fastq.gz"
TABLE="${PER_READ:-${ROOT}/Improve/results/${ASSEMBLY}/mito_both/per_read.tsv}"
KTABLE="${ROOT}/Kmer/results/${ASSEMBLY}/${SIMULATOR}/scoring/per_read_kmer.tsv"
OUT="${ROOT}/Kmer/results/${ASSEMBLY}/${SIMULATOR}/landscape"

SETS="TRUE_W U50_W KMER_W KMER_W_FP"

for f in "${READS}" "${TABLE}" "${KTABLE}" "${LIB}"; do
    [[ -s "${f}" ]] || { echo "Missing: ${f}" >&2; exit 1; }
done

mkdir -p "${OUT}"
module purge
module load seqkit/2.13.0 repeatmasker/4.1.5

echo "assembly    : ${ASSEMBLY}"
echo "u50 cutoff  : best_frac < ${U50}"
echo "k-mer cutoff: frac_hits >= ${KMER_CUT}"
echo "FP injection: ${FP_PCT}% of KMER_W_FP"
echo "reads/set   : ${N}"
echo "library     : $(basename "${LIB}")"
echo

# ---------------------------------------------------------------------------
# Read sets
#
# TRUE_W and U50_W come from the alignment table, exactly as in 08. KMER_W
# comes from the per-read k-mer fractions.
# ---------------------------------------------------------------------------
awk -F'\t'               'NR>1 && $2=="W"           {print $1}' "${TABLE}" > "${OUT}/TRUE_W.ids"
awk -F'\t' -v t="${U50}" 'NR>1 && $6 <  t           {print $1}' "${TABLE}" > "${OUT}/U50_W.ids"
awk -F'\t' -v c="${KMER_CUT}" 'NR>1 && $6 + 0 >= c  {print $1}' "${KTABLE}" > "${OUT}/KMER_W.ids"

# Autosomal reads the k-mer scoring did NOT call, as the pool to inject from
awk -F'\t' 'NR>1 && $2=="autosomes" {print $1}' "${TABLE}" | sort > "${OUT}/autosomal.ids"
awk -F'\t' -v c="${KMER_CUT}" 'NR>1 && $6 + 0 >= c {print $1}' "${KTABLE}" | sort > "${OUT}/.called"
comm -23 "${OUT}/autosomal.ids" "${OUT}/.called" > "${OUT}/autosomal_pool.ids"
rm -f "${OUT}/.called"

echo "set sizes before subsampling:"
for s in TRUE_W U50_W KMER_W; do
    printf '  %-12s %d\n' "${s}" "$(wc -l < "${OUT}/${s}.ids")"
done
printf '  %-12s %d\n' 'auto pool' "$(wc -l < "${OUT}/autosomal_pool.ids")"
echo

# ---------------------------------------------------------------------------
# Subsample
#
# shuf with a fixed random source, as in 08, so the same reads are chosen on a
# rerun and the sets are reproducible.
# ---------------------------------------------------------------------------
echo "subsampling to ${N} reads per set (seed ${SEED})"
for s in TRUE_W U50_W KMER_W; do
    avail=$(wc -l < "${OUT}/${s}.ids")
    if (( avail < N )); then
        echo "Only ${avail} reads in ${s}; lower SUBSAMPLE_N" >&2
        exit 1
    fi
    shuf -n "${N}" --random-source=<(yes "${SEED}") "${OUT}/${s}.ids" > "${OUT}/${s}.sub.ids"
done

# KMER_W_FP: the same count, but with FP_PCT of it drawn from autosomal reads
N_FP=$(awk -v n="${N}" -v p="${FP_PCT}" 'BEGIN {printf "%d", (n * p / 100) + 0.5}')
N_TP=$(( N - N_FP ))
echo "  KMER_W_FP: ${N_TP} called reads plus ${N_FP} injected autosomal reads"
shuf -n "${N_TP}" --random-source=<(yes "${SEED}") "${OUT}/KMER_W.ids" > "${OUT}/KMER_W_FP.sub.ids"
shuf -n "${N_FP}" --random-source=<(yes "$((SEED + 1))") "${OUT}/autosomal_pool.ids" >> "${OUT}/KMER_W_FP.sub.ids"
echo

# ---------------------------------------------------------------------------
# Extract and mask, with 08's settings unchanged
# ---------------------------------------------------------------------------
for s in ${SETS}; do
    fa="${OUT}/${s}.fasta"
    if [[ ! -s "${fa}" ]]; then
        echo "extracting ${s} ..."
        seqkit grep -f "${OUT}/${s}.sub.ids" -j 4 "${READS}" | seqkit fq2fa > "${fa}"
        n_got=$(grep -c '^>' "${fa}" || true)
        echo "  ${n_got} reads"
        if (( n_got != N )); then
            echo "  WARNING: expected ${N}. Read names in the two tables may not match." >&2
        fi
    fi
    if [[ ! -s "${OUT}/${s}/${s}.fasta.out" ]]; then
        mkdir -p "${OUT}/${s}"
        echo "masking ${s} ..."
        RepeatMasker -e rmblast -lib "${LIB}" -pa $(( THREADS / 4 )) -a -cutoff 250 \
            -dir "${OUT}/${s}" "${fa}" > "${OUT}/${s}/RepeatMasker.log" 2>&1
    fi
done

# ---------------------------------------------------------------------------
# Summarise, identical to 08 so the numbers are comparable
# ---------------------------------------------------------------------------
summarise() {
    local s="$1"
    local o="${OUT}/${s}/${s}.fasta.out"
    local fa="${OUT}/${s}.fasta"
    local tot
    tot=$(awk '!/^>/ {t += length($0)} END {print t}' "${fa}")

    awk 'NR>3 && NF>10 {print $5"\t"$6"\t"$7"\t"$11"\t"$2}' "${o}" \
      | sort -k1,1 -k2,2n \
      | awk -v s="${s}" -v tot="${tot}" '
            {
                cls = $4; sub(/\/.*/, "", cls)
                if (cls == "RC")  cls = "Helitron"
                if (cls == "PLE") cls = "Penelope"
                len = $3 - $2 + 1
                bycls[cls] += len
                bin = int($5); if (bin > 50) bin = 50
                bydiv[bin] += len
                dsum += $5 * len; dlen += len
                if ($5 < 15) low += len

                if ($1 != cur) { if (cur != "") merged += end - start + 1; cur = $1; start = $2; end = $3 }
                else if ($2 > end + 1) { merged += end - start + 1; start = $2; end = $3 }
                else if ($3 > end) { end = $3 }
            }
            END {
                if (cur != "") merged += end - start + 1
                printf "%s\tmasked_pct\t%.2f\n", s, 100*merged/tot
                printf "%s\tmean_div\t%.2f\n", s, dsum/dlen
                printf "%s\tpct_div_under15\t%.2f\n", s, 100*low/dlen
                for (c in bycls) printf "%s\tclass_%s\t%.2f\n", s, c, 100*bycls[c]/dlen
                for (b in bydiv) printf "%s\tdivbin_%d\t%.3f\n", s, b, 100*bydiv[b]/dlen
            }' >> "${OUT}/summary.tsv"
}

: > "${OUT}/summary.tsv"
for s in ${SETS}; do summarise "${s}"; done

# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------
val() { awk -F'\t' -v s="$1" -v k="$2" '$1==s && $2==k {print $3}' "${OUT}/summary.tsv"; }

echo
echo "=============================================================="
echo " Repeat landscape: u50 against the k-mer criterion"
echo " ${ASSEMBLY}, ${N} reads per set"
echo "=============================================================="
echo
printf '%-22s %12s %12s %12s %12s\n' '' TRUE_W U50_W KMER_W KMER_W_FP
for k in masked_pct mean_div pct_div_under15; do
    printf '%-22s %12s %12s %12s %12s\n' "${k}" \
        "$(val TRUE_W "${k}")" "$(val U50_W "${k}")" \
        "$(val KMER_W "${k}")" "$(val KMER_W_FP "${k}")"
done

echo
echo "Share of masked sequence by repeat class (%), with error against TRUE_W"
printf '%-12s %10s %10s %10s %10s %9s %9s %9s\n' \
    class TRUE_W U50_W KMER_W KMER_W_FP 'u50-err' 'kmer-err' 'kmerFP-err'
for c in LINE LTR DNA SINE Helitron Satellite Penelope Unknown; do
    t=$(val TRUE_W "class_${c}"); u=$(val U50_W "class_${c}")
    m=$(val KMER_W "class_${c}"); f=$(val KMER_W_FP "class_${c}")
    [[ -z "${t}${u}${m}${f}" ]] && continue
    printf '%-12s %10s %10s %10s %10s %9s %9s %9s\n' "${c}" \
        "${t:-0}" "${u:-0}" "${m:-0}" "${f:-0}" \
        "$(awk -v a="${u:-0}" -v t="${t:-0}" 'BEGIN {printf "%+.2f", a-t}')" \
        "$(awk -v a="${m:-0}" -v t="${t:-0}" 'BEGIN {printf "%+.2f", a-t}')" \
        "$(awk -v a="${f:-0}" -v t="${t:-0}" 'BEGIN {printf "%+.2f", a-t}')"
done

echo
echo "Divergence distribution, share of masked sequence per 1% bin"
printf '%6s %10s %10s %10s %10s\n' bin TRUE_W U50_W KMER_W KMER_W_FP
for b in $(seq 0 20); do
    t=$(val TRUE_W "divbin_${b}"); u=$(val U50_W "divbin_${b}")
    m=$(val KMER_W "divbin_${b}"); f=$(val KMER_W_FP "divbin_${b}")
    [[ -z "${t}${u}${m}${f}" ]] && continue
    printf '%6s %10s %10s %10s %10s\n' "${b}" "${t:-0}" "${u:-0}" "${m:-0}" "${f:-0}"
done

# ---------------------------------------------------------------------------
# The single number that decides it
#
# Total absolute error across divergence bins: how far the whole distribution
# sits from the truth, rather than how far any one bin does. This is the
# measure used earlier to show u50's landscape was sound, so the comparison is
# like for like.
# ---------------------------------------------------------------------------
echo
echo "=============================================================="
echo " Total absolute error across divergence bins, against TRUE_W"
echo "=============================================================="
awk -F'\t' '
    $2 ~ /^divbin_/ { v[$1"\t"$2] = $3; bins[$2] = 1 }
    END {
        split("U50_W KMER_W KMER_W_FP", m, " ")
        for (i in m) {
            tot = 0; mx = 0; mxb = ""
            for (b in bins) {
                d = v[m[i]"\t"b] - v["TRUE_W\t"b]
                if (d < 0) d = -d
                tot += d
                if (d > mx) { mx = d; mxb = b }
            }
            sub(/divbin_/, "", mxb)
            printf "  %-12s total %7.3f   worst bin %6.3f at %s%% divergence\n", m[i], tot, mx, mxb
        }
    }' "${OUT}/summary.tsv"

cat <<EOF

 Lower is better. The comparison that decides whether to recommend the k-mer
 criterion for landscape work is KMER_W_FP against U50_W, because that is the
 k-mer set carrying a pessimistic allowance for its own false positives.

 If KMER_W_FP is clearly lower, the k-mer criterion gives a more faithful
 landscape as well as better recall, and is worth recommending. If the two are
 close, the extra reads do not buy landscape accuracy, and u50 remains the
 simpler choice for that purpose even though it finds fewer reads: worth
 knowing and worth saying, since it would mean the recall gain matters for
 marker discovery rather than for composition.

Output in ${OUT}
EOF
