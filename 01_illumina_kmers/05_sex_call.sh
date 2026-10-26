#!/bin/bash
#SBATCH --job-name=sex_Bmk
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=logs/sexcall_%j.out
#SBATCH --error=logs/sexcall_%j.err
#
# 05_sex_call.sh
#
# Determines the sex of every sample from Z coverage, which is the validation
# step Jamie specified, and produces the validated sample sheet the k-mer
# analysis will be built on.
#
# Females are ZW and carry one Z against two copies of each autosome, so their
# Z-to-autosome depth ratio sits near 0.5. Males are ZZ and sit near 1.0. The
# W is absent from the reference, which is deliberate: it is repetitive enough
# that including it would distort coverage elsewhere.
#
# ---------------------------------------------------------------------------
# Why three measures rather than one
#
#   mosdepth mean depth, length-weighted. The ratio this gives is the one to
#   believe, because depth is what the biology predicts.
#
#   idxstats mapped reads per scaffold, normalised by scaffold length. Cruder,
#   since it ignores where in a scaffold the reads fell, but it comes from the
#   index alone and shares no code with mosdepth, so agreement between the two
#   means something.
#
#   indexcov, which Jamie asked for, run across the whole cohort at once. Its
#   value is that it normalises between samples rather than within one, so it
#   catches a sample that is odd relative to its peers rather than odd in
#   absolute terms.
#
# A sample is called only when the measures agree. Where they disagree it is
# flagged for inspection rather than resolved by picking a favourite, because
# a wrongly sexed male is the most damaging error available here: the criterion
# is "absent from all males", so one female mistaken for a male removes real W
# k-mers from the result and there is no way to notice afterwards.
# ---------------------------------------------------------------------------
#
# What this produces, in Validation/:
#   sex_calls.tsv       per sample: ratios, calls, agreement, annotation
#   validated.tsv       the sheet for the k-mer step, confident calls only
#   indexcov/           indexcov's own output, including its HTML plots
#   summary.txt         counts per species and sex, and what is unusable
#
# Submit from the project root, after 04_align.sh:
#   sbatch scripts/05_sex_call.sh
#
set -uo pipefail

ROOT="/scratch/y344n359/Bombyx_W_kmer"
MANIFEST="${ROOT}/config/samples.tsv"
CFG="${ROOT}/config"
ALN_DIR="${ROOT}/Alignment"
OUT="${ROOT}/Validation"
REF="${ROOT}/Reference/Bmandarina_GCA_030267445.2_ASM3026744v2_genomic_mtDNAincluded.fna"

# Ratio bands. A female should be near 0.5 and a male near 1.0, so the gap is
# wide and these cutoffs are generous. Anything landing between them is called
# ambiguous on purpose: in the middle of that gap the data is telling us
# something other than sex, such as aneuploidy, contamination or a mixed
# library, and a forced call would hide it.
# Two measures on two scales, so two pairs of thresholds.
#
# mosdepth is run with MAPQ >= 20. The autosomes are more repetitive than the
# Z, so they lose proportionally more depth to that filter and the ratio sits
# high: mori males 1.119 to 1.216, females 0.612 to 0.645. Dropping the filter
# on one male moved it from 1.199 to 1.048, confirming the mechanism.
#
# idxstats counts every mapped read with no filter at all, so its ratio sits
# near the biological expectation: males 0.965 to 1.050, females 0.623 to
# 0.652. Sharing one pair of thresholds between the two put the male read
# ratios astride the male boundary and made four true males ambiguous.
FEMALE_MAX="${FEMALE_MAX:-0.85}"        # depth ratio, mosdepth, MAPQ >= 20
MALE_MIN="${MALE_MIN:-1.00}"
RFEMALE_MAX="${RFEMALE_MAX:-0.80}"      # read ratio, idxstats, unfiltered
RMALE_MIN="${RMALE_MIN:-0.85}"

# A ratio built on near-zero depth carries no information. SRR13558698 gave
# 0.000 over 0.001 and was called female with confidence. Below this autosomal
# depth the sample is reported as unusable instead of being called.
MIN_AUTO_DEPTH="${MIN_AUTO_DEPTH:-3}"

mkdir -p "${OUT}/indexcov" "${ROOT}/logs"
module purge
module load samtools/1.22.1 goleft/0.2.6

Z_NAME=$(head -1 "${CFG}/chrom_Z.txt" 2>/dev/null || true)
if [[ -z "${Z_NAME}" ]]; then
    echo "No Z scaffold in ${CFG}/chrom_Z.txt. Run 03_prep_reference.sh first." >&2
    exit 1
fi

echo "Z scaffold : ${Z_NAME}"
echo "autosomes  : $(wc -l < "${CFG}/chrom_autosomes.txt") scaffolds"
echo "depth ratio : female < ${FEMALE_MAX}, male > ${MALE_MIN}   (MAPQ >= 20)"
echo "read ratio  : female < ${RFEMALE_MAX}, male > ${RMALE_MIN}   (unfiltered)"
echo "min depth   : ${MIN_AUTO_DEPTH}x autosomal, below which no call is made"
echo

# ---------------------------------------------------------------------------
# Per-sample ratios from mosdepth and idxstats
# ---------------------------------------------------------------------------
TABLE="${OUT}/sex_calls.tsv"
printf 'species\taccession\texpected_sex\tdepth_Z\tdepth_auto\tratio_depth\tratio_reads\tcall_depth\tcall_reads\tagree\tannotation\tmean_depth\tmapped_pct\tdup_pct\tinsert_depth\n' > "${TABLE}"

n_done=0
n_missing=0

while IFS=$'\t' read -r species acc sex layout platform strategy reads bases cov bytes ftp1 ftp2; do
    [[ "${species}" == "species" ]] && continue
    [[ -n "${acc// /}" ]] || continue

    d="${ALN_DIR}/${species}/${acc}"
    summary="${d}/${acc}.mosdepth.summary.txt"
    idxstats="${d}/${acc}.idxstats"

    if [[ ! -s "${summary}" || ! -s "${idxstats}" ]]; then
        printf '%s\t%s\t%s\tNA\tNA\tNA\tNA\tNOT_ALIGNED\tNOT_ALIGNED\tNA\tNA\tNA\tNA\tNA\tNA\n' \
               "${species}" "${acc}" "${sex}" >> "${TABLE}"
        n_missing=$((n_missing + 1))
        continue
    fi
    n_done=$((n_done + 1))

    # mapping rate and duplicate rate, for context on an odd ratio
    mapped_pct="NA"; dup_pct="NA"
    if [[ -s "${d}/${acc}.flagstat" ]]; then
        mapped_pct=$(awk '/ mapped \(/ {gsub(/[(%]/, "", $(NF-1)); print $(NF-1); exit}' "${d}/${acc}.flagstat")
        total=$(awk 'NR == 1 {print $1}' "${d}/${acc}.flagstat")
        dups=$(awk '/duplicates/ {print $1; exit}' "${d}/${acc}.flagstat")
        [[ -n "${total}" && "${total}" -gt 0 && -n "${dups}" ]] && \
            dup_pct=$(awk -v d="${dups}" -v t="${total}" 'BEGIN {printf "%.2f", 100*d/t}')
    fi

    insert_depth="NA"
    [[ -s "${d}/${acc}.insert_coverage.txt" ]] && \
        insert_depth=$(awk '/mean_depth_over_insert/ {print $2}' "${d}/${acc}.insert_coverage.txt")

    awk -v sp="${species}" -v ac="${acc}" -v ex="${sex}" \
        -v zf="${CFG}/chrom_Z.txt" -v af="${CFG}/chrom_autosomes.txt" \
        -v idx="${idxstats}" -v fmax="${FEMALE_MAX}" -v mmin="${MALE_MIN}" \
        -v rfmax="${RFEMALE_MAX}" -v rmmin="${RMALE_MIN}" -v mind="${MIN_AUTO_DEPTH}" \
        -v mp="${mapped_pct}" -v dp="${dup_pct}" -v ins="${insert_depth}" '
        BEGIN {
            while ((getline line < zf) > 0) if (line != "") is_z[line] = 1
            while ((getline line < af) > 0) if (line != "") is_a[line] = 1

            # idxstats: scaffold, length, mapped, unmapped
            while ((getline line < idx) > 0) {
                split(line, f, "\t")
                if (f[1] == "*" || f[2] + 0 == 0) continue
                if (f[1] in is_z) { rz += f[3]; lz += f[2] }
                if (f[1] in is_a) { ra += f[3]; la += f[2] }
            }
        }
        NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        {
            name = $col["chrom"]; len = $col["length"]; mean = $col["mean"]
            if (name in is_z) { z_bp += len; z_sum += mean * len }
            if (name in is_a) { a_bp += len; a_sum += mean * len }
        }
        END {
            dz = (z_bp > 0) ? z_sum / z_bp : 0
            da = (a_bp > 0) ? a_sum / a_bp : 0
            rd = (da > 0) ? dz / da : 0

            # reads per base, so scaffold length cannot bias the comparison
            pz = (lz > 0) ? rz / lz : 0
            pa = (la > 0) ? ra / la : 0
            rr = (pa > 0) ? pz / pa : 0

            if (da < mind) {
                cd = "LOW_DEPTH"; cr = "LOW_DEPTH"; agree = "yes"
            } else {
                cd = (rd < fmax)  ? "F" : (rd > mmin)  ? "M" : "AMBIGUOUS"
                cr = (rr < rfmax) ? "F" : (rr > rmmin) ? "M" : "AMBIGUOUS"
                agree = (cd == cr) ? "yes" : "NO"
            }

            ann = "ok"
            if (cd == "LOW_DEPTH")               ann = "UNUSABLE_LOW_DEPTH"
            else if (ex == "X")                  ann = "was_unknown"
            else if (cd == "AMBIGUOUS")          ann = "ambiguous"
            else if (cd != ex)                   ann = "CONTRADICTS_ANNOTATION"

            printf "%s\t%s\t%s\t%.3f\t%.3f\t%.4f\t%.4f\t%s\t%s\t%s\t%s\t%.2f\t%s\t%s\t%s\n",
                   sp, ac, ex, dz, da, rd, rr, cd, cr, agree, ann, da, mp, dp, ins
        }' "${summary}" >> "${TABLE}"

done < "${MANIFEST}"

echo "Samples with alignments : ${n_done}"
echo "Samples still missing   : ${n_missing}"
echo

# ---------------------------------------------------------------------------
# indexcov, across the cohort
#
# Run over the CRAM indexes, which is why 04 keeps CRAM rather than BAM.
# --sex names the scaffolds to treat as sex chromosomes; its default is the
# human X and Y, so it has to be pointed at the Z explicitly or it reports
# nothing useful.
# ---------------------------------------------------------------------------
mapfile -t crais < <(find "${ALN_DIR}" -name '*.cram.crai' | sort)
if (( ${#crais[@]} > 0 )); then
    echo "Running indexcov over ${#crais[@]} samples ..."
    if goleft indexcov --sex "${Z_NAME}" --fai "${REF}.fai" \
           --directory "${OUT}/indexcov" "${crais[@]}" 2>&1 | tail -20; then
        echo "indexcov output in ${OUT}/indexcov"
        ls "${OUT}/indexcov" | sed 's/^/  /'
    else
        echo "indexcov did not complete. The mosdepth and idxstats ratios" >&2
        echo "above stand on their own, so this is not fatal, but its" >&2
        echo "between-sample normalisation is then missing." >&2
    fi
else
    echo "No CRAM indexes found yet, so indexcov was skipped."
fi
echo

# ---------------------------------------------------------------------------
# The validated sheet
#
# Only samples whose two measures agree and which are not ambiguous go through.
# Everything else is listed in the summary with its reason.
# ---------------------------------------------------------------------------
awk -F'\t' 'NR == 1 { print "species\taccession\tsex\tratio\tmean_depth"; next }
    $10 == "yes" && $8 != "AMBIGUOUS" && $8 != "NOT_ALIGNED" && $8 != "LOW_DEPTH" {
        printf "%s\t%s\t%s\t%s\t%s\n", $1, $2, $8, $6, $12
    }' "${TABLE}" > "${OUT}/validated.tsv"

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
{
echo "=============================================================="
echo " Sex calls by species"
echo "=============================================================="
awk -F'\t' 'NR > 1 { n[$1"\t"$8]++ }
    END {
        printf "  %-12s %-12s %6s\n", "species", "call", "n"
        for (k in n) { split(k, p, "\t"); printf "  %-12s %-12s %6d\n", p[1], p[2], n[k] }
    }' "${TABLE}" | sort

echo
echo "=============================================================="
echo " Samples needing attention"
echo "=============================================================="
awk -F'\t' 'NR > 1 && ($11 == "CONTRADICTS_ANNOTATION" || $11 == "ambiguous" || $10 == "NO") {
        printf "  %-12s %-10s expected %-2s  depth-ratio %-8s read-ratio %-8s  %s%s\n",
               $2, $1, $3, $6, $7, $11, ($10 == "NO" ? "  [measures disagree]" : "")
    }' "${TABLE}"
echo "  (nothing listed above means every sample agreed with itself and with"
echo "   its annotation)"

echo
echo "=============================================================="
echo " Usable for the k-mer analysis"
echo "=============================================================="
awk -F'\t' 'NR > 1 { n[$1"\t"$3]++ }
    END {
        printf "  %-12s %-6s %6s\n", "species", "sex", "n"
        for (k in n) { split(k, p, "\t"); printf "  %-12s %-6s %6d\n", p[1], p[2], n[k] }
    }' "${OUT}/validated.tsv" | sort

echo
echo " The male count is the one that constrains the result. A k-mer counts as"
echo " female specific only if no male carries it, so each male added removes"
echo " more autosomal sequence from the candidate set. Too few males and the"
echo " result is dominated by sequence that is merely unobserved in males"
echo " rather than genuinely absent from them."
echo
echo " Shallow males are a particular problem: coverage gaps in a thin male"
echo " look identical to true absence. Check mean_depth in validated.tsv"
echo " before deciding which males to use."
} | tee "${OUT}/summary.txt"

echo
echo "Full table    : ${TABLE}"
echo "Validated     : ${OUT}/validated.tsv"
echo "Summary       : ${OUT}/summary.txt"
echo
echo "Next: build per-sample k-mer tables from the validated samples, then"
echo "find the k-mers present in at least N females and absent from every"
echo "male. The threshold for each sample's table should come from its own"
echo "count histogram rather than a fixed number, because the boundary"
echo "between errors and real sequence moves with coverage."
