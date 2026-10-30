#!/bin/bash
#SBATCH --job-name=hifi_del
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=36:00:00
#SBATCH --output=logs/hifidel_%j.out
#SBATCH --error=logs/hifidel_%j.err
#
# 41_hifi_deliverables.sh
#
# Calls W reads from a HiFi dataset and writes the annotated FASTA.
#
# Renamed from 41_p50T_deliverables.sh: it was written for p50T but is
# parameterised, and p50ma now runs through it too so that both datasets are
# called by the same rule.
#
# ---------------------------------------------------------------------------
# The calling rule
#
#   A read is called W if at least MIN_KMERS of its 31-mers are in the
#   female-specific set. That is all.
#
# In a ZW system, sequence present in females and absent from males is
# W-linked, so a read carrying enough female-specific k-mers is a W read.
# Whether it aligns to an assembled W is a check we report, not a condition
# of the call, because the assembled W is incomplete and downstream work may
# want exactly the reads that are not in it.
#
# This replaces the earlier rule, which was a fraction of the read's k-mers
# plus a minimum read length standing in for a minimum count. That was wrong
# twice over. A fraction is a different test at different read lengths: a
# 47 bp read holds 17 31-mers so one match is 6%, while a 15 kb read holds
# 15,000 and needs about 300. And the length floor derived from it scales the
# wrong way, so lowering the fraction to gain sensitivity raised the floor
# until it excluded real reads: at 0.002 with a 20 k-mer minimum the floor
# came out at 10,030 bp.
#
# kmc_tools filter takes an integer -ci as an absolute count of matching
# k-mers and a float in [0,1] as a fraction. Verified on 100,000 reads of
# SRR23490963 against the mori set:
#
#   -ci0.5      6 reads        -ci2      3212 reads
#   -ci0.02   960 reads        -ci20     1503 reads
#                              -ci200     975 reads
#
# The integers fall monotonically as the count rises, which a fraction could
# not do. So the count is available directly and no fraction is needed.
#
# MIN_KMERS has to be calibrated, not argued. The first attempt used 20 on
# the reasoning that twenty exact 31-mer matches cannot happen by chance. That
# reasoning is wrong, because a read's 31-mers overlap: one shared 50 bp
# segment supplies 20 consecutive matching k-mers in a single stroke, so
# twenty k-mers is about fifty bases of shared sequence rather than twenty
# independent observations. Any dispersed repeat family with a W-derived
# member clears it.
#
# Measured on p50T (SRR23490963): at 20 k-mers, 24,414 reads called and 58.5%
# on the assembled W, against 15,751 and 89.1% under the old 2%-of-read rule.
# The 8,663 reads the looser rule added contributed 250 on-W calls between
# them, so 97% of the addition was off-W, spread across the autosomes.
#
# A count is still the right shape of rule, because it removes the length
# dependence that made the fraction behave differently on a 47 bp read and a
# 15 kb one. It just has to be a count corresponding to a meaningful LENGTH
# of match. STEP=sweep measures that instead of guessing it.
#
# ---------------------------------------------------------------------------
# Datasets, reads and assemblies
#
# Each dataset has one PacBio run and one assembly, and the pairing is fixed
# here rather than left to defaults, because a default that pooled two runs
# and named the wrong assembly survived in this script for a week:
#
#   p50T    SRR23490963   p50T_ASM2736675v1    B. mori throughout
#   p50ma   DRR452101     p50ma_ASM3026992v2   hybrid: B. mori autosomes and Z,
#                                              B. mandarina W and mitochondrion
#
# DRR452102 is a second run of the p50ma library and is excluded: pooling it
# doubles every count and changes nothing else. ACCS and ASM can still be
# overridden, but only with PAIRING_OVERRIDE=1, so that doing it is a decision.
#
# The aln field is only meaningful against the assembly carrying the W these
# reads have, which is the dataset's own assembly. The W:A coverage ratios
# that confirmed this were measured on SRR23490963 and on DRR452102, the
# second run of the p50ma library:
#
#   SRR23490963   0.447 on ASM2736675v1,  0.083 on ASM3026992v2
#   DRR452102     0.084 on ASM2736675v1,  0.258 on ASM3026992v2
#
# ---------------------------------------------------------------------------
# Steps
#   check    verifies the reads, reports their properties, resolves the
#            reference. Changes nothing.
#   score    filters the reads at MIN_KMERS and writes the called set.
#   sweep    after align, reports reads called and on-W fraction across a
#            ladder of thresholds, so MIN_KMERS is chosen from the data.
#            Runs on the already-called set rather than the raw reads, so it
#            is minutes rather than hours, and needs no realignment.
#   align    maps the called reads for the aln annotation. Reporting only.
#   density  matches per read, from the rungs the sweep already wrote, for
#            comparison against the same measurement on simulated reads.
#   deliver  writes the FASTA with annotated headers.
#
# Submit from the project root, one step at a time. DATASET, SPECIES, CRIT and
# MIN_KMERS are required; the run and the assembly follow from DATASET:
#   sbatch --export=ALL,STEP=score,DATASET=p50T,SPECIES=mori,CRIT=mori_f6,\
# MIN_KMERS=50 Kmer/scripts/41_hifi_deliverables.sh
#
# Set names. Every set is named for its female rule: mori_f3 is the B. mori set
# requiring 3 of 6 females, mori_f6 all 6, mandarina_7M_f6 the B. mandarina set
# requiring all 6. mori_f3 was built before that naming existed and still lives
# in Kmer/criteria/mori, with its calls under Partition/<dataset>_call, so the
# name is mapped to those places here; CRIT=mori is accepted as the same set.
#
# Delivered files are named <dataset>_<set>_k<threshold>_W_reads.*, because the
# same set is now delivered at more than one threshold. Files from before that
# naming (p50T_W_reads.fasta, p50ma_mandarina_7M_f6_W_reads.fasta) are found
# under their old names and compared against, so a renamed file is still
# checked to hold the same reads.
#
set -uo pipefail

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

ROOT="/scratch/y344n359/Bombyx_W_chromosome"
REAL_LADDER="20 30 40 50 60 70 80 100 150 200 300 500 1000"
KMER_ROOT="${KMER_ROOT:-/scratch/y344n359/Bombyx_W_kmer}"
STEP="${STEP:-check}"
DATASET="${DATASET:?set DATASET=p50T or p50ma}"
SPECIES="${SPECIES:?set SPECIES=mori or mandarina, the panel the k-mer set came from}"
CRIT="${CRIT:?set CRIT to a k-mer set, e.g. mori_f3, mori_f6 or mandarina_7M_f6}"
case "${CRIT}" in
    mori|mori_f3) SET_NAME="mori_f3"; SET_DIR="mori" ;;
    *)            SET_NAME="${CRIT}";  SET_DIR="${CRIT}" ;;
esac
K="${K:-31}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"

# No default threshold. A default of 20 sat here after 50 had been chosen, and
# a step submitted without MIN_KMERS would have rewritten a delivered FASTA
# with calls at 20. check is the one step that does not use it.
if [[ "${STEP}" == "check" ]]; then
    MIN_KMERS="${MIN_KMERS:-unset}"
else
    MIN_KMERS="${MIN_KMERS:?set MIN_KMERS, the minimum matching k-mers per read}"
    [[ "${MIN_KMERS}" =~ ^[0-9]+$ ]] || die "MIN_KMERS must be a whole number, got ${MIN_KMERS}"
fi

case "${DATASET}" in
    p50T)  PAIR_ACCS="SRR23490963"; PAIR_ASM="p50T_ASM2736675v1"
           ASM_MAKEUP="B. mori throughout" ;;
    p50ma) PAIR_ACCS="DRR452101";   PAIR_ASM="p50ma_ASM3026992v2"
           ASM_MAKEUP="hybrid: B. mori autosomes and Z, B. mandarina W and mitochondrion" ;;
    *)     die "DATASET must be p50T or p50ma, got ${DATASET}" ;;
esac
ACCS="${ACCS:-${PAIR_ACCS}}"
ASM="${ASM:-${PAIR_ASM}}"
if [[ "${ACCS}" != "${PAIR_ACCS}" || "${ASM}" != "${PAIR_ASM}" ]]; then
    [[ "${PAIRING_OVERRIDE:-0}" == "1" ]] || die "${DATASET} is ${PAIR_ACCS} on ${PAIR_ASM}; got ACCS=${ACCS} ASM=${ASM}.
       Set PAIRING_OVERRIDE=1 if that is deliberate."
    echo "WARNING: non-standard pairing for ${DATASET}: ${ACCS} on ${ASM}" >&2
fi

# The set must come from the panel named, or the header and the panel list
# written into the deliverable would describe the wrong animals.
[[ "${CRIT}" == "${SPECIES}" || "${CRIT}" == "${SPECIES}_"* ]] \
    || die "CRIT=${CRIT} does not belong to the ${SPECIES} panel"

REF="${REF:-${ROOT}/Assemblies/renamed/${ASM}_chr.fas.gz}"
SET_DB="${SET_DB:-${KMER_ROOT}/Kmer/criteria/${SET_DIR}/female_specific}"
TRAIT="${TRAIT:-${KMER_ROOT}/Kmer/meta/${SPECIES}_trait.csv}"

# The criteria set is part of what a call is, so a run with a different set
# must not land on top of one made with the mori set. The mori runs are the
# delivered ones and keep the plain names they were written under; anything
# else carries the set it used.
#
# LABEL is the single source of that naming. On 28 Oct the working directory
# carried the suffix and the deliverable filenames did not, so a mandarina run
# overwrote Deliverables/p50ma_W_reads.fasta with its own calls while leaving
# the mori working directory untouched. Deriving every output name from one
# variable is what stops the two drifting apart again.
#
# Since 29 Oct the label carries the set and the threshold, because a set is
# delivered at more than one threshold. OLD_LABEL is the name the same file had
# before that, used only to find a previously delivered copy to compare with.
LABEL="${DATASET}_${SET_NAME}_k${MIN_KMERS}"
WORK="${ROOT}/Partition/${DATASET}_call"
OLD_LABEL="${DATASET}"
if [[ "${SET_DIR}" != "mori" ]]; then
    WORK="${WORK}_${SET_DIR}"   # the path the 28 Oct runs already wrote to
    OLD_LABEL="${DATASET}_${SET_DIR}"
fi
OUT="${ROOT}/Deliverables"
mkdir -p "${WORK}" "${OUT}" "${ROOT}/logs"

# One lock per step and threshold for the steps whose files carry the
# threshold, so the same set can be scored, aligned and delivered at 30 and at
# 50 side by side. sweep writes sweep.tsv and the rung files, which do not, so
# it keeps one lock per working directory.
case "${STEP}" in
    score|align|density|deliver) LOCK="${WORK}/.running_${STEP}_k${MIN_KMERS}" ;;
    *)                           LOCK="${WORK}/.running_${STEP}" ;;
esac
if ! mkdir "${LOCK}" 2>/dev/null; then
    echo "Another ${STEP} job is running here. Remove ${LOCK} if it is dead." >&2
    exit 1
fi
trap 'rm -rf "${LOCK}" 2>/dev/null' EXIT

module purge
module load seqkit/2.13.0 kmc/3.2.4 minimap2/2.30 samtools/1.22.1 2>/dev/null \
  || { module load seqkit; module load kmc; module load minimap2; module load samtools; }

echo "=============================================================="
echo " ${DATASET}, step ${STEP}"
echo "=============================================================="
echo " accessions : ${ACCS}"
echo " assembly   : ${ASM}"
echo " panel      : ${SPECIES}"
echo " k-mer set  : ${SET_DB}"
echo " rule       : a read is called W if >= ${MIN_KMERS} of its ${K}-mers are in the set"
echo " outputs    : ${WORK}  and  ${OUT}/${LABEL}_W_reads.*"
echo

# Read names carry their run accession (SRR23490963.1000181). A called set
# containing any other accession was built from a different read set, which is
# how a pooled p50ma call would show itself. Used wherever a cached called set
# is picked up rather than made.
check_accessions() {
    local fa="$1" bad
    bad=$(grep '^>' "${fa}" | sed 's/^>//; s/[ .].*$//' | LC_ALL=C sort -u \
          | awk -v ok="${ACCS}" 'BEGIN { n = split(ok, a, " "); for (i = 1; i <= n; i++) keep[a[i]] = 1 }
                                 !($1 in keep)' | head -5)
    [[ -z "${bad}" ]] || die "${fa} holds reads from ${bad//$'\n'/ }, not only ${ACCS}.
       It was built from a different read set. Move it aside and rerun STEP=score."
}

# Collect the reads. fasterq-dump writes plain .fastq, ENA served .fastq.gz,
# so both are looked for; READS overrides entirely.
READ_FILES=()
if [[ -n "${READS:-}" ]]; then
    for f in ${READS}; do [[ -s "${f}" ]] && READ_FILES+=("${f}"); done
else
    for a in ${ACCS}; do
        f=$(ls "${ROOT}/real_reads/${a}"/*.fastq "${ROOT}/real_reads/${a}"/*.fastq.gz 2>/dev/null | head -1)
        [[ -n "${f}" ]] && READ_FILES+=("${f}")
    done
fi

# ===========================================================================
# check
# ===========================================================================
if [[ "${STEP}" == "check" ]]; then
    ok=1
    if [[ -z "${READS:-}" ]]; then
        for a in ${ACCS}; do
            d="${ROOT}/real_reads/${a}"
            if [[ -f "${d}/.done" ]]; then
                echo "-- ${a}: fetched and verified"
                sed 's/^/     /' "${d}/.done"
            else
                echo "-- ${a}: NOT verified, no .done marker"
                ok=0
            fi
            echo
        done
    fi

    if (( ${#READ_FILES[@]} == 0 )); then
        echo "No read files found. Looked for .fastq and .fastq.gz under" >&2
        echo "  ${ROOT}/real_reads/<accession>/" >&2
        echo "or pass READS= explicitly." >&2
        exit 1
    fi
    echo "-- read files"
    printf '   %s\n' "${READ_FILES[@]}"
    echo
    echo "-- read properties"
    seqkit stats -a "${READ_FILES[@]}" 2>/dev/null | sed 's/^/   /'
    echo
    echo "   Q30 above 90% confirms HiFi. If it is not, exact ${K}-mer matching"
    echo "   will not work on these reads and nothing below is worth running."
    echo
    (( ok )) || { echo "Not all accessions are verified." >&2; exit 1; }

    echo "-- reference"
    [[ -s "${REF}" ]] || { echo "   missing ${REF}" >&2; exit 1; }
    WNAME=$(seqkit seq -n -i "${REF}" 2>/dev/null | grep -ix 'ChrW' | head -1)
    [[ -n "${WNAME}" ]] || { echo "   no ChrW in ${REF}" >&2; exit 1; }
    WLEN=$(seqkit fx2tab -nil "${REF}" | awk -v w="${WNAME}" '$1 == w {print $NF}')
    echo "   ${REF}"
    echo "   carries ${WNAME}, ${WLEN} bp"
    echo
    echo "-- k-mer set"
    for e in kmc_pre kmc_suf; do
        [[ -s "${SET_DB}.${e}" ]] || { echo "   missing ${SET_DB}.${e}" >&2; exit 1; }
    done
    echo "   ${SET_DB}  present"
    echo
    echo "Checks passed. Next: STEP=score."
    exit 0
fi

# Only scoring reads the raw data. align and deliver work from the called set
# and the status file in the work directory, so requiring read files there just
# makes them fail if the reads have since been moved.
if [[ "${STEP}" == "score" ]]; then
    (( ${#READ_FILES[@]} )) || { echo "No read files for: ${ACCS}" >&2; exit 1; }
fi

# ===========================================================================
# score
# ===========================================================================
if [[ "${STEP}" == "score" ]]; then
    # Each accession is filtered on its own and the called sets joined. The
    # rule is per read, so this is identical to filtering a merged file and
    # avoids writing a second copy of 82 GB of reads. It also gives a per
    # accession count, which a merged run would hide.
    CALLED="${WORK}/called_k${MIN_KMERS}.fa"
    nin=0
    if [[ ! -s "${CALLED}" ]]; then
        : > "${CALLED}.part"
        for f in "${READ_FILES[@]}"; do
            tag=$(basename "${f}" | sed 's/\.\(fastq\|fq\|fasta\|fa\)\(\.gz\)\?$//')
            fmt="-fq"; [[ "${f}" =~ \.(fa|fasta)(\.gz)?$ ]] && fmt="-fa"
            # The threshold MUST be in the name. Without it, a run at a new
            # MIN_KMERS silently reuses the previous threshold's output and
            # the delivered headers describe a set that was never built.
            sub="${WORK}/called_${tag}_k${MIN_KMERS}.fa"
            if [[ ! -s "${sub}" ]]; then
                echo "  filtering ${tag} at >= ${MIN_KMERS} matching ${K}-mers ..."
                kmc_tools -t"${THREADS}" filter "${SET_DB}" "${f}" ${fmt} -ci"${MIN_KMERS}" \
                          "${sub}" -fa > "${WORK}/filter_${tag}_k${MIN_KMERS}.log" 2>&1 \
                    || { echo "  filter failed on ${tag}, see ${WORK}/filter_${tag}_k${MIN_KMERS}.log" >&2; exit 1; }
            fi
            n_this=$(grep -c '^>' "${sub}")
            t_this=$(seqkit stats -T "${f}" 2>/dev/null | awk 'NR==2 {print $4}')
            nin=$(( nin + ${t_this:-0} ))
            awk -v g="${tag}" -v n="${n_this}" -v t="${t_this:-0}" 'BEGIN {
                printf "    %-14s %9d of %9d called  %.3f%%\n", g, n, t, (t ? 100*n/t : 0) }'
            cat "${sub}" >> "${CALLED}.part"
        done
        mv "${CALLED}.part" "${CALLED}"
    else
        for f in "${READ_FILES[@]}"; do
            t_this=$(seqkit stats -T "${f}" 2>/dev/null | awk 'NR==2 {print $4}')
            nin=$(( nin + ${t_this:-0} ))
        done
    fi
    echo
    ncall=$(grep -c '^>' "${CALLED}")
    check_accessions "${CALLED}"

    # Read names must stay unique across accessions or the annotation join
    # downstream will silently duplicate rows.
    nuniq=$(grep '^>' "${CALLED}" | awk '{print $1}' | LC_ALL=C sort -u | wc -l)
    if (( nuniq != ncall )); then
        echo "  ${ncall} called reads but only ${nuniq} distinct names." >&2
        echo "  Two accessions share read names; the annotation step would" >&2
        echo "  mis-join. Stopping." >&2
        exit 1
    fi
    grep '^>' "${CALLED}" | awk '{print substr($1, 2)}' | LC_ALL=C sort -u \
        > "${WORK}/called_k${MIN_KMERS}.ids"

    awk -v n="${ncall}" -v t="${nin}" 'BEGIN {
        printf "  called   : %d of %d  %.3f%%\n", n, t, (t ? 100*n/t : 0) }'
    echo
    echo "  The rule has no length term, so this count does not depend on the"
    echo "  read length distribution and is comparable across datasets."
    echo
    seqkit stats -a "${CALLED}" 2>/dev/null | sed 's/^/  /'
    echo
    echo "Next: STEP=align."
    exit 0
fi

# ===========================================================================
# align, which annotates and reports but does not change the call
# ===========================================================================
if [[ "${STEP}" == "align" ]]; then
    CALLED="${WORK}/called_k${MIN_KMERS}.fa"
    [[ -s "${CALLED}" ]] || { echo "No called reads; run STEP=score first." >&2; exit 1; }
    BAM="${WORK}/called_k${MIN_KMERS}_vs_ref.bam"
    # A BAM older than the called set it came from was made from an earlier
    # score at this threshold, so it is remade rather than reused.
    MM2LOG="${WORK}/mm2_k${MIN_KMERS}.log"
    if [[ ! -s "${BAM}" || "${CALLED}" -nt "${BAM}" ]]; then
        echo "Mapping $(grep -c '^>' "${CALLED}") called reads to ${ASM} ..."
        rm -f "${BAM}" "${BAM}.bai"
        minimap2 -t "${THREADS}" -ax map-hifi "${REF}" "${CALLED}" 2>"${MM2LOG}" \
          | samtools sort -@ 4 -o "${BAM}" - 2>>"${MM2LOG}" \
          || { echo "alignment failed, see ${MM2LOG}" >&2; exit 1; }
        samtools index "${BAM}"
    fi

    WNAME=$(seqkit seq -n -i "${REF}" | grep -ix 'ChrW' | head -1)
    samtools view -@ 4 -F 0x900 "${BAM}" \
      | awk -F'\t' '
          { name = $1; cig = $6; len = length($10); aln = 0
            if ($3 == "*" || cig == "*") { print name "\tunmapped\t0.000"; next }
            while (match(cig, /[0-9]+M/)) {
                aln += substr(cig, RSTART, RLENGTH - 1) + 0
                cig  = substr(cig, RSTART + RLENGTH) }
            printf "%s\t%s\t%.3f\n", name, $3, (len ? aln/len : 0) }' \
      | LC_ALL=C sort -k1,1 > "${WORK}/read_status_k${MIN_KMERS}.tsv"

    awk -F'\t' -v w="${WNAME}" '
        { n++; if ($2 == w) a++; else if ($2 == "unmapped") u++; else o++ }
        END {
          printf "  called reads        %8d\n", n
          printf "  on %-16s %8d  %6.2f%%\n", w, a, (n ? 100*a/n : 0)
          printf "  elsewhere           %8d  %6.2f%%\n", o, (n ? 100*o/n : 0)
          printf "  unmapped            %8d  %6.2f%%\n", u, (n ? 100*u/n : 0) }' \
        "${WORK}/read_status_k${MIN_KMERS}.tsv"
    echo
    echo "  This is reported, not applied. The call is from k-mers alone, so a"
    echo "  read that did not land on the assembled W is still delivered: the"
    echo "  assembled W is incomplete and those reads may be the interesting"
    echo "  ones. The figure is here so the two approaches can be compared."
    echo
    echo "Next: STEP=deliver."
    exit 0
fi

# ===========================================================================
# sweep: pick MIN_KMERS from the data
#
# Any read clearing a higher threshold already cleared the one used for
# called_k<MIN_KMERS>.fa, so the ladder runs over that file rather than the
# raw reads. The alignment status from STEP=align is reused, so nothing is
# remapped.
#
# Using the on-W fraction to CHOOSE the threshold is not the same as using it
# to filter the output. The assembled W is incomplete, so it must not decide
# whether an individual read is delivered. It is a legitimate independent
# measurement for calibrating the method, which is what this does.
# ===========================================================================
if [[ "${STEP}" == "sweep" ]]; then
    CALLED="${WORK}/called_k${MIN_KMERS}.fa"
    STATUS="${WORK}/read_status_k${MIN_KMERS}.tsv"
    [[ -s "${CALLED}" ]] || { echo "No called reads; run STEP=score." >&2; exit 1; }
    [[ -s "${STATUS}" ]] || { echo "No alignment status; run STEP=align." >&2; exit 1; }
    WNAME=$(seqkit seq -n -i "${REF}" | grep -ix 'ChrW' | head -1)
    # The rungs of the simulated sweeps (44_simulated_partition.sh) from 20 up,
    # so real and simulated curves share every point and each delivered
    # threshold (30, 50, 70) is a rung rather than a point between two. The
    # ladder was 20 50 100 150 200 300 400 600 1000 until 29 Oct; 50 and 100
    # are on both, so the step from 50 to 100 quoted in the write-up is still
    # read straight from this table.
    LADDER="${LADDER:-${REAL_LADDER}}"

    echo " sweeping over ${CALLED}"
    echo " every threshold below is >= ${MIN_KMERS}, so the called set already"
    echo " contains every read any of them would select."
    echo
    printf '  %8s %10s %10s %9s %12s %10s\n' \
        "k-mers" "approx bp" "called" "on W" "on W %" "off W"
    printf '  %8s %10s %10s %9s %12s %10s\n' \
        "--------" "----------" "----------" "---------" "------------" "----------"

    # sweep.tsv carries no threshold in its name, so a sweep from a different
    # starting point would replace the one other steps and figures read.
    first=$(for n in ${LADDER}; do (( n >= MIN_KMERS )) && { echo "${n}"; break; }; done)
    if [[ -s "${WORK}/sweep.tsv" && "${FORCE:-0}" != "1" ]]; then
        have=$(awk 'NR == 1 { print $1 }' "${WORK}/sweep.tsv")
        [[ "${have}" == "${first}" ]] || die "${WORK}/sweep.tsv starts at ${have}; this sweep would start at ${first}.
       Run the sweep from MIN_KMERS=${have}, or set FORCE=1 to replace it."
    fi
    : > "${WORK}/sweep.tsv"
    for n in ${LADDER}; do
        (( n < MIN_KMERS )) && continue
        sub="${WORK}/sweep_k${n}.fa"
        if [[ ! -s "${sub}" ]]; then
            kmc_tools -t"${THREADS}" filter "${SET_DB}" "${CALLED}" -fa -ci"${n}" \
                      "${sub}" -fa >/dev/null 2>&1 \
                || { echo "  filter failed at ${n}" >&2; continue; }
        fi
        grep '^>' "${sub}" | awk '{print substr($1, 2)}' | LC_ALL=C sort -u > "${WORK}/sweep_k${n}.ids"
        read -r tot onw < <(LC_ALL=C join -t$'\t' "${WORK}/sweep_k${n}.ids" "${STATUS}" \
          | awk -F'\t' -v w="${WNAME}" '{n++; if ($2 == w) a++} END {print n+0, a+0}')
        awk -v n="${n}" -v t="${tot}" -v a="${onw}" -v k="${K}" 'BEGIN {
            printf "  %8d %10d %10d %9d %11.2f%% %10d\n", n, n + k - 1, t, a,
                   (t ? 100*a/t : 0), t - a }'
        printf '%s\t%s\t%s\n' "${n}" "${tot}" "${onw}" >> "${WORK}/sweep.tsv"
        rm -f "${sub}"
    done

    echo
    echo "  approx bp is the shortest contiguous stretch of female-specific"
    echo "  sequence that can supply that many overlapping ${K}-mers, which is"
    echo "  what the threshold is really asking for."
    echo
    # What each step costs and buys. Purity alone always favours the highest
    # threshold, because throwing reads away can only raise a percentage, so
    # the figure to judge on is how many off-W reads a step removes per on-W
    # read it destroys. A step is worth taking while that ratio is comfortably
    # above 1 and not once it falls below.
    echo "  marginal cost of each step up the ladder:"
    echo
    printf '  %-14s %11s %11s %13s %14s\n' \
        "step" "reads lost" "on-W lost" "off-W removed" "off-W per on-W"
    printf '  %-14s %11s %11s %13s %14s\n' \
        "--------------" "-----------" "-----------" "-------------" "--------------"
    awk -F'\t' '
      { n[NR] = $1; t[NR] = $2; a[NR] = $3; o[NR] = $2 - $3; rows = NR }
      END {
        knee = n[1]; kneeset = 0
        for (i = 2; i <= rows; i++) {
            dl = t[i-1] - t[i]
            da = a[i-1] - a[i]
            do_ = o[i-1] - o[i]
            ratio = (da > 0 ? do_ / da : (do_ > 0 ? 9999 : 0))
            printf "  %-14s %11d %11d %13d", n[i-1] " -> " n[i], dl, da, do_
            if (da > 0 && ratio < 9999) printf " %14.2f\n", ratio
            else                        printf " %14s\n", (do_ > 0 ? "free" : "-")
            # The knee is the last threshold reached by a step still removing
            # more false reads than it destroys real ones.
            if (!kneeset && ratio >= 1) knee = n[i]
            else if (!kneeset && ratio < 1) kneeset = 1 }
        print ""
        printf "  Recommended MIN_KMERS: %d\n", knee
        printf "  (%d bases of female-specific sequence)\n", knee + 30
        print  ""
        print  "  That is the last step up the ladder that still removes more"
        print  "  off-W reads than it destroys on-W ones. Beyond it the trade"
        print  "  inverts and the gain in percentage comes from discarding real"
        print  "  reads, not from removing false ones."
        print  ""
        print  "  Purity is NOT the thing to maximise. Throwing reads away can"
        print  "  only raise a percentage, and the assembled W is incomplete, so"
        print  "  100% is neither achievable nor the target."
        print  ""
        print  "  This threshold depends on how densely the k-mer set covers the"
        print  "  target W, so it does not necessarily transfer between datasets."
        print  "  Sweep each one and compare before settling on a shared value." }' \
      "${WORK}/sweep.tsv"
    echo
    echo "  Then rerun STEP=score with MIN_KMERS set to the chosen value, and"
    echo "  align and deliver after it. ${WORK}/sweep.tsv holds the numbers."
    exit 0
fi

# ===========================================================================
# density: how many of these k-mers a read actually carries
#
# The sweep already wrote a nested id list at every rung, and the sets are
# nested, so the highest rung a read cleared is its match count to within one
# ladder step. Nothing is rescored.
#
# This exists to be compared against the same measurement on the simulated
# reads. The threshold is really cutting against the low tail of the per-read
# density distribution rather than against the chromosome average, so if the
# simulation is to stand in for the real data it has to resemble it in that
# distribution and not merely in its mean. If the two disagree, the recall
# figures the simulation produces do not transfer.
#
# Alignment stands in for truth here, as it must on real data, and the same
# caveat applies as everywhere else: the assembled W is incomplete, so a read
# counted as elsewhere may still be W-derived.
# ===========================================================================
if [[ "${STEP}" == "density" ]]; then
    CALLED="${WORK}/called_k${MIN_KMERS}.fa"
    STATUS="${WORK}/read_status_k${MIN_KMERS}.tsv"
    [[ -s "${CALLED}" ]] || { echo "No called reads; run STEP=score." >&2; exit 1; }
    [[ -s "${STATUS}" ]] || { echo "No alignment status; run STEP=align." >&2; exit 1; }
    WNAME=$(seqkit seq -n -i "${REF}" | grep -ix 'ChrW' | head -1)
    LADDER="${LADDER:-${REAL_LADDER}}"

    LEN="${WORK}/lengths_k${MIN_KMERS}.tsv"
    if [[ ! -s "${LEN}" ]]; then
        echo " read lengths"
        seqkit fx2tab -nil "${CALLED}" | LC_ALL=C sort -k1,1 > "${LEN}"
    fi

    RUNG="${WORK}/rung_k${MIN_KMERS}.tsv"
    : > "${RUNG}.raw"
    for n in ${LADDER}; do
        (( n < MIN_KMERS )) && continue
        f="${WORK}/sweep_k${n}.ids"
        # -f not -s: a rung that no read cleared leaves an empty file, which is
        # a result, not a missing input. Treating it as missing kills the step
        # at exactly the rung that tells us where the distribution ends.
        [[ -f "${f}" ]] || { echo " missing ${f}; run STEP=sweep first" >&2; exit 1; }
        [[ -s "${f}" ]] || continue
        awk -v m="${n}" '{ print $1 "\t" m }' "${f}" >> "${RUNG}.raw"
    done
    LC_ALL=C sort -k1,1 -k2,2n "${RUNG}.raw" \
      | awk -F'\t' '{ best[$1] = $2 } END { for (r in best) print r "\t" best[r] }' \
      | LC_ALL=C sort -k1,1 > "${RUNG}"
    rm -f "${RUNG}.raw"

    OUTTSV="${WORK}/density_k${MIN_KMERS}.tsv"
    LC_ALL=C join -t$'\t' "${RUNG}" "${LEN}" \
      | LC_ALL=C join -t$'\t' - "${STATUS}" \
      | awk -F'\t' -v w="${WNAME}" '
            {
                kb = $3 / 1000
                printf "%s\t%d\t%d\t%s\t%.2f\n", $1, $3, $2,
                       (($4 == w) ? "onW" : "elsewhere"), ($2 / kb)
            }' \
      | { printf 'read_id\tlength\trung\tplacement\trung_per_kb\n'; cat; } > "${OUTTSV}"

    nrow=$(( $(wc -l < "${OUTTSV}") - 1 ))
    echo " ${nrow} reads in ${OUTTSV}"

    echo
    echo "=== rungs per kb, reads aligning to ${WNAME} ==="
    echo "   the rung is the highest threshold a read cleared, so this is a"
    echo "   lower bound on its matches per kb, to within one ladder step."
    echo "   A median at the top of the ladder means the measurement is"
    echo "   censored and the per-kb figures are only ${LADDER##* } over length."
    awk -F'\t' 'NR > 1 && $4 == "onW" { print $5 }' "${OUTTSV}" \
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
    echo "=== length against rung, reads aligning to ${WNAME} ==="
    bucket_stream() {
        awk -F'\t' 'NR > 1 && $4 == "onW" {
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
    echo "  Compare against the same table from 44 STEP=density on the"
    echo "  simulated reads of the matching dataset."
    exit 0
fi

# ===========================================================================
# deliver
# ===========================================================================
if [[ "${STEP}" == "deliver" ]]; then
    CALLED="${WORK}/called_k${MIN_KMERS}.fa"
    STATUS="${WORK}/read_status_k${MIN_KMERS}.tsv"
    [[ -s "${CALLED}" ]] || { echo "No called reads; run STEP=score." >&2; exit 1; }
    [[ -s "${STATUS}" ]] || { echo "No alignment status; run STEP=align." >&2; exit 1; }
    [[ "${STATUS}" -nt "${CALLED}" ]] \
        || die "$(basename "${STATUS}") is older than $(basename "${CALLED}"), so it describes an earlier call; rerun STEP=align at MIN_KMERS=${MIN_KMERS}"
    WNAME=$(seqkit seq -n -i "${REF}" | grep -ix 'ChrW' | head -1)

    # Every called read must appear in the status file. If it does not, the
    # two came from different thresholds and the annotation would be wrong.
    ncall=$(grep -c '^>' "${CALLED}")
    nstat=$(wc -l < "${STATUS}")
    if (( ncall != nstat )); then
        echo "  ${ncall} called reads but ${nstat} rows in" >&2
        echo "  $(basename "${STATUS}")." >&2
        echo "  These were produced at different thresholds. Rerun STEP=align" >&2
        echo "  at MIN_KMERS=${MIN_KMERS} before delivering." >&2
        exit 1
    fi
    echo "  ${ncall} called reads, all present in the alignment status"
    check_accessions "${CALLED}"

    FA="${OUT}/${LABEL}_W_reads.fasta"
    TMP="${WORK}/.deliver_k${MIN_KMERS}"; rm -rf "${TMP}"; mkdir -p "${TMP}"

    # A delivered file is only ever replaced by one made at the same threshold.
    # Anything else needs FORCE=1, so a step submitted with the wrong MIN_KMERS
    # cannot quietly rewrite what has been handed over.
    if [[ -s "${FA}" ]]; then
        old_mk=$(grep -m1 '^>' "${FA}" | grep -o 'minkmers=[0-9]*' | cut -d= -f2)
        if [[ "${old_mk}" != "${MIN_KMERS}" && "${FORCE:-0}" != "1" ]]; then
            die "${FA} was made at ${old_mk:-an unknown threshold}, not ${MIN_KMERS}.
       Set FORCE=1 to replace it."
        fi
    fi

    # What the set is, read from the set's own records rather than restated
    # here, so the header cannot describe a different rule from the one that
    # built the set. 12_kmer_criteria.sh writes ops_criteria.txt with one f line
    # per female, one m line per male carrying the male minimum, and the female
    # requirement as the output -ci. The per-female minimum count is applied
    # when each female is flattened and is not written to that file; 4 is
    # 12's default, every set in this project was built with it, and the
    # per-female k-mer counts in counts.tsv match each library counted at 4.
    CRIT_DIR="${KMER_ROOT}/Kmer/criteria/${SET_DIR}"
    OPS="${CRIT_DIR}/ops_criteria.txt"
    [[ -s "${OPS}" ]] || die "no ${OPS}: this set was not built by 12_kmer_criteria.sh and cannot be described"
    FEM_MIN_COUNT="${FEM_MIN_COUNT:-4}"
    read -r n_fem n_male min_fem male_ci <<<"$(awk '
        /^f[0-9]+ = / { f++ }
        /^m[0-9]+ = / { m++; if (match($0, /-ci[0-9]+$/)) mci = substr($0, RSTART + 3) }
        /^OUTPUT_PARAMS:/ { p = 1; next }
        p && /^-ci[0-9]+$/ { req = substr($0, 4) }
        END { print f + 0, m + 0, req + 0, mci + 0 }' "${OPS}")"
    (( n_fem > 0 && n_male > 0 && min_fem > 0 && male_ci > 0 )) \
        || die "could not read the rule from ${OPS} (females ${n_fem}, males ${n_male}, requirement ${min_fem}, male -ci ${male_ci})"
    set_size=$(awk -F'\t' '$1 == "female_specific_final" { print $2 }' "${CRIT_DIR}/counts.tsv" 2>/dev/null)
    [[ "${set_size}" =~ ^[0-9]+$ ]] || die "no female_specific_final in ${CRIT_DIR}/counts.tsv"
    if (( min_fem == n_fem )); then fem_words="all ${n_fem} of ${n_fem}"
    else fem_words="at least ${min_fem} of ${n_fem}"; fi
    case "${SPECIES}" in
        mori)      panel_name="B. mori" ;;
        mandarina) panel_name="B. mandarina" ;;
        *)         panel_name="${SPECIES}" ;;
    esac
    tr_f=$(awk -F, 'NR > 1 && $2 == "F"' "${TRAIT}" 2>/dev/null | wc -l)
    tr_m=$(awk -F, 'NR > 1 && $2 == "M"' "${TRAIT}" 2>/dev/null | wc -l)
    (( tr_f == n_fem && tr_m == n_male )) \
        || die "the ${SPECIES} panel file lists ${tr_f} females and ${tr_m} males, but ${SET_NAME} was built from ${n_fem} and ${n_male}"

    seqkit fx2tab -nil "${CALLED}" | awk '{print $1"\t"$NF}' | LC_ALL=C sort -k1,1 > "${TMP}/len"
    LC_ALL=C join -t$'\t' -a1 -e NA -o 0,1.2,2.2,2.3 "${TMP}/len" "${STATUS}" \
      | awk -F'\t' -v ds="${DATASET}" -v acc="${ACCS// /,}" -v mk="${MIN_KMERS}" \
            -v k="${K}" -v w="${WNAME}" '
          { where = ($3 == "NA" ? "unmapped" : $3)
            cls = (where == w ? "aligned_W" : (where == "unmapped" ? "unmapped" : "aligned_" where))
            printf "%s\tdataset=%s accession=%s len=%s call=W method=kmer%s minkmers=%s aln=%s aln_cov=%s\n",
                   $1, ds, acc, $2, k, mk, cls, ($4 == "NA" ? "0.000" : $4) }' \
      > "${TMP}/hdr"

    # The records are annotated and sorted, then checksummed.
    #
    # kmc_tools filter runs on many threads and emits reads as workers finish,
    # so two runs over the same input give the same records in a different
    # order. On 28 Oct a restored file matched byte for byte in length but not
    # in content for exactly that reason, and it took a header comparison to
    # establish that nothing was wrong. Sorting by read name removes the
    # ambiguity: the body of this file is now a function of its inputs alone.
    # No fallbacks here. An earlier version copied the unannotated or unsorted
    # records through when seqkit failed, which delivers a file that looks
    # finished and is not.
    seqkit replace -p '^(\S+).*$' -r '$1 {kv}' -k "${TMP}/hdr" --keep-key "${CALLED}" \
        > "${TMP}/body.unsorted" 2> "${TMP}/replace.log" \
        || die "seqkit replace failed: $(head -3 "${TMP}/replace.log")"
    # One line per sequence (-w 0). KMC reads FASTA line by line in its -fa
    # mode and fails on wrapped records, and these are reads that others will
    # count k-mers from.
    seqkit sort -n -w 0 "${TMP}/body.unsorted" > "${TMP}/new.fasta" 2> "${TMP}/sort.log" \
        || die "seqkit sort failed: $(head -3 "${TMP}/sort.log")"
    nb=$(grep -c '^>' "${TMP}/new.fasta")
    (( nb == ncall )) || die "${nb} records after annotation, ${ncall} called"
    nann=$(grep -c '^>.* aln=' "${TMP}/new.fasta")
    (( nann == ncall )) || die "only ${nann} of ${ncall} records carry the annotation"
    # The file must read back as FASTA with every record intact.
    nread=$(seqkit seq -n "${TMP}/new.fasta" 2>/dev/null | wc -l)
    (( nread == ncall )) || die "seqkit reads ${nread} records back from the new file, not ${ncall}"
    FA_MD5=$(md5sum "${TMP}/new.fasta" | awk '{ print $1 }')

    # The description goes in a separate text file, not in the FASTA. It used
    # to be a block of lines beginning with ';' at the top of the FASTA, which
    # seqkit rejects outright ("invalid FASTA/Q format") and KMC fails on, so
    # the delivered files could not be read by the tools anyone would use on
    # them. The FASTA is now plain, and its md5 is simply the md5 of the file.
    INFO="${OUT}/${LABEL}_W_reads.info.txt"
    {
        echo "PacBio HiFi reads called W-linked from female-specific ${K}-mers"
        echo
        echo "file                 ${LABEL}_W_reads.fasta"
        echo "md5                  ${FA_MD5}"
        echo "reads                ${ncall}"
        echo "generated            $(date -Is)"
        echo
        echo "dataset              ${DATASET}"
        echo "pacbio run           ${ACCS}"
        echo "assembly             ${ASM}"
        echo "                     ${ASM_MAKEUP}"
        echo "illumina panel       ${panel_name}, ${n_fem} females and ${n_male} males"
        printf 'k-mer set            %s, %s %s-mers\n' "${SET_NAME}" \
            "$(echo "${set_size}" | sed ':a;s/\B[0-9]\{3\}\>/,&/;ta')" "${K}"
        echo "set criteria         seen at least ${FEM_MIN_COUNT} times in ${fem_words} panel"
        echo "                     females, and fewer than ${male_ci} times in every one of"
        echo "                     the ${n_male} panel males"
        echo "call rule            a read is called when at least ${MIN_KMERS} of its"
        echo "                     ${K}-mers are in the set; no fraction and no"
        echo "                     length term"
        echo
        echo "The call uses the k-mers alone. In each record header, aln is where"
        echo "the read's primary alignment landed on the assembly above, and aln_cov"
        echo "the fraction of the read that alignment covers. Neither was used in"
        echo "the call, and a read that did not align to the assembled W is still"
        echo "included, because the assembled W is incomplete. For the same reason,"
        echo "the share of reads aligned to the W is agreement with that assembly,"
        echo "not a measure of accuracy; accuracy was measured on simulated reads"
        echo "and is given in README.md."
        echo
        echo "panel used:"
        awk -F, 'NR>1 {sub(/\.fastq\.gz$/,"",$1); printf "  %-14s %s\n", $1, $2}' "${TRAIT}"
    } > "${TMP}/new.info"

    # Replacing a delivered file at the same threshold should leave its records
    # unchanged. The old file is normalised the same way before comparing:
    # comment lines dropped, records sorted by name, one line per sequence. So a
    # file in the old format, wrapped and with a comment block, still compares
    # on content alone.
    PREV=""
    if [[ -s "${FA}" ]]; then
        PREV="${FA}"
    elif [[ -s "${OUT}/${OLD_LABEL}_W_reads.fasta" \
            && "$(grep -m1 '^>' "${OUT}/${OLD_LABEL}_W_reads.fasta" | grep -o 'minkmers=[0-9]*' | cut -d= -f2)" == "${MIN_KMERS}" ]]; then
        PREV="${OUT}/${OLD_LABEL}_W_reads.fasta"
    fi
    if [[ -n "${PREV}" ]]; then
        OLD_MD5=$(grep -v '^;' "${PREV}" | seqkit sort -n -w 0 2>/dev/null | md5sum | awk '{ print $1 }')
        if [[ "${OLD_MD5}" == "${FA_MD5}" ]]; then
            echo "  records identical to ${PREV##*/}; only the name, format and description changed"
        elif [[ "${FORCE:-0}" == "1" ]]; then
            echo "  WARNING: records differ from ${PREV##*/} (FORCE=1 given)" >&2
        else
            die "the records differ from those in ${PREV} (old ${OLD_MD5}, new ${FA_MD5}).
       The new file is in ${TMP}/new.fasta. Set FORCE=1 to replace."
        fi
    else
        echo "  no earlier file for ${DATASET}, ${SET_NAME} at ${MIN_KMERS}; this is a new delivery"
    fi
    mv "${TMP}/new.fasta" "${FA}"
    mv "${TMP}/new.info" "${INFO}"
    [[ "$(md5sum "${FA}" | awk '{ print $1 }')" == "${FA_MD5}" ]] || die "${FA} changed while being moved"
    echo "  md5 ${FA_MD5}, written to ${INFO}"
    grep '^>' "${FA}" | awk '{print substr($1, 2)}' | LC_ALL=C sort -u \
        > "${OUT}/${LABEL}_W_reads.ids"
    (( $(wc -l < "${OUT}/${LABEL}_W_reads.ids") == ncall )) \
        || die "${OUT}/${LABEL}_W_reads.ids does not hold ${ncall} names"
    rm -rf "${TMP}"

    echo "  ${FA}"
    seqkit stats -a "${FA}" 2>/dev/null | sed 's/^/    /'
    echo "  first headers:"
    grep '^>' "${FA}" | head -3 | sed 's/^/    /'
    echo
    grep '^>' "${FA}" | grep -o 'aln=[^ ]*' | sort | uniq -c | sort -rn | head -6 \
      | sed 's/^/    /'
    exit 0
fi

echo "STEP must be check, score, align, sweep or deliver." >&2
exit 1
