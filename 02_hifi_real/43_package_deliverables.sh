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
# Assembles the six files Jamie asked for, plus supporting material, with a
# README and a manifest.
#
# An earlier version of this script named the files by species. That was the
# wrong axis: the request is indexed by dataset, p50T and p50ma, so that is
# what the files are called, and this script clears the species-named layout
# if it finds it.
#
# ---------------------------------------------------------------------------
# What was asked for
#
#   1. two tables of all k-mers identified from the respective samples,
#      one per dataset
#   2. two tables of the W chromosome k-mers, one per dataset
#   3. two W-specific PacBio FASTA files with correct annotation,
#      one per dataset
#
# Six files, at the top level, named exactly by dataset so there is no
# question which is which. Everything else is supporting material in one
# subdirectory and was not requested.
#
# ---------------------------------------------------------------------------
# What goes into each dataset, and why it is not obvious
#
# p50T and p50ma are both Bombyx mori p50 strains. They differ in which W
# they carry: ASM3026992v2, the p50ma assembly, has its W reported as a
# B. mandarina W introgressed into a mori background, which is what the "ma"
# refers to. So the first table is a property of the Illumina panel and the
# second is a property of the particular W.
#
# The assignment comes from the corrected supplementary table: p50T is
# SRR23490963, p50ma is DRR452101, and the third row, mandarina, is a
# different assembly whose runs are male and play no part here. An earlier
# version of that table had its labels shifted by one row, which is what
# produced the long-running confusion about which dataset was which.
#
# The corrected assignment agrees with what we measured independently, by
# W-to-autosome coverage ratio:
#
#   SRR23490963  ->  W:A 0.447 against ASM2736675v1, 0.083 against ASM3026992v2
#   DRR452101/2  ->  W:A 0.084 against ASM2736675v1, 0.258 against ASM3026992v2
#
# so each read set is annotated against the assembly whose W it carries, and
# that now matches its label rather than contradicting it.
#
# ---------------------------------------------------------------------------
# Rerunnable. Each file is copied if present and listed as pending if not.
# Nothing is moved; sources stay where they are.
#
# Submit from the Bombyx_W_kmer project root:
#   bash scripts/43_package_deliverables.sh
#
set -uo pipefail

KROOT="${KROOT:-/scratch/y344n359/Bombyx_W_kmer}"
CROOT="${CROOT:-/scratch/y344n359/Bombyx_W_chromosome}"
DEL="${DEL:-${KROOT}/Deliverables}"
SRC="${CROOT}/Deliverables"
STAMP=$(date +%Y-%m-%d)

mkdir -p "${DEL}/supporting/read_ids" "${KROOT}/logs"

LOCK="${DEL}/.running_package"
if ! mkdir "${LOCK}" 2>/dev/null; then
    echo "Another packaging job is running. Remove ${LOCK} if it is dead." >&2
    exit 1
fi
trap 'rm -rf "${LOCK}" 2>/dev/null' EXIT

module purge
module load seqkit/2.13.0 2>/dev/null || module load seqkit

# Clear the species-named layout from the previous version, which was the
# wrong axis. Only those two directories are touched.
for d in mori mandarina validation; do
    [[ -d "${DEL}/${d}" ]] && rm -rf "${DEL}/${d}" && echo "removed stale ${d}/"
done

MAN="${DEL}/MANIFEST.txt"
: > "${MAN}"
PENDING=()

hsize() {
    stat -c%s "$1" | awk '{ if ($1 >= 1073741824) printf "%.1fG", $1/1073741824;
        else if ($1 >= 1048576) printf "%.0fM", $1/1048576;
        else if ($1 >= 1024) printf "%.0fK", $1/1024; else printf "%dB", $1 }'
}

# place <destination> <source> <description>
place() {
    local dst="$1" src="$2" desc="$3" rows=""
    if [[ ! -s "${src}" ]]; then
        PENDING+=("${desc}")
        return 1
    fi
    cp -p "${src}" "${dst}"
    case "${dst}" in
        *.tsv|*.csv) rows="$(( $(grep -vc '^#' "${dst}") - 1 )) k-mers" ;;
        *.fasta)     rows="$(grep -c '^>' "${dst}") reads" ;;
        *.ids)       rows="$(grep -c '' "${dst}") ids" ;;
    esac
    printf '%-26s %7s  %-18s %s\n' "${dst#${DEL}/}" "$(hsize "${dst}")" "${rows}" "${desc}" >> "${MAN}"
    printf '%-26s          from %s\n' "" "${src}" >> "${MAN}"
    return 0
}

echo "=============================================================="
echo " Packaging into ${DEL}"
echo "=============================================================="
echo

{
  echo "MANIFEST"
  echo "generated ${STAMP}"
  echo
  echo "The six requested files are at the top level. Everything under"
  echo "supporting/ was not requested and is there because it is needed to"
  echo "check the six."
  echo
  echo "Each file was copied from the path shown beneath it. Sources are left"
  echo "in place, so this set is a snapshot and later pipeline runs do not"
  echo "change it."
  echo
} > "${MAN}"

# ---------------------------------------------------------------------------
# The six
# ---------------------------------------------------------------------------
echo "-- p50ma"
place "${DEL}/p50ma_kmers_all.tsv" "${SRC}/p50ma_kmer_sample_matrix.tsv" \
      "p50ma: every female-specific 31-mer, by sample"
place "${DEL}/p50ma_kmers_W.tsv"   "${SRC}/p50ma_kmer_sample_matrix_W.tsv" \
      "p50ma: the W subset, by sample"
place "${DEL}/p50ma_W_reads.fasta" "${SRC}/p50ma_W_reads.fasta" \
      "p50ma: HiFi reads called W"

echo "-- p50T"
place "${DEL}/p50T_kmers_all.tsv" "${SRC}/p50T_kmer_sample_matrix.tsv" \
      "p50T: every female-specific 31-mer, by sample"
place "${DEL}/p50T_kmers_W.tsv"   "${SRC}/p50T_kmer_sample_matrix_W.tsv" \
      "p50T: the W subset, by sample"
place "${DEL}/p50T_W_reads.fasta" "${SRC}/p50T_W_reads.fasta" \
      "p50T: HiFi reads called W"

# ---------------------------------------------------------------------------
# Supporting
# ---------------------------------------------------------------------------
echo "-- supporting"
place "${DEL}/supporting/sex_calls.tsv" "${KROOT}/Validation/sex_calls.tsv" \
      "sex validation, every sample, all three measures"
place "${DEL}/supporting/validated.tsv" "${KROOT}/Validation/validated.tsv" \
      "the samples that passed validation"
place "${DEL}/supporting/mori_panel.csv" "${KROOT}/Kmer/meta/mori_trait.csv" \
      "the mori Illumina panel, with validated sex"
place "${DEL}/supporting/mandarina_panel.csv" "${KROOT}/Kmer/meta/mandarina_trait.csv" \
      "the mandarina Illumina panel, with validated sex"
place "${DEL}/supporting/read_ids/p50ma_W_reads.ids" "${SRC}/p50ma_W_reads.ids" \
      "p50ma: called read names alone"
place "${DEL}/supporting/read_ids/p50T_W_reads.ids" "${SRC}/p50T_W_reads.ids" \
      "p50T: called read names alone"

if [[ -d "${KROOT}/Validation/indexcov" ]]; then
    mkdir -p "${DEL}/supporting/indexcov"
    cp -p "${KROOT}/Validation/indexcov"/*.html "${DEL}/supporting/indexcov/" 2>/dev/null
    n=$(ls "${DEL}/supporting/indexcov"/*.html 2>/dev/null | wc -l)
    printf '%-26s %7s  %-18s %s\n' "supporting/indexcov/" "-" "${n} files" \
      "indexcov per-chromosome coverage plots" >> "${MAN}"
fi

# ---------------------------------------------------------------------------
# README
# ---------------------------------------------------------------------------
mf=$(awk -F, 'NR>1 && $2=="F"' "${DEL}/supporting/mori_panel.csv" 2>/dev/null | wc -l)
mm=$(awk -F, 'NR>1 && $2=="M"' "${DEL}/supporting/mori_panel.csv" 2>/dev/null | wc -l)
af=$(awk -F, 'NR>1 && $2=="F"' "${DEL}/supporting/mandarina_panel.csv" 2>/dev/null | wc -l)
am=$(awk -F, 'NR>1 && $2=="M"' "${DEL}/supporting/mandarina_panel.csv" 2>/dev/null | wc -l)

kall="not yet built"; kW="not yet built"; nrd="not yet built"
[[ -s "${DEL}/p50ma_kmers_all.tsv" ]] && kall=$(printf "%'d" $(( $(grep -vc '^#' "${DEL}/p50ma_kmers_all.tsv") - 1 )))
[[ -s "${DEL}/p50ma_kmers_W.tsv"   ]] && kW=$(printf "%'d" $(( $(grep -vc '^#' "${DEL}/p50ma_kmers_W.tsv") - 1 )))
[[ -s "${DEL}/p50ma_W_reads.fasta" ]] && nrd=$(printf "%'d" "$(grep -c '^>' "${DEL}/p50ma_W_reads.fasta")")

cat > "${DEL}/README.md" <<EOF
# Female-specific k-mers and W-linked PacBio reads

${STAMP}

Female-specific k-mers from Illumina resequencing, used to identify PacBio
HiFi reads originating from the W chromosome.

## The six files

    p50ma_kmers_all.tsv     every female-specific 31-mer, one column per sample
    p50ma_kmers_W.tsv       the subset confirmed on p50ma's W
    p50ma_W_reads.fasta     the HiFi reads called W, headers annotated

    p50T_kmers_all.tsv      the same three for p50T
    p50T_kmers_W.tsv
    p50T_W_reads.fasta

Everything under \`supporting/\` was not asked for and is there so the six can
be checked: the sex validation for every sample with all three coverage
measures, the two panels as used, the called read names on their own, and
indexcov's own plots.

\`MANIFEST.txt\` lists every file with its size, its row count and the path it
came from.

## What is in each dataset

p50T and p50ma are both *Bombyx mori* p50 strains. What distinguishes them is
the W: ASM3026992v2, the p50ma assembly, has its W reported as a
*B. mandarina* W introgressed into a mori background, which is what "ma"
refers to. So the first table is a property of the Illumina panel, while the
second is a property of that particular W, and the two W tables are genuinely
different even where the two panels are the same.

Each read set is annotated against the assembly carrying the W it actually
has, measured by W-to-autosome coverage ratio:

    SRR23490963   W:A 0.447 on ASM2736675v1,  0.083 on ASM3026992v2
    DRR452101/2   W:A 0.084 on ASM2736675v1,  0.258 on ASM3026992v2

so p50T is annotated against ASM2736675v1 and p50ma against ASM3026992v2,
which is both what the coverage says and what the supplementary table says.

p50ma is built from DRR452101, the accession the table cites. DRR452102 is
the second run of the same experiment and library, DRX437192 on sample
SAMD00586865, and is downloaded and verified here if the extra depth is ever
wanted. It is not included in these files.

## How the k-mers were produced

Sex was validated from Z coverage before any k-mer work, because females are
ZW and carry one Z against two autosomal copies while males are ZZ. Three
measures were taken: mosdepth mean depth, idxstats mapped reads per scaffold,
and indexcov across the whole cohort, the last of which normalises between
samples rather than within one. A sample was called only where the measures
agreed; where they disagreed it was flagged rather than resolved by
preference. Alignment used the curated *B. mandarina* reference with the
mitochondrial scaffold, which excludes the W deliberately so its repeat
content does not distort coverage elsewhere.

k-mers are 31 bases, each sample counted at \`-ci 2\`, so a k-mer seen once in
a sample is not stored. A k-mer is female-specific if it is present at count
4 or more in at least 3 panel females and below count 2 in every panel male.

All six files here are built from the mori panel: ${mf} female and ${mm} male.
A B. mandarina panel of ${af} female and ${am} male was also validated and is
discussed at the end, but contributes nothing to these files.

## How the reads were called

A read is called W if at least 50 of its 31-mers are in the female-specific
set. There is no fraction and no length term, so the call does not depend on
how long the read is and the same rule applies to both datasets.

That value was measured, not argued. An earlier rule used a fraction of the
read's k-mers, which is a different test at different lengths: a 47 bp read
holds 17 31-mers so one match is 6% of it, while a 15 kb read holds about
15,000 and needs around 300. On a male PacBio run that mechanism produced
3,352 false calls, 99.9% of which did not align anywhere.

A flat count of 20 was tried next and is also too weak, for a reason worth
recording: a read's 31-mers overlap, so one W-specific SNP in otherwise
shared sequence generates up to 31 W-specific k-mers at a stroke. Twenty
k-mers is less than a single SNP's worth of evidence. At 20 the call rate
was 24,414 reads with 58% on the assembled W; at 50 it is 16,271 with 87.5%.

50 was chosen by sweeping 20 to 1000 and measuring what each step costs, as
off-W reads removed per on-W read destroyed. From 20 to 50 that ratio is 208
on one dataset and 9 on the other; from 50 to 100 it falls below 1 on both.
Both datasets elbow in the same place.

Headers look like this:

    >SRR23490963.15185 dataset=p50T accession=SRR23490963 len=13208 call=W
     method=kmer31 minkmers=50 aln=aligned_W aln_cov=1.000

\`aln\` is where the read's primary alignment landed and \`aln_cov\` what
fraction of the read it covered. Neither is used in the call, which is from
k-mers alone, so the two approaches can be compared rather than conflated.

## Reading the k-mer tables

One row per k-mer, then a placement column per assembly, then one count
column per panel sample named \`<accession>_<sex>\`.

The placement columns say where that k-mer sits in each assembly: on the W
and nowhere else, on the W and also elsewhere, in the assembly but not on the
W, or not in that assembly at all. They are recorded, not applied, and the
table is not filtered by them. A repeat-rich W assembles badly, so k-mers
absent from an assembly are expected and are not the same thing as wrong: on
the mori panel, 83.5% of the absent group appear in no male at all against
83.2% of the group the assembly confirms on the W, which is to say the two
are indistinguishable by an independent measure.

The male count columns were recounted keeping single observations, so a male
column reads 0 or 1 and the difference is informative: a k-mer absent from
every male is stronger evidence than one seen once in several. 83% of the set
appears in no male, 11% in exactly one, and a thin tail runs out to a single
k-mer present in all eleven. The female columns keep the two-observation
threshold, so a 0 there means not seen twice rather than never seen.

## Current state

Both datasets draw on the same panel of 1,144,328 female-specific 31-mers,
because both are mori. What differs is the W each is checked against and the
reads each was used to score.

    p50T    934,620 k-mers W-only on ASM2736675v1
            16,271 reads called from SRR23490963, 87.5% on that W

    p50ma   112,484 k-mers W-only on ASM3026992v2
            15,865 reads called from DRR452101, 92.4% on that W

Those two percentages are agreement with an incomplete assembly, not
accuracy, and should not be read as a false-positive rate.

## Things worth knowing before using these

The mori panel uses 3 of 6 females, not 3 of 5 as originally suggested.
SRR10757943 is annotated male in GenBank and in the sample list, but its
Z-to-autosome depth ratio is 0.606, against 0.61 to 0.64 for every confirmed
female and 1.11 to 1.22 for every confirmed male. The validation step moved
it, which is what it is for. The list it came from still has it as male and
should be corrected.

"Absent from all males" is implemented as below count 2 in every male rather
than wholly absent. At \`-ci 1\` a male database admits sequencing errors
wholesale, which would delete real W k-mers from the result. Every male count
is in the tables, so the strictness can be tightened afterwards without
recomputing anything.

A note on mandarina, which is not used here but is relevant to anyone applying
this method to a wild population. mori is inbred, at 0.74 distinct 31-mers per
genomic position; mandarina is wild and outbred at 1.08 and roughly 1%
heterozygosity. "Present in
females, absent from males" therefore catches not only the W but any variant
the sampled males happen to lack. At 3 of 6 females and 7 males the mandarina
set is 36.3 million 31-mers, against 2.8 million for the whole of an
assembled W, so at that threshold it is dominated by segregating variation
rather than by the W. Retention across added females is the diagnostic: flat
means a shared chromosome, geometric decay means segregating variation.

Two mandarina samples were excluded: DRR395323, ambiguous at a ratio of 0.973
with 30% duplication and its two measures disagreeing, and SRR13558698,
unusable at zero depth. SRR6111382 was kept but is the weakest call in either
panel, female at 0.786 where every other mandarina female sits at 0.62 to
0.64.

The *B. mandarina* mitochondrial insert was not used for taxon validation, as
agreed: it segregates within mandarina, so absence proves nothing, and in
practice presence does not either. Its 248 bp are a low-complexity AT-rich
tandem duplication, and a known mori sample returned 1,015 reads carrying
supposedly mandarina-specific 31-mers from it.
EOF

{
  echo
  echo "PENDING"
  echo
  if (( ${#PENDING[@]} )); then
      printf '  %s\n' "${PENDING[@]}"
  else
      echo "  nothing: all six files and all supporting material are present"
  fi
} >> "${MAN}"

echo
echo "=============================================================="
echo " The six requested files"
echo "=============================================================="
for f in p50ma_kmers_all.tsv p50ma_kmers_W.tsv p50ma_W_reads.fasta \
         p50T_kmers_all.tsv  p50T_kmers_W.tsv  p50T_W_reads.fasta; do
    if [[ -s "${DEL}/${f}" ]]; then
        printf '  %-26s %7s  present\n' "${f}" "$(hsize "${DEL}/${f}")"
    else
        printf '  %-26s %7s  MISSING\n' "${f}" "-"
    fi
done

echo
echo "=============================================================="
echo " Still to build"
echo "=============================================================="
if (( ${#PENDING[@]} )); then
    printf '  %s\n' "${PENDING[@]}"
    echo
    echo "  Rerun this script when they exist. Placed files are overwritten"
    echo "  with the same content, so rerunning costs nothing."
else
    echo "  Nothing. The set is complete."
fi

echo
echo "  ${DEL}/README.md"
echo "  ${MAN}"
