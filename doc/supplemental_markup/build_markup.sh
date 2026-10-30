#!/bin/bash
#
# build_markup.sh
#
# Rebuilds the marked-up copy of Jamie's supplemental from his original, so
# that every correction is reproducible and the markup can be regenerated when
# a number changes rather than patched by hand.
#
#   bash build_markup.sh
#
# Produces W_kmer_pipeline-Supplemental_YN.docx: his document with every factual
# correction as a tracked change, the Sex:Coverage column filled, the
# B. mandarina paragraph inserted, replies to his three embedded comments, and
# comments of our own where the call is his rather than ours.

set -euo pipefail

SKILL="${SKILL:-/root/.claude/skills/synced/38fefb05-89fa-4ebf-bd31-8c28842783c9_45ab0cb9-2804-47c6-b74b-ccc07e6d04fe/docx}"
ORIG="${ORIG:-original.docx}"
OUT="${OUT:-W_kmer_pipeline-Supplemental_YN.docx}"
A=(--author "Yomiran Nissan" --initials "YN")

[[ -s "${ORIG}" ]] || { echo "ERROR: no ${ORIG}" >&2; exit 1; }

echo "=== unpacking ${ORIG}"
rm -rf unpacked "${OUT}"
unzip -q "${ORIG}" -d unpacked/
# A docx from outside is untrusted: drop any symlink entries before touching it.
find unpacked -type l -delete
python3 "${SKILL}/scripts/merge_runs.py" unpacked/

echo
echo "=== tracked changes"
python3 redline.py

echo
echo "=== comments"
# Replies to the three questions Jamie left in the document. Each is anchored
# below to the same range as its parent, which is how Word shows a reply.
python3 "${SKILL}/scripts/comment.py" unpacked/ "${A[@]}" --parent 1 \
"The kmc_tools reference is the KMC 3 paper: Kokot M, Dlugosz M, Deorowicz S (2017) KMC 3: counting and manipulating k-mer statistics. Bioinformatics 33:2759-2761. KmerGO2 should be cited separately for the female-specific selection step; kmc_tools was used only to apply the finished set to the HiFi reads." >/dev/null

python3 "${SKILL}/scripts/comment.py" unpacked/ "${A[@]}" --parent 2 \
"Worth adding, in rough order of usefulness: PBSIM3 with the QSHMM error model and badread as the independent second simulator; sex chromosomes simulated at half depth to reproduce the hemizygous coverage of a real female library; parameters tuned against DRR452102 and matched to within 5 bp on both mean read length and N50; and the realised aggregate read identity of the PBSIM3 output, 99.52%, against 99.62 to 99.67% measured on the real libraries. The last of these matters because a 31-mer survives only if every base in it is correct, so a slightly noisier simulation makes the test conservative rather than optimistic. Related query on the sentence this is attached to: if Q28 was the parameter we set then both figures are true, but the realised identity of 99.52% is nearer Q23, and it is the realised one the kmers actually met. I would give that instead." >/dev/null

python3 "${SKILL}/scripts/comment.py" unpacked/ "${A[@]}" --parent 0 \
"Done, from supporting/validated.tsv: the column now holds each sample's median Z depth over median autosomal depth, with the call it produced. Final counts are 6 female and 11 male for B. mori and 6 female and 7 male for B. mandarina. Note the mori counts do not follow the Sex:GenBank column. SRR10757943 is annotated male but its ratio is 0.606, against 0.61 to 0.64 for every confirmed female and 1.11 to 1.22 for every confirmed male, so it is female on coverage and counted as such. That is the only row where the two columns disagree and it deserves a sentence in the text rather than leaving a reader to spot it." >/dev/null

# Our own, where the call is yours rather than ours.
python3 "${SKILL}/scripts/comment.py" unpacked/ "${A[@]}" \
"Suggestion rather than a correction. In a ZW system the W is present in females and absent from males, so sequence found in females and never in males is W-linked by construction rather than by presumption. It is worth stating that positively here, because it is the methodological claim which separates this approach from an alignment-based one: a female-specific kmer set defines candidate W sequence without reference to an assembled W, whereas any criterion based on aligning to an assembly can only recover what that assembly already contains. The W is the worst-assembled part of the genome, which is precisely why that difference matters. Worth noting too that an assembly is needed nowhere in the read classification itself; it is used only to sex the Illumina samples." >/dev/null

python3 "${SKILL}/scripts/comment.py" unpacked/ "${A[@]}" \
"Corrected from supporting/validated.tsv. 12 to 27x matched neither measure: median autosomal depth runs 12.3 to 23.3x across the mori libraries, and the 27 looks like SRR10757939's Z depth of 26.96 rather than an autosomal figure. The mandarina libraries are much deeper, so I have split the two rather than pooling them." >/dev/null

python3 "${SKILL}/scripts/comment.py" unpacked/ "${A[@]}" \
"DRR395323 and SRR13558698 should both come out of this table. Neither was in the B. mandarina panel, and neither was excluded by choice: both failed the sex call. DRR395323 sits between the sexes at a depth ratio of 0.973 with the depth and read-count measures disagreeing, the only sample in either panel where they do. SRR13558698 has essentially no coverage, 0.000x on the Z and 0.001x on the autosomes. Removing them leaves 13 mandarina rows, which matches the 6 female and 7 male in the text. Worth a sentence somewhere that two libraries were excluded for failing the sex call, since that is the criterion doing real work. One further flag: SRR6111382 is retained and called female, but at 0.786 it sits well above every other female in either panel, which cluster at 0.61 to 0.64. Both measures agree on female so it stays, but it is one of the six mandarina females whose kmers went into that set, and a sample which is not cleanly female inflates a female-specific set because only the male pool does any excluding. That is a second reason, independent of the panel size, why the mandarina set may be oversized." >/dev/null

python3 "${SKILL}/scripts/comment.py" unpacked/ "${A[@]}" \
"The figure this paragraph refers to is fig_mandarina_control.pdf, which I will send separately: two panels, one per dataset, showing recall and precision across the full threshold ladder for both kmer sets on the same simulated reads. Numbering it Fig S3 here is a guess; renumber as suits the rest of the supplemental. The underlying tables are sweep.tsv in each of the four partition directories, and each directory carries a provenance.tsv recording which kmer database produced it, with a checksum." >/dev/null

echo "  7 comments added"

echo
echo "=== anchoring"
python3 anchor_comments.py

echo
echo "=== packing ${OUT}"
(cd unpacked && zip -Xrq "../${OUT}" .)

echo
echo "=== validation"
python3 "${SKILL}/scripts/office/validate.py" "${OUT}" \
    --original "${ORIG}" --author "Yomiran Nissan"
