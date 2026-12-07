# Figure captions

Blue is p50T and orange is p50ma throughout. Each of the first four figures is
drawn once per k-mer set, and its file name ends in the set: mori_f3, mori_f6 or
mandarina_7M_f6. Dashed vertical lines mark the threshold the write-up uses:
70 for p50T and 50 for p50ma with the *B. mori* sets, and 70 for the *B. mandarina* set.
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
reads: recall is the W-aligned reads classified W over all 14,457 such reads in
p50T or 17,319 in p50ma, and precision the share of reads classified W that align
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
