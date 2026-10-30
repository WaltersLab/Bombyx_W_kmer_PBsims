# Figure captions

Blue is p50T and orange is p50ma throughout. Each of the first four figures is
drawn once per k-mer set, and its file name ends in the set: mori_f3, mori_f6 or
mandarina_7M_f6. Dashed vertical lines mark the thresholds that set was
delivered at.

fig_threshold_real, fig_threshold_sim and fig_accuracy each come a second time
with _clean at the end of the name: the same curves without point markers and
without the delivered thresholds marked, so no bar is singled out either. The
hollow markers for exact zeros stay, because without them a zero on a log axis
reads as a small count, and so do the u50 lines.

**fig_pipeline.** The pipeline for one k-mer set, with each parameter as used.
Solid boxes on the left decide what reaches the output. Dashed boxes on the
right check and report but never filter, and the assembly appears only there.
In a ZW system, sequence present in females and absent from males is W-linked,
so the female-specific set is the W set by construction.

**fig_threshold_real.** Threshold calibration on the real HiFi reads, one
column per dataset. Top, reads retained as the threshold rises, split by where
they aligned. Middle, off-W reads removed for every on-W read lost at each step,
with break-even marked; the coloured bars are the steps that end on a delivered
threshold. Bottom, agreement with the assembled W, and how much of the on-W set
each threshold keeps relative to the lowest rung. Neither bottom curve is recall
or precision: on real reads there is no truth to measure against, only an
assembly known to be incomplete.

**fig_threshold_sim.** The same set applied to simulated HiFi reads, where the
origin of every read is known, for each dataset under both simulators. Top,
reads called as the threshold rises, split into those truly from the W and those
from elsewhere; hollow markers are exact zeros, which a log axis cannot
otherwise show. Middle, false positives removed for every true W read lost; the
infinity bars are steps that cost no W read at all. Bottom, recall and
precision.

**fig_accuracy.** Recall, in the dataset's colour, and precision, in grey,
against known read origin on the PBSIM3 reads, with the u50 criterion on the
same reads marked by the dashed horizontal lines.

**fig_kmer_placement.** For each k-mer set, the share of its 31-mers that an
assembly places on its W and nowhere else in that assembly, for the p50T
assembly (B. mori W) and the p50ma assembly (B. mandarina W).
