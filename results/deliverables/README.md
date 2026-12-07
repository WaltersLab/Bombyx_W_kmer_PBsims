# Female-specific k-mers and W-linked PacBio reads

2026-12-07

These files identify PacBio HiFi reads from the W chromosome, using 31-mers
present in female and absent from male Illumina resequencing. `MANIFEST.txt`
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
was counted: *B. mori*, 6 female and 11 male, and *B. mandarina*, 6 female and
7 male. A 31-mer is kept if it is seen at least 4 times in enough of the
panel's females and fewer than 2 times in every one of its males. How many
females is enough is what separates the sets, and their names say it:

| set | panel | rule | k-mers |
|---|---|---|---|
| mori_f3 | *B. mori* | at least 3 of 6 females | 1,144,328 |
| mori_f6 | *B. mori* | all 6 of 6 females | 890,218 |
| mandarina_7M_f6 | *B. mandarina* | all 6 of 6 females | 532,912 |

mori_f3 is the set delivered first. mori_f6 is added so that the *B. mori* and
*B. mandarina* results can be compared under the same female rule.

## The files

For each PacBio dataset and k-mer set, two tables:

    <dataset>_<set>_kmers_all.tsv   every k-mer in the set, one count column per library
    <dataset>_<set>_kmers_W.tsv     the subset the dataset's own assembly places only on its W

and for each threshold the calls were made at, the reads:

    <dataset>_<set>_k<threshold>_W_reads.fasta

The mori sets on p50T compare like with like. The mori sets on p50ma are
cross-species: *B. mori* k-mers against a *B. mandarina* W. The mandarina set
on p50ma matches the species of that W.

Files delivered before 29 October had shorter names. Each was compared with the
file that replaces it when this set was assembled:

| earlier name | now | what changed |
|---|---|---|
| p50T_kmers_all.tsv | p50T_mori_f3_kmers_all.tsv | same rows; only the comment header was rewritten |
| p50T_kmers_W.tsv | p50T_mori_f3_kmers_W.tsv | same rows; only the comment header was rewritten |
| p50ma_kmers_all.tsv | p50ma_mori_f3_kmers_all.tsv | same rows; only the comment header was rewritten |
| p50ma_kmers_W.tsv | p50ma_mori_f3_kmers_W.tsv | same rows; only the comment header was rewritten |
| p50T_W_reads.fasta | p50T_mori_f3_k50_W_reads.fasta | same reads and headers; the comment block that opened the old file is now in supporting/read_info/ |
| p50ma_W_reads.fasta | p50ma_mori_f3_k50_W_reads.fasta | same reads and headers; the comment block that opened the old file is now in supporting/read_info/ |
| p50ma_mandarina_kmers_all.tsv | p50ma_mandarina_7M_f6_kmers_all.tsv | male columns recounted keeping single observations (they were all 0); every k-mer, placement and female count unchanged |
| p50ma_mandarina_kmers_W.tsv | p50ma_mandarina_7M_f6_kmers_W.tsv | male columns recounted keeping single observations (they were all 0); every k-mer, placement and female count unchanged |
| p50ma_mandarina_W_reads.fasta | p50ma_mandarina_7M_f6_k70_W_reads.fasta | same reads and headers; the comment block that opened the old file is now in supporting/read_info/ |

`panel_summary.tsv` summarises both Illumina panels and every library in them,
as written by 16_panel_summary.sh on 2026-12-07. It gives the size of each
panel's set, and the part of it each assembly places only on its W, under every
female rule from 3 of 6 to 6 of 6, and a row for each of the 11 FASTA files
with recall and precision under each simulator and the real reads called.

## Results

| reads | set | threshold | recall, PBSIM3 | precision, PBSIM3 | recall, badread | precision, badread | real reads called | on the assembled W |
|---|---|---|---|---|---|---|---|---|
| p50T | mori_f3 | 50 | 99.4% | 97.8% | 99.6% | 99.3% | 16,271 | 87.5% |
| p50T | mori_f3 | 70 | 99.2% | 99.5% | 99.4% | 99.7% | 16,153 | 88.0% |
| p50ma | mori_f3 | 30 | 91.0% | 84.2% | 91.5% | 92.8% | 18,736 | 83.6% |
| p50ma | mori_f3 | 50 | 85.0% | 94.4% | 85.9% | 96.2% | 15,865 | 92.4% |
| p50T | mori_f6 | 50 | 98.7% | 98.8% | 98.7% | 99.5% | 16,138 | 87.9% |
| p50ma | mori_f6 | 30 | 88.2% | 88.4% | 88.8% | 94.3% | 17,456 | 87.2% |
| p50ma | mori_f6 | 50 | 80.9% | 96.3% | 82.0% | 97.3% | 14,774 | 94.5% |
| p50ma | mandarina_7M_f6 | 30 | 30.0% | 21.2% | 30.1% | 20.1% | 44,602 | 11.5% |
| p50ma | mandarina_7M_f6 | 50 | 24.2% | 39.5% | 24.8% | 37.0% | 18,003 | 23.5% |
| p50ma | mandarina_7M_f6 | 70 | 21.0% | 53.8% | 21.6% | 50.1% | 10,422 | 35.2% |
| p50ma | mandarina_7M_f6 | 200 | 13.0% | 82.7% | 13.6% | 81.9% | 3,360 | 69.6% |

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
are, and `results/threshold_table.md` in the repository does so: of all the
reads, 14,457 of 1,708,715 in p50T and 17,319 of 2,595,047 in p50ma have their
primary alignment on the assembled W (`supporting/W_truth.tsv`), counted with
the same alignment the calls were checked against.

## What the results show

The mori sets recover nearly every simulated p50T W read. On p50ma they work
across the species boundary: only 9.8% of mori_f3 sits on p50ma's W, against
81.7% on p50T's, yet at 50 it still recovers 85.0% of the simulated W reads at
94.4% precision.

Requiring all six females makes little difference on p50T. On p50ma, at 50, it
costs 4.1 points of recall for 1.9 points of precision, and the real p50ma
calls fall from 15,865 to 14,774. The two rules are not equivalent even on this
laboratory panel: requiring all six removes 22.2% of the set, and 19.9% of the
k-mers it places on p50T's assembled W.

The mandarina set performs far worse on p50ma than either mori set, although
its species matches p50ma's W. At 70 it reaches 21.0% recall at 53.8%
precision, so about half of what it calls is not from the assembled W. Its
k-mers also sit on p50T's *B. mori* W far more than on p50ma's *B. mandarina*
one, 39.6% of the set against 4.9%, the same proportional loss the mori set
shows between the two Ws. We have not yet established why. One possibility is
that the six wild females and the p50ma W come from different *B. mandarina*
populations, which the panel's mitochondrial sequence can test.

## Thresholds

A read is called W-linked when at least the threshold number of its 31-mers are
in the set. There is no fraction and no length term, so the rule does not
depend on read length. Raising the threshold trades recall for precision, and
every threshold tested is scored, on both simulators and on the real reads, in
`results/threshold_table.md` in the repository.

The write-up uses mori_f3 at 70 on p50T and at 50 on p50ma, and those are the
thresholds the figures mark. On p50T, PBSIM3 puts both its best F1 and its
fewest misclassified reads (W reads missed plus false calls) at 70, and on the
real reads every step up to 70 removes more reads off the assembled W than on
it; badread puts its best F1 lower, at 60. From 50 to 70 the p50T calls go from
99.4% recall at 97.8% precision to 99.2% at 99.5% (PBSIM3). On p50ma, PBSIM3
puts both at 50 and badread its best F1 at 30, and the real reads side with
PBSIM3: from 40 to 50 each on-W read lost still removes 1.51 off-W reads, and
from 50 to 60 only 0.57.

The other thresholds are delivered for comparison. 50 on p50T was the first
choice, made on the real reads before the simulations existed: on the first
ladder, of 20, 50, 100 and up, the step from 50 to 100 still removed 2.41 reads
off the W for every read on it lost on p50T, against 0.30 on p50ma. 30 is
delivered on p50ma because badread puts the best F1 for both mori sets there,
while PBSIM3 puts it at 50 for mori_f3 and 40 for mori_f6. At 30 the mori_f3
calls recover 91.0% of the simulated W reads at 84.2% precision, against 85.0%
at 94.4% at 50 (PBSIM3). mori_f6 is delivered at 50 on p50T and at 30 and 50 on
p50ma; its figures mark 70 and 50 like mori_f3's, so the two sets can be
compared at the thresholds the write-up uses. On the real reads the mori_f6
steps pay up to 60 on p50T, and from 40 to 50 on p50ma they still remove 1.01
off-W reads per on-W read lost, from 50 to 60 only 0.24.

For the mandarina set, 70 is where F1 peaks under both simulators, and it is
the threshold its figures mark. 30 and 50 are delivered beside it to show the
trade: from 70 down to 30, recall rises from 21.0% to 30.0% while precision
falls from 53.8% to 21.2% (PBSIM3). 200 is delivered as well, because counting
a missed W read and a false call the same, both simulators have the fewest
misclassified reads there: from 70 up to 200, recall falls from 21.0% to 13.0%
while precision rises from 53.8% to 82.7% (PBSIM3). F1 peaks lower because,
with recall this low, it weighs each W read lost more heavily than each false
call removed. The real reads would put it higher still: on them every step up
to 300 removes more reads off the assembled W than on it.

## Figures

In `figures/`, each as PNG and PDF, in the design of the write-up. Every value
they show is read from the tables named in `figures/inputs.txt`, and the
numbers behind them are in `figures/figure_numbers.txt`. The real-read sweeps
were rerun on 29 October on the rungs of the simulated ones (20, 30, 40, 50,
60, 70, 80, 100, 150, 200, 300, 500, 1000), so every delivered threshold is a
rung.

Blue is p50T and orange is p50ma throughout. Each of the first four figures is
drawn once per k-mer set, and its file name ends in the set: mori_f3, mori_f6
or mandarina_7M_f6. Dashed vertical lines mark the threshold the write-up uses:
70 for p50T and 50 for p50ma with the *B. mori* sets, and 70 for the *B.
mandarina* set. Calls are also delivered at other thresholds; README.md lists
them.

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
every W-aligned read lost at each step, with break-even marked; the coloured
bar is the step that ends on the selected threshold. Bottom, recall and
precision, with the reads whose primary alignment is on the assembled W taken
as the W reads: recall is the W-aligned reads classified W over all 14,457 such
reads in p50T or 17,319 in p50ma, and precision the share of reads classified W
that align to the W. W reads from parts of the W the assembly lacks align
elsewhere, so both are measured against an incomplete assembly.

**fig_threshold_sim.** The same set applied to simulated HiFi reads, where the
origin of every read is known, for each dataset under both simulators. Top,
reads called as the threshold rises, split into those truly from the W and
those from elsewhere; hollow markers are exact zeros, which a log axis cannot
otherwise show. Middle, false positives removed for every true W read lost; the
infinity bars are steps that cost no W read at all, and the coloured bar is the
step that ends on the selected threshold. Bottom, recall and precision.

**fig_accuracy.** Recall, in the dataset's colour, and precision, in grey,
against known read origin on the PBSIM3 reads, with the u50 criterion on the
same reads marked by the dashed horizontal lines.

**fig_kmer_placement.** For each k-mer set, the share of its 31-mers that an
assembly places on its W and nowhere else in that assembly, for the p50T
assembly (B. mori W) and the p50ma assembly (B. mandarina W).

## How the k-mers were produced

Every Illumina library was aligned with bwa mem 0.7.19 to the *B. mandarina*
reference GCA_030267445.2 (ASM3026744v2) with its mitogenome added. That
reference carries no W, which is deliberate: W repeats would distort coverage
elsewhere. Sex was called from the ratio of Z to autosomal coverage, measured
two ways that share no code, mosdepth 0.3.11 mean depth at mapping quality 20
or more, and samtools 1.22.1 idxstats mapped reads per base, and a library was
called only where the two agreed. goleft indexcov was run across each panel for
inspection; its plots are in `supporting/indexcov/`, and it was not part of the
call.

On the depth measure, females sit at 0.61 to 0.64 and males at 1.11 to 1.22 in
the *B. mori* panel, and at 0.62 to 0.79 and 1.06 to 1.22 in the *B. mandarina*
one. The male ratios sit above 1 because the mapping-quality filter removes
proportionally more depth from the more repetitive autosomes. Mean autosomal
depth runs 12.3 to 23.3x across the *B. mori* libraries and 16.9 to 137.3x
across the *B. mandarina* ones.

SRR10757943 is annotated male but its ratio is 0.606, so it is female on
coverage and is counted as one. DRR395323 was excluded because its two measures
disagree, at a depth ratio of 0.973. SRR13558698 was excluded because almost
nothing mapped. SRR6111382 is kept as female, but at 0.786 it sits well above
every other female.

Each library was counted at k = 31 with KMC, keeping k-mers seen at least
twice, and the sets were selected from those databases with kmc_tools 3.2.4.
The male requirement is fewer than 2 rather than none, because a single
observation in a male is as likely to be a sequencing error as real sequence.

## Reading the FASTA files

    >SRR23490963.1000181 dataset=p50T accession=SRR23490963 len=19003 call=W method=kmer31 minkmers=50 aln=aligned_W aln_cov=0.951

`aln` is where the read's primary alignment landed on the dataset's assembly,
and `aln_cov` what fraction of the read it covered. Neither was used in the
call. The FASTA files are plain, one line per sequence, so any FASTA reader
takes them. What each one is, its set, rule, threshold, panel and md5, is in
the matching file under `supporting/read_info/`. The files delivered before 29
October began with a block of comment lines starting with `;`, which seqkit and
KMC both refuse; those comments are now in the description files.

## Reading the k-mer tables

One row per k-mer, then a placement column for each assembly, then one count
column per library named `<accession>_<sex>`. The placement columns say where
the k-mer sits in that assembly: on the W and nowhere else, on the W and also
elsewhere, elsewhere only, or absent. They are recorded, not applied. The
assembled W is incomplete, so k-mers absent from an assembly are expected and
are not the same thing as wrong.

Female columns come from databases that keep k-mers seen at least twice, so a 0
means not seen twice rather than never seen. Male columns were recounted
keeping single observations, so they read 0 or 1, and a k-mer absent from every
male is stronger evidence than one seen once in several.