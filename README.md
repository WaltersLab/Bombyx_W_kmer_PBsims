# Bombyx_W_kmer_PBsims

Finding W-linked PacBio HiFi reads in *Bombyx mori* using k-mers that are
specific to females, and testing that method against simulated reads where the
true origin of every read is known.

In a ZW system the W is present in females and absent from males, so sequence
found in females and never in males is W-linked. That makes a female-specific
k-mer set the W set by construction rather than by comparison to a reference,
which matters because the W is the worst-assembled part of the genome: defining
W sequence by aligning to an assembled W can only ever recover what is already
in the assembly.

The full reasoning, including why each threshold is what it is, is in
[`doc/W_kmer_pipeline.docx`](doc/).

## What came out of it

The k-mer set is 1,144,328 31-mers built from 17 *B. mori* Illumina
resequencing libraries, 6 female and 11 male. Applied to real HiFi it calls
16,271 reads for p50T and 15,865 for p50ma, about 254 Mb and 249 Mb of
sequence.

Applied to simulated HiFi, where the origin of every read is recorded, it can
be scored properly and compared against the published u50 criterion (reads
aligning to a male assembly over less than half their length):

| dataset | recall | precision | u50 recall | u50 precision |
|---------|--------|-----------|------------|---------------|
| p50T    | 99.4%  | 97.8%     | 66.4%      | 87.5%         |
| p50ma   | 85.0%  | 94.4%     | 70.2%      | 87.9%         |

Both simulators agree closely, 99.6% and 85.9%, which matters because PBSIM3
and Badread model sequencing error differently.

The two datasets differ because of how densely the k-mer set covers each W.
Measured per read, p50T carries a median of 95 matching 31-mers per kb with a
narrow spread; p50ma carries 12.1 with a spread of more than twentyfold. It is
the sparse tail rather than the average that sets recall: on p50ma the bottom
decile carries 2.5 per kb, so a read there needs 20 kb to reach the threshold
of 50, which is longer than most of the library. The real and simulated reads
agree on that distribution to within about 7%, which is what licenses quoting
the simulated accuracy figures for the real deliverables.

## Layout

Scripts keep the numbers they ran under, so the SLURM logs and the write-up
still point at the right things. The organisation is in the directories.

| directory | what it does |
|---|---|
| `config/` | `paths.sh`, the single place every location is defined, and the sample panels |
| `01_illumina_kmers/` | download and verify the Illumina libraries, call sex from Z coverage, count k-mers, apply the female-specific criteria |
| `02_hifi_real/` | fetch the HiFi runs, confirm their sex, call W reads, package the deliverables |
| `03_simulation/` | prepare the assemblies and simulate PacBio reads with PBSIM3 and Badread |
| `04_u50_baseline/` | the published u50 criterion and its repeat landscape, for comparison |
| `05_benchmark/` | the test itself: the Illumina k-mer set against the simulated reads |
| `06_figures/` | the plotting scripts |
| `results/` | the small tables the write-up rests on |
| `figures/` | the figures, PNG and PDF |
| `doc/` | the write-up and the script that builds it |
| `archive/` | superseded, exploratory or shelved work, kept for the record |

Nothing large is in here. Reads, alignments and k-mer databases stay on scratch
and `config/paths.sh` says where.

## Running it

Everything reads `config/paths.sh`, so start there if anything has moved.

```bash
source config/paths.sh
```

The chain, in order. Each script takes a `STEP` and most take a `DATASET`, and
each prints what it resolved before doing anything.

```bash
# the k-mer set, from real Illumina data
bash 01_illumina_kmers/01_download.sh
bash 01_illumina_kmers/05_sex_call.sh          # Z:autosome, three measures that must agree
bash 01_illumina_kmers/11_kmergo_run.sh
bash 01_illumina_kmers/12_kmer_criteria.sh     # >= 4 in >= 3 females, < 2 in every male

# W reads in real HiFi
STEP=score  DATASET=p50T MIN_KMERS=50 bash 02_hifi_real/41_hifi_deliverables.sh
STEP=align  DATASET=p50T MIN_KMERS=50 bash 02_hifi_real/41_hifi_deliverables.sh
STEP=deliver DATASET=p50T MIN_KMERS=50 bash 02_hifi_real/41_hifi_deliverables.sh
bash 02_hifi_real/43_package_deliverables.sh

# the benchmark
STEP=check                      bash 05_benchmark/44_simulated_partition.sh
STEP=sweep   DATASET=p50T SIM=pbsim3 bash 05_benchmark/44_simulated_partition.sh
STEP=density DATASET=p50T SIM=pbsim3 bash 05_benchmark/44_simulated_partition.sh
STEP=windows DATASET=p50T SIM=pbsim3 MIN_KMERS=50 bash 05_benchmark/44_simulated_partition.sh

# figures and document
bash 06_figures/43_plot_threshold.sh
cd doc && npm install docx && node build_doc.js
```

A full rerun from nothing means re-downloading about 140 GB of HiFi, recounting
k-mers across 17 libraries and re-simulating both read sets. That is days of
compute, not hours. The cheap end of the chain, from the existing k-mer
database onwards, reruns in minutes and is the right way to check a change.

## The two numbers everything turns on

**k = 31.** Long enough that a match is not coincidence: against a 460 Mb
genome the chance of a given 31-mer occurring by accident is about one in ten
billion. Not longer, because a k-mer survives only if every base is right, and
at HiFi accuracy a 31-mer survives about 97% of the time against about 1% on
PacBio RS II subreads. Odd, so a k-mer is never its own reverse complement.

**50 matching k-mers to call a read.** Calibrated by sweeping the threshold and
asking what each step costs: how many off-W reads it removes per on-W read it
destroys. The step from 20 to 50 removes 8,104 off-W reads for 39 real ones on
p50T and 12,387 for 1,423 on p50ma; after that the trade collapses by about two
orders of magnitude on both. Because the k-mers overlap, a single W-specific
substitution generates up to 31 W-specific k-mers, so 50 is a little over one
and a half substitutions' worth of evidence, and the earlier value of 20 was
less than one.

The threshold is not a constant. It depends on k-mer density over the W in
question, which differs about eightfold between these two datasets, so anything
new should be swept rather than assumed.

## Known limitations

The on-W percentages in the deliverables, 87.5% and 92.4%, are agreement with
an incomplete assembly rather than accuracy. The simulation puts the real
figures at 97.8% and 94.4%, so the delivered numbers understate the method.
Reads that did not align to the assembled W are delivered with the rest,
because that assembly is known to be incomplete and those reads may be the ones
worth having.

Fifty may be the wrong threshold for p50ma. On simulated truth its trade turns
negative between 30 and 40, and 30 would deliver about 91% of its W reads
instead of 86% with precision falling from 96% to 93%. The value was set for
both datasets before there was any truth to check it against.

About 4% of p50ma's W reads carry fewer than ten of these k-mers and no
threshold recovers them.

The method needs enough males. A k-mer survives if no sampled male carries it,
so in an outbred population it catches the W plus any variant the sampled males
happen to lack. On a wild *B. mandarina* panel of seven males and six females
the result was 36.3 million 31-mers, more than ten times a whole W, with no
plateau as the female requirement tightened. That is segregating variation, not
a shared chromosome, and that panel is not usable this way.

Martina's window measure is close to saturated at 5 kb: the W is covered about
twelve times over and a window needs only one read, which is why u50 scores 97%
on windows while recovering 66% of the reads. It belongs next to the recall
rather than instead of it.

## Things worth knowing before reading the older logs

The dataset labels do not follow the assembly names. Following the corrected
supplementary table, p50T is SRR23490963 and p50ma is DRR452101. An earlier
version of that table had the labels shifted by one row, and logs from before
21 October may carry the wrong pairing. Every independent measurement we made,
W:A coverage ratios among them, agreed with the corrected table.

DRR452102 is excluded. It is a near-identical PacBio run to DRR452101, 2.63
against 2.60 million reads, and when both are swept together the W read count
roughly doubles with the proportion on the W unchanged at every threshold. It
is left out because the corrected table lists only one of them as p50ma.

SRR10757943 is annotated male in GenBank and in the sample list, but its
Z-to-autosome ratio is 0.606 against 0.61 to 0.64 for every confirmed female
and 1.11 to 1.22 for every confirmed male. The validation step caught it; the
list it came from still says male.

Sweep tables written by `41_hifi_deliverables.sh` have no header row and three
columns: threshold, reads called, reads on the assembled W. Those written by
`44_simulated_partition.sh` have a header and seven columns. The plotting
script detects which it is given.

## Where the data lives

| what | where |
|---|---|
| the six deliverables | `/nfs/work/jwalters/Bombyx_K_mer/` |
| female-specific k-mer database | `Bombyx_W_kmer/Kmer/criteria/mori/female_specific` |
| real HiFi reads | `Bombyx_W_chromosome/real_reads/` |
| simulated reads | `Bombyx_W_chromosome/Simulation/` |
| real-data calling | `Bombyx_W_chromosome/Partition/` |
| benchmark output | `Bombyx_W_chromosome/Simulation/partition/` |

## Deliverables

Six files at `/nfs/work/jwalters/Bombyx_K_mer/`, two per dataset plus the
k-mer tables, with `README.md` and `MANIFEST.txt` beside them. Copies of those
two are in `results/deliverables/` here.
