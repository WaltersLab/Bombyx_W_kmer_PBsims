const fs = require("fs");
const {
  Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType,
  Table, TableRow, TableCell, WidthType, ShadingType, BorderStyle,
  ImageRun, PageOrientation,
} = require("docx");

const INK = "0B0B0B", MUTED = "52514E", RULE = "D9D8D4", HEAD = "1F4E79";

const P = (text, opts = {}) => new Paragraph({
  spacing: { after: opts.after ?? 140, line: 300 },
  alignment: opts.align,
  children: [new TextRun({ text, size: opts.size ?? 21, color: opts.color ?? INK,
                           italics: opts.italics, bold: opts.bold })],
});

// A paragraph built from alternating normal/bold fragments.
const PR = (frags, opts = {}) => new Paragraph({
  spacing: { after: opts.after ?? 140, line: 300 },
  children: frags.map(f => new TextRun({
    text: f.t, bold: f.b, italics: f.i, size: 21,
    color: f.c ?? INK, font: f.mono ? "Consolas" : undefined,
  })),
});

const H1 = t => new Paragraph({
  heading: HeadingLevel.HEADING_1, spacing: { before: 320, after: 140 },
  children: [new TextRun({ text: t, size: 28, bold: true, color: HEAD })],
});
const H2 = t => new Paragraph({
  heading: HeadingLevel.HEADING_2, spacing: { before: 240, after: 110 },
  children: [new TextRun({ text: t, size: 23, bold: true, color: HEAD })],
});

const BULLET = t => new Paragraph({
  bullet: { level: 0 }, spacing: { after: 90, line: 290 },
  children: [new TextRun({ text: t, size: 21, color: INK })],
});

const CAPTION = (n, t) => new Paragraph({
  spacing: { before: 60, after: 240, line: 280 },
  children: [
    new TextRun({ text: `Figure ${n}. `, size: 18, bold: true, color: MUTED }),
    new TextRun({ text: t, size: 18, color: MUTED }),
  ],
});

const FIG = (file, w, h) => new Paragraph({
  alignment: AlignmentType.CENTER, spacing: { before: 160, after: 0 },
  children: [new ImageRun({
    type: "png", data: fs.readFileSync(file),
    transformation: { width: w, height: h },
  })],
});

// ---------------------------------------------------------------- tables
const CW = [1900, 2400, 2400, 2660];      // sums to 9360 dxa = 6.5"
const cell = (t, { b = false, head = false, w } = {}) => new TableCell({
  width: { size: w, type: WidthType.DXA },
  shading: head ? { type: ShadingType.CLEAR, fill: "EEF4FC" } : undefined,
  margins: { top: 90, bottom: 90, left: 120, right: 120 },
  children: [new Paragraph({
    spacing: { after: 0, line: 260 },
    children: [new TextRun({ text: t, size: 19, bold: b || head, color: INK })],
  })],
});

const table = (widths, rows) => new Table({
  columnWidths: widths,
  width: { size: widths.reduce((a, b) => a + b, 0), type: WidthType.DXA },
  borders: {
    top:    { style: BorderStyle.SINGLE, size: 4, color: RULE },
    bottom: { style: BorderStyle.SINGLE, size: 4, color: RULE },
    left:   { style: BorderStyle.NONE }, right: { style: BorderStyle.NONE },
    insideHorizontal: { style: BorderStyle.SINGLE, size: 2, color: RULE },
    insideVertical:   { style: BorderStyle.NONE },
  },
  rows: rows.map((r, i) => new TableRow({
    tableHeader: i === 0,
    children: r.map((t, j) => cell(t, { head: i === 0, w: widths[j] })),
  })),
});

const SPACER = new Paragraph({ spacing: { after: 160 }, children: [] });


// ================================================================= content
const PORTRAIT = {
  page: {
    size: { width: 12240, height: 15840, orientation: PageOrientation.PORTRAIT },
    margin: { top: 1080, bottom: 1080, left: 1440, right: 1440 },
  },
};
// One landscape section, for the four-panel figure only. Four columns do not
// fit across a portrait page at a legible size, and shrinking them to fit was
// the reason it was left out of earlier drafts.
const LANDSCAPE = {
  page: {
    // Dimensions only, with no orientation field. Given PageOrientation.LANDSCAPE
    // docx writes the flag but keeps the portrait width and height, and readers
    // go by the dimensions, so the page comes out portrait with the figure
    // clipped off the right edge.
    size: { width: 15840, height: 12240 },
    margin: { top: 1080, bottom: 1080, left: 1080, right: 1080 },
  },
};

const doc = new Document({
  creator: "Yomiran Nissan",
  title: "Finding W-linked HiFi reads with female-specific k-mers",
  styles: { default: { document: { run: { font: "Calibri", size: 21 } } } },
  sections: [
    { properties: PORTRAIT, children: [
new Paragraph({
  spacing: { after: 60 },
  children: [new TextRun({
    text: "Finding W-linked HiFi reads with female-specific k-mers",
    size: 32, bold: true, color: HEAD })],
}),
new Paragraph({
  spacing: { after: 300 },
  border: { bottom: { style: BorderStyle.SINGLE, size: 6, color: RULE, space: 8 } },
  children: [
    new TextRun({ text: "Bombyx mori", size: 18, color: MUTED, italics: true }),
    new TextRun({ text: " W chromosome project, Walters Lab  ·  23 October 2026",
                  size: 18, color: MUTED }),
  ],
}),


H1("What this does"),

P("We want to know which PacBio HiFi reads from a female silkworm came from the W, without leaning on an assembly of the W to tell us."),

P("The trick is that females are ZW and males are ZZ, so the W is in females and completely absent from males. Anything we find in females and never in males has to be W-linked. That makes the female-specific k-mer set the W set by definition, rather than by comparison to a reference."),

P("This matters because the W is the worst-assembled part of the genome. It is repetitive, it does not recombine, and assemblies either leave it out or make a mess of it. If we defined W sequence by aligning to an assembled W we could only ever find what was already in there. Working from the Illumina data means we can pick up W reads that no assembly contains, which is the interesting part."),

P("So: Illumina resequencing from several males and several females gives us the k-mer set, and the k-mer set is used to score HiFi reads."),

H1("The pipeline"),

FIG("fig1_pipeline.png", 500, 400),
CAPTION(1, "Solid boxes on the left decide what reaches the output. Dashed boxes on the right check and report but never filter. The assembly only appears on the right."),

P("That split is the main design decision. An assembly is used three times and never gets to decide anything: once to validate sex, because a Z-to-autosome ratio needs something to align to; once to label where each k-mer sits, which is a column in the table rather than a filter; and once to record where each called read landed, which goes in the FASTA header and is not used in the call."),

H1("Why these numbers"),

H2("k = 31"),

P("Long enough that a match is not a coincidence. The number of possible 31-mers runs to billions of billions, against a genome of 460 million positions, so the chance of a given 31-mer turning up by accident is around one in ten billion."),

P("Longer is not better. A k-mer only survives if every base in it is right, so the longer it is the more often sequencing error destroys it. At HiFi accuracy a 31-mer survives about 97% of the time. On PacBio RS II subreads, at roughly 87% per base, it survives about once in a hundred, which is why this approach simply does not work on that data. 31 is also odd, so a k-mer can never be its own reverse complement."),

H2("Keeping k-mers seen twice or more"),

P("A k-mer seen exactly once in a library is more likely to be a sequencing error than real sequence. At these depths real sequence turns up many times, so dropping singletons loses almost nothing and removes most of the error."),

H2("Present in 3 females at count 4, absent from all males"),

P("Three of six females comes from the brief, which suggested about half. Four is about depth: the W is hemizygous so its coverage is roughly half the autosomal figure, and at 12 to 27-fold a real W k-mer is seen well above four times. Counts of one to three are where error and coverage gaps live."),

P("The male side is slightly looser than the brief, which said absent from all males. We use below count 2 instead of wholly absent. Counting males down to one observation would pull every sequencing error in every male library into the exclusion list, and each of those would silently delete a real W k-mer. Below 2 is the strictest rule that avoids that. Every male count is in the table anyway, so anyone can tighten it afterwards without recomputing."),

H2("At least 50 matching k-mers to call a read"),

P("This one took three goes and the first two were wrong in ways worth knowing."),

P("We started with a fraction, 2% of a read's k-mers. The problem is that a fraction means different things at different read lengths. A 47 bp read holds 17 31-mers, so one match is already 6% of it, while a 15 kb read holds 15,000 and needs about 300. Running a male PacBio set through it, which should have given nothing, produced 3,355 calls, and 3,352 of those were reads under 200 bp that did not align anywhere."),

P("Then we tried a flat count of 20, on the reasoning that twenty exact matches cannot be chance. That is wrong too, and Martina put her finger on why: the k-mers overlap, so one W-specific SNP in otherwise shared sequence throws off up to 31 W-specific k-mers in a single stroke. Twenty is less than one SNP's worth of evidence. At 20 we called 24,414 reads with 58% landing on the assembled W. At 50 it is 16,271 with 87.5%."),

P("So we stopped arguing and swept it, from 20 up to 1000, asking what each step actually costs: how many off-W reads it removes for each on-W read it destroys. Going from 20 to 50 removes 8,104 off-W reads at the cost of 39 real ones on p50T, and 12,387 for 1,423 on p50ma. After that the trade collapses by about two orders of magnitude: on p50ma the next step is already below break-even, and on p50T it clears the line only on 123 reads against the 8,104 of the step before. Both datasets elbow in the same place, so 50 it is, which in SNP terms is a bit over one and a half."),

P("The value depends on how densely the k-mer set covers the W in question, and measured per read those densities differ about eightfold between our two datasets, so it should be re-swept for anything new rather than assumed."),

FIG("fig_threshold_real_doc.png", 545, 633),
CAPTION(2, "Threshold calibration on the real HiFi reads. Top, reads retained as the threshold rises, split by where they aligned. Middle, off-W reads removed for every on-W read destroyed, with break-even marked. Bottom, agreement with the assembled W and how much of the on-W set each threshold keeps. Neither bottom curve is recall or precision: on real reads there is no truth to measure against, only an assembly known to be incomplete."),

H1("Testing the real k-mer set on simulated reads"),

P("Everything above is calibration against an assembly we know to be incomplete, so it can say which threshold is better but not how accurate the answer is. Accuracy needs reads whose origin is already known, and the only place that exists is the simulation."),

P("So the test is this: take the female-specific set built from the real Illumina resequencing, the same 1,144,328 31-mers behind the deliverables, and run it against simulated HiFi reads where every read carries a record of the chromosome it came from. Nothing is rebuilt and nothing is tuned to the simulation. Recall and precision then mean what they say, rather than agreement with a reference."),

P("That is a harder test than it may look, and a different one from what the simulation work did before. The earlier pipeline derived its own female-specific table from the simulated female and male read sets, so the k-mers and the reads came from the same source and shared all of its assumptions. Here the k-mers come from real animals sequenced on a different platform, and the only thing connecting them to the reads is the W itself. If the set were picking up library artefacts or assembly quirks rather than W sequence, this is where it would show."),

P("The published u50 criterion was scored on exactly the same read sets for comparison."),


    ] },
    { properties: LANDSCAPE, children: [
FIG("fig_sim_full.png", 870, 523),
CAPTION(3, "The real Illumina-derived k-mer set applied to the simulated HiFi reads, where the origin of every read is known. Both datasets under both simulators. Top, reads called as the threshold rises, split into those truly from the W and those from elsewhere; hollow markers are exact zeros, which a log axis cannot otherwise show. Middle, false positives removed for every true W read destroyed; the infinity bars are steps that cost no W read at all. Bottom, recall and precision. The two simulators model sequencing error differently and agree closely, so the result is not an artefact of one error profile."),
    ] },
    { properties: PORTRAIT, children: [

SPACER,
table([2300, 1750, 1750, 1750, 1810], [
  ["", "recall", "precision", "u50 recall", "u50 precision"],
  ["p50T", "99.4%", "97.8%", "66.4%", "87.5%"],
  ["p50ma", "85.0%", "94.4%", "70.2%", "87.9%"],
]),
SPACER,

P("The k-mer criterion beats u50 on both counts and on both datasets. The second simulator agrees closely, 99.6% and 85.9%, which matters because the two model sequencing error differently, so this is not an artefact of one error profile."),

FIG("fig2_accuracy.png", 580, 251),
CAPTION(4, "The same result reduced to the comparison that matters: recall and precision against known read origin on the simulated reads, with u50 marked for comparison. p50T has a wide range where both are high. p50ma trades one against the other throughout, so the threshold genuinely costs W reads there."),

P("Martina's window measure says the same thing more gently. Counting 5 kb windows along the W that at least one read touches, the k-mer set covers all 1,724 windows on p50T against u50's 1,680, and 2,238 of 2,245 on p50ma against u50's 2,209. Every window u50 misses on p50T is recovered. That measure is close to saturated, though: the W is covered about twelve times over and a window needs only one read, which is why u50 scores 97% on windows while recovering 66% of the reads. It belongs next to the recall rather than instead of it."),

P("One step remains before those figures can be quoted for the real deliverables, which are real reads rather than simulated ones. It is only fair if the simulated reads resemble the real ones in whatever drives the result, so we checked rather than assumed. What drives it is how many of these k-mers an individual read carries. Measured per read, real p50T W reads sit at a median of 95 matches per kb and simulated ones at 89 to 96; real p50ma at 12.1 and simulated at 11.2 to 11.5. Medians within 7%, and the eightfold difference between the datasets reproduced by both simulators."),

P("The spread is the mechanism, and it is not the average that matters. On p50T even the bottom tenth of reads carries 45 matches per kb, so a read needs barely a kilobase to clear 50 and almost nothing is lost. On p50ma the bottom tenth carries 2.5 per kb, so a read there needs 20 kb to clear 50, which is longer than most of the library. That is the sixth of the W reads the threshold cuts off, and it is why the two datasets behave so differently."),

H1("Results"),

SPACER,
table([2600, 2500, 2400, 1860], [
  ["", "p50T", "p50ma", ""],
  ["HiFi accession", "SRR23490963", "DRR452101", ""],
  ["reads in the run", "1,708,715", "2,595,047", ""],
  ["reads called W", "16,271  (0.95%)", "15,865  (0.61%)", ""],
  ["sequence called", "254 Mb", "249 Mb", ""],
  ["on that assembly's W", "87.5%", "92.4%", ""],
  ["W-only k-mers", "934,620", "112,484", ""],
  ["GC of called reads", "46.3%", "45.9%", "genome 38.6%"],
]),
SPACER,

P("Three things there are reassuring, and none of them is forced by the method."),

P("The two datasets pull out almost the same amount of sequence, 254 Mb and 249 Mb, even though they are different animals with different W chromosomes checked against different assemblies. The called reads sit at 46.3% and 45.9% GC against a genome average of 38.6%, in both, so we have selected a real sequence compartment rather than a random slice of the library. And the shortest read called is about 1.35 kb in each, which the rule never asks for: a short read simply cannot carry fifty matching k-mers unless most of it is W."),

H1("Things to keep in mind"),

P("The percentages on the W are agreement with an incomplete assembly, not accuracy. The simulation puts the real figures at 97.8% and 94.4%, so those numbers understate the method. Reads that did not align to the assembled W are delivered with the rest, because that W is known to be incomplete and those reads may be the ones worth having."),

P("Fifty may be the wrong choice for p50ma. On simulated truth its trade turns negative between 30 and 40, and a threshold of 30 would deliver 91% of its W reads instead of 86%, with precision falling from 96% to 93%. We set 50 for both before we had any truth to check it against. If these reads are going into an assembly then recall is probably worth more than precision; p50T is comfortably right at 50 either way."),

P("About 4% of p50ma's W reads carry fewer than ten of these k-mers, and no threshold recovers them. That is a floor on the method for that dataset rather than something to tune."),

P("The method needs enough males. A k-mer survives if no sampled male carries it, so in an outbred population it catches the W plus any variant the sampled males happen to lack. On a wild B. mandarina panel of seven males and six females the result was 36.3 million 31-mers, more than ten times a whole W, and tightening the female requirement shrank it geometrically with no plateau. That is segregating variation, not a shared chromosome."),

P("One sample moved during validation. SRR10757943 is annotated male in GenBank and in the sample list, but its Z-to-autosome ratio is 0.606, against 0.61 to 0.64 for every confirmed female and 1.11 to 1.22 for every confirmed male. That is what validation is for, though the list it came from still says male."),

    ] },
  ],
});

Packer.toBuffer(doc).then(b => {
  fs.writeFileSync("W_kmer_pipeline.docx", b);
  console.log("wrote W_kmer_pipeline.docx");
});
