#!/usr/bin/env python3
"""Apply tracked changes to Jamie's supplemental draft.

Every factual correction goes in as a <w:del>/<w:ins> pair attributed to the
author below, so the accepted and rejected views both read correctly. Editorial
suggestions are NOT made here; those go in as comments, because the prose is
his and a suggestion is not a correction.

Run from the directory holding unpacked/.
"""
import re
import sys
from pathlib import Path

AUTHOR = "Yomiran Nissan"
DATE = "2026-10-28T00:00:00Z"

DOC = Path("unpacked/word/document.xml")
xml = DOC.read_text(encoding="utf-8")

_id = [9000]


def nid():
    _id[0] += 1
    return _id[0]


def runs(doc):
    return list(re.finditer(r"<w:r(?: [^>]*)?>.*?</w:r>", doc, re.S))


def run_text(r):
    return "".join(re.findall(r"<w:t(?:\s[^>]*)?>(.*?)</w:t>", r, re.S))


def rpr(r):
    m = re.search(r"<w:rPr>.*?</w:rPr>", r, re.S)
    return m.group(0) if m else ""


def plain(text, props):
    if not text:
        return ""
    return f'<w:r>{props}<w:t xml:space="preserve">{text}</w:t></w:r>'


def deleted(text, props):
    if not text:
        return ""
    return (
        f'<w:del w:id="{nid()}" w:author="{AUTHOR}" w:date="{DATE}">'
        f'<w:r>{props}<w:delText xml:space="preserve">{text}</w:delText></w:r>'
        f"</w:del>"
    )


def inserted(text, props):
    if not text:
        return ""
    return (
        f'<w:ins w:id="{nid()}" w:author="{AUTHOR}" w:date="{DATE}">'
        f'<w:r>{props}<w:t xml:space="preserve">{text}</w:t></w:r>'
        f"</w:ins>"
    )


def replace_in_run(anchor, old, new, note=""):
    """Find the single run containing `anchor`, replace `old` with `new` there.

    `old` must occur exactly once in that run. An empty `new` is a deletion; an
    empty `old` is not allowed, because an insertion needs a position and
    insert_after is the tool for that.
    """
    global xml
    if not old:
        sys.exit("replace_in_run needs text to replace; use insert_after")
    hits = [r for r in runs(xml) if anchor in run_text(r.group(0))]
    if len(hits) != 1:
        sys.exit(f"anchor {anchor!r} matched {len(hits)} runs, need exactly 1")
    r = hits[0]
    body, text, props = r.group(0), run_text(r.group(0)), rpr(r.group(0))
    if text.count(old) != 1:
        sys.exit(f"{old!r} occurs {text.count(old)} times in the run, need 1")
    i = text.index(old)
    rebuilt = (
        plain(text[:i], props)
        + deleted(old, props)
        + inserted(new, props)
        + plain(text[i + len(old):], props)
    )
    xml = xml[: r.start()] + rebuilt + xml[r.end():]
    print(f"  [{'edit' if new else ' cut'}] {note or old[:60]}")


def insert_after(anchor, text, note=""):
    """Append an inserted run at the end of the run containing `anchor`."""
    global xml
    hits = [r for r in runs(xml) if anchor in run_text(r.group(0))]
    if len(hits) != 1:
        sys.exit(f"anchor {anchor!r} matched {len(hits)} runs, need exactly 1")
    r = hits[0]
    props = rpr(r.group(0))
    xml = xml[: r.end()] + inserted(text, props) + xml[r.end():]
    print(f"  [ add] {note or text[:60]}")


# ===========================================================================
# 1. Opening sentence. These are read sets, not assemblies, and the preposition
#    is missing. Order put to p50T first, which is the order used everywhere
#    after this point.
# ===========================================================================
replace_in_run(
    "We implemented a kmer-counting approach",
    "the W chromosome the p50ma and p50T assembly data sets",
    "the W chromosome in the p50T and p50ma PacBio HiFi data sets",
    note="opening: read sets, not assembly data sets",
)

# ===========================================================================
# 2. The mandarina panel. 13 libraries, 6 female and 7 male, after sex was
#    called from coverage.
# ===========================================================================
replace_in_run(
    "with B. mandarina we used P female and Q male",
    "P female and Q male",
    "6 female and 7 male",
    note="mandarina panel: 6 female, 7 male",
)

# ===========================================================================
# 3. Alignment software, and the assembly it was aligned to.
# ===========================================================================
replace_in_run(
    "we aligned the Illumina data to the T2T genome assembly",
    "the T2T genome assembly with &lt;software, settings?&gt;",
    "the Dazao T2T genome assembly with bwa mem 0.7.19 under default settings",
    note="alignment: bwa mem 0.7.19, Dazao T2T",
)

# ===========================================================================
# 4. Sex was not called from indexcov alone. Three measures were computed and
#    a sample was only called when all three agreed, which is what caught
#    SRR10757943.
# ===========================================================================
replace_in_run(
    "assessed relative coverage of the Z chromosome with IndexCov",
    "assessed relative coverage of the Z chromosome with IndexCov",
    "assessed relative coverage of the Z chromosome using three independent "
    "measures which were required to agree before a sample was called: "
    "mosdepth 0.3.11, samtools 1.22.1 idxstats, and goleft indexcov",
    note="sexing: three measures, required to agree",
)

# ===========================================================================
# 5. The male criterion. A kmer was discarded if it was seen twice or more in
#    any male; a single observation in a male was tolerated, on the same
#    sequencing-error logic used to discard singletons in the first place.
# ===========================================================================
replace_in_run(
    "but not observed in any male sample",
    "but not observed in any male sample",
    "but not observed twice or more in any male sample",
    note="male criterion: not observed twice or more",
)

# ===========================================================================
# 6. The set sizes. The figures in the draft are not set sizes: they are the
#    numbers of kmers from the B. mori set which place on each assembly's W
#    scaffold, which is an assembly-dependent annotation and not a property of
#    either set.
# ===========================================================================
replace_in_run(
    "These criteria yielded",
    "yielded 934,620 female-specific kmers for B. mori and 112,484 for B. mandarina",
    "yielded 1,144,328 female-specific kmers for B. mori and 36,337,241 for B. mandarina",
    note="set sizes: 1,144,328 and 36,337,241",
)

# ===========================================================================
# 7. Figure 1 centre panel. It is not a ratio of W-mapping to elsewhere-mapping
#    reads within a set; it is the marginal trade between consecutive
#    thresholds, which is what the threshold was actually chosen on.
# ===========================================================================
replace_in_run(
    "N.B. Here",
    "Center: The ratio of W-mapping reads to reads mapping elsewhere "
    "(i.e., correctly:incorrectly classified) for each subsequent set of "
    "kmer-classified W reads removed by increasing minimum kmer.",
    "Center: the marginal trade at each step up the kmer ladder, that is, the "
    "number of reads mapping elsewhere which that step removes per read "
    "mapping to the W which it also removes. A value above one means the step "
    "discards more incorrectly than correctly classified reads, and the "
    "threshold was set at the point beyond which this ratio collapses.",
    note="Fig 1 centre: marginal trade, not a within-set ratio",
)

# ===========================================================================
# 8. Figure 2's caption is Figure 1's, carried over. Three things differ: the
#    centre panel again, the bottom row, which is recall and precision rather
#    than a percentage relative to a baseline rung, and the foot of the ladder,
#    which is 10 on the simulated sweep rather than 20.
# ===========================================================================
replace_in_run(
    "Center: The ratio of true W reads to Z+autosomal reads",
    "Center: The ratio of true W reads to Z+autosomal reads "
    "(i.e., correctly:incorrectly classified) for each subsequent set of "
    "kmer-classified W reads removed by increasing minimum kmer. "
    "Bottom: The percent of correctly kmer-classified W reads (squares) and "
    "the amount of correctly kmer-classified W reads expressed as percent of "
    "such reads classified using a minimum of 20 kmers (circles). ",
    "Center: the marginal trade at each step up the kmer ladder, that is, the "
    "number of reads not originating from the W which that step removes per "
    "true W read which it also removes. "
    "Bottom: recall, the percentage of all reads truly originating from the W "
    "which were classified as W-linked (circles), and precision, the "
    "percentage of reads classified as W-linked which truly originate from "
    "the W (squares). Because the true origin of every read is known, these "
    "are accuracies rather than agreement with an assembly, and the ladder "
    "begins at 10 rather than 20. ",
    note="Fig 2 caption: centre panel, bottom row, ladder start",
)

# ===========================================================================
# 9. The simulated accuracy, stated. The draft asserts that 50 is a good
#    threshold without giving the figures the simulation exists to produce, and
#    the comparison against u50 on the same reads is the result which
#    distinguishes the method.
# ===========================================================================
insert_after(
    "the true origin of every read was known",
    " At a threshold of 50, recall and precision against known read origin "
    "were 99.4% and 97.8% for p50T and 85.0% and 94.4% for p50ma. The two "
    "simulators agree closely despite modelling sequencing error differently, "
    "giving recall of 99.6% and 85.9% respectively under badread. Applied to "
    "the same reads, the u50 alignment criterion gives 66.4% recall at 87.5% "
    "precision for p50T and 70.2% at 87.9% for p50ma.",
    note="simulated accuracy and the u50 comparison",
)

# ===========================================================================
# 10. The missing verb in the closing sentence.
# ===========================================================================
replace_in_run(
    "we 16,271 W reads in p50T",
    "we 16,271 W reads",
    "we identified 16,271 W reads",
    note="closing sentence: missing verb",
)

# ===========================================================================
# 11. The depth range. 12 to 27x matches neither measure: across the 17 mori
#     libraries median autosomal depth runs 12.3 to 23.3x, and the 27 appears
#     to be SRR10757939's Z depth of 26.96 rather than an autosomal figure.
#     The mandarina libraries are far deeper and want quoting separately. The
#     sentence also has no full stop.
# ===========================================================================
replace_in_run(
    "Absolute sequencing depth ranged",
    "Absolute sequencing depth ranged from 12-27x median",
    "Median autosomal sequencing depth ranged from 12.3 to 23.3x across the "
    "B. mori libraries and from 16.9 to 137.3x across the B. mandarina "
    "libraries.",
    note="depth range: 12.3 to 23.3x mori, 16.9 to 137.3x mandarina",
)

# ===========================================================================
# 12. The Sex:Coverage column. Ratio of median Z depth to median autosomal
#     depth, with the call it produced. Taken from supporting/validated.tsv
#     and supporting/sex_calls.tsv, which are the tables the pipeline wrote.
#
#     Two rows carry an exclusion rather than a call, because they failed the
#     criteria rather than being left out by choice.
# ===========================================================================
COVERAGE = {
    "DRR783202": "F (0.629)",   "DRR783205": "F (0.645)",
    "DRR783207": "F (0.643)",   "DRR783210": "F (0.643)",
    "SRR10757945": "F (0.612)", "DRR783201": "M (1.188)",
    "DRR783203": "M (1.193)",   "DRR783204": "M (1.187)",
    "DRR783206": "M (1.216)",   "DRR783208": "M (1.216)",
    "DRR783209": "M (1.207)",   "SRR10757938": "M (1.154)",
    "SRR10757939": "M (1.155)", "SRR10757940": "M (1.119)",
    "SRR10757941": "M (1.113)", "SRR10757942": "M (1.125)",
    "SRR10757943": "F (0.606)",
    "DRR395323": "excluded: ambiguous (0.973)",
    "DRR093001": "M (1.056)",
    "SRR13558698": "excluded: no coverage",
    "DRR059709": "M (1.141)",   "DRR059710": "M (1.058)",
    "SRR6111375": "M (1.217)",  "SRR6111376": "M (1.161)",
    "SRR6111377": "F (0.622)",  "SRR6111379": "F (0.627)",
    "SRR6111381": "M (1.168)",  "SRR6111382": "F (0.786)",
    "SRR6111383": "M (1.157)",  "SRR18079067": "F (0.627)",
    "SRR18079108": "F (0.637)", "SRR19146812": "F (0.623)",
}


def fill_coverage_column():
    """Put each sample's Z:autosome ratio into the fourth cell of its row."""
    global xml
    filled, seen = 0, set()
    out, pos = [], 0
    for tr in re.finditer(r"<w:tr\b.*?</w:tr>", xml, re.S):
        cells = list(re.finditer(r"<w:tc>.*?</w:tc>", tr.group(0), re.S))
        if len(cells) != 4:
            continue
        acc = "".join(re.findall(r"<w:t(?:\s[^>]*)?>(.*?)</w:t>", cells[0].group(0), re.S)).strip()
        if acc not in COVERAGE:
            continue
        cell = cells[3].group(0)
        if "</w:p>" not in cell:
            sys.exit(f"{acc}: fourth cell has no paragraph to write into")
        props = rpr(cell)  # the cell's own run properties, so it matches
        run = inserted(COVERAGE[acc], props)
        new_cell = cell.replace("</w:p>", run + "</w:p>", 1)
        abs_start = tr.start() + cells[3].start()
        abs_end = tr.start() + cells[3].end()
        out.append((abs_start, abs_end, new_cell))
        seen.add(acc)
        filled += 1

    for start, end, new in reversed(out):
        xml = xml[:start] + new + xml[end:]

    missing = set(COVERAGE) - seen
    if missing:
        sys.exit(f"no table row found for: {', '.join(sorted(missing))}")
    print(f"  [ add] Sex:Coverage filled for {filled} samples")


fill_coverage_column()

# ===========================================================================
# 13. The B. mandarina paragraph. Inserted whole, with its paragraph mark
#     marked as inserted so that rejecting it removes the paragraph rather
#     than leaving an empty one behind.
# ===========================================================================
MANDARINA = (
    "The B. mandarina female-specific kmers were not used to classify any "
    "HiFi read, and the same analysis shows why they could not be. Put "
    "through the identical sweep against the simulated reads, the "
    "B. mandarina set gives, at a threshold of 50, 90.3% recall at 1.55% "
    "precision for p50T and 42.8% recall at 0.96% precision for p50ma, "
    "against 99.4% at 97.8% and 85.0% at 94.4% for the B. mori set on the "
    "same reads (Fig S3). It fails on both axes rather than trading one for "
    "the other, and its best F1 anywhere on the threshold ladder is 0.374 "
    "and 0.065 respectively. Two causes compound. Reads truly originating "
    "from the W carry a median of only 3.3 B. mandarina kmers per kb in "
    "p50ma, against 12.1 B. mori kmers per kb, so the set does not densely "
    "cover the B. mori W: a 31-mer survives only if every one of its bases "
    "matches, and across the species divergence most do not. At the same "
    "time the set matches a small number of kmers in very nearly every read, "
    "which follows from the panel. With seven males sampled from an outbred "
    "wild population, a kmer passes the absent-from-all-males criterion "
    "whenever those seven happen to lack it, so the majority of these 36.3 "
    "million kmers represent segregating variation rather than a chromosome. "
    "The approach therefore carries a requirement: the male panel must be "
    "large enough, or the population inbred enough, that absence across the "
    "sampled males implies absence in males generally. Inbred laboratory "
    "B. mori strains satisfy this and a panel of seven wild B. mandarina "
    "males does not."
)


def insert_paragraph_after(anchor, text):
    """Add a new, fully tracked paragraph after the one holding `anchor`."""
    global xml
    hits = [r for r in runs(xml) if anchor in run_text(r.group(0))]
    if len(hits) != 1:
        sys.exit(f"anchor {anchor!r} matched {len(hits)} runs, need exactly 1")
    end = xml.find("</w:p>", hits[0].end())
    if end < 0:
        sys.exit("no paragraph end after the anchor")
    end += len("</w:p>")
    props = rpr(hits[0].group(0))
    para = (
        "<w:p>"
        f"<w:pPr><w:rPr><w:ins w:id=\"{nid()}\" w:author=\"{AUTHOR}\" "
        f"w:date=\"{DATE}\"/></w:rPr></w:pPr>"
        + inserted(text, props)
        + "</w:p>"
    )
    xml = xml[:end] + para + xml[end:]
    print("  [ add] B. mandarina paragraph")


insert_paragraph_after("A kmer count of 4 corresponds", MANDARINA)

DOC.write_text(xml, encoding="utf-8")
print(f"\nwrote {DOC} ({len(xml)} bytes)")
