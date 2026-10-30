#!/usr/bin/env python3
"""Anchor the comments added by build_markup.sh.

comment.py writes the six cross-linked comment files but cannot know where in
the text each comment belongs, so the range markers are placed here.

Replies (3, 4, 5) are anchored to the same range as their parent, which is how
Word shows a reply thread. The rest (6 to 9) get a range of their own around a
phrase in the body.
"""
import re
import sys
from pathlib import Path

DOC = Path("unpacked/word/document.xml")
xml = DOC.read_text(encoding="utf-8")

REF = ('<w:r><w:rPr><w:rStyle w:val="CommentReference"/><w:sz w:val="24"/>'
       '<w:szCs w:val="24"/></w:rPr><w:commentReference w:id="{}"/></w:r>')

REPLIES = [(3, 1), (4, 2), (5, 0)]
ANCHORS = [
    (6, "Presumably these female-specific kmers belong to the W chromosome"),
    (7, "Median autosomal sequencing depth ranged"),
    (8, "DRR395323"),
    (9, "The B. mandarina female-specific kmers were not used"),
]


def mirror_parent(reply, parent):
    """Give a reply the same range as the comment it answers."""
    global xml
    for frag, repl in (
        (f'<w:commentRangeStart w:id="{parent}"/>',
         f'<w:commentRangeStart w:id="{parent}"/>'
         f'<w:commentRangeStart w:id="{reply}"/>'),
        (f'<w:commentRangeEnd w:id="{parent}"/>',
         f'<w:commentRangeEnd w:id="{reply}"/>'
         f'<w:commentRangeEnd w:id="{parent}"/>'),
        (REF.format(parent), REF.format(parent) + REF.format(reply)),
    ):
        n = xml.count(frag)
        if n != 1:
            sys.exit(f"reply {reply}: {frag[:48]!r} occurs {n} times, need 1")
        xml = xml.replace(frag, repl)
    print(f"  reply {reply} anchored to the range of comment {parent}")


def anchor(cid, needle):
    """Put a comment range around `needle` inside whichever run holds it."""
    global xml
    hits = [m for m in re.finditer(r"<w:r(?: [^>]*)?>.*?</w:r>", xml, re.S)
            if needle in "".join(
                re.findall(r"<w:t(?:\s[^>]*)?>(.*?)</w:t>", m.group(0), re.S))]
    if len(hits) != 1:
        sys.exit(f"comment {cid}: {needle[:48]!r} in {len(hits)} runs, need 1")
    r = hits[0]
    body = r.group(0)
    text = "".join(re.findall(r"<w:t(?:\s[^>]*)?>(.*?)</w:t>", body, re.S))
    m = re.search(r"<w:rPr>.*?</w:rPr>", body, re.S)
    props = m.group(0) if m else ""
    # An inserted run must stay inside its <w:ins>, so a comment on inserted
    # text is anchored around the whole run rather than splitting it.
    inside_ins = xml.rfind("<w:ins ", 0, r.start()) > xml.rfind("</w:ins>", 0, r.start())
    if inside_ins:
        xml = (xml[:r.start()] + f'<w:commentRangeStart w:id="{cid}"/>'
               + body + f'<w:commentRangeEnd w:id="{cid}"/>' + REF.format(cid)
               + xml[r.end():])
        print(f'  comment {cid} anchored on the inserted run at "{needle[:44]}"')
        return
    i = text.index(needle)

    def run(t):
        return f'<w:r>{props}<w:t xml:space="preserve">{t}</w:t></w:r>' if t else ""

    rebuilt = (run(text[:i])
               + f'<w:commentRangeStart w:id="{cid}"/>' + run(needle)
               + f'<w:commentRangeEnd w:id="{cid}"/>' + REF.format(cid)
               + run(text[i + len(needle):]))
    xml = xml[:r.start()] + rebuilt + xml[r.end():]
    print(f'  comment {cid} anchored on "{needle[:44]}"')


for reply, parent in REPLIES:
    mirror_parent(reply, parent)
for cid, needle in ANCHORS:
    anchor(cid, needle)

DOC.write_text(xml, encoding="utf-8")

ids = sorted({int(i) for i in re.findall(
    r'<w:comment(?:RangeStart|RangeEnd|Reference) w:id="(\d+)"', xml)})
print(f"\n  anchored comment ids: {ids}")
expected = sorted([p for p, _ in REPLIES] + [c for c, _ in ANCHORS] + [0, 1, 2])
if ids != expected:
    sys.exit(f"expected {expected}")
print("  every comment is anchored")
