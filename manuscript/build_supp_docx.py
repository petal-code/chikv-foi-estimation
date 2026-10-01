"""Cut our supplementary figures out of the shared supplement.

Keeps the figures that belong to this analysis, drops the rest, removes the
comments and accepts the tracked changes, and replaces every caption with the
current one from manuscript/supplementary_captions.html. Our own numbering
runs SX1 to SX36 and sits at S6 to S41 in the host document, so the captions
are renumbered on the way in.

    python3 manuscript/build_supp_docx.py <source.docx> <out.docx>
"""
import re, sys, zipfile
from xml.etree import ElementTree as ET

from build_section_docx import w, W, accept_revisions, set_text, strip_comments

ET.register_namespace("w", W)

OFFSET = 5                     # our SX1 is the host's S6
FIRST_CAPTION = 21             # paragraph index of the host's Figure S6
STEP_INDEX = {}                # filled from the source


def our_captions(path="manuscript/supplementary_captions.html"):
    html = open(path, encoding="utf-8").read()
    out = {}
    for m in re.finditer(r"<p>(.*?)</p>", html, re.S):
        body = m.group(1)
        num = re.match(r"\s*<b>Figure SX(\d+)\.", body)
        if not num:
            continue
        segs = []
        for part in re.split(r"(<b>.*?</b>)", body, flags=re.S):
            if not part:
                continue
            bold = part.startswith("<b>")
            text = re.sub(r"<[^>]+>", "", part)
            text = (text.replace("&amp;", "&").replace("&lt;", "<")
                        .replace("&gt;", ">").replace("&nbsp;", " "))
            text = re.sub(r"\s+", " ", text)
            if text:
                segs.append((text, bold))
        # renumber this analysis's own labels into the host's sequence
        segs = [(re.sub(r"SX(\d+)",
                        lambda n: f"S{int(n.group(1)) + OFFSET}", t), b)
                for t, b in segs]
        out[int(num.group(1))] = segs
    return out


def main(src, out):
    caps = our_captions()
    zin = zipfile.ZipFile(src)
    root = ET.fromstring(zin.read("word/document.xml"))
    body = root.find(w("body"))
    paras = body.findall(w("p"))

    # Caption paragraphs are the ones that open "Figure S<n>."
    caption_at = {}
    for i, p in enumerate(paras):
        t = "".join(x.text or "" for x in p.iter(w("t")))
        m = re.match(r"\s*Figure S(\d+)\.", t)
        if m:
            caption_at[int(m.group(1))] = i
    ours = {n: i for n, i in caption_at.items()
            if 1 <= n - OFFSET <= max(caps)}
    if len(ours) != len(caps):
        raise SystemExit(f"found {len(ours)} of our captions, expected {len(caps)}")

    first, last = min(ours.values()), max(ours.values())
    # keep the title, the section heading, and everything from the first of
    # our figures to the last caption
    keep = {0, 2} | set(range(first - 2, last + 1))
    for i, p in enumerate(paras):
        if i not in keep:
            body.remove(p)

    for host_n, i in ours.items():
        p = paras[i]
        strip_comments(p)
        accept_revisions(p)
        set_text(p, caps[host_n - OFFSET])
    for i in sorted(keep):
        if i not in ours.values():
            strip_comments(paras[i])
            accept_revisions(paras[i])

    doc = ET.tostring(root, encoding="UTF-8", xml_declaration=True)
    drop = {"word/comments.xml", "word/commentsExtended.xml",
            "word/commentsIds.xml", "word/commentsExtensible.xml"}
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            if item.filename in drop:
                continue
            data = zin.read(item.filename)
            if item.filename == "word/document.xml":
                data = doc
            elif item.filename in ("[Content_Types].xml",
                                   "word/_rels/document.xml.rels"):
                text = data.decode("utf-8")
                text = re.sub(r"<Override[^>]*comments[^>]*/>", "", text)
                text = re.sub(r"<Relationship[^>]*comments[^>]*/>", "", text)
                data = text.encode("utf-8")
            zout.writestr(item, data)
    print("wrote", out, f"({len(ours)} captions replaced)")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
