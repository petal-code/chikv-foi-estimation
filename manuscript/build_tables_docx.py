"""Render the supplementary tables as a Word document.

Takes the tables from manuscript/supplementary_tables.html and writes them as
real Word tables, using the shared supplement as the template so the fonts,
margins and page setup are the host document's own and the result pastes in
at the end of it.

    python3 manuscript/build_tables_docx.py <template.docx> <out.docx>
"""
import html as html_mod
import re, sys, zipfile
from xml.sax.saxutils import escape

W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"

SOURCE = "manuscript/supplementary_tables.html"
BORDER = "".join(
    f'<w:{e} w:val="single" w:sz="4" w:space="0" w:color="808080"/>'
    for e in ("top", "left", "bottom", "right", "insideH", "insideV"))


def runs(text, bold=False, size=18):
    rpr = f'<w:rPr>{"<w:b/>" if bold else ""}<w:sz w:val="{size}"/>' \
          f'<w:szCs w:val="{size}"/></w:rPr>'
    return f'<w:r>{rpr}<w:t xml:space="preserve">{escape(text)}</w:t></w:r>'


def para(text, bold=False, size=20, after=120):
    return (f'<w:p><w:pPr><w:spacing w:after="{after}"/></w:pPr>'
            f'{runs(text, bold, size)}</w:p>')


def caption(label, rest):
    return ('<w:p><w:pPr><w:spacing w:after="80"/></w:pPr>'
            + runs(label, bold=True, size=20)
            + runs(" " + rest, bold=False, size=20) + '</w:p>')


def cell(text, bold):
    return ('<w:tc><w:tcPr><w:tcW w:w="0" w:type="auto"/></w:tcPr>'
            '<w:p><w:pPr><w:spacing w:after="0"/></w:pPr>'
            + runs(text, bold) + '</w:p></w:tc>')


def table(rows):
    grid = "".join('<w:gridCol/>' for _ in rows[0])
    body = "".join(
        "<w:tr>" + "".join(cell(c, i == 0) for c in r) + "</w:tr>"
        for i, r in enumerate(rows))
    return ('<w:tbl><w:tblPr><w:tblW w:w="5000" w:type="pct"/>'
            f'<w:tblBorders>{BORDER}</w:tblBorders>'
            '<w:tblLayout w:type="autofit"/></w:tblPr>'
            f'<w:tblGrid>{grid}</w:tblGrid>{body}</w:tbl>')


def read_tables(path=SOURCE):
    src = open(path, encoding="utf-8").read()
    out = []
    for cap, tbl in re.findall(r"<p><b>(Table SY\d+\..*?)</p>\s*<table.*?>(.*?)</table>",
                               src, re.S):
        clean = lambda x: html_mod.unescape(re.sub(r"<[^>]+>", "", x)).strip()
        rows = [[clean(c) for c in
                 re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", r, re.S)]
                for r in re.findall(r"<tr>(.*?)</tr>", tbl, re.S)]
        full = clean(cap)
        label = re.match(r"(Table SY\d+\.)", full).group(1)
        out.append((label, full[len(label):].strip(), rows))
    return out


def main(template, out):
    tables = read_tables()
    if not tables:
        raise SystemExit(f"no tables found in {SOURCE}")

    zin = zipfile.ZipFile(template)
    doc = zin.read("word/document.xml").decode("utf-8")
    sect = re.search(r"<w:sectPr\b.*?</w:sectPr>", doc, re.S)
    sect = sect.group(0) if sect else ""

    parts = [para("Supplementary Tables", bold=True, size=28, after=240)]
    for label, rest, rows in tables:
        parts.append(caption(label, rest))
        parts.append(table(rows))
        parts.append(para("", size=18, after=240))

    head = doc[:doc.index("<w:body>") + len("<w:body>")]
    doc = head + "".join(parts) + sect + "</w:body></w:document>"

    # No images are left, so the media and their relationships go with them.
    media = {n for n in zin.namelist() if n.startswith("word/media/")}
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            if item.filename in media:
                continue
            if item.filename in ("word/comments.xml", "word/commentsExtended.xml",
                                 "word/commentsIds.xml", "word/commentsExtensible.xml"):
                continue
            data = zin.read(item.filename)
            if item.filename == "word/document.xml":
                data = doc.encode("utf-8")
            elif item.filename in ("[Content_Types].xml",
                                   "word/_rels/document.xml.rels"):
                text = data.decode("utf-8")
                text = re.sub(r"<Override[^>]*comments[^>]*/>", "", text)
                text = re.sub(r"<Relationship[^>]*(comments|/media/)[^>]*/>", "", text)
                data = text.encode("utf-8")
            zout.writestr(item, data)
    print(f"wrote {out} ({len(tables)} tables)")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
