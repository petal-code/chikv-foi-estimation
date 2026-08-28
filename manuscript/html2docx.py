#!/usr/bin/env python3
"""Convert the restricted HTML subset used for the manuscript text into a docx."""
import os, re, shutil, subprocess, sys, tempfile, zipfile
from html.parser import HTMLParser
from xml.sax.saxutils import escape

W = ('xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" '
     'xmlns:m="http://schemas.openxmlformats.org/officeDocument/2006/math"')


def find_pandoc():
    if os.environ.get("PANDOC") and shutil.which(os.environ["PANDOC"]):
        return shutil.which(os.environ["PANDOC"])
    if shutil.which("pandoc"):
        return shutil.which("pandoc")
    try:
        import pypandoc
        return pypandoc.get_pandoc_path()
    except Exception:
        return None


def build_omml(lines):
    """LaTeX -> Word native equations (OMML), one per line, via pandoc.

    Returns a list aligned with `lines`, or [] if pandoc is unavailable or the
    round trip does not produce exactly one equation per line. Callers fall
    back to monospace LaTeX source, so a missing pandoc degrades rather than
    fails.
    """
    pandoc = find_pandoc()
    if not pandoc or not lines:
        return []
    with tempfile.TemporaryDirectory() as td:
        src, dst = os.path.join(td, "eq.md"), os.path.join(td, "eq.docx")
        with open(src, "w", encoding="utf-8") as f:
            f.write("\n\n".join("$$%s$$" % l for l in lines))
        try:
            subprocess.run([pandoc, src, "-o", dst], check=True,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            doc = zipfile.ZipFile(dst).read("word/document.xml").decode("utf-8")
        except Exception:
            return []
    blocks = re.findall(r"<m:oMathPara>.*?</m:oMathPara>", doc, re.S)
    return blocks if len(blocks) == len(lines) else []


def is_math(text):
    """<code> holds either math or a software name / file path. Math carries a
    backslash, a subscript or a superscript; paths and package names do not."""
    if "/" in text or "." in text:
        return False
    return any(ch in text for ch in ("\\", "_", "^"))


def build_omml_inline(exprs):
    """Same round trip as build_omml, for inline math inside running text."""
    pandoc = find_pandoc()
    if not pandoc or not exprs:
        return []
    with tempfile.TemporaryDirectory() as td:
        src, dst = os.path.join(td, "inl.md"), os.path.join(td, "inl.docx")
        with open(src, "w", encoding="utf-8") as f:
            f.write("\n\n".join("$%s$" % e for e in exprs))
        try:
            subprocess.run([pandoc, src, "-o", dst], check=True,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            doc = zipfile.ZipFile(dst).read("word/document.xml").decode("utf-8")
        except Exception:
            return []
    blocks = re.findall(r"<m:oMath>.*?</m:oMath>", doc, re.S)
    return blocks if len(blocks) == len(exprs) else []


def collect_inline_math(html):
    """<code> spans holding math, in document order."""
    return [c for c in re.findall(r"<code>(.*?)</code>", html, re.S) if is_math(c)]


def collect_equations(html):
    """Equation lines from every <pre> block, in document order."""
    lines = []
    for blk in re.findall(r"<pre>(.*?)</pre>", html, re.S):
        lines += [l.strip() for l in blk.split("\n") if l.strip()]
    return lines

def run(text, bold=False, ital=False, mono=False, color=None, preserve=False):
    if text == "":
        return ""
    rpr = ""
    if bold:  rpr += "<w:b/>"
    if ital:  rpr += "<w:i/>"
    if mono:  rpr += '<w:rFonts w:ascii="Courier New" w:hAnsi="Courier New"/><w:sz w:val="20"/>'
    if color: rpr += '<w:color w:val="%s"/>' % color
    rpr = "<w:rPr>%s</w:rPr>" % rpr if rpr else ""
    sp = ' xml:space="preserve"' if preserve else ""
    return "<w:r>%s<w:t%s>%s</w:t></w:r>" % (rpr, sp, escape(text))

def para(runs, style=None, spacing=True, mono=False):
    ppr = ""
    if style: ppr += '<w:pStyle w:val="%s"/>' % style
    if mono:
        ppr += '<w:spacing w:line="240" w:lineRule="auto" w:after="0"/><w:ind w:left="480"/>'
    elif spacing:
        ppr += '<w:spacing w:line="480" w:lineRule="auto" w:after="120"/>'
    ppr = "<w:pPr>%s</w:pPr>" % ppr if ppr else ""
    return "<w:p>%s%s</w:p>" % (ppr, "".join(runs))

class Conv(HTMLParser):
    def __init__(self):
        super().__init__()
        self.body = []
        self.runs = []
        self.stack = []
        self.block = None
        self.tbl = None
        self.row = None
        self.cell = None
        self.pre_buf = []
        self.omml = []
        self.eq_i = 0
        self.code_buf = None
        self.omml_inline = []
        self.inl_i = 0

    def fmt(self):
        return dict(
            bold = any(t in ("b", "strong", "th") for t in self.stack),
            ital = any(t in ("i", "em") for t in self.stack),
            mono = any(t in ("code", "pre") for t in self.stack),
            color = "7F0000" if "note" in self.stack else None,
        )

    def flush(self):
        # An unclosed <p> used to drop everything before the next block. Emit
        # what is pending instead of discarding it.
        if self.runs and self.block in ("h1", "h2", "h3", "p"):
            style = {"h1": "Heading1", "h2": "Heading2",
                     "h3": "Heading3"}.get(self.block)
            self.body.append(para(self.runs, style=style,
                                  spacing=style is None))
        self.runs = []

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if a.get("class") == "note":
            self.stack.append("note")
        if tag in ("h1", "h2", "h3", "p", "pre"):
            if self.cell is None: self.flush()
            self.block = tag; self.runs = []
        elif tag == "table":
            self.tbl = []
        elif tag == "tr":
            self.row = []
        elif tag in ("td", "th"):
            self.cell = []; self.stack.append(tag); self.runs = []
        elif tag == "hr":
            self.body.append(para([run("")], spacing=False))
        elif tag in ("b", "strong", "i", "em", "code"):
            self.stack.append(tag)
            if tag == "code":
                self.code_buf = []
        elif tag == "br":
            pass

    def handle_endtag(self, tag):
        if tag in ("h1", "h2", "h3"):
            style = {"h1": "Heading1", "h2": "Heading2", "h3": "Heading3"}[tag]
            self.body.append(para(self.runs, style=style, spacing=False))
            self.runs = []; self.block = None
        elif tag == "p":
            self.body.append(para(self.runs)); self.runs = []; self.block = None
        elif tag == "pre":
            for line in [l.strip() for l in "".join(self.pre_buf).split("\n")]:
                if not line:
                    continue
                if self.eq_i < len(self.omml):
                    self.body.append("<w:p>%s</w:p>" % self.omml[self.eq_i])
                else:
                    self.body.append(
                        para([run(line, mono=True, preserve=True)], mono=True))
                self.eq_i += 1
            self.pre_buf = []; self.runs = []; self.block = None
        elif tag in ("td", "th"):
            if tag in self.stack: self.stack.remove(tag)
            self.row.append(self.runs); self.runs = []; self.cell = None
        elif tag == "tr":
            self.tbl.append(self.row); self.row = None
        elif tag == "table":
            self.body.append(self.render_table()); self.tbl = None
        elif tag in ("b", "strong", "i", "em", "code"):
            if tag == "code" and self.code_buf is not None:
                text = "".join(self.code_buf); self.code_buf = None
                if is_math(text):
                    if self.inl_i < len(self.omml_inline):
                        self.runs.append(self.omml_inline[self.inl_i])
                    else:
                        self.runs.append(run(text, mono=True, preserve=True))
                    self.inl_i += 1
                else:
                    self.runs.append(run(text, mono=True, preserve=True))
            if tag in self.stack: self.stack.remove(tag)
        if tag == "p" and "note" in self.stack:
            self.stack.remove("note")

    def handle_data(self, data):
        if self.block == "pre":
            self.pre_buf.append(data)
            return
        if self.code_buf is not None:
            self.code_buf.append(data)
            return
        if self.block is None and self.cell is None:
            return
        text = re.sub(r"\s+", " ", data)
        if text.strip() == "" and not self.runs:
            return
        self.runs.append(run(text, preserve=True, **self.fmt()))

    def render_table(self):
        ncol = max(len(r) for r in self.tbl)
        total = 9360
        w = total // ncol
        grid = "".join('<w:gridCol w:w="%d"/>' % w for _ in range(ncol))
        rows = []
        for r in self.tbl:
            cells = []
            for c in r:
                cells.append(
                    '<w:tc><w:tcPr><w:tcW w:w="%d" w:type="dxa"/></w:tcPr>%s</w:tc>'
                    % (w, para(c, spacing=False)))
            rows.append("<w:tr>%s</w:tr>" % "".join(cells))
        borders = "".join(
            '<w:%s w:val="single" w:sz="4" w:color="808080"/>' % s
            for s in ("top", "left", "bottom", "right", "insideH", "insideV"))
        return ('<w:tbl><w:tblPr><w:tblW w:w="%d" w:type="dxa"/>'
                '<w:tblBorders>%s</w:tblBorders></w:tblPr>'
                '<w:tblGrid>%s</w:tblGrid>%s</w:tbl>%s'
                % (total, borders, grid, "".join(rows), para([run("")], spacing=False)))

STYLES = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:styles ''' + W + '''>
<w:docDefaults><w:rPrDefault><w:rPr>
<w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman"/>
<w:sz w:val="24"/></w:rPr></w:rPrDefault></w:docDefaults>
<w:style w:type="paragraph" w:default="1" w:styleId="Normal"><w:name w:val="Normal"/></w:style>
<w:style w:type="paragraph" w:styleId="Heading1"><w:name w:val="heading 1"/>
<w:basedOn w:val="Normal"/><w:pPr><w:outlineLvl w:val="0"/>
<w:spacing w:before="360" w:after="160"/></w:pPr>
<w:rPr><w:b/><w:sz w:val="30"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Heading2"><w:name w:val="heading 2"/>
<w:basedOn w:val="Normal"/><w:pPr><w:outlineLvl w:val="1"/>
<w:spacing w:before="280" w:after="140"/></w:pPr>
<w:rPr><w:b/><w:sz w:val="26"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Heading3"><w:name w:val="heading 3"/>
<w:basedOn w:val="Normal"/><w:pPr><w:outlineLvl w:val="2"/>
<w:spacing w:before="240" w:after="120"/></w:pPr>
<w:rPr><w:i/><w:sz w:val="24"/></w:rPr></w:style>
</w:styles>'''

CONTENT_TYPES = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
<Default Extension="xml" ContentType="application/xml"/>
<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>
<Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>
</Types>'''

RELS = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>
</Relationships>'''

DOC_RELS = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>
</Relationships>'''

def main(src, dst):
    html = open(src, encoding="utf-8").read()
    html = html[html.index("<body>") + 6 : html.index("</body>")]
    c = Conv()
    c.omml = build_omml(collect_equations(html))
    c.omml_inline = build_omml_inline(collect_inline_math(html))
    c.feed(html)
    body = "".join(c.body)
    sect = ('<w:sectPr><w:pgSz w:w="12240" w:h="15840"/>'
            '<w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440"/></w:sectPr>')
    doc = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
           '<w:document %s><w:body>%s%s</w:body></w:document>' % (W, body, sect))
    with zipfile.ZipFile(dst, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", CONTENT_TYPES)
        z.writestr("_rels/.rels", RELS)
        z.writestr("word/document.xml", doc)
        z.writestr("word/_rels/document.xml.rels", DOC_RELS)
        z.writestr("word/styles.xml", STYLES)
    print("wrote", dst)

main(sys.argv[1], sys.argv[2])
