#!/usr/bin/env python3
"""Build two Microsoft Word (.docx) copies of the revised 2D-spectrum manuscript:
  1) Manuscript_revised_2D_spectrum.docx                 (clean, publication-formatted, embedded Figs 1-4)
  2) Manuscript_revised_2D_spectrum_TRACKED_CHANGES.docx (genuine OOXML <w:ins>/<w:del> Track Changes vs v6)

Uses only lxml + PIL + zipfile (no external pandoc/python-docx needed).
"""
import difflib
import os
import re
import zipfile
from lxml import etree
from PIL import Image

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")  # paper-v8
V6_MD = os.path.join(ROOT, "..", "paper-revised", "Manuscript_revised_2D_spectrum.md")  # comparison base: agy 2D-spectrum version
REV_MD = os.path.join(ROOT, "Manuscript_v8_three_gradients.md")
FIG_DIR = os.path.join(ROOT, "figures")
OUT_CLEAN = os.path.join(ROOT, "Manuscript_v8_three_gradients.docx")
OUT_TRACK = os.path.join(ROOT, "Manuscript_v8_three_gradients_TRACKED_vs_2D.docx")

W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
R_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
WP_NS = "http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing"
A_NS = "http://schemas.openxmlformats.org/drawingml/2006/main"
PIC_NS = "http://schemas.openxmlformats.org/drawingml/2006/picture"
XML_NS = "http://www.w3.org/XML/1998/namespace"

W = "{%s}" % W_NS
R = "{%s}" % R_NS
WP = "{%s}" % WP_NS
A = "{%s}" % A_NS
PIC = "{%s}" % PIC_NS

AUTHOR = "GCATmb v8 three-gradient revision"
DATE_ISO = "2026-12-09T18:00:00Z"


def clean_tex_unicode(expr):
    """Convert inline LaTeX math expressions to clean Unicode for Word."""
    repl = [
        (r"\Delta\text{AIC}", "\u0394AIC"),
        (r"\text{ARI}", "ARI"),
        (r"\text{SD/SD}", "SD/SD"),
        (r"\text{SD}", "SD"),
        (r"\text{units/SD}", "units/SD"),
        (r"\text{pts/SD}", "pts/SD"),
        (r"\text{M}", "M"),
        (r"\text{Q67}", "Q67"),
        (r"\text{RR}", "RR"),
        (r"\text{Prevotella}", "Prevotella"),
        (r"\text{Bacteroides}", "Bacteroides"),
        (r"\text{Phocaeicola}", "Phocaeicola"),
        (r"\text{H}_2", "H\u2082"),
        (r"\text{CO}_2", "CO\u2082"),
        (r"\text{nonlin}", "nonlin"),
        (r"\text{resid}", "resid"),
        (r"\hat{\sigma}", "\u03c3\u0302"),
        (r"\log_{10}", "log\u2081\u2080"),
        (r"\log_2", "log\u2082"),
        (r"\beta", "\u03b2"),
        (r"\times", "\u00d7"),
        (r"\le", "\u2264"),
        (r"\ge", "\u2265"),
        (r"\pm", "\u00b1"),
        (r"\approx", "\u2248"),
        (r"\to", "\u2192"),
        (r"\text{–}", "\u2013"),
        (r"\text{ to }", " to "),
        (r"\;", " "),
        (r"\,", " "),
        (r"^\circ", "\u00b0"),
        (r"\text{C}", "C"),
        (r"\%", "%"),
    ]
    out = expr
    for a, b in repl:
        out = out.replace(a, b)
    out = re.sub(r"\\text\{([^}]+)\}", r"\1", out)
    # Superscripts / subscripts in simple Unicode
    sup_map = str.maketrans("0123456789+-", "\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079\u207a\u207b")
    sub_map = str.maketrans("0123456789HN", "\u2080\u2081\u2082\u2083\u2084\u2085\u2086\u2087\u2088\u2089\u2095\u2099")
    out = re.sub(r"\^\{([0-9+\-]+)\}", lambda m: m.group(1).translate(sup_map), out)
    out = re.sub(r"\^([0-9\-]+)", lambda m: m.group(1).translate(sup_map), out)
    out = re.sub(r"_\{([0-9HN]+)\}", lambda m: m.group(1).translate(sub_map), out)
    out = re.sub(r"_([0-9HN])", lambda m: m.group(1).translate(sub_map), out)
    out = out.replace("{", "").replace("}", "")
    return out


def strip_md_to_plain(s):
    """Convert inline markdown + LaTeX into clean plain Unicode text (for diffing)."""
    s = re.sub(r"\$([^$]+)\$", lambda m: clean_tex_unicode(m.group(1)), s)
    s = re.sub(r"<sup>(.*?)</sup>", r"\1", s)
    s = re.sub(r"\*\*(.+?)\*\*", r"\1", s)
    s = re.sub(r"\*(.+?)\*", r"\1", s)
    s = re.sub(r"`([^`]+)`", r"\1", s)
    s = s.replace("\\*", "*")
    return s


def parse_inline_runs(text):
    """Parse markdown inline syntax (**bold**, *italic*, nested *italic* inside **bold**,
    `code`, <sup>..</sup>, $math$) into list of (text_str, bold, italic, sup, code)."""
    text = re.sub(r"\$([^$]+)\$", lambda m: clean_tex_unicode(m.group(1)), text)
    text = text.replace("\\*", "*")
    # Match **...** allowing single *italic* inside, or *italic*, `code`, <sup>..</sup>
    pattern = re.compile(r"(\*\*(?:(?!\*\*).)+\*\*|\*[^*]+\*|`[^`]+`|<sup>[^<]+</sup>)")
    runs = []
    pos = 0
    for m in pattern.finditer(text):
        if m.start() > pos:
            runs.append((text[pos:m.start()], False, False, False, False))
        tok = m.group(0)
        if tok.startswith("**") and tok.endswith("**"):
            inner = tok[2:-2]
            # Parse nested *italic* inside **bold**
            sub_pos = 0
            for sm in re.finditer(r"\*([^*]+)\*", inner):
                if sm.start() > sub_pos:
                    runs.append((inner[sub_pos:sm.start()], True, False, False, False))
                runs.append((sm.group(1), True, True, False, False))
                sub_pos = sm.end()
            if sub_pos < len(inner):
                runs.append((inner[sub_pos:], True, False, False, False))
        elif tok.startswith("*") and tok.endswith("*"):
            runs.append((tok[1:-1], False, True, False, False))
        elif tok.startswith("`") and tok.endswith("`"):
            runs.append((tok[1:-1], False, False, False, True))
        elif tok.startswith("<sup>") and tok.endswith("</sup>"):
            runs.append((tok[5:-6], False, False, True, False))
        pos = m.end()
    if pos < len(text):
        runs.append((text[pos:], False, False, False, False))
    return [r for r in runs if r[0]]


class DocxBuilder:
    def __init__(self, track_revisions=False):
        self.track_revisions = track_revisions
        self.rev_id = 1
        self.img_id = 1
        self.images = []  # list of (rid, fname, bytes)
        self.doc = etree.Element(W + "document", nsmap={"w": W_NS, "r": R_NS, "wp": WP_NS, "a": A_NS, "pic": PIC_NS})
        self.body = etree.SubElement(self.doc, W + "body")

    def next_rev(self):
        rid = str(self.rev_id)
        self.rev_id += 1
        return rid

    def _make_rpr(self, bold=False, italic=False, sup=False, code=False, size_hp=None, color=None):
        rpr = etree.Element(W + "rPr")
        if code:
            rfonts = etree.SubElement(rpr, W + "rFonts")
            rfonts.set(W + "ascii", "Consolas")
            rfonts.set(W + "hAnsi", "Consolas")
        if bold:
            etree.SubElement(rpr, W + "b")
        if italic:
            etree.SubElement(rpr, W + "i")
        if sup:
            va = etree.SubElement(rpr, W + "vertAlign")
            va.set(W + "val", "superscript")
        if size_hp is not None:
            sz = etree.SubElement(rpr, W + "sz")
            sz.set(W + "val", str(size_hp))
            szcs = etree.SubElement(rpr, W + "szCs")
            szcs.set(W + "val", str(size_hp))
        if color is not None:
            col = etree.SubElement(rpr, W + "color")
            col.set(W + "val", color)
        return rpr

    def _append_run(self, parent, txt, bold=False, italic=False, sup=False, code=False,
                    size_hp=None, color=None, is_del=False):
        r = etree.SubElement(parent, W + "r")
        rpr = self._make_rpr(bold, italic, sup, code, size_hp, color)
        if len(rpr) > 0:
            r.append(rpr)
        t_el = etree.SubElement(r, W + ("delText" if is_del else "t"))
        t_el.set("{%s}space" % XML_NS, "preserve")
        t_el.text = txt
        return r

    def add_paragraph(self, text="", style=None, space_before=0, space_after=120,
                      indent_left=0, italic_all=False, size_hp=None, color=None,
                      wrap_rev=None, align=None):
        p = etree.SubElement(self.body, W + "p")
        ppr = etree.SubElement(p, W + "pPr")
        if style:
            ps = etree.SubElement(ppr, W + "pStyle")
            ps.set(W + "val", style)
        sp = etree.SubElement(ppr, W + "spacing")
        sp.set(W + "before", str(space_before))
        sp.set(W + "after", str(space_after))
        sp.set(W + "line", "276")
        sp.set(W + "lineRule", "auto")
        if indent_left > 0:
            ind = etree.SubElement(ppr, W + "ind")
            ind.set(W + "left", str(indent_left))
        if align:
            jc = etree.SubElement(ppr, W + "jc")
            jc.set(W + "val", align)

        container = p
        if wrap_rev in ("ins", "del"):
            rev = etree.SubElement(p, W + wrap_rev)
            rev.set(W + "id", self.next_rev())
            rev.set(W + "author", AUTHOR)
            rev.set(W + "date", DATE_ISO)
            container = rev

        if text:
            for seg, b, it, sp_flag, cd in parse_inline_runs(text):
                self._append_run(container, seg, bold=b, italic=(it or italic_all),
                                 sup=sp_flag, code=cd, size_hp=size_hp, color=color,
                                 is_del=(wrap_rev == "del"))
        return p

    def add_diff_paragraph(self, old_text, new_text, style=None, space_before=0, space_after=120, indent_left=0):
        """Word-level tracked-changes paragraph with genuine OOXML <w:ins> and <w:del>."""
        p = etree.SubElement(self.body, W + "p")
        ppr = etree.SubElement(p, W + "pPr")
        if style:
            ps = etree.SubElement(ppr, W + "pStyle")
            ps.set(W + "val", style)
        sp = etree.SubElement(ppr, W + "spacing")
        sp.set(W + "before", str(space_before))
        sp.set(W + "after", str(space_after))
        sp.set(W + "line", "276")
        sp.set(W + "lineRule", "auto")
        if indent_left > 0:
            ind = etree.SubElement(ppr, W + "ind")
            ind.set(W + "left", str(indent_left))

        old_toks = re.findall(r"\S+\s*", old_text)
        new_toks = re.findall(r"\S+\s*", new_text)
        sm = difflib.SequenceMatcher(None, old_toks, new_toks, autojunk=False)
        for tag, i1, i2, j1, j2 in sm.get_opcodes():
            if tag == "equal":
                chunk = "".join(new_toks[j1:j2])
                if chunk:
                    self._append_run(p, chunk)
            elif tag in ("delete", "replace"):
                del_chunk = "".join(old_toks[i1:i2])
                if del_chunk:
                    d_el = etree.SubElement(p, W + "del")
                    d_el.set(W + "id", self.next_rev())
                    d_el.set(W + "author", AUTHOR)
                    d_el.set(W + "date", DATE_ISO)
                    self._append_run(d_el, del_chunk, is_del=True)
                if tag == "replace":
                    ins_chunk = "".join(new_toks[j1:j2])
                    if ins_chunk:
                        i_el = etree.SubElement(p, W + "ins")
                        i_el.set(W + "id", self.next_rev())
                        i_el.set(W + "author", AUTHOR)
                        i_el.set(W + "date", DATE_ISO)
                        self._append_run(i_el, ins_chunk)
            elif tag == "insert":
                ins_chunk = "".join(new_toks[j1:j2])
                if ins_chunk:
                    i_el = etree.SubElement(p, W + "ins")
                    i_el.set(W + "id", self.next_rev())
                    i_el.set(W + "author", AUTHOR)
                    i_el.set(W + "date", DATE_ISO)
                    self._append_run(i_el, ins_chunk)
        return p

    def add_table(self, headers, rows, wrap_rev=None):
        tbl = etree.SubElement(self.body, W + "tbl")
        tblPr = etree.SubElement(tbl, W + "tblPr")
        tblW = etree.SubElement(tblPr, W + "tblW")
        tblW.set(W + "w", "9360")
        tblW.set(W + "type", "dxa")
        borders = etree.SubElement(tblPr, W + "tblBorders")
        for bname, col, sz in (("top", "1B4F8A", "8"), ("bottom", "1B4F8A", "8"),
                               ("insideH", "D9E2EC", "4"), ("left", "none", "0"),
                               ("right", "none", "0"), ("insideV", "none", "0")):
            b = etree.SubElement(borders, W + bname)
            b.set(W + "val", "none" if col == "none" else "single")
            if col != "none":
                b.set(W + "sz", sz)
                b.set(W + "color", col)
        cellMar = etree.SubElement(tblPr, W + "tblCellMar")
        for mname, val in (("top", "70"), ("bottom", "70"), ("left", "100"), ("right", "100")):
            m = etree.SubElement(cellMar, W + mname)
            m.set(W + "w", val)
            m.set(W + "type", "dxa")

        all_rows = [headers] + rows
        for r_idx, row in enumerate(all_rows):
            tr = etree.SubElement(tbl, W + "tr")
            if r_idx == 0:
                trPr = etree.SubElement(tr, W + "trPr")
                etree.SubElement(trPr, W + "tblHeader")
            for c_idx, cell_txt in enumerate(row):
                tc = etree.SubElement(tr, W + "tc")
                tcPr = etree.SubElement(tc, W + "tcPr")
                if r_idx == 0:
                    shd = etree.SubElement(tcPr, W + "shd")
                    shd.set(W + "val", "clear")
                    shd.set(W + "fill", "EEF3F9")
                elif r_idx % 2 == 0:
                    shd = etree.SubElement(tcPr, W + "shd")
                    shd.set(W + "val", "clear")
                    shd.set(W + "fill", "FAFBFD")
                p = etree.SubElement(tc, W + "p")
                ppr = etree.SubElement(p, W + "pPr")
                sp = etree.SubElement(ppr, W + "spacing")
                sp.set(W + "before", "20")
                sp.set(W + "after", "20")
                container = p
                if wrap_rev in ("ins", "del"):
                    rev = etree.SubElement(p, W + wrap_rev)
                    rev.set(W + "id", self.next_rev())
                    rev.set(W + "author", AUTHOR)
                    rev.set(W + "date", DATE_ISO)
                    container = rev
                for seg, b, it, sp_flag, cd in parse_inline_runs(cell_txt):
                    self._append_run(container, seg, bold=(b or r_idx == 0), italic=it,
                                     sup=sp_flag, code=cd, size_hp=18,
                                     color="153E6C" if r_idx == 0 else None,
                                     is_del=(wrap_rev == "del"))
        # Blank spacer paragraph after table
        self.add_paragraph("", space_before=0, space_after=80)

    def add_image(self, img_path, caption, max_width_in=6.3, wrap_rev=None):
        with Image.open(img_path) as im:
            w_px, h_px = im.size
        cx = int(max_width_in * 914400)
        cy = int(cx * (h_px / float(w_px)))
        rid = "rIdImg%d" % self.img_id
        img_num = self.img_id
        self.img_id += 1
        fname = "media/image%d.png" % img_num
        with open(img_path, "rb") as fh:
            self.images.append((rid, fname, fh.read()))

        p = etree.SubElement(self.body, W + "p")
        ppr = etree.SubElement(p, W + "pPr")
        jc = etree.SubElement(ppr, W + "jc")
        jc.set(W + "val", "center")
        sp = etree.SubElement(ppr, W + "spacing")
        sp.set(W + "before", "160")
        sp.set(W + "after", "60")

        container = p
        if wrap_rev == "ins":
            rev = etree.SubElement(p, W + "ins")
            rev.set(W + "id", self.next_rev())
            rev.set(W + "author", AUTHOR)
            rev.set(W + "date", DATE_ISO)
            container = rev

        run = etree.SubElement(container, W + "r")
        drawing = etree.SubElement(run, W + "drawing")
        inline = etree.SubElement(drawing, WP + "inline", distT="0", distB="0", distL="0", distR="0")
        etree.SubElement(inline, WP + "extent", cx=str(cx), cy=str(cy))
        etree.SubElement(inline, WP + "effectExtent", l="0", t="0", r="0", b="0")
        etree.SubElement(inline, WP + "docPr", id=str(img_num), name="Figure %d" % img_num)
        cNv = etree.SubElement(inline, WP + "cNvGraphicFramePr")
        etree.SubElement(cNv, A + "graphicFrameLocks", noChangeAspect="1")
        graphic = etree.SubElement(inline, A + "graphic")
        gdata = etree.SubElement(graphic, A + "graphicData", uri=PIC_NS)
        pic = etree.SubElement(gdata, PIC + "pic")
        nvPicPr = etree.SubElement(pic, PIC + "nvPicPr")
        etree.SubElement(nvPicPr, PIC + "cNvPr", id=str(img_num), name=os.path.basename(img_path))
        etree.SubElement(nvPicPr, PIC + "cNvPicPr")
        blipFill = etree.SubElement(pic, PIC + "blipFill")
        blip = etree.SubElement(blipFill, A + "blip")
        blip.set(R + "embed", rid)
        stretch = etree.SubElement(blipFill, A + "stretch")
        etree.SubElement(stretch, A + "fillRect")
        spPr = etree.SubElement(pic, PIC + "spPr")
        xfrm = etree.SubElement(spPr, A + "xfrm")
        etree.SubElement(xfrm, A + "off", x="0", y="0")
        etree.SubElement(xfrm, A + "ext", cx=str(cx), cy=str(cy))
        prst = etree.SubElement(spPr, A + "prstGeom", prst="rect")
        etree.SubElement(prst, A + "avLst")

        self.add_paragraph(caption, italic_all=True, size_hp=19, color="444444",
                           space_before=40, space_after=180, wrap_rev=wrap_rev)

    def save(self, out_path):
        # Page layout: Letter / A4-friendly 1 inch margins
        sectPr = etree.SubElement(self.body, W + "sectPr")
        pgSz = etree.SubElement(sectPr, W + "pgSz")
        pgSz.set(W + "w", "11906")
        pgSz.set(W + "h", "16838")
        pgMar = etree.SubElement(sectPr, W + "pgMar")
        for m in ("top", "right", "bottom", "left"):
            pgMar.set(W + m, "1260")

        styles_xml = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:styles xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">
  <w:docDefaults>
    <w:rPrDefault><w:rPr>
      <w:rFonts w:ascii="Calibri" w:hAnsi="Calibri" w:cs="Calibri"/>
      <w:sz w:val="21"/><w:szCs w:val="21"/><w:color w:val="1F2428"/>
    </w:rPr></w:rPrDefault>
  </w:docDefaults>
  <w:style w:type="paragraph" w:default="1" w:styleId="Normal">
    <w:name w:val="Normal"/>
  </w:style>
  <w:style w:type="paragraph" w:styleId="Title">
    <w:name w:val="Title"/><w:basedOn w:val="Normal"/>
    <w:rPr><w:b/><w:sz w:val="32"/><w:szCs w:val="32"/><w:color w:val="153E6C"/></w:rPr>
  </w:style>
  <w:style w:type="paragraph" w:styleId="Heading1">
    <w:name w:val="heading 1"/><w:basedOn w:val="Normal"/>
    <w:pPr><w:keepNext/><w:pBdr><w:bottom w:val="single" w:sz="8" w:space="4" w:color="257DE0"/></w:pBdr></w:pPr>
    <w:rPr><w:b/><w:sz w:val="26"/><w:szCs w:val="26"/><w:color w:val="153E6C"/></w:rPr>
  </w:style>
  <w:style w:type="paragraph" w:styleId="Heading2">
    <w:name w:val="heading 2"/><w:basedOn w:val="Normal"/>
    <w:pPr><w:keepNext/></w:pPr>
    <w:rPr><w:b/><w:sz w:val="23"/><w:szCs w:val="23"/><w:color w:val="1B4F8A"/></w:rPr>
  </w:style>
  <w:style w:type="paragraph" w:styleId="Heading3">
    <w:name w:val="heading 3"/><w:basedOn w:val="Normal"/>
    <w:pPr><w:keepNext/></w:pPr>
    <w:rPr><w:b/><w:sz w:val="21"/><w:szCs w:val="21"/><w:color w:val="2F4F4F"/></w:rPr>
  </w:style>
</w:styles>"""

        track_tag = "<w:trackRevisions/>" if self.track_revisions else ""
        settings_xml = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:settings xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">
  %s
  <w:defaultTabStop w:val="720"/>
</w:settings>""" % track_tag

        content_types = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Default Extension="png" ContentType="image/png"/>
  <Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>
  <Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>
  <Override PartName="/word/settings.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.settings+xml"/>
</Types>"""

        root_rels = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>
</Relationships>"""

        doc_rels_items = [
            '<Relationship Id="rIdStyles" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>',
            '<Relationship Id="rIdSettings" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/settings" Target="settings.xml"/>',
        ]
        for rid, fname, _ in self.images:
            doc_rels_items.append(
                '<Relationship Id="%s" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="%s"/>' % (rid, fname)
            )
        doc_rels = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
                    '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">\n  '
                    + "\n  ".join(doc_rels_items) + "\n</Relationships>")

        doc_bytes = etree.tostring(self.doc, xml_declaration=True, encoding="UTF-8", standalone=True)
        with zipfile.ZipFile(out_path, "w", zipfile.ZIP_DEFLATED) as z:
            z.writestr("[Content_Types].xml", content_types)
            z.writestr("_rels/.rels", root_rels)
            z.writestr("word/_rels/document.xml.rels", doc_rels)
            z.writestr("word/styles.xml", styles_xml)
            z.writestr("word/settings.xml", settings_xml)
            z.writestr("word/document.xml", doc_bytes)
            for _, fname, data in self.images:
                z.writestr("word/" + fname, data)
        # Sanity validate all XML parts inside the generated docx
        with zipfile.ZipFile(out_path, "r") as z:
            for name in z.namelist():
                if name.endswith(".xml") or name.endswith(".rels"):
                    etree.fromstring(z.read(name))
        print("Wrote & validated", out_path, "(%.2f MB)" % (os.path.getsize(out_path) / 1e6))


def parse_md_blocks(md_text):
    """Parse markdown into typed blocks: h1, h2, h3, h4, p, ul, ol, table, img, hr."""
    lines = md_text.splitlines()
    blocks = []
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if not s:
            i += 1; continue
        if s == "---":
            blocks.append(("hr", "")); i += 1; continue
        m_img = re.match(r"!\[(.*?)\]\(figures/([^)]+)\)", s)
        if m_img:
            blocks.append(("img", (m_img.group(2), m_img.group(1)))); i += 1; continue
        if s.startswith("|") and i + 1 < len(lines) and lines[i + 1].strip().startswith("|---"):
            hdr = [c.strip() for c in s.strip("|").split("|")]
            i += 2
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
                i += 1
            blocks.append(("table", (hdr, rows))); continue
        if s.startswith("# "):
            blocks.append(("h1", s[2:])); i += 1; continue
        if s.startswith("## "):
            blocks.append(("h2", s[3:])); i += 1; continue
        if s.startswith("### "):
            blocks.append(("h3", s[4:])); i += 1; continue
        if s.startswith("#### "):
            blocks.append(("h4", s[5:])); i += 1; continue
        if s.startswith("- "):
            blocks.append(("ul", s[2:])); i += 1; continue
        m_ol = re.match(r"^(\d+)\.\s+(.*)$", s)
        if m_ol:
            blocks.append(("ol", (m_ol.group(1), m_ol.group(2)))); i += 1; continue
        blocks.append(("p", s)); i += 1
    return blocks


def build_clean_docx(rev_blocks):
    doc = DocxBuilder(track_revisions=False)
    for btype, payload in rev_blocks:
        if btype == "hr":
            continue
        elif btype == "h1":
            doc.add_paragraph(payload, style="Title", space_before=0, space_after=160)
        elif btype == "h2":
            doc.add_paragraph(payload, style="Heading1", space_before=240, space_after=100)
        elif btype == "h3":
            doc.add_paragraph(payload, style="Heading2", space_before=180, space_after=80)
        elif btype == "h4":
            doc.add_paragraph(payload, style="Heading3", space_before=140, space_after=60)
        elif btype == "ul":
            doc.add_paragraph("\u2022  " + payload, indent_left=360, space_before=20, space_after=60)
        elif btype == "ol":
            num, txt = payload
            doc.add_paragraph("%s.  %s" % (num, txt), indent_left=360, space_before=20, space_after=60)
        elif btype == "table":
            hdr, rows = payload
            doc.add_table(hdr, rows)
        elif btype == "img":
            fn, cap = payload
            doc.add_image(os.path.join(FIG_DIR, fn), cap)
        elif btype == "p":
            doc.add_paragraph(payload, space_before=0, space_after=110)
    doc.save(OUT_CLEAN)


def extract_v6_sections(v6_text):
    """Extract clean prose paragraphs by major section from v6 markdown (skipping journal-list notes and raw tables)."""
    sections = {}
    cur = "HEADER"
    sections[cur] = []
    skip_journal = False
    for raw in v6_text.splitlines():
        s = raw.strip()
        if not s or s.startswith("|"):
            continue
        if s.startswith("PROPOSTES REVISTES"):
            skip_journal = True
            continue
        if s.startswith("## "):
            skip_journal = False
            cur = s[3:].strip().upper()
            sections.setdefault(cur, [])
            continue
        if skip_journal:
            continue
        # Strip inline review brackets from v6 drafts only when comparing? Keep them so Track Changes shows they were cleaned!
        sections[cur].append(s)
    return sections


def split_rev_sections(rev_blocks):
    """Group revised blocks by major ## section."""
    order = ["HEADER"]
    secs = {"HEADER": []}
    cur = "HEADER"
    for b in rev_blocks:
        if b[0] == "h2":
            cur = b[1].strip().upper()
            if cur not in secs:
                order.append(cur)
                secs[cur] = []
        else:
            secs[cur].append(b)
    return order, secs


def build_tracked_docx(v6_text, rev_blocks):
    v6_secs = extract_v6_sections(v6_text)
    rev_order, rev_secs = split_rev_sections(rev_blocks)

    doc = DocxBuilder(track_revisions=True)
    # Brief reviewer note at top (not tracked, plain guidance)
    doc.add_paragraph(
        "TRACKED CHANGES MANUSCRIPT: 2D-spectrum revision (two varimax axes) "
        "vs. v8 three-gradient revision with timing analyses. Open in Microsoft Word or LibreOffice with "
        "'All Markup' enabled to review, accept, or reject individual insertions and deletions.",
        italic_all=True, size_hp=18, color="1B4F8A", space_before=0, space_after=160
    )

    # Map revised major section -> matching v6 section key
    sec_map = {
        "HEADER": "HEADER",
        "ABSTRACT": "ABSTRACT",
        "BACKGROUND": "BACKGROUND",
        "METHODS": "METHODS",
        "RESULTS": "RESULTS",
        "DISCUSSION": "DISCUSSION",
        "CONCLUSIONS": "CONCLUSIONS",
        "DECLARATIONS": "DECLARATIONS",
        "KEY REFERENCES": None,
    }

    for sec in rev_order:
        if sec != "HEADER":
            doc.add_paragraph(sec, style="Heading1", space_before=240, space_after=100)

        v6_key = sec_map.get(sec)
        v6_paras = v6_secs.get(v6_key, []) if v6_key else []
        # For DISCUSSION, also merge v6's "STRENGTHS AND LIMITATIONS" so strengths/limitations diff cleanly!
        if sec == "DISCUSSION" and "STRENGTHS AND LIMITATIONS" in v6_secs:
            v6_paras = v6_paras + v6_secs["STRENGTHS AND LIMITATIONS"]

        blocks = rev_secs[sec]

        # Special clean diff for HEADER (Title + Authors)
        if sec == "HEADER":
            v6_title = v6_paras[0] if v6_paras else ""
            for btype, payload in blocks:
                if btype == "h1":
                    doc.add_diff_paragraph(v6_title, strip_md_to_plain(payload), style="Title", space_after=160)
                elif btype == "p":
                    doc.add_paragraph(payload, space_after=80)
            continue

        # Collect plain prose paragraphs of revised section to align best-matching v6 paragraphs
        used_v6 = set()
        for btype, payload in blocks:
            if btype == "hr":
                continue
            elif btype in ("h3", "h4"):
                st = "Heading2" if btype == "h3" else "Heading3"
                doc.add_paragraph(payload, style=st, space_before=160, space_after=70, wrap_rev="ins")
            elif btype == "table":
                hdr, rows = payload
                doc.add_table(hdr, rows, wrap_rev="ins")
            elif btype == "img":
                fn, cap = payload
                doc.add_image(os.path.join(FIG_DIR, fn), cap, wrap_rev="ins")
            elif btype in ("p", "ul", "ol"):
                rev_plain = strip_md_to_plain(payload[1] if btype == "ol" else payload)
                prefix = "\u2022  " if btype == "ul" else (("%s.  " % payload[0]) if btype == "ol" else "")
                ind = 360 if btype in ("ul", "ol") else 0

                # Find best unused v6 paragraph with meaningful word overlap (>= 0.28 similarity)
                best_idx, best_sim = None, 0.0
                for idx, vp in enumerate(v6_paras):
                    if idx in used_v6 or len(vp) < 35:
                        continue
                    sim = difflib.SequenceMatcher(None, vp.lower().split(), rev_plain.lower().split()).ratio()
                    if sim > best_sim:
                        best_sim, best_idx = sim, idx

                if best_idx is not None and best_sim >= 0.24:
                    used_v6.add(best_idx)
                    doc.add_diff_paragraph(v6_paras[best_idx], prefix + rev_plain, indent_left=ind, space_after=100)
                else:
                    doc.add_paragraph(prefix + (payload[1] if btype == "ol" else payload),
                                      indent_left=ind, space_after=100, wrap_rev="ins")

        # Append any substantive v6 paragraphs from this section that were deleted/replaced
        # (e.g., K-means cluster results, pairwise LR forest plot, within-cluster stepwise, LDA)
        leftover = [v6_paras[i] for i in range(len(v6_paras)) if i not in used_v6 and len(v6_paras[i]) >= 60]
        if leftover and sec in ("ABSTRACT", "BACKGROUND", "METHODS", "RESULTS", "DISCUSSION", "CONCLUSIONS"):
            doc.add_paragraph(
                "[Replaced / removed 2D-version %s paragraphs — shown as tracked deletions below]" % sec.title(),
                italic_all=True, size_hp=18, color="8B0000", space_before=120, space_after=40
            )
            for lp in leftover:
                doc.add_paragraph(lp, space_after=80, wrap_rev="del")

    doc.save(OUT_TRACK)


def main():
    with open(REV_MD, "r", encoding="utf-8") as fh:
        rev_text = fh.read()
    with open(V6_MD, "r", encoding="utf-8") as fh:
        v6_text = fh.read()
    rev_blocks = parse_md_blocks(rev_text)
    build_clean_docx(rev_blocks)
    build_tracked_docx(v6_text, rev_blocks)


if __name__ == "__main__":
    main()
