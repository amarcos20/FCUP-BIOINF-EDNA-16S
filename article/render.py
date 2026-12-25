"""Gera o artigo em DOCX (python-docx) e em PDF (reportlab) a partir do mesmo conteúdo (content.py).
Layout do template TP2 de SGM: cabeçalho com logótipo e imagem, resumo em caixa cinzenta, corpo a duas colunas."""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import content as C

HERE = Path(__file__).parent
BLUE = "4472C4"
GREY = "E7E6E6"
RUNNING = "Microbiomas do solo por 16S nanopore (FCUP, 2026)"


def tokens(text):
    """Divide texto com marcas *itálico*, **negrito**, ^sup^ em (texto, estilo)."""
    out = []
    for part in re.split(r"(\*\*.+?\*\*|\*.+?\*|\^.+?\^)", text):
        if not part:
            continue
        if part.startswith("**"):
            out.append((part[2:-2], "b"))
        elif part.startswith("*"):
            out.append((part[1:-1], "i"))
        elif part.startswith("^"):
            out.append((part[1:-1], "s"))
        else:
            out.append((part, ""))
    return out


# ------------------------------------------------------------------------------------------ DOCX
def build_docx(path):
    from docx import Document
    from docx.enum.table import WD_TABLE_ALIGNMENT
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Cm, Pt, RGBColor

    doc = Document()
    sec = doc.sections[0]
    sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    sec.left_margin = sec.right_margin = Cm(1.8)
    sec.top_margin, sec.bottom_margin = Cm(1.8), Cm(1.8)
    st = doc.styles["Normal"]
    st.font.name = "Times New Roman"
    st.font.size = Pt(9)
    st.element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
    st.paragraph_format.space_after = Pt(4)
    st.paragraph_format.line_spacing = 1.0

    def run(p, text, style="", size=None, color=None, font=None):
        r = p.add_run(text)
        if style == "b":
            r.bold = True
        if style == "i":
            r.italic = True
        if style == "s":
            r.font.superscript = True
        if size:
            r.font.size = Pt(size)
        if color:
            r.font.color.rgb = RGBColor.from_string(color)
        if font:
            r.font.name = font
        return r

    def para(text, align="j", style_size=None, space_after=4, keep_next=False, first=None, font=None, color=None):
        p = doc.add_paragraph()
        p.alignment = {"j": WD_ALIGN_PARAGRAPH.JUSTIFY, "l": WD_ALIGN_PARAGRAPH.LEFT, "c": WD_ALIGN_PARAGRAPH.CENTER}[align]
        p.paragraph_format.space_after = Pt(space_after)
        p.paragraph_format.keep_with_next = keep_next
        for t, s in tokens(text):
            run(p, t, s, style_size, color, font)
        return p

    def heading(text, level):
        p = doc.add_paragraph()
        p.paragraph_format.keep_with_next = True
        p.paragraph_format.space_before = Pt(8 if level == 1 else 4)
        p.paragraph_format.space_after = Pt(3)
        if level == 1:
            run(p, text, "", 12, BLUE, "Open Sans")
        else:
            run(p, text, "b", 8.5, "595959", "Open Sans")
        return p

    def shade(cell, fill):
        tcPr = cell._tc.get_or_add_tcPr()
        sh = OxmlElement("w:shd")
        sh.set(qn("w:val"), "clear")
        sh.set(qn("w:color"), "auto")
        sh.set(qn("w:fill"), fill)
        tcPr.append(sh)

    def set_cols(section, n, space=Cm(0.7)):
        sectPr = section._sectPr
        for old in sectPr.findall(qn("w:cols")):
            sectPr.remove(old)
        cols = OxmlElement("w:cols")
        cols.set(qn("w:num"), str(n))
        cols.set(qn("w:space"), str(int(space.twips)))
        # ordem do esquema: ... pgMar, ..., cols, formProt, vAlign, noEndnote, titlePg, ..., docGrid
        after = [qn(f"w:{t}") for t in ("formProt", "vAlign", "noEndnote", "titlePg", "textDirection", "bidi", "rtlGutter", "docGrid")]
        nxt = next((c for c in sectPr if c.tag in after), None)
        if nxt is not None:
            nxt.addprevious(cols)
        else:
            sectPr.append(cols)

    def borders(table, top=True, mid=True, bottom=True):
        tbl = table._tbl
        tblPr = tbl.tblPr
        b = OxmlElement("w:tblBorders")
        for edge, on in (("top", top), ("bottom", bottom)):
            e = OxmlElement(f"w:{edge}")
            e.set(qn("w:val"), "single" if on else "nil")
            e.set(qn("w:sz"), "8")
            e.set(qn("w:color"), "000000")
            b.append(e)
        tblPr.append(b)

    # ---- cabeçalho de página (a partir da pág. 2) e rodapé
    sec.different_first_page_header_footer = True
    hp = sec.header.paragraphs[0]
    hp.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run(hp, "Sequenciação de Genomas e Metagenomas | Relatório 2026", "", 10, "404040", "Open Sans")
    for foot in (sec.footer, sec.first_page_footer):
        fp = foot.paragraphs[0]
        fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
        run(fp, "- ", "", 8)
        r = fp.add_run()
        for tag, txt in (("begin", None), (None, "PAGE"), ("end", None)):
            if tag:
                e = OxmlElement("w:fldChar")
                e.set(qn("w:fldCharType"), tag)
            else:
                e = OxmlElement("w:instrText")
                e.text = txt
            r._r.append(e)
        run(fp, " -", "", 8)
        fp2 = foot.add_paragraph()
        run(fp2, f"{C.SHORT_AUTHORS} (2026) · {RUNNING}", "i", 7.5, "7F7F7F", "Avenir LT Pro")

    # ---- primeira secção (1 coluna): logótipo e banner lado a lado, autores, resumo
    hdr_tbl = doc.add_table(rows=1, cols=2)
    hdr_tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    borders(hdr_tbl, top=False, mid=False, bottom=False)
    c0, c1 = hdr_tbl.rows[0].cells[0], hdr_tbl.rows[0].cells[1]
    c0.width, c1.width = Cm(7.4), Cm(10.0)
    p0 = c0.paragraphs[0]
    p0.paragraph_format.space_after = Pt(0)
    p0.add_run().add_picture(str(HERE / "assets/tpl-000.png"), width=Cm(4.2))
    p1 = c1.paragraphs[0]
    p1.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    p1.paragraph_format.space_after = Pt(0)
    p1.add_run().add_picture(str(HERE / "assets/tpl-001.png"), width=Cm(8.6))
    tp = doc.add_paragraph()
    tp.paragraph_format.space_before = Pt(6)
    tp.paragraph_format.space_after = Pt(4)
    run(tp, C.TITLE, "b", 14, None, "Open Sans")
    para(C.AUTHORS if "^" in C.AUTHORS else f"{C.AUTHORS}^a^", "l", 9.5, 0)
    for line in C.AFFILIATIONS:
        p = para(line, "l", 7, 0, color="7F7F7F")
    doc.add_paragraph().paragraph_format.space_after = Pt(2)
    t = doc.add_table(rows=1, cols=1)
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    c = t.rows[0].cells[0]
    shade(c, GREY)
    c.paragraphs[0].paragraph_format.space_after = Pt(2)
    run(c.paragraphs[0], "Resumo", "", 12, BLUE, "Open Sans")
    p = c.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    for tx, s in tokens(C.ABSTRACT):
        run(p, tx, s, 9, None, "Open Sans")
    p = c.add_paragraph()
    run(p, "Palavras-chave: ", "b", 8.5, None, "Open Sans")
    run(p, C.KEYWORDS, "", 8.5, None, "Open Sans")

    # ---- corpo a duas colunas
    from docx.enum.section import WD_SECTION
    body = doc.add_section(WD_SECTION.CONTINUOUS)
    set_cols(body, 2)
    n_fig = n_tab = 0

    def add_fig(path, caption, width_cm=8.3):
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.keep_with_next = True
        p.paragraph_format.space_after = Pt(2)
        p.add_run().add_picture(str(HERE.parent / path), width=Cm(width_cm))
        para(caption, "j", 8, 6)

    def add_table(caption, header, rows, foot=None, widths=None, fs=7.5, center_all=False):
        from docx.enum.table import WD_ALIGN_VERTICAL
        para(caption, "j", 8, 2, keep_next=True)
        t = doc.add_table(rows=1 + len(rows), cols=len(header))
        t.alignment = WD_TABLE_ALIGNMENT.CENTER
        borders(t)
        colw_cm = 8.2
        fs = 6.0 if len(header) >= 7 else 6.5
        t.autofit = False
        tblPr = t._tbl.tblPr
        for tag in ("w:tblW", "w:tblLayout", "w:tblCellMar"):
            for old in tblPr.findall(qn(tag)):
                tblPr.remove(old)
        tblW = OxmlElement("w:tblW")
        tblW.set(qn("w:w"), str(int(Cm(colw_cm).twips)))
        tblW.set(qn("w:type"), "dxa")
        tblPr.append(tblW)
        tblLayout = OxmlElement("w:tblLayout")
        tblLayout.set(qn("w:type"), "fixed")
        tblPr.append(tblLayout)
        tblCellMar = OxmlElement("w:tblCellMar")
        for side, val in (("top", 20), ("bottom", 20), ("left", 24), ("right", 24)):
            m = OxmlElement(f"w:{side}")
            m.set(qn("w:w"), str(val))
            m.set(qn("w:type"), "dxa")
            tblCellMar.append(m)
        tblPr.append(tblCellMar)
        # Evita linhas isoladas no fim das colunas; repete o cabeçalho quando a
        # tabela ocupar mais do que uma coluna de texto.
        tblHeader = OxmlElement("w:tblHeader")
        tblHeader.set(qn("w:val"), "true")
        t.rows[0]._tr.get_or_add_trPr().append(tblHeader)
        for row in t.rows:
            trPr = row._tr.get_or_add_trPr()
            cantSplit = OxmlElement("w:cantSplit")
            trPr.append(cantSplit)
        for j, h in enumerate(header):
            cell = t.rows[0].cells[j]
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            cell.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER
            cell.paragraphs[0].paragraph_format.space_after = Pt(0)
            for tx, s in tokens(h):
                run(cell.paragraphs[0], tx, "b" if s != "i" else "bi", fs, None, "Open Sans")
        for i, r in enumerate(rows):
            for j, v in enumerate(r):
                txt = str(v)
                is_long = (not center_all) and len(txt) > 14 and any(c.isalpha() for c in txt)
                cell = t.rows[i + 1].cells[j]
                if i % 2 == 1:
                    shade(cell, "F5F5F5")
                cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
                cell.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.LEFT if is_long else WD_ALIGN_PARAGRAPH.CENTER
                cell.paragraphs[0].paragraph_format.space_after = Pt(0)
                for tx, s in tokens(txt):
                    run(cell.paragraphs[0], tx, s, fs, None, "Open Sans")
        # linha por baixo do cabeçalho
        for cell in t.rows[0].cells:
            tcPr = cell._tc.get_or_add_tcPr()
            b = OxmlElement("w:tcBorders")
            e = OxmlElement("w:bottom")
            e.set(qn("w:val"), "single")
            e.set(qn("w:sz"), "6")
            e.set(qn("w:color"), "000000")
            b.append(e)
            tcPr.append(b)
        scaled_w = [w * (colw_cm / sum(widths)) for w in widths] if widths else [colw_cm / len(header)] * len(header)
        tblGrid = t._tbl.tblGrid
        for old in list(tblGrid):
            tblGrid.remove(old)
        for w in scaled_w:
            gc = OxmlElement("w:gridCol")
            gc.set(qn("w:w"), str(int(Cm(w).twips)))
            tblGrid.append(gc)
        for row in t.rows:
            for j, w in enumerate(scaled_w):
                row.cells[j].width = Cm(w)
                tcPr = row.cells[j]._tc.get_or_add_tcPr()
                for old in tcPr.findall(qn("w:tcW")):
                    tcPr.remove(old)
                tcW = OxmlElement("w:tcW")
                tcW.set(qn("w:w"), str(int(Cm(w).twips)))
                tcW.set(qn("w:type"), "dxa")
                tcPr.append(tcW)
        if foot:
            para(foot, "j", 7, 6)
        else:
            doc.add_paragraph().paragraph_format.space_after = Pt(2)

    WIDE_FIGS = set()
    for blk in C.BLOCKS:
        kind = blk[0]
        if kind == "h1":
            heading(blk[1], 1)
        elif kind == "h2":
            heading(blk[1], 2)
        elif kind == "p":
            para(blk[1])
        elif kind == "fig":
            n_fig += 1
            if blk[1] in WIDE_FIGS:
                s_wide = doc.add_section(WD_SECTION.CONTINUOUS)
                set_cols(s_wide, 1)
                add_fig(blk[1], f"**Figura {n_fig}** – {blk[2]}", width_cm=16.8)
                s_two = doc.add_section(WD_SECTION.CONTINUOUS)
                set_cols(s_two, 2)
            else:
                add_fig(blk[1], f"**Figura {n_fig}** – {blk[2]}")
        elif kind == "table":
            n_tab += 1
            add_table(f"**Tabela {n_tab}** – {blk[1]}", blk[2], blk[3], blk[4] if len(blk) > 4 else None,
                      blk[5] if len(blk) > 5 else None,
                      7.0, center_all=(n_tab < 7))  # tamanho de letra igual em todas as tabelas
        elif kind == "refs":
            for i, r in enumerate(C.REFERENCES, 1):
                p = para(f"{i}. {r}", "l", 8, 2)
                p.paragraph_format.left_indent = Cm(0.45)
                p.paragraph_format.first_line_indent = Cm(-0.45)
    doc.save(path)


# ------------------------------------------------------------------------------------------ PDF
def build_pdf(path):
    from reportlab.lib import colors
    from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY, TA_LEFT
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.units import cm
    from reportlab.platypus import (BaseDocTemplate, Frame, FrameBreak, Image, KeepTogether, NextPageTemplate,
                                    PageBreak, PageTemplate, Paragraph, Spacer, Table, TableStyle)

    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    lin_dir = Path("/usr/share/fonts/truetype/msttcorefonts")
    if lin_dir.exists():
        fonts = (("TNR", "Times_New_Roman.ttf"), ("TNR-B", "Times_New_Roman_Bold.ttf"), ("TNR-I", "Times_New_Roman_Italic.ttf"),
                 ("TNR-BI", "Times_New_Roman_Bold_Italic.ttf"), ("AR", "Arial.ttf"), ("AR-B", "Arial_Bold.ttf"),
                 ("AR-I", "Arial_Italic.ttf"), ("AR-BI", "Arial_Bold_Italic.ttf"))
        fd = str(lin_dir) + "/"
    else:
        fonts = (("TNR", "times.ttf"), ("TNR-B", "timesbd.ttf"), ("TNR-I", "timesi.ttf"), ("TNR-BI", "timesbi.ttf"),
                 ("AR", "arial.ttf"), ("AR-B", "arialbd.ttf"), ("AR-I", "ariali.ttf"), ("AR-BI", "arialbi.ttf"))
        fd = "C:/Windows/Fonts/"
    for nm, fn in fonts:
        pdfmetrics.registerFont(TTFont(nm, fd + fn))
    pdfmetrics.registerFontFamily("TNR", normal="TNR", bold="TNR-B", italic="TNR-I", boldItalic="TNR-BI")
    pdfmetrics.registerFontFamily("AR", normal="AR", bold="AR-B", italic="AR-I", boldItalic="AR-BI")
    W, H = A4
    M = 1.8 * cm
    gap = 0.7 * cm
    colw = (W - 2 * M - gap) / 2
    blue = colors.HexColor("#" + BLUE)

    def mk(s):
        s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s.replace("&", "&amp;").replace("<", "&lt;"))
        s = re.sub(r"\*(.+?)\*", r"<i>\1</i>", s)
        s = re.sub(r"\^(.+?)\^", r"<super>\1</super>", s)
        return s

    body = ParagraphStyle("body", fontName="TNR", fontSize=9, leading=10.6, alignment=TA_JUSTIFY, spaceAfter=4)
    h1 = ParagraphStyle("h1", fontName="AR", fontSize=12, leading=14, textColor=blue, spaceBefore=7, spaceAfter=3, keepWithNext=1)
    h2 = ParagraphStyle("h2", fontName="AR-B", fontSize=8.3, leading=10, textColor=colors.HexColor("#595959"), spaceBefore=3, spaceAfter=2, keepWithNext=1)
    cap = ParagraphStyle("cap", parent=body, fontName="AR", fontSize=7.4, leading=9, spaceAfter=6)
    capt = ParagraphStyle("capt", parent=cap, spaceAfter=2, keepWithNext=1)
    foot = ParagraphStyle("foot", parent=cap, fontSize=6.6, leading=8)
    ref = ParagraphStyle("ref", parent=body, fontSize=7.8, leading=9.2, alignment=TA_LEFT, leftIndent=11, firstLineIndent=-11, spaceAfter=2)
    au = ParagraphStyle("au", fontName="TNR", fontSize=9.5, leading=11, alignment=TA_LEFT)
    af = ParagraphStyle("af", fontName="TNR-I", fontSize=7, leading=8.5, textColor=colors.HexColor("#7F7F7F"))
    ab = ParagraphStyle("ab", fontName="AR", fontSize=8.6, leading=10.6, alignment=TA_JUSTIFY)
    tc = ParagraphStyle("tc", fontName="AR", fontSize=6.8, leading=8)
    tch = ParagraphStyle("tch", parent=tc, fontName="AR-B")

    def on_page(canv, doc):
        canv.saveState()
        if doc.page > 1:
            canv.setFont("AR", 9.5)
            canv.setFillColor(colors.HexColor("#404040"))
            canv.drawCentredString(W / 2, H - 1.1 * cm, "Sequenciação de Genomas e Metagenomas | Relatório 2026")
            canv.setStrokeColor(colors.HexColor("#808080")); canv.setLineWidth(.4)
            canv.line(W / 2 - 6.5 * cm, H - 1.25 * cm, W / 2 + 6.5 * cm, H - 1.25 * cm)
        canv.setFillColor(colors.black); canv.setFont("AR", 8)
        canv.drawCentredString(W / 2, 1.2 * cm, f"- {doc.page} -")
        canv.setFont("AR-I", 7); canv.setFillColor(colors.HexColor("#7F7F7F"))
        canv.drawString(M, 0.8 * cm, f"{C.SHORT_AUTHORS} (2026) · {RUNNING}")
        canv.restoreState()

    top_h = 11.2 * cm
    f_top = Frame(M, H - M - top_h, W - 2 * M, top_h, id="top", leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)
    first_cols = [Frame(M, M + 0.4 * cm, colw, H - 2 * M - top_h - 0.4 * cm, id="c1", leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0),
                  Frame(M + colw + gap, M + 0.4 * cm, colw, H - 2 * M - top_h - 0.4 * cm, id="c2", leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)]
    later_cols = [Frame(M, M + 0.4 * cm, colw, H - 2 * M - 0.6 * cm, id="l1", leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0),
                  Frame(M + colw + gap, M + 0.4 * cm, colw, H - 2 * M - 0.6 * cm, id="l2", leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)]
    wide_top_h = 9.4 * cm
    wide_frames = [
        Frame(M, H - M - wide_top_h - 0.6 * cm, W - 2 * M, wide_top_h, id="w1", leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0),
        Frame(M, M + 0.4 * cm, colw, H - 2 * M - wide_top_h - 1.0 * cm, id="w2", leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0),
        Frame(M + colw + gap, M + 0.4 * cm, colw, H - 2 * M - wide_top_h - 1.0 * cm, id="w3", leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0),
    ]
    doc = BaseDocTemplate(str(path), pagesize=A4, leftMargin=M, rightMargin=M, topMargin=M, bottomMargin=M,
                          title=C.TITLE, author=C.AUTHORS)
    doc.addPageTemplates([PageTemplate("first", [f_top] + first_cols, onPage=on_page),
                          PageTemplate("later", later_cols, onPage=on_page),
                          PageTemplate("wide", wide_frames, onPage=on_page)])

    st = []
    img_logo = Image(str(HERE / "assets/tpl-000.png"), width=4.2 * cm, height=4.2 * cm * 141 / 356)
    img_banner = Image(str(HERE / "assets/tpl-001.png"), width=8.6 * cm, height=8.6 * cm * 444 / 964)
    hdr_tbl = Table([[img_logo, img_banner]], colWidths=[W - 2 * M - 8.8 * cm, 8.8 * cm])
    hdr_tbl.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "MIDDLE"), ("ALIGN", (1, 0), (1, 0), "RIGHT"),
                                 ("LEFTPADDING", (0, 0), (-1, -1), 0), ("RIGHTPADDING", (0, 0), (-1, -1), 0),
                                 ("TOPPADDING", (0, 0), (-1, -1), 0), ("BOTTOMPADDING", (0, 0), (-1, -1), 0)]))
    st.append(hdr_tbl)
    st.append(Spacer(1, 6))
    st.append(Paragraph(mk(C.TITLE_LINE), ParagraphStyle("tt", parent=au, fontName="TNR-B", fontSize=11, leading=13, spaceAfter=3)))
    st.append(Paragraph(mk(C.AUTHORS if "^" in C.AUTHORS else f"{C.AUTHORS}^a^"), au))
    for line in C.AFFILIATIONS:
        st.append(Paragraph(mk(line), af))
    st.append(Spacer(1, 5))
    abs_tbl = Table([[Paragraph(f'<font color="#{BLUE}" size="12">Resumo</font>', ab)],
                     [Paragraph(mk(C.ABSTRACT), ab)],
                     [Paragraph(f"<b>Palavras-chave:</b> {mk(C.KEYWORDS)}", ab)]], colWidths=[W - 2 * M])
    abs_tbl.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), colors.HexColor("#" + GREY)),
                                 ("LEFTPADDING", (0, 0), (-1, -1), 10), ("RIGHTPADDING", (0, 0), (-1, -1), 10),
                                 ("TOPPADDING", (0, 0), (-1, -1), 3), ("BOTTOMPADDING", (0, 0), (-1, -1), 3)]))
    st.append(abs_tbl)
    st.append(FrameBreak())
    st.append(NextPageTemplate("later"))

    WIDE_FIGS = set()
    n_fig = n_tab = 0
    from PIL import Image as PI
    for blk in C.BLOCKS:
        kind = blk[0]
        if kind == "h1":
            st.append(Paragraph(blk[1], h1))
        elif kind == "h2":
            st.append(Paragraph(blk[1], h2))
        elif kind == "p":
            st.append(Paragraph(mk(blk[1]), body))
        elif kind == "fig":
            n_fig += 1
            p = HERE.parent / blk[1]
            w, h = PI.open(p).size
            if blk[1] in WIDE_FIGS:
                fw = W - 2 * M
                st.append(NextPageTemplate("wide"))
                st.append(PageBreak())
                st.append(KeepTogether([Image(str(p), width=fw, height=fw * h / w), Spacer(1, 2),
                                        Paragraph(mk(f"**Figura {n_fig}** – {blk[2]}"), cap)]))
                st.append(NextPageTemplate("later"))
                st.append(FrameBreak())
            else:
                st.append(KeepTogether([Image(str(p), width=colw, height=colw * h / w), Spacer(1, 2),
                                        Paragraph(mk(f"**Figura {n_fig}** – {blk[2]}"), cap)]))
        elif kind == "table":
            n_tab += 1
            header, rows = blk[2], blk[3]
            table_fs = 7.0  # tamanho de letra igual em todas as tabelas
            table_tc_c = ParagraphStyle(f"tc{n_tab}c", parent=tc, fontSize=table_fs, leading=table_fs + 1.2, alignment=TA_CENTER)
            table_tc_l = ParagraphStyle(f"tc{n_tab}l", parent=tc, fontSize=table_fs, leading=table_fs + 1.2, alignment=TA_LEFT)
            table_tch = ParagraphStyle(f"tch{n_tab}", parent=table_tc_c, fontName="AR-B", alignment=TA_CENTER)
            data = [[Paragraph(mk(h), table_tch) for h in header]] + [
                [Paragraph(mk(str(v)), table_tc_l if (n_tab >= 7 and len(str(v)) > 14 and any(c.isalpha() for c in str(v))) else table_tc_c) for v in r]
                for r in rows
            ]
            widths = blk[5] if len(blk) > 5 and blk[5] else [colw / len(header)] * len(header)
            widths = [w * cm if w < 50 else w for w in widths]
            scale = colw / sum(widths)
            t = Table(data, colWidths=[w * scale for w in widths], repeatRows=1)
            t_style = [
                ("LINEABOVE", (0, 0), (-1, 0), 0.8, colors.black), ("LINEBELOW", (0, 0), (-1, 0), 0.5, colors.black),
                ("LINEBELOW", (0, -1), (-1, -1), 0.8, colors.black), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("LEFTPADDING", (0, 0), (-1, -1), 2), ("RIGHTPADDING", (0, 0), (-1, -1), 2),
                ("TOPPADDING", (0, 0), (-1, -1), 1), ("BOTTOMPADDING", (0, 0), (-1, -1), 1),
            ]
            for r_idx in range(2, len(data), 2):
                t_style.append(("BACKGROUND", (0, r_idx), (-1, r_idx), colors.HexColor("#F5F5F5")))
            t.setStyle(TableStyle(t_style))
            items = [Paragraph(mk(f"**Tabela {n_tab}** – {blk[1]}"), capt), t]
            items.append(Paragraph(mk(blk[4]), foot) if len(blk) > 4 and blk[4] else Spacer(1, 6))
            st.append(items[0])
            st.append(t)
            st.append(items[-1])
        elif kind == "refs":
            for i, r in enumerate(C.REFERENCES, 1):
                st.append(Paragraph(mk(f"{i}. {r}"), ref))
    doc.build(st)


if __name__ == "__main__":
    out = HERE
    build_docx(out / "relatorio_edna_16s.docx")
    build_pdf(out / "relatorio_edna_16s.pdf")
    print("ok")
