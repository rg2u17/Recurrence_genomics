# Generic methods flow diagram: the framework used to follow up any occurrence locus whose lead variant
# passes the recurrence look-up (applied to UMOD/PDILT rs77924615 and SLC30A10 rs4846607), in the style of
# umod/11_make_umod_flow_figure.R. Methods only: no results and no locus-specific items appear in the boxes.
# Writes DIR_FIGURES/locus_followup/locus_followup_spec.json (read by make_locus_flow_figure.R for the PDF/PNG)
# and locus_followup_flow.pptx (editable, native shapes). Run from this folder:
#   python3 make_locus_flow.py && Rscript make_locus_flow_figure.R
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config_local import DIR_FIGURES
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.dml import MSO_LINE_DASH_STYLE
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Emu, Inches, Pt

OUT = os.path.join(DIR_FIGURES, "locus_followup")
os.makedirs(OUT, exist_ok=True)
COL = {"gray":   ("F1EFE8", "5F5E5A", "444441"),
       "purple": ("EEEDFE", "534AB7", "3C3489"),
       "teal":   ("E1F5EE", "0F6E56", "085041")}
LINE0, STEP = 42, 17                                      # first body line below box top; line spacing
def box_h(n): return LINE0 + STEP * (n - 1) + 14

# one box per analysis: (title, one-line detail); summary-statistic analyses in two columns
# (what the variant does | shared signal and causality), All of Us analyses in one column
LEFT = [("Annotation", "VEP, CADD, SpliceAI"), ("Gene expression (eQTL)", "Kidney and tissue eQTL"),
        ("Regulatory elements", "Chromatin, cCREs, enhancers"), ("Phenome-wide look-up", "GWAS Catalog, PheWebs")]
MID = [("Colocalisation", "Single causal variant"), ("Fine-mapping", "SuSiE, multi-signal coloc"),
       ("Conditional analysis", "Competing regional signals"), ("Mendelian randomisation", "Two-sample cis-MR")]
RIGHT = [("Recurrence by genotype", "PWP, any-event, SPARE"), ("Mediation analysis", "Candidate mediators"),
         ("Clinical correlation", "Serum and urine biochemistry"), ("Prognostic value", "Versus EAU risk, PRS"),
         ("Rare variants", "Rare variants in the gene")]

W = 680
R1, HR, GR = 232, 56, 10                                   # first box top; right-column box height and gap
SPAN = len(RIGHT) * HR + (len(RIGHT) - 1) * GR
HL = 72; GL = (SPAN - len(LEFT) * HL) / (len(LEFT) - 1)    # left boxes fill the same height
CB = R1 + SPAN + 16                                        # container bottom
TY = CB + 46                                               # triangulation box top
H = TY + 60 + 40

PX, PW, TX, TW = (42, 239), 185, 464, 174
boxes = [
    dict(x=120, y=30, w=440, h=56, col="gray", centre=True,
         title="Prespecified recurrence look-up of occurrence loci",
         lines=["Lead variants tested in the AoU recurrence GWAS (Bonferroni)"]),
    dict(x=170, y=116, w=340, h=48, col="gray", centre=True, title="Each locus passing the look-up",
         lines=["Lead variant and candidate genes"]),
]
for col, items in ((0, LEFT), (1, MID)):
    for k, (t, l) in enumerate(items):
        boxes.append(dict(x=PX[col], y=R1 + k * (HL + GL), w=PW, h=HL, col="purple", centre=True, title=t, lines=[l]))
for k, (t, l) in enumerate(RIGHT):
    boxes.append(dict(x=TX, y=R1 + k * (HR + GR), w=TW, h=HR, col="teal", centre=True, title=t, lines=[l]))
boxes.append(dict(x=80, y=TY, w=520, h=60, col="gray", centre=True, title="Triangulation",
                  lines=["Regulatory mechanism, causal effect and clinical relevance"]))
CX = ((PX[0] - 12 + PX[1] + PW + 12) / 2, TX + TW / 2)
containers = [dict(x=PX[0] - 12, y=195, w=PX[1] + PW - PX[0] + 24, h=CB - 195, label="Summary-statistic analyses", lx=CX[0]),
              dict(x=TX - 12, y=195, w=TW + 24, h=CB - 195, label="All of Us cohort", lx=CX[1])]
BUS2, BUS3 = 180, CB + 22
segs = [(340, 86, 340, 114, True),
        (340, 164, 340, BUS2, False), (CX[0], BUS2, CX[1], BUS2, False),
        (CX[0], BUS2, CX[0], 193, True), (CX[1], BUS2, CX[1], 193, True),
        (CX[0], CB, CX[0], BUS3, False), (CX[1], CB, CX[1], BUS3, False), (CX[0], BUS3, CX[1], BUS3, False),
        (340, BUS3, 340, TY - 2, True)]

json.dump(dict(W=W, H=H, LINE0=LINE0, STEP=STEP, COL=COL, boxes=boxes, containers=containers, segs=segs),
          open(os.path.join(OUT, "locus_followup_spec.json"), "w"), indent=1, ensure_ascii=False)

# ---- editable PowerPoint ---------------------------------------------------------------------------
S = 7.5 / W
def u(v): return Emu(int(round(Inches(v * S))))
FONT = "Arial"
prs = Presentation()
prs.slide_width, prs.slide_height = u(W), u(H)
slide = prs.slides.add_slide(prs.slide_layouts[6])

def style_text(tf, margins):
    tf.word_wrap = True
    tf.margin_top, tf.margin_right, tf.margin_bottom, tf.margin_left = (Pt(m) for m in margins)

def add_run(p, text, size, bold, colour):
    r = p.add_run(); r.text = text
    r.font.name, r.font.size, r.font.bold = FONT, Pt(size), bold
    r.font.color.rgb = RGBColor.from_string(colour)

for i, c in enumerate(containers, 1):
    sh = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, u(c["x"]), u(c["y"]), u(c["w"]), u(c["h"]))
    sh.name = f"Container {i}"; sh.fill.background()
    sh.line.color.rgb = RGBColor.from_string("8C8C8C"); sh.line.width = Pt(0.75)
    sh.line.dash_style = MSO_LINE_DASH_STYLE.DASH; sh.shadow.inherit = False
    tb = slide.shapes.add_textbox(u(c["x"]), u(c["y"] + 6), u(c["w"]), u(26))
    tb.name = f"Container label {i}"
    style_text(tb.text_frame, (0, 0, 0, 0)); tb.text_frame.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tb.text_frame.paragraphs[0]; p.alignment = PP_ALIGN.CENTER
    add_run(p, c["label"], 10.5, True, "333333")

for i, (x1, y1, x2, y2, head) in enumerate(segs, 1):
    ln = slide.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, u(x1), u(y1), u(x2), u(y2))
    ln.name = f"Connector {i}"
    ln.line.color.rgb = RGBColor.from_string("595959"); ln.line.width = Pt(0.75)
    if head:                                              # python-pptx has no arrowhead API
        ln.line._get_or_add_ln().append(ln.line._get_or_add_ln().makeelement(
            qn("a:tailEnd"), {"type": "triangle", "w": "med", "len": "med"}))

for b in boxes:
    fill, line, text = COL[b["col"]]
    sh = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, u(b["x"]), u(b["y"]), u(b["w"]), u(b["h"]))
    sh.name = f"{b['title']} box"
    sh.fill.solid(); sh.fill.fore_color.rgb = RGBColor.from_string(fill)
    sh.line.color.rgb = RGBColor.from_string(line); sh.line.width = Pt(0.75)
    sh.shadow.inherit = False
    tf = sh.text_frame
    style_text(tf, (2, 6, 2, 6) if b.get("centre") else (7, 4, 4, 7))
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE if b.get("centre") else MSO_ANCHOR.TOP
    align = PP_ALIGN.CENTER if b.get("centre") else PP_ALIGN.LEFT
    p = tf.paragraphs[0]; p.alignment = align
    p.space_after = Pt(2 if b.get("centre") else 4)
    add_run(p, b["title"], 10.5, True, text)
    for t in b["lines"]:
        p = tf.add_paragraph(); p.alignment = align
        add_run(p, t, 9, False, text)

prs.core_properties.title = "Locus follow-up framework: methods flow"
prs.save(os.path.join(OUT, "locus_followup_flow.pptx"))
print("wrote", os.path.join(OUT, "locus_followup_spec.json"), "and locus_followup_flow.pptx")
