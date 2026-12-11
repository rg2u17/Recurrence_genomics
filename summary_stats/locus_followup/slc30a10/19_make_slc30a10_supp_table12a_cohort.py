# Supplementary Table 12a (rs4846607, SLC30A10) in the cohort layout:
# Cohort | Analysis/phenotype | Outcome / exposure | Population/Source | Estimate type | Estimate (95% CI) | p
# Reads the estimates from DIR_SLC/slc30a10_supp_table12a.docx (18_make_slc30a10_supp_table12_integrated.R) and writes
# DIR_SLC/slc30a10_supp_table12a_cohort.docx; every estimate/p is copied and checked against the source. Also drops the
# rare-variant clause from the shared intro of slc30a10_supp_table12{b,c,d,e}.docx.
# Run from this folder: python3 19_make_slc30a10_supp_table12a_cohort.py (needs python-docx)
import os, re, sys, zipfile
from xml.sax.saxutils import escape
from docx import Document

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config_local import DIR_SLC  # noqa: E402
os.chdir(DIR_SLC)

SRC = "slc30a10_supp_table12a.docx"
OUT = "slc30a10_supp_table12a_cohort.docx"

# source rows keyed by (analysis without footnote letters, outcome, population)
src = {}
for r in Document(SRC).tables[0].rows[1:]:
    c = [x.text for x in r.cells]
    if len(set(c)) == 1: continue                                  # section header rows
    a = re.sub(r"[a-i](,[a-i])*$", "", c[0]).strip()
    src[(a, c[1], c[2])] = (c[4], c[5], c[6])

def S(a, o, p):                                                    # look up (type, estimate, p)
    return src[(a, o, p)]

G, PW, PH = "eQTL (GTEx v10, single tissue)", "Published PheWAS", "Published GWAS"
RV, TI = "Rare damaging SLC30A10 variants", "Thr95Ile (rs188273166)"
# (cohort, analysis, analysis footnotes, outcome, outcome footnotes, population label, source key)
rows = [
 ("Published", "eQTL (GTEx v10)", "a", "SLC30A10 expression", "", "Terminal ileum", (G, "SLC30A10 expression, terminal ileum", "GTEx v10")),
 ("Published", "eQTL (GTEx v10)", "a", "SLC30A10 expression", "", "Transverse colon", (G, "SLC30A10 expression, transverse colon", "GTEx v10")),
 ("Published", "eQTL (GTEx v10)", "a", "SLC30A10 expression", "", "Liver", (G, "SLC30A10 expression, liver", "GTEx v10")),
 ("Published", "Serum calcium GWAS (Loya 2025)", "b,c", "Serum calcium", "", "UKB (EUR)", (PH, "Serum calcium", "UK Biobank, EUR (Loya 2025)")),
 ("Published", "PheWAS (BioBank Japan)", "b", "Serum calcium", "", "BBJ (EAS)", (PW, "Serum calcium", "BioBank Japan")),
 ("Published", "PheWAS (BioBank Japan)", "b", "Alkaline phosphatase", "d", "BBJ (EAS)", (PW, "Alkaline phosphatase", "BioBank Japan")),
 ("Published", "Kidney stone PheWAS", "b", "Calculus of kidney and ureter", "", "FinnGen R12 (EUR)", (PW, "Calculus of kidney and ureter", "FinnGen R12")),
 ("Published", "Kidney stone PheWAS", "b", "Urinary calculus (PheCode 594)", "", "UKB TOPMed-imputed PheWeb (EUR)", (PW, "Urinary calculus (PheCode 594)", "UK Biobank (TOPMed-imputed PheWeb)")),
 ("Published", "Kidney stone PheWAS", "b", "Urolithiasis", "", "BBJ (EAS)", (PW, "Urolithiasis", "BioBank Japan")),
 ("Published", "Bone PheWAS", "b,e", "Osteoporosis", "", "FinnGen R12 (EUR)", (PW, "Osteoporosis", "FinnGen R12")),
 ("Published", "Bone PheWAS", "b,e", "Fracture of femur", "", "FinnGen R12 (EUR)", (PW, "Fracture of femur", "FinnGen R12")),
 ("Published", "Bone PheWAS", "b,e", "Osteopenia or other disorder of bone and cartilage (PheCode 743.9)", "", "UKB SAIGE PheWeb (EUR)",
  (PW, "Osteopenia or other disorder of bone and cartilage (PheCode 743.9)", "UK Biobank (SAIGE PheWeb)")),
]
used = {r[6] for r in rows}
# rare SLC30A10 variants (and Thr95Ile) are not reported here: only the published rows are kept
RARE = {"Rare damaging SLC30A10 variants", "Thr95Ile (rs188273166)"}
assert used == {k for k in src if k[0] not in RARE}, set(src) ^ used
assert len(rows) == 12 and len(src) == 38, len(rows)

# ---------- table XML ----------
W = [760, 1640, 1820, 1330, 640, 1150, 576]                         # sums to 7916, the source grid
assert sum(W) == 7916
def run(t, sup=False, b=False, i=False):
    rp = '<w:sz w:val="18" /><w:szCs w:val="18" />' + ('<w:b /><w:bCs />' if b else '') + ('<w:i /><w:iCs />' if i else '') \
         + ('<w:vertAlign w:val="superscript" />' if sup else '')
    return f'<w:r><w:rPr>{rp}</w:rPr><w:t xml:space="preserve">{escape(t)}</w:t></w:r>'
def text_runs(t, b=False):                                          # italicise gene names
    out = []
    for k, part in enumerate(re.split(r"(SLC30A10)", t)):
        if part: out.append(run(part, b=b, i=(k % 2 == 1)))
    return "".join(out)
def cell(runs, top=False):
    bd = '<w:tcBorders><w:top w:val="single" w:sz="4" w:space="0" w:color="808080" /></w:tcBorders>' if top else ''
    return f'<w:tc><w:tcPr>{bd}</w:tcPr><w:p><w:pPr><w:pStyle w:val="Compact" /><w:jc w:val="left" /></w:pPr>{runs}</w:p></w:tc>'
H = ["Cohort", "Analysis/phenotype", "Outcome / exposure", "Population/Source", "Estimate type", "Estimate (95% CI)", "p"]
trs = ['<w:tr><w:trPr><w:tblHeader w:val="on" /></w:trPr>' + "".join(cell(run(h, b=True)) for h in H) + '</w:tr>']
prev = None
for coh, an, afn, o, ofn, pop, key in rows:
    typ, est, p = S(*key)
    new_coh = prev is None or coh != prev[0]
    new_an = new_coh or an != prev[1]
    new_o = new_an or o != prev[3]
    new_typ = new_coh or typ != prev[7]
    c = [run(coh, b=True) if new_coh else "",
         (text_runs(an) + (run(afn, sup=True) if afn else "")) if new_an else "",
         (text_runs(o) + (run(ofn, sup=True) if ofn else "")) if new_o else "",
         run(pop), run(typ) if new_typ else "", run(est), run(p)]
    trs.append('<w:tr>' + "".join(cell(x, top=new_coh and prev is not None) for x in c) + '</w:tr>')
    prev = (coh, an, afn, o, ofn, pop, key, typ)
grid = "".join(f'<w:gridCol w:w="{w}" />' for w in W)
TBL = ('<w:tbl><w:tblPr><w:tblStyle w:val="Table" /><w:tblW w:type="pct" w:w="5000" /><w:tblLayout w:type="fixed" />'
       '<w:tblLook w:firstRow="1" w:lastRow="0" w:firstColumn="0" w:lastColumn="0" w:noHBand="0" w:noVBand="0" w:val="0020" />'
       f'</w:tblPr><w:tblGrid>{grid}</w:tblGrid>' + "".join(trs) + '</w:tbl>')

z = zipfile.ZipFile(SRC); x = z.read("word/document.xml").decode()
assert x.count("<w:tbl>") == 1
x = re.sub(r"<w:tbl>.*?</w:tbl>", lambda m: TBL, x, flags=re.S)
# intro: the comparison column is gone, so say where per-carrier estimates are
old = "Every estimate is per copy of G unless the row says otherwise (genotype comparisons; MR per SD of exposure; other variants per the allele named; rare variants per carrier)."
new = "Published estimates are per copy of G; All of Us estimates compare carriers of the rare variants with non-carriers."
assert x.count(escape(old)) == 1; x = x.replace(escape(old), new)
# abbreviations: only those used in this table
ab = ("AoU, All of Us; ALT, alanine aminotransferase; AST, aspartate aminotransferase; BBJ, BioBank Japan; CI, confidence interval; "
      "EAS, East Asian ancestry; EAU, European Association of Urology; EHR, electronic health record; eQTL, expression quantitative trait locus; "
      "EUR, European ancestry; GTEx, Genotype-Tissue Expression project; GWAS, genome-wide association study; HR, hazard ratio; "
      "NES, normalised effect size; OR, odds ratio; PC, genetic principal component; PheWAS, phenome-wide association study; "
      "PTH, parathyroid hormone; PWP, Prentice–Williams–Peterson; SD, standard deviation; SPARE, saddle-point-approximation recurrent-event GWAS method; "
      "UKB, UK Biobank; WGS, whole-genome sequencing.")
paras = re.findall(r"<w:p>(?:(?!<w:p>).)*?AFR, African ancestry.*?</w:p>", x, flags=re.S)
assert len(paras) == 1, len(paras)
x = x.replace(paras[0], f'<w:p><w:pPr><w:pStyle w:val="BodyText" /></w:pPr><w:r><w:t xml:space="preserve">{escape(ab)}</w:t></w:r></w:p>')
o = zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED)
for it in z.infolist():
    o.writestr(it, x.encode() if it.filename == "word/document.xml" else z.read(it.filename))
o.close()
# round-trip check: every estimate/p in the output matches the source
chk = [[c.text for c in r.cells] for r in Document(OUT).tables[0].rows[1:]]
assert len(chk) == 12 and [(r[5], r[6]) for r in chk] == [S(*k[6])[1:] for k in rows]
d = Document(OUT); P = d.paragraphs
def set_runs(par, parts):                                           # parts: (text, italic)
    for r in list(par.runs): r._element.getparent().remove(r._element)
    for t, it in parts:
        par.add_run(t).italic = it
assert P[0].text.startswith("Supplementary Table 12a.")
for r in P[0].runs[1:]: r._element.getparent().remove(r._element)
P[0].add_run(" Expression and published associations: rs4846607 (")
P[0].add_run("SLC30A10").italic = True; P[0].add_run(").")
assert P[1].text.startswith("rs4846607 is chr1")
set_runs(P[1], [("rs4846607 is chr1:219,919,846 G>A (GRCh38), intronic in ", False), ("SLC30A10", True),
                ("; G is the stone-risk allele. Every estimate is per copy of G.", False)])
for par in P[7:11]:                                                 # footnotes f-i: rare-variant analyses only
    assert par.text[:1] in "fghi"; par._element.getparent().remove(par._element)
P = d.paragraphs; assert P[-1].text.startswith("AoU, All of Us")
set_runs(P[-1], [("AoU, All of Us; BBJ, BioBank Japan; CI, confidence interval; EAS, East Asian ancestry; eQTL, expression quantitative "
                  "trait locus; EUR, European ancestry; GTEx, Genotype-Tissue Expression project; GWAS, genome-wide association study; "
                  "NES, normalised effect size; OR, odds ratio; PheWAS, phenome-wide association study; SD, standard deviation; "
                  "UKB, UK Biobank; WGS, whole-genome sequencing.", False)])
d.save(OUT)
txt = "\n".join(p.text for p in Document(OUT).paragraphs)
assert not re.search(r"(?i)rare|Thr95|carrier", txt), "rare-variant text left"
print("wrote", OUT, len(chk), "rows")

# 3) 12b-12e share the integrated-table intro, which still lists "rare variants per carrier": drop that clause
for k in "bcde":
    f = f"slc30a10_supp_table12{k}.docx"; z = zipfile.ZipFile(f); x = z.read("word/document.xml").decode()
    n = x.count("; rare variants per carrier)")
    if n == 0: continue                                             # already patched
    x = x.replace("; rare variants per carrier)", ")")
    tmp = f + ".tmp"; o = zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED)
    for it in z.infolist(): o.writestr(it, x.encode() if it.filename == "word/document.xml" else z.read(it.filename))
    o.close(); z.close(); import os; os.replace(tmp, f); print("patched intro in", f)
