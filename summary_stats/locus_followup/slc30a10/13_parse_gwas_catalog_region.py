# Genome-wide significant GWAS Catalog associations in the SLC30A10 fine-mapping window for a fixed list of trait
# groups (calcium and its regulators, manganese and blood traits, kidney function, stones, bone), from the
# per-variant JSON of 12_fetch_gwas_catalog_region.py. Mirrors the UMOD parser.
# A trait matches if its reported trait or any mapped EFO trait matches a pattern (case-insensitive) and does
# not match EXCLUDE.  Run from this folder:  python3 -I 13_parse_gwas_catalog_region.py
#   -> DIR_SLC/data_public/gwas_catalog_slc30a10_region/associations_gw.tsv
import glob, json, os, re, sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config_local import DIR_SLC  # noqa: E402
os.chdir(DIR_SLC)

RAW = "data_public/gwas_catalog_slc30a10_region/raw"
P_MAX = 5e-8
TRAITS = {
    "calcium axis": r"calcium|parathyroid|\bpth\b|vitamin d|hydroxyvitamin|calcidiol|calcitriol|phosphate|phosphorus"
                    r"|alkaline phosphatase|magnesium",
    "manganese or blood": r"manganese|\biron\b|ferritin|transferrin|h(a)?emoglobin|reticulocyte|red cell distribution"
                          r"|red blood cell|erythrocyte|h(a)?ematocrit|mean corpuscular",
    "kidney function": r"glomerular filtration|\begfr|creatinine|cystatin|urea nitrogen|chronic kidney disease"
                       r"|kidney function|renal function|kidney disease|kidney disorder|renal failure|kidney failure"
                       r"|nephropathy|albuminuria|albumin.to.creatinine",
    "kidney stones": r"calculus|calculi|kidney stone|urinary stone|lithiasis|nephrolith|urolith",
    "bone": r"bone mineral|\bbmd\b|bone density|osteopor|fracture|heel bone|speed of sound",
}
EXCLUDE = r"carcinoma|cancer|tumou?r|neoplas|cerebrospinal"

rows = []
for f in sorted(glob.glob(os.path.join(RAW, "*.json"))):
    rs = os.path.basename(f)[:-5]
    d = json.load(open(f))
    if d.get("page", {}).get("totalPages", 1) > 1:
        raise SystemExit(f"{rs}: more than one page of associations; refetch with a larger size")
    for a in d.get("_embedded", {}).get("associations", []):
        if a.get("multi_snp_haplotype") or a.get("snp_interaction"):
            continue
        if a.get("p_value") is None or a["p_value"] > P_MAX:
            continue
        labels = list(a.get("reported_trait") or []) + [t["efo_trait"] for t in a.get("efo_traits") or []]
        text = " | ".join(labels)
        if re.search(EXCLUDE, text, re.I):
            continue
        groups = [g for g, pat in TRAITS.items() if re.search(pat, text, re.I)]
        if not groups:
            continue
        rows.append(dict(rsid=rs, trait_group="; ".join(groups), reported_trait="; ".join(a.get("reported_trait") or []),
                         efo_traits="; ".join(t["efo_trait"] for t in a.get("efo_traits") or []),
                         p=a["p_value"], effect_allele="; ".join(a.get("snp_effect_allele") or []),
                         accession=a.get("accession_id"), pubmed_id=a.get("pubmed_id"),
                         first_author=a.get("first_author"), location="; ".join(a.get("locations") or [])))
out = pd.DataFrame(rows).sort_values(["p", "rsid"])
out.to_csv("data_public/gwas_catalog_slc30a10_region/associations_gw.tsv", sep="\t", index=False)
print(f"{len(glob.glob(os.path.join(RAW, '*.json')))} variants read; {len(out)} associations at p < {P_MAX:g} "
      f"for the prespecified traits, at {out.rsid.nunique()} variants, from {out.pubmed_id.nunique()} papers")
print(out.groupby("trait_group").rsid.nunique().to_string())
