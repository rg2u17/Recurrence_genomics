# Distance of each UMOD promoter variant from rs77924615 and from the UMOD transcription start site,
# with UK Biobank LD r2 to rs77924615. Positions are GRCh38, taken from the UKB LD variant file (built
# from the GCST90471009 GRCh38 positions) and checked against the 1000G EUR genotype file. The UMOD TSS is
# txEnd of NM_003361.4 (minus strand) in the UCSC ncbiRefSeqSelect download.
# Needs data_public/ucsc_refseq_umod.json, cached by the Rmd's genehancer chunk.
# Run from this folder:  python3 09_promoter_distances.py  ->  $DIR_UMOD/results/umod_promoter_distances.csv
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config_local import DIR_UMOD
import numpy as np
import pandas as pd

os.chdir(DIR_UMOD)

LEAD = "rs77924615"
VARS = {"rs12917707": "SuSiE CS (lead); Köttgen 2009",
        "rs12922822": "SuSiE CS", "rs9933330": "SuSiE CS", "rs13334589": "SuSiE CS",
        "rs4293393": "Gudbjartsson 2010; Trudu 2013; Li 2022",
        "rs13329952": "Pattaro 2016 (GWAS Catalog only)",
        "rs12934455": "Joseph 2022 (GWAS Catalog only)",
        "rs36060036": "Robinson-Cohen 2023; Koyama 2025 (GWAS Catalog only)"}

d = "data_public/ukb_ld_polyfun_region/"
pv = pd.read_csv(d + "ukb_ld_umod_region.pvar", sep="\t")
n = len(pv)
R = np.fromfile(d + "ukb_ld_umod_region.ld.bin", dtype=np.float32).reshape((n, n), order="F")
row = {r: i for i, r in enumerate(pv.ID)}
missing = [v for v in [LEAD, *VARS] if v not in row]
assert not missing, f"not in UKB LD file: {missing}"

kg = pd.read_csv("data_public/kg_eur_region.gt.tsv", sep="\t", header=None, usecols=[0, 1, 2])
kg_set = {(p, frozenset((a, b))) for p, a, b in zip(kg[0], kg[1], kg[2])}

ref = json.load(open("data_public/ucsc_refseq_umod.json"))
umod = [t for t in ref["ncbiRefSeqSelect"] if t["name2"] == "UMOD"][0]
assert umod["strand"] == "-" and ref["genome"] == "hg38"
TSS = umod["txEnd"]                       # 0-based exclusive end = 1-based position of the first base

i0 = row[LEAD]
lead_pos = int(pv.POS[i0])
out = []
for v, src in VARS.items():
    i = row[v]
    pos = int(pv.POS[i])
    out.append(dict(variant=v, source=src, pos_grch38=pos,
                    in_1000g=(pos, frozenset((pv.REF[i], pv.ALT[i]))) in kg_set,
                    dist_to_rs77924615_bp=lead_pos - pos,
                    upstream_of_umod_tss_bp=pos - TSS,
                    r2_ukb_with_rs77924615=round(float(R[i, i0]) ** 2, 3)))
out = pd.DataFrame(out)
print(f"{LEAD}: GRCh38 {lead_pos:,}; {lead_pos - TSS:,} bp upstream of the UMOD TSS ({TSS:,}); "
      f"in 1000G: {(lead_pos, frozenset((pv.REF[i0], pv.ALT[i0]))) in kg_set}")
print(out.to_string(index=False))
out.to_csv("results/umod_promoter_distances.csv", index=False)
