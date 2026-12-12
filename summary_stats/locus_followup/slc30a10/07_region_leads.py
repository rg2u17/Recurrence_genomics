# Lead variant per trait in the rs4846607 +/- 500 kb window (GRCh38), and rs4846607's own association.
# Inputs: DIR_SLC/data_ours/ region files from 00_extract_region.sh (occurrence cohorts and metas, AoU SPARE).
# Output: DIR_SLC/results/slc30a10_region_leads.csv. Run from this folder: python3 -I 07_region_leads.py
import glob, math, os, sys
import pandas as pd
from scipy.stats import norm

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config_local import DIR_SLC  # noqa: E402
os.chdir(DIR_SLC)
LEAD = 219919846
out = []
def summarise(name, d, bp, z, p, extra=None):
    idcol = next(c for c in ["SNP", "MARKERNAME"] if c in d)
    d = d.assign(_bp=bp, _z=z, _p=p).dropna(subset=["_p"])
    top = d.loc[d["_p"].idxmin()]
    me = d[d["_bp"] == LEAD]
    out.append({"trait": name, "n_variants": len(d), "lead_bp": int(top["_bp"]), "lead_id": top[idcol],
                "lead_p": top["_p"], "lead_dist_kb": round((top["_bp"] - LEAD) / 1000, 1),
                "rs4846607_p": me["_p"].min() if len(me) else None,
                "rs4846607_z": me["_z"].iloc[0] if len(me) else None,
                "rs4846607_rank": int((d["_p"] < me["_p"].min()).sum() + 1) if len(me) else None})
for f in sorted(glob.glob("data_ours/occ_*.region.tsv")):
    d = pd.read_csv(f, sep="\t"); z = d.BETA / d.SE
    # z per A at the lead: EA/NEA orientation
    zz = z.where(~((d.POSITION == LEAD) & (d.EA == "G")), -z)
    summarise(os.path.basename(f).replace(".region.tsv", ""), d, d.POSITION, zz, 2 * norm.sf(abs(z)))
for a in ["EUR", "AFR", "AMR", "EAS", "POOLED"]:
    d = pd.read_csv(f"data_ours/aou_spare_{a}.region.tsv", sep="\t")
    z = -d.log_HR_approx / d.log_HR_approx_SE        # log_HR_approx refers to REF; this is z per ALT
    summarise(f"rec_spare_{a}", d, d.BP, z, d.pSPA)
d = pd.read_csv("data_ours/aou_spare_pooled_export.region.tsv", sep="\t")
summarise("rec_spare_pooled_export", d, d.position, d.beta / d.se, d.p)
for f in sorted(glob.glob("data_ours/meta_occ_*.region.tsv")):
    d = pd.read_csv(f, sep="\t"); z = d.BETA / d.SE
    pos = d.POS if "POS" in d else d.BP
    ea = d.EA if "EA" in d else d.A1
    zz = z.where(~((pos == LEAD) & (ea == "G")), -z)
    summarise(os.path.basename(f).replace(".region.tsv", ""), d, pos, zz, d.P)
r = pd.DataFrame(out); r.to_csv("results/slc30a10_region_leads.csv", index=False)
pd.set_option("display.width", 200); print(r.to_string(index=False))
