# GWAS Catalog associations for every variant in the SLC30A10 fine-mapping window (rs4846607 +/- 250 kb,
# chr1:219,669,846-220,169,846, GRCh38) that is in the UK Biobank LD panel: only these can be assigned to a
# SuSiE credible set by LD. Mirrors ../umod/04_fetch_gwas_catalog_region.py.
# The v2 API ignores region filters, so this queries /api/v2/associations?rs_id= once per variant.
# Input: data_public/ukb_ld/ukb_ld_slc30a10_region.pvar (05_prep_ukb_ld_polyfun.py).
# Raw JSON: DIR_SLC/data_public/gwas_catalog_slc30a10_region/raw/. Run from this folder:  python3 -I 12_fetch_gwas_catalog_region.py
import json, os, shutil, sys, time, urllib.request

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config_local import DIR_SLC  # noqa: E402
os.chdir(DIR_SLC)

OUT = "data_public/gwas_catalog_slc30a10_region/raw"
API = "https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id={}&size=500"
LO, HI = 219669846, 220169846
os.makedirs(OUT, exist_ok=True)
pv = pd.read_csv("data_public/ukb_ld/ukb_ld_slc30a10_region.pvar", sep="\t")
pv = pv[(pv.POS >= LO) & (pv.POS <= HI)]
ids = sorted({i for i in pv.ID if isinstance(i, str) and i.startswith("rs")})

def get(rs):
    f = os.path.join(OUT, rs + ".json")
    if os.path.exists(f) and os.path.getsize(f) > 0:
        return rs, "cached"
    err = ""
    for attempt in range(4):
        try:
            with urllib.request.urlopen(API.format(rs), timeout=60) as r:
                body = r.read()
            json.loads(body)                                   # must parse before it is kept
            open(f, "wb").write(body)
            return rs, "ok"
        except Exception as e:                                 # rate limit or timeout: back off and retry
            err = str(e); time.sleep(5 * 2 ** attempt)
    return rs, "failed: " + err

res = []
for k, rs in enumerate(ids):
    r = get(rs); res.append(r)
    if r[1] == "ok": time.sleep(0.5)
    if k % 250 == 0: print(k, "/", len(ids), flush=True)
failed = [r for r in res if r[1].startswith("failed")]
print(f"{len(ids)} rsIDs; {sum(r[1] == 'ok' for r in res)} fetched, "
      f"{sum(r[1] == 'cached' for r in res)} cached, {len(failed)} failed")
for r in failed[:20]:
    print(*r)
sys.exit(1 if failed else 0)
