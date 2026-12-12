# GWAS Catalog associations for every variant in the UMOD fine-mapping window (rs77924615 +/- 250 kb, GRCh38)
# that is in the UK Biobank LD panel: only these can be assigned to a SuSiE credible set by LD. The v2 REST API
# ignores region filters, so this queries /api/v2/associations?rs_id= once per variant.
# Input: $DIR_UMOD/data_public/ukb_ld_polyfun_region/ukb_ld_umod_region.pvar (03_prep_ukb_ld_polyfun.py).
# Raw JSON goes to $DIR_UMOD/data_public/gwas_catalog_umod_region/raw/.
# Run from this folder:  python3 -I 04_fetch_gwas_catalog_region.py
import json, os, sys, time, urllib.request
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config_local import DIR_UMOD
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

os.chdir(DIR_UMOD)

OUT = "data_public/gwas_catalog_umod_region/raw"
API = "https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id={}&size=500"
os.makedirs(OUT, exist_ok=True)
pv = pd.read_csv("data_public/ukb_ld_polyfun_region/ukb_ld_umod_region.pvar", sep="\t")
ids = sorted({i for i in pv.ID if isinstance(i, str) and i.startswith("rs")})

def get(rs):
    f = os.path.join(OUT, rs + ".json")
    if os.path.exists(f) and os.path.getsize(f) > 0:
        return rs, "cached"
    for attempt in range(4):
        try:
            with urllib.request.urlopen(API.format(rs), timeout=60) as r:
                body = r.read()
            json.loads(body)                                   # must parse before it is kept
            open(f, "wb").write(body)
            return rs, "ok"
        except Exception as e:                                 # rate limit or timeout: back off and retry
            err = str(e); time.sleep(2 ** attempt)
    return rs, "failed: " + err

with ThreadPoolExecutor(max_workers=1) as ex:
    res = list(ex.map(get, ids))
failed = [r for r in res if r[1].startswith("failed")]
print(f"{len(ids)} rsIDs; {sum(r[1] == 'ok' for r in res)} fetched, "
      f"{sum(r[1] == 'cached' for r in res)} cached, {len(failed)} failed")
for r in failed[:20]:
    print(*r)
sys.exit(1 if failed else 0)
