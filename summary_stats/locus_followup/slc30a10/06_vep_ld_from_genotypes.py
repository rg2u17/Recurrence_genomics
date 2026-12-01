# VEP for every variant with r2 >= 0.2 with rs4846607, r2 computed from the 1000 Genomes high-coverage EUR
# genotypes (results/slc30a10_r2_1000g_hc_eur.csv from 02_r2_1000g_hc_eur.R). Ensembl REST VEP region endpoint,
# MANE/canonical. Output: DIR_SLC/results/slc30a10_ld_partners_vep_hc.csv.
# Run from this folder: python3 -I 06_vep_ld_from_genotypes.py
import csv, json, os, sys, time, urllib.request
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config_local import DIR_SLC  # noqa: E402
os.chdir(DIR_SLC)
rows = [r for r in csv.DictReader(open("results/slc30a10_r2_1000g_hc_eur.csv")) if float(r["r2"]) >= 0.2]
def vep(batch):
    body = json.dumps({"variants": batch}).encode()
    for a in range(5):
        try:
            req = urllib.request.Request("https://rest.ensembl.org/vep/human/region?canonical=1&mane=1", data=body,
                                         headers={"Content-Type": "application/json", "Accept": "application/json"})
            return json.loads(urllib.request.urlopen(req, timeout=180).read())
        except Exception as e:
            err = e; time.sleep(2 ** a)
    raise SystemExit(err)
def fmt(r):   # VCF-style: chrom pos id ref alt
    return f"1 {r['bp']} . {r['ref']} {r['alt']} . . ."
out = []
for i in range(0, len(rows), 150):
    out += vep([fmt(r) for r in rows[i:i + 150]])
r2 = {(int(r["bp"]), r["ref"], r["alt"]): float(r["r2"]) for r in rows}
CODING = {"missense_variant", "stop_gained", "stop_lost", "start_lost", "frameshift_variant", "inframe_insertion",
          "inframe_deletion", "splice_donor_variant", "splice_acceptor_variant", "splice_region_variant", "synonymous_variant",
          "5_prime_UTR_variant", "3_prime_UTR_variant", "splice_polypyrimidine_tract_variant", "splice_donor_region_variant"}
res = []
for x in out:
    p, ref, alt = x["input"].split()[1], x["input"].split()[3], x["input"].split()[4]
    tcs = x.get("transcript_consequences", [])
    hits = sorted({f'{t.get("gene_symbol")}:{",".join(sorted(set(t["consequence_terms"]) & CODING))}' + (f':{t["amino_acids"]}' if t.get("amino_acids") else "")
                   for t in tcs if set(t["consequence_terms"]) & CODING})
    res.append({"bp": p, "ref": ref, "alt": alt, "r2": r2.get((int(p), ref, alt)), "id": ";".join(c["id"] for c in x.get("colocated_variants", [])[:2]),
                "most_severe": x.get("most_severe_consequence"), "coding_utr_splice": ";".join(hits)})
with open("results/slc30a10_ld_partners_vep_hc.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(res[0])); w.writeheader(); w.writerows(res)
from collections import Counter
print(len(rows), "variants r2>=0.2;", Counter(r["most_severe"] for r in res))
for r in sorted(res, key=lambda r: -r["r2"]):
    if r["coding_utr_splice"]: print(r["bp"], r["id"], round(r["r2"], 3), r["coding_utr_splice"])
