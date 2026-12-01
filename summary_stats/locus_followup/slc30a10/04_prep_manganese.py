# Moksnes 2024 whole-blood manganese meta (GRCh37 METAL .tbl, region only) -> GRCh38 standard file.
# GRCh37 -> GRCh38 via the GRCh37 positions carried in the harmonised serum-calcium file (GCST90468065,
# variant_id = chr_pos37_ref_alt), as for urinary uromodulin; variants not found there are dropped.
# Run from this folder: python3 -I 04_prep_manganese.py -> DIR_SLC/data_public/manganese.region.std.tsv
import csv, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config_local import DIR_SLC  # noqa: E402
os.chdir(DIR_SLC)
m = {}
with open("data_public/GCST90468065.region.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        c, p37, a, b = r["variant_id"].split("_")
        m[(int(p37), frozenset((a, b)))] = int(r["base_pair_location"])
offs = {}
n = k = 0
with open("data_public/moksnes2024/Manganese_meta.region_grch37.tsv") as f, open("data_public/manganese.region.std.tsv", "w") as o:
    o.write("bp\tbp37\tea\toa\tbeta\tse\teaf\tp\tN\tdirection\tlabel\n")
    for r in csv.DictReader(f, delimiter="\t"):
        n += 1
        p37 = int(r["MarkerName"].split(":")[1].split("_")[0]); ea, oa = r["Allele1"].upper(), r["Allele2"].upper()
        bp = m.get((p37, frozenset((ea, oa))))
        if bp is None: continue
        k += 1; offs[p37 - bp] = offs.get(p37 - bp, 0) + 1
        o.write(f'{bp}\t{p37}\t{ea}\t{oa}\t{r["Effect"]}\t{r["StdErr"]}\t{r["Freq1"]}\t{r["P-value"]}\t6564\t{r["Direction"]}\t'
                f'Whole-blood manganese (Moksnes 2024)\n')
print(n, "variants;", k, "lifted via the calcium file; GRCh37-GRCh38 offsets:", offs)
