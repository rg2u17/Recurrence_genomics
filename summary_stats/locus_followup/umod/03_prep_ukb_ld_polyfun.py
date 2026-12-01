# UK Biobank LD for the UMOD cis-MR region from the public PolyFun matrices (Weissbrod et al., Nat Genet
# 2020; ~337,000 unrelated British-ancestry UKB participants, imputed dosages, GRCh37, 3 Mb windows):
#   https://broad-alkesgroup-ukbb-ld.s3.amazonaws.com/UKBB_LD/chr16_20000001_23000001.{npz,gz}
# Download both files into $DIR_UMOD/data_public/ukb_ld_polyfun/ first. Writes the .pvar / .ld.bin / .afreq
# files that 07_cis_mr_panel.R and the Rmd read (LD_SOURCE=ukb LD_DIR=data_public/ukb_ld_polyfun_region).
# GRCh37 -> GRCh38 uses the GRCh37 position carried in the circulating uromodulin GWAS (GCST90471009,
# column 9) plus the allele set, as 02_prep_joseph2022_uumod.R does. Every MR candidate must be in that
# GWAS, so nothing usable is lost. The allele coding of the correlations is checked against the 1000G EUR
# dosages; the .pvar ALT is the counted allele.
# Run from this folder (the path is relative to $DIR_UMOD):
#   python3 -I 03_prep_ukb_ld_polyfun.py data_public/ukb_ld_polyfun
import gzip, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config_local import DIR_UMOD
import numpy as np
import pandas as pd
from scipy import sparse

os.chdir(DIR_UMOD)

src = sys.argv[1]
stem = os.path.join(src, "chr16_20000001_23000001")
out_dir = "data_public/ukb_ld_polyfun_region"
LO, HI = 20131010, 20631010            # GRCh38 window of the Rmd (rs77924615 +/- 250 kb)
N_LD = 337000                          # approximate (Weissbrod 2020); only reported, not used in estimates

snps = pd.read_csv(stem + ".gz", sep=r"\s+")
snps.columns = [c.lower() for c in snps.columns]
snps["i"] = np.arange(len(snps))
print(f"PolyFun window: {len(snps)} variants; columns {list(snps.columns)}")

exp = pd.read_csv("data_public/GCST90471009.region.tsv", sep="\t", header=None)
exp = pd.DataFrame({"pos37": exp[8].str.extract(r"^16_(\d+)_")[0].astype(int), "pos38": exp[1],
                    "a": exp[2], "b": exp[3]})
exp = exp[(exp.pos38 >= LO) & (exp.pos38 <= HI)]
exp["set"] = [frozenset(x) for x in zip(exp.a, exp.b)]
snps["set"] = [frozenset(x) for x in zip(snps.allele1, snps.allele2)]
m = snps.merge(exp[["pos37", "pos38", "set"]], left_on=["position", "set"], right_on=["pos37", "set"])
m = m.drop_duplicates("i").drop_duplicates(["pos38", "set"], keep=False).sort_values("pos38")
print(f"{len(m)} variants mapped into the GRCh38 window")

A = sparse.load_npz(stem + ".npz").tocsr()
idx = m.i.to_numpy()
R = A[idx][:, idx].toarray().astype(np.float64)
d = np.diag(R).copy()
upper_only = np.allclose(np.tril(R, -1), 0) or np.allclose(np.triu(R, 1), 0)
if upper_only:                          # stored as one triangle: symmetrise, unit diagonal
    R = R + R.T
    np.fill_diagonal(R, 1.0)
print(f"stored as one triangle: {upper_only}; diagonal before symmetrising: {d.min():.3f}-{d.max():.3f}")
assert np.allclose(R, R.T, atol=1e-6)

# allele coding check: with allele1 counted at every variant, the UKB correlations should match the
# 1000G EUR ALT-dosage correlations once each variant is re-signed to 1000G's ALT. (Counting allele2 at
# every variant gives the same r, so this checks the per-variant coding, which is what matters.)
kg = pd.read_csv("data_public/kg_eur_region.gt.tsv", sep="\t", header=None)
gt = kg.iloc[:, 3:].to_numpy(str)
dos = (np.char.startswith(gt, "1").astype(float) +
       np.array([[g[2:3] == "1" for g in row] for row in gt], float))
kg_key = list(zip(kg[0], [frozenset(x) for x in zip(kg[1], kg[2])]))
kg_row = {k: j for j, k in enumerate(kg_key)}
both = [(t, kg_row[(p, s)]) for t, (p, s) in enumerate(zip(m.pos38, m.set)) if (p, s) in kg_row]
rng = np.random.default_rng(1)
pick = rng.choice(len(both), size=min(400, len(both)), replace=False)
tt = np.array([both[k][0] for k in pick]); jj = np.array([both[k][1] for k in pick])
Rk = np.corrcoef(dos[jj])
sg = np.where(m.allele1.to_numpy()[tt] == kg[2].to_numpy()[jj], 1.0, -1.0)
Ru = R[np.ix_(tt, tt)] * np.outer(sg, sg)
keep = np.triu(np.abs(Rk) > 0.3, 1)
agree = np.corrcoef(Ru[keep], Rk[keep])[0, 1]
print(f"UKB vs 1000G r over {keep.sum()} pairs with |r| > 0.3: correlation {agree:.3f}, "
      f"median |difference| {np.median(np.abs(Ru[keep] - Rk[keep])):.3f}")
assert agree > 0.9, "UKB and 1000G LD disagree; check the allele coding"
counted, other = "allele1", "allele2"

os.makedirs(out_dir, exist_ok=True)
pvar = pd.DataFrame({"#CHROM": 16, "POS": m.pos38.to_numpy(), "ID": m.rsid.to_numpy(),
                     "REF": m[other].to_numpy(), "ALT": m[counted].to_numpy()})
pvar.to_csv(os.path.join(out_dir, "ukb_ld_umod_region.pvar"), sep="\t", index=False)
R.astype(np.float32).T.tofile(os.path.join(out_dir, "ukb_ld_umod_region.ld.bin"))   # column-major, as R reads it
pvar.assign(ALT_FREQS="NA", OBS_CT=2 * N_LD)[["#CHROM", "ID", "REF", "ALT", "ALT_FREQS", "OBS_CT"]].to_csv(
    os.path.join(out_dir, "ukb_ld_umod_region.afreq"), sep="\t", index=False)
print(f"wrote {out_dir}/ukb_ld_umod_region.{{pvar,ld.bin,afreq}}: {len(m)} variants; ALT = {counted}")
