#!/usr/bin/env python3
"""Prepare the All of Us KSD (occurrence) GWAS summary statistics, one file per genetic ancestry, for export
to the multi-cohort meta-analysis (summary_stats/occurrence_meta). Run on the workbench:
    python3 ~/export_aou_ksd_sumstats.py
then download ~/aou_downloads/aou_ksd_sumstats.zip.

Input: data/sumstats_aou_ksd/aou_ksd_<anc>.txt.gz from 05_prs_ct_build (Step 1a): SNP CHR POS A1 A2 BETA SE P N EAF,
GRCh38, A1 = effect allele, N = plink2 OBS_CT.
Disclosure control: variants with a minor allele count below 20 (2 * N * MAF) are dropped, and MAF >= 1% within
the ancestry is applied. Only N and EAF are written; no per-variant case or control counts.
"""
import os, subprocess, zipfile
import numpy as np, pandas as pd

ANCS = ["afr", "amr", "eas", "eur", "sas", "mid"]
MIN_MAC, MIN_MAF = 20, 0.01
r = subprocess.run("wb resource resolve --id=bucket", shell=True, capture_output=True, text=True)
BUCKET = next(l.strip().rstrip("/") for l in r.stdout.splitlines() if l.startswith("gs://"))
OUT = os.path.expanduser("~/aou_downloads/aou_ksd_sumstats"); os.makedirs(OUT, exist_ok=True)
summary = []
for a in ANCS:
    gs = f"{BUCKET}/data/sumstats_aou_ksd/aou_ksd_{a}.txt.gz"
    loc = f"/tmp/aou_ksd_{a}.txt.gz"
    if subprocess.run(f"wb gsutil -q cp {gs} {loc}", shell=True).returncode != 0:
        print(f"{a}: {gs} not found -- skipped"); continue
    d = pd.read_csv(loc, sep="\t", usecols=["SNP", "CHR", "POS", "A1", "A2", "BETA", "SE", "P", "N", "EAF"],
                    dtype={"CHR": str})
    n0 = len(d)
    maf = np.minimum(d.EAF, 1 - d.EAF)
    mac = 2 * d.N * maf
    keep = np.isfinite(maf) & np.isfinite(d.N) & (maf >= MIN_MAF) & (mac >= MIN_MAC)
    d = d[keep]
    out = os.path.join(OUT, f"aou_v9_ksd_{a}_maf01_mac20.txt.gz")
    d.to_csv(out, sep="\t", index=False, compression="gzip")
    os.remove(loc)
    summary.append(dict(ancestry=a, variants_in=n0, variants_out=len(d), dropped=n0 - len(d),
                        min_mac_out=float((2 * d.N * np.minimum(d.EAF, 1 - d.EAF)).min()) if len(d) else np.nan,
                        max_N=int(d.N.max()) if len(d) else 0))
    print(f"{a}: {n0:,} -> {len(d):,} variants (MAF >= {MIN_MAF}, MAC >= {MIN_MAC}) -> {os.path.basename(out)}")
s = pd.DataFrame(summary); s.to_csv(os.path.join(OUT, "export_summary.csv"), index=False); print(s)
assert (s.min_mac_out >= MIN_MAC).all(), "a file still contains a variant with MAC < 20 -- do not download"
zp = os.path.expanduser("~/aou_downloads/aou_ksd_sumstats.zip")
with zipfile.ZipFile(zp, "w", zipfile.ZIP_STORED) as z:          # already gzipped
    for f in sorted(os.listdir(OUT)):
        z.write(os.path.join(OUT, f), arcname=f"aou_ksd_sumstats/{f}")
print(f"\n-> {zp} ({os.path.getsize(zp) / 2**20:.0f} MB). Download it from the Jupyter file browser.")
