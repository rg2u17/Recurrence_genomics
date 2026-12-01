# =============================================================================
# 02_ld_scores_1kg.py -- HapMap3 LD scores per ancestry from the PRS-CSx 1000 Genomes LD blocks
# -----------------------------------------------------------------------------
# Used for per-cohort LDSC intercepts (03_ldsc_intercepts.R): lambda GC over-corrects large polygenic
# cohorts, while the LDSC intercept separates confounding from polygenic signal. LD scores are computed
# from the PRS-CSx 1000G LD matrices (<ref_1kg>/ldblk_1kg_<anc>/ldblk_1kg_chr<N>.hdf5; r within ldetect blocks).
#
# L2_j = sum_k r2adj_jk over SNPs in j's LD block, r2adj = r^2 - (1 - r^2) / (n - 2) (LDSC's bias
# correction; n = 1000G sample size). Blocks replace LDSC's 1 cM window; ldetect blocks are close to
# LD-independent, so the truncation is small. The scores are GRCh37 positions, matched by rsID.
#
# Usage: python3 -I 02_ld_scores_1kg.py <ref_1kg dir> <out dir>   (run_all.sh: DIR_RESOURCES/ref_1kg, DIR_META/ldsc)
# Output: <out>/ld_<anc>.tsv.gz (SNP CHR BP L2) for eur, afr, amr, eas
# =============================================================================
import gzip, os, sys
import h5py
import numpy as np

REF, OUT = sys.argv[1], sys.argv[2]
N_1KG = {"eur": 503, "afr": 661, "amr": 347, "eas": 504}   # 1000G phase 3 super-population sizes
os.makedirs(OUT, exist_ok=True)

for anc, n in N_1KG.items():
    d = os.path.join(REF, f"ldblk_1kg_{anc}")
    info = {}
    with open(os.path.join(d, "snpinfo_1kg_hm3")) as f:
        next(f)
        for line in f:
            chrom, snp, bp = line.split()[:3]
            info[snp] = (chrom, bp)
    out = os.path.join(OUT, f"ld_{anc}.tsv.gz")
    n_snp = 0
    with gzip.open(out, "wt") as g:
        g.write("SNP\tCHR\tBP\tL2\n")
        for chrom in range(1, 23):
            with h5py.File(os.path.join(d, f"ldblk_1kg_chr{chrom}.hdf5"), "r") as h:
                for blk in h.keys():
                    r = np.asarray(h[blk]["ldblk"], dtype=np.float64)
                    snps = [s.decode() for s in h[blk]["snplist"][:]]
                    if r.size == 0:
                        continue
                    r2 = r * r
                    l2 = (r2 - (1 - r2) / (n - 2)).sum(axis=1)
                    for s, v in zip(snps, l2):
                        c, bp = info.get(s, (str(chrom), "NA"))
                        g.write(f"{s}\t{c}\t{bp}\t{v:.4f}\n")
                    n_snp += len(snps)
    print(f"{anc}: {n_snp:,} SNPs -> {out}", flush=True)
