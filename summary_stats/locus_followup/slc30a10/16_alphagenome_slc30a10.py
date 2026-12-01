"""AlphaGenome predictions for the SLC30A10 stone signal (rs4846607) and its key neighbours, GRCh38.

Run from this folder with an AlphaGenome API key in the environment (the key is read from ALPHAGENOME_API_KEY only):
    export ALPHAGENOME_API_KEY=...
    python 16_alphagenome_slc30a10.py      (a Python environment with the alphagenome package)

AlphaGenome reports ALT - REF, so every score is the effect of ALT relative to the GRCh38 reference
(REF bases checked against hg38 with the UCSC API):
  rs4846607    chr1:219,919,846  G>A   lead; A = stone-protective, lower serum calcium
  rs148355772  chr1:219,914,024  C>CTAAAAAAT  SLC30A10 3' UTR indel, r2 0.96 with rs4846607 (1000G EUR)
  rs3011       chr1:219,912,111  G>C   SLC30A10 3' UTR, serum-calcium lead, r2 0.85
  rs884127     chr1:219,908,808  G>A   intronic/downstream, r2 0.79 (urinary Mg/Ca GWAS)
  rs6541114    chr1:219,900,937  T>G   blood-manganese lead; T = Mn-raising, so ALT G = Mn-lowering
A positive RNA-seq score means ALT is predicted to RAISE expression.
Check the effect allele of each GWAS against these before reading a sign.

Tissues of interest: liver (SLC30A10 exports manganese into bile), small intestine/duodenum/colon
(manganese excretion and the main site of active calcium absorption) and kidney.

Writes to DIR_SLC/alphagenome/ (model predictions only, no participant data):
  scores_all.csv            every recommended scorer, every track, all five variants (tidy_scores)
  scores_region_genes.csv   gene-level scores for the genes in the region
  scores_summary.csv        per variant x gene x output type: median, % positive, tissue-of-interest tracks
  rna_exons_lead.csv        rs4846607 REF vs ALT RNA-seq summed over SLC30A10 and EPRS1 exons, tissues of interest
  tracks_lead.png           rs4846607 REF vs ALT RNA-seq and DNase around SLC30A10, tissues of interest
"""
import json
import os
import sys
import traceback

import numpy as np
import pandas as pd
from alphagenome.data import genome
from alphagenome.models import dna_client, variant_scorers

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config_local import DIR_SLC  # noqa: E402
os.chdir(DIR_SLC)

OUT = "alphagenome"
os.makedirs(OUT, exist_ok=True)
VARIANTS = [("rs4846607", 219919846, "G", "A"), ("rs148355772", 219914024, "C", "CTAAAAAAT"),
            ("rs3011", 219912111, "G", "C"), ("rs884127", 219908808, "G", "A"),
            ("rs6541114", 219900937, "T", "G")]
LEAD = VARIANTS[0]
GENES = ("SLC30A10", "EPRS1", "BPNT1", "IARS2", "RAB3GAP2", "ZC3H11B", "MARK1", "LYPLAL1")
TISSUE_RE = "liver|hepat|intestin|duoden|jejun|ileum|colon|kidney|renal|nephr"

model = dna_client.create(os.environ["ALPHAGENOME_API_KEY"])
meta = model.output_metadata(dna_client.Organism.HOMO_SAPIENS)
def terms(df):
    if df is None or not len(df):
        return []
    m = df["biosample_name"].astype(str).str.contains(TISSUE_RE, case=False)
    return sorted(df.loc[m, "ontology_curie"].dropna().unique())
T_RNA, T_DNASE = terms(meta.rna_seq), terms(meta.dnase)
print("RNA-seq terms of interest:", T_RNA)
print("DNase terms of interest:", T_DNASE)

def make(v):
    name, pos, ref, alt = v
    var = genome.Variant(chromosome="chr1", position=pos, reference_bases=ref, alternate_bases=alt, name=name)
    return var, var.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)

# 1. variant scores, every recommended scorer, all tissues, every variant
tidy_all = []
for v in VARIANTS:
    var, interval = make(v)
    try:
        sc = model.score_variant(interval=interval, variant=var,
                                 variant_scorers=list(variant_scorers.RECOMMENDED_VARIANT_SCORERS.values()))
        t = variant_scorers.tidy_scores(sc); t.insert(0, "rsid", v[0]); tidy_all.append(t)
        print(f"scored {v[0]} ({len(t)} rows); interval {interval}")
    except Exception as e:
        print(f"{v[0]} scoring failed:", repr(e)); traceback.print_exc()
tidy = pd.concat(tidy_all, ignore_index=True)
tidy.to_csv(f"{OUT}/scores_all.csv", index=False)
g = tidy[tidy["gene_name"].isin(GENES)] if "gene_name" in tidy else tidy.iloc[0:0]
g.to_csv(f"{OUT}/scores_region_genes.csv", index=False)

rows = []
for (rs, gene, otype), d in g.groupby(["rsid", "gene_name", "output_type"], sort=False):
    toi = d[d["biosample_name"].astype(str).str.contains(TISSUE_RE, case=False)]
    rows.append(dict(rsid=rs, gene=gene, output_type=otype, n_tracks=len(d),
                     median=d["raw_score"].median(), pct_positive=np.mean(d["raw_score"] > 0),
                     max_abs_quantile=d["quantile_score"].abs().max(),
                     tissues_of_interest="; ".join(f"{r.biosample_name} {r.raw_score:+.4f} (q {r.quantile_score:+.2f})"
                                                   for r in toi.itertuples())))
summ = pd.DataFrame(rows)
summ.to_csv(f"{OUT}/scores_summary.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120)
print("\n--- gene-level scores (ALT vs REF; positive = ALT raises) ---")
print(summ[summ["gene"].isin(("SLC30A10", "EPRS1"))].drop(columns="tissues_of_interest").to_string(index=False))
print("\n--- SLC30A10 RNA-seq, tissues of interest ---")
for r in summ[(summ["gene"] == "SLC30A10") & summ["output_type"].astype(str).str.contains("RNA", case=False)].itertuples():
    print(f"{r.rsid:12s} {r.tissues_of_interest}")

# 2. lead variant: REF vs ALT RNA-seq summed over SLC30A10 and EPRS1 exons, tissues of interest
var, interval = make(LEAD)
tx = json.load(open("data_public/ucsc_refseq_region.json"))["ncbiRefSeqSelect"]
EXONS = {t["name2"]: list(zip(map(int, t["exonStarts"].strip(",").split(",")),
                              map(int, t["exonEnds"].strip(",").split(","))))
         for t in tx if t["name2"] in ("SLC30A10", "EPRS1")}
if T_RNA:
    try:
        pr = model.predict_variant(interval=interval, variant=var, ontology_terms=T_RNA,
                                   requested_outputs=[dna_client.OutputType.RNA_SEQ])
        md = pr.reference.rna_seq.metadata.reset_index(drop=True)
        rows = []
        for gene, ex in EXONS.items():
            idx = np.concatenate([np.arange(max(s, interval.start), min(e, interval.end)) - interval.start
                                  for s, e in ex])
            r = pr.reference.rna_seq.values[idx].sum(0); a = pr.alternate.rna_seq.values[idx].sum(0)
            for j in range(len(md)):
                rows.append(dict(gene=gene, track=md.loc[j, "name"], strand=md.loc[j, "strand"],
                                 biosample=md.loc[j, "biosample_name"], ref=r[j], alt=a[j],
                                 log2fc=np.log2((a[j] + 1e-3) / (r[j] + 1e-3))))
        ex_df = pd.DataFrame(rows)
        ex_df.to_csv(f"{OUT}/rna_exons_lead.csv", index=False)
        print("\n--- rs4846607: RNA-seq summed over exons (SLC30A10 and EPRS1 are on the minus strand) ---")
        print(ex_df.to_string(index=False))
    except Exception as e:
        print("exon RNA-seq skipped:", repr(e)); traceback.print_exc()

# 3. plot: lead variant, RNA-seq and DNase, REF vs ALT, around SLC30A10
try:
    import matplotlib; matplotlib.use("Agg")
    from alphagenome.visualization import plot_components
    # at most 50 tracks can be plotted: liver, small intestine and kidney only
    PLOT_TERMS = ["UBERON:0002107", "UBERON:0002108", "UBERON:0002113"]
    po = model.predict_variant(interval=interval, variant=var, ontology_terms=PLOT_TERMS,
                               requested_outputs=[dna_client.OutputType.RNA_SEQ, dna_client.OutputType.DNASE])
    zoom = genome.Interval("chr1", 219890000, 219990000)   # rs6541114, SLC30A10 and the 3' end of EPRS1
    fig = plot_components.plot(
        [plot_components.OverlaidTracks(tdata={"REF (G)": po.reference.rna_seq, "ALT (A)": po.alternate.rna_seq},
                                        colors={"REF (G)": "dimgrey", "ALT (A)": "red"}),
         plot_components.OverlaidTracks(tdata={"REF (G)": po.reference.dnase, "ALT (A)": po.alternate.dnase},
                                        colors={"REF (G)": "dimgrey", "ALT (A)": "red"})],
        interval=zoom, annotations=[plot_components.VariantAnnotation([var])])
    fig.savefig(f"{OUT}/tracks_lead.png", dpi=150, bbox_inches="tight")
except Exception as e:
    print("plot skipped:", e)
print("\ndone; outputs in", OUT)
