#!/usr/bin/env bash
# Extract chr1:219,419,846-220,419,846 (rs4846607 +/- 500 kb, GRCh38) from the harmonised occurrence cohorts, the
# AoU SPARE recurrence GWAS and the occurrence metas into $DIR_SLC/data_ours/. Streams with awk (low memory).
# Run from this folder:  bash 00_extract_region.sh
set -euo pipefail
. ../config_local.sh
D="$DIR_SLC/data_ours"; mkdir -p "$D"
LO=219419846; HI=220419846
for c in ukb_wgs_eur mvp_eur mvp_afr mvp_his finngen_r12 bbj_eas aou_eur aou_afr aou_amr aou_eas aou_mid aou_sas; do
  gzcat "$DIR_META/harmonised/$c.txt.gz" | awk -v lo=$LO -v hi=$HI 'NR==1 || ($8==1 && $9>=lo && $9<=hi)' > "$D/occ_$c.region.tsv"
done
for a in EUR AFR AMR EAS POOLED; do
  gzcat "$DIR_AOU_GWAS/${a}_SPARE/spare_chr1.txt.gz" | awk -v lo=$LO -v hi=$HI 'NR==1 || ($5>=lo && $5<=hi)' > "$D/aou_spare_$a.region.tsv"
done
# pooled SPARE export (effects on ALT): SNP chromosome position ref alt p beta se eaf N
gzcat "$DIR_AOU_GWAS/spare_method_compare/spare_pooled_sumstats.txt.gz" | awk -v lo=$LO -v hi=$HI 'NR==1 || ($2==1 && $3>=lo && $3<=hi)' > "$D/aou_spare_pooled_export.region.tsv"
# occurrence metas: leave-AoU-out IVW+LDSC (all ancestries and EUR) and the primary IVW+LDSC meta
gzcat "$DIR_META/leaveout_ldsc/aou/all_ivw.txt.gz" | awk -v lo=$LO -v hi=$HI 'NR==1 || ($3==1 && $4>=lo && $4<=hi)' > "$D/meta_occ_xaou_ivw_ldsc.region.tsv"
gzcat "$DIR_META/leaveout_ldsc/aou/eur_ivw.txt.gz" | awk -v lo=$LO -v hi=$HI 'NR==1 || ($3==1 && $4>=lo && $4<=hi)' > "$D/meta_occ_xaou_eur_ivw_ldsc.region.tsv"
gzcat "$DIR_META/primary/new_meta_ivw_ldsc.txt.gz" | awk -v lo=$LO -v hi=$HI 'NR==1 || ($3==1 && $4>=lo && $4<=hi)' > "$D/meta_occ_12cohort_ivw_ldsc.region.tsv"
echo done
