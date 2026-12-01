#!/usr/bin/env bash
# Extract chr16:19,881,010-20,881,010 (rs77924615 +/- 500 kb, GRCh38) from the harmonised occurrence cohorts and
# the AoU SPARE recurrence GWAS into $DIR_UMOD/data_ours/. Streams with awk (low memory).
# Run from this folder:  bash 00_extract_region.sh
set -euo pipefail
. ../config_local.sh
D="$DIR_UMOD/data_ours"; mkdir -p "$D"
LO=19881010; HI=20881010
for c in ukb_wgs_eur mvp_eur finngen_r12 bbj_eas aou_eur; do
  gzcat "$DIR_META/harmonised/$c.txt.gz" | awk -v lo=$LO -v hi=$HI 'NR==1 || ($8==16 && $9>=lo && $9<=hi)' > "$D/occ_$c.region.tsv"
done
for a in EUR AFR AMR EAS; do
  gzcat "$DIR_AOU_GWAS/${a}_SPARE/spare_chr16.txt.gz" | awk -v lo=$LO -v hi=$HI 'NR==1 || ($5>=lo && $5<=hi)' > "$D/aou_spare_$a.region.tsv"
done
# SPARE MR-MEGA and pooled SPARE exports (effects on ALT): SNP chromosome position ref alt p beta se eaf N
gzcat "$DIR_AOU_GWAS/spare_mrmega_sumstats.txt.gz" | awk -v lo=$LO -v hi=$HI 'NR==1 || ($2==16 && $3>=lo && $3<=hi)' > "$D/aou_spare_mrmega.region.tsv"
gzcat "$DIR_AOU_GWAS/spare_method_compare/spare_pooled_sumstats.txt.gz" | awk -v lo=$LO -v hi=$HI 'NR==1 || ($2==16 && $3>=lo && $3<=hi)' > "$D/aou_spare_pooled_export.region.tsv"
echo done
