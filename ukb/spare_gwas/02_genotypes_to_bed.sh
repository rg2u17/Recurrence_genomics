#!/usr/bin/env bash
# UK Biobank SPARE GWAS, step 2 of 3: per-chromosome PLINK BED of the stone formers for SPARE.bed,
# as in aou/notebooks/03_spare_gwas.ipynb (plink2 --keep <stone formers> --geno 0.05 --maf 0.01
# --make-bed), so MAF and call rate are computed within the recurrence cohort. Launches one Swiss
# Army Knife job per chromosome. Run in a RAP terminal (dx logged in to the project) after step 1.
# In : ukb_spare_eids.txt (step 1, in /spare_gwas_ukb/) and the DRAGEN WGS PLINK 2 files per chromosome
#      (GENO_DIR / GENO_STEM below, {CHR} = 1..22; edit them if the files differ). The script checks every
#      chromosome's .pgen/.pvar/.psam, and that /spare_gwas_ukb/bed/ is empty, before launching anything.
# Out: ukb_spare_chr{1..22}.bed/.bim/.fam, written by the jobs to /spare_gwas_ukb/bed/.
# Run: bash 02_genotypes_to_bed.sh
set -euo pipefail

PROJ_FOLDER="spare_gwas_ukb"                       # outputs of step 1 live here
GENO_DIR="/mnt/project/Bulk/DRAGEN WGS/DRAGEN population level WGS variants, PLINK format [500k release]"   # standard RAP bulk WGS PLINK folder
GENO_STEM="ukb24308_c{CHR}_b0_v1"                  # per-chromosome stem, {CHR} = 1..22
INSTANCE="mem2_ssd1_v2_x16"
CHROMS=$(seq 1 22)

# ---- 0. check the genotype files exist ---------------------------------------
# Through the /mnt/project mount, not `dx ls`: the UKB folder name contains
# "[500k release]", and dx may read the brackets as a glob pattern.
[ -d /mnt/project ] || { echo "run this on the RAP, where the project is mounted at /mnt/project"; exit 1; }
for c in $CHROMS; do
  stem="${GENO_STEM//\{CHR\}/$c}"
  for ext in pgen pvar psam; do
    [ -f "${GENO_DIR}/${stem}.${ext}" ] || { echo "missing: ${GENO_DIR}/${stem}.${ext} -- set GENO_DIR/GENO_STEM"; exit 1; }
  done
done
# step 1's keep-list via dx, not the mount: /mnt/project is a snapshot from session
# start and may not show a file uploaded since (the jobs mount the project afresh)
dx describe "/${PROJ_FOLDER}/ukb_spare_eids.txt" > /dev/null 2>&1 || { echo "run step 1 first (ukb_spare_eids.txt not found)"; exit 1; }
[ "$(dx ls "/${PROJ_FOLDER}/bed/" 2>/dev/null | wc -l)" -eq 0 ] || {
  echo "/${PROJ_FOLDER}/bed/ is not empty: clear it first (dx rm -r /${PROJ_FOLDER}/bed), or re-runs leave duplicate files"; exit 1; }
echo "genotype files found for chromosomes 1-22"

# ---- 1. one Swiss Army Knife job per chromosome --------------------------------
# The keep file is built inside the job from the .psam's own header, so it has the
# same ID columns as the genotypes (#IID only, or #FID IID).
# IDs are reset to <CHROM>:pos:REF:ALT -- '@' is the pvar's own CHROM, so no
# prefix is added (a literal 'chr' would give chrchr1 if CHROM is already chr1);
# the report reads REF/ALT from the ID's 3rd/4th fields, so either style works.
# --output-chr 26 writes numeric chromosome codes to the .bim: SPARE copies them
# into its Chr column, and the report parses that as an integer.
for c in $CHROMS; do
  stem="${GENO_STEM//\{CHR\}/$c}"
  pfile="${GENO_DIR}/${stem}"
  cmd="set -euo pipefail
awk 'NR==FNR { k[\$1]; next }
     FNR==1  { for (i = 1; i <= NF; i++) if (\$i == \"IID\" || \$i == \"#IID\") c = i
               print (c == 1 ? \"#IID\" : \"#FID\\tIID\"); next }
     (\$c in k) { print (c == 1 ? \$1 : \$1 \"\\t\" \$2) }' ukb_spare_eids.txt '${pfile}.psam' > keep_chr${c}.txt
echo \"keep: \$((\$(wc -l < keep_chr${c}.txt) - 1)) samples\"
plink2 --pfile '${pfile}' --keep keep_chr${c}.txt \
       --geno 0.05 --maf 0.01 \
       --set-all-var-ids '@:#:\$r:\$a' --new-id-max-allele-len 400 truncate \
       --output-chr 26 \
       --make-bed --out ukb_spare_chr${c}
rm keep_chr${c}.txt"
  dx run swiss-army-knife \
    -iin="/${PROJ_FOLDER}/ukb_spare_eids.txt" \
    -icmd="${cmd}" \
    --instance-type "${INSTANCE}" \
    --destination "/${PROJ_FOLDER}/bed/" \
    --name "spare_bed_chr${c}" \
    --priority normal -y --brief
done
echo "launched 22 jobs; monitor with: dx find jobs --name 'spare_bed_chr*' --state running"
echo "when all are done:  dx ls /${PROJ_FOLDER}/bed/   (expect ukb_spare_chr{1..22}.bed/.bim/.fam)"
