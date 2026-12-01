#!/usr/bin/env bash
# 1000 Genomes high-coverage (30x, GRCh38) phased genotypes of the unrelated EUR samples (no parent in the
# pedigree) for chr1:219,419,846-220,419,846 (rs4846607 +/- 500 kb), MAF >= 1% in those samples (bcftools
# recomputes AC/AN after -S). Same command as ../umod/01_kg_eur_region.sh with the SLC30A10 window.
# Output: $DIR_SLC/data_public/kg_eur_region.gt.tsv (POS, REF, ALT, one GT column per sample; no header),
# plus kg_samples.txt (pedigree) and eur_ids.txt (sample list). Requires bcftools and remote https access.
# Run from this folder:  bash 01_kg_eur_region.sh
set -euo pipefail
. ../config_local.sh
D="$DIR_SLC/data_public"; mkdir -p "$D"
KG=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
curl -s "$KG/20130606_g1k_3202_samples_ped_population.txt" > "$D/kg_samples.txt"
awk 'NR > 1 && $7 == "EUR" && $3 == "0" && $4 == "0" {print $2}' "$D/kg_samples.txt" > "$D/eur_ids.txt"
VCF="$KG/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr1.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
bcftools view -S "$D/eur_ids.txt" -r chr1:219419846-220419846 -q 0.01:minor "$VCF" 2> "$D/kg.err" |
  bcftools query -f '%POS\t%REF\t%ALT[\t%GT]\n' > "$D/kg_eur_region.gt.tsv"
echo "$(wc -l < "$D/kg_eur_region.gt.tsv") variants, $(wc -l < "$D/eur_ids.txt") samples"
