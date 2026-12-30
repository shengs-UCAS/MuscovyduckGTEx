#!/usr/bin/env bash
# Retain high-confidence biallelic SNPs with VCFtools.
# Manuscript filters: MAF > 0.05, missing rate < 0.1, biallelic.
# VCFtools --maf is inclusive, so --maf 0.05 keeps MAF >= 0.05.
#
# Inputs:
#   results/gatk/joint.snp.filtered.vcf.gz
# Outputs:
#   results/snp/qc.biallelic.maf05.vcf.gz
#
# Example:
#   bash 01_wgs_snp/03_filter_snps.sh

set -euo pipefail

INVCF="${INVCF:-results/gatk/joint.snp.filtered.vcf.gz}"
OUTDIR="${OUTDIR:-results/snp}"
PREFIX="${PREFIX:-qc.biallelic.maf05}"

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  sed -n '2,14p' "$0"
  exit 0
fi

mkdir -p "${OUTDIR}"

vcftools --gzvcf "${INVCF}" \
  --remove-filtered-all \
  --min-alleles 2 \
  --max-alleles 2 \
  --maf 0.05 \
  --max-missing 0.9 \
  --recode \
  --recode-INFO-all \
  --stdout \
  | bgzip -c > "${OUTDIR}/${PREFIX}.vcf.gz"

tabix -f -p vcf "${OUTDIR}/${PREFIX}.vcf.gz"
bcftools index -n "${OUTDIR}/${PREFIX}.vcf.gz"

echo "Wrote ${OUTDIR}/${PREFIX}.vcf.gz"
