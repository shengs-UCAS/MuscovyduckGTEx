#!/usr/bin/env bash
# PLINK2 SNP QC and genotype PCA covariates for GEMMA.
# Filters: SNP call rate < 95% (--geno 0.05), MAF < 0.01, HWE P < 1e-6.
#
# Inputs:
#   data/snp/qc.snps.vcf.gz
# Outputs:
#   results/gwas/gwas_qc.pgen/.pvar/.psam
#   results/gwas/gwas_pca.eigenvec
#
# Example:
#   bash 04_gwas/01_plink2_qc_pca.sh

set -euo pipefail

VCF="${VCF:-data/snp/qc.snps.vcf.gz}"
OUTDIR="${OUTDIR:-results/gwas}"
THREADS="${THREADS:-16}"

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  sed -n '2,14p' "$0"
  exit 0
fi

mkdir -p "${OUTDIR}"

plink2 --vcf "${VCF}" \
  --chr-set 39 \
  --allow-extra-chr \
  --make-pgen \
  --out "${OUTDIR}/gwas_raw" \
  --threads "${THREADS}"

plink2 --pfile "${OUTDIR}/gwas_raw" \
  --chr-set 39 \
  --geno 0.05 \
  --maf 0.01 \
  --hwe 1e-6 \
  --make-pgen \
  --out "${OUTDIR}/gwas_qc" \
  --threads "${THREADS}"

plink2 --pfile "${OUTDIR}/gwas_qc" \
  --chr-set 39 \
  --indep-pairwise 50 5 0.2 \
  --out "${OUTDIR}/gwas_pruned" \
  --threads "${THREADS}"

plink2 --pfile "${OUTDIR}/gwas_qc" \
  --chr-set 39 \
  --extract "${OUTDIR}/gwas_pruned.prune.in" \
  --pca 10 \
  --out "${OUTDIR}/gwas_pca" \
  --threads "${THREADS}"

echo "Wrote ${OUTDIR}/gwas_qc.pgen and ${OUTDIR}/gwas_pca.eigenvec"
