#!/usr/bin/env bash
# Compute Jiaji selection statistics: DAF, FST, iHS, XPEHH, and XPnSL.
#
# Inputs:
#   data/snp/qc.snps.vcf.gz
#   data/population/jiaji.sample.list
#   data/population/other.sample.list
# Outputs:
#   results/cms/phased.vcf.gz
#   results/cms/daf, fst, ihs, xpehh, xpnsl
#
# Example:
#   bash 07_cms/01_selection_stats.sh

set -euo pipefail

VCF="${VCF:-data/snp/qc.snps.vcf.gz}"
JJ="${JJ:-data/population/jiaji.sample.list}"
OTHER="${OTHER:-data/population/other.sample.list}"
OUTDIR="${OUTDIR:-results/cms}"
THREADS="${THREADS:-16}"
SELSCAN="${SELSCAN:-selscan}"
NORM="${NORM:-norm}"

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  sed -n '2,15p' "$0"
  exit 0
fi

mkdir -p "${OUTDIR}"/{vcf,map,freq,fst,ihs,xpehh,xpnsl}

bcftools annotate --set-id '%CHROM:%POS' "${VCF}" -Oz -o "${OUTDIR}/snps.ID.vcf.gz"
tabix -f -p vcf "${OUTDIR}/snps.ID.vcf.gz"

bcftools query -f '%CHROM\t%ID\t0\t%POS\n' "${OUTDIR}/snps.ID.vcf.gz" > "${OUTDIR}/plink.map"
beagle gt="${OUTDIR}/snps.ID.vcf.gz" out="${OUTDIR}/phased" map="${OUTDIR}/plink.map"
tabix -f -p vcf "${OUTDIR}/phased.vcf.gz"

bcftools view -S "${JJ}" "${OUTDIR}/phased.vcf.gz" -Oz -o "${OUTDIR}/jiaji.vcf.gz"
bcftools view -S "${OTHER}" "${OUTDIR}/phased.vcf.gz" -Oz -o "${OUTDIR}/other.vcf.gz"
tabix -f -p vcf "${OUTDIR}/jiaji.vcf.gz"
tabix -f -p vcf "${OUTDIR}/other.vcf.gz"

vcftools --gzvcf "${OUTDIR}/jiaji.vcf.gz" --freq --out "${OUTDIR}/freq/jiaji"
vcftools --gzvcf "${OUTDIR}/other.vcf.gz" --freq --out "${OUTDIR}/freq/other"

vcftools --gzvcf "${OUTDIR}/phased.vcf.gz" \
  --weir-fst-pop "${JJ}" \
  --weir-fst-pop "${OTHER}" \
  --out "${OUTDIR}/fst/jiaji_vs_other"

"${SELSCAN}" --ihs --threads "${THREADS}" \
  --vcf "${OUTDIR}/jiaji.vcf.gz" --map "${OUTDIR}/plink.map" \
  --out "${OUTDIR}/ihs/jiaji"
"${NORM}" --ihs --files "${OUTDIR}/ihs/jiaji.ihs.out"

"${SELSCAN}" --xpehh --threads "${THREADS}" \
  --vcf "${OUTDIR}/jiaji.vcf.gz" --vcf-ref "${OUTDIR}/other.vcf.gz" \
  --map "${OUTDIR}/plink.map" --out "${OUTDIR}/xpehh/jiaji_vs_other"
"${NORM}" --xpehh --files "${OUTDIR}/xpehh/jiaji_vs_other.xpehh.out"

"${SELSCAN}" --xpnsl --threads "${THREADS}" \
  --vcf "${OUTDIR}/jiaji.vcf.gz" --vcf-ref "${OUTDIR}/other.vcf.gz" \
  --map "${OUTDIR}/plink.map" --out "${OUTDIR}/xpnsl/jiaji_vs_other"
"${NORM}" --xpnsl --files "${OUTDIR}/xpnsl/jiaji_vs_other.xpnsl.out"

echo "Wrote selection statistics under ${OUTDIR}"
