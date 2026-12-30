#!/usr/bin/env bash
# Build a SnpEff database and annotate the QC SNP VCF.
#
# Inputs:
#   data/reference/genome.fa
#   data/reference/genes.gff
#   results/snp/qc.biallelic.maf05.vcf.gz
# Outputs:
#   results/snpeff/qc.snpeff.vcf.gz
#   results/snpeff/qc.snpeff.summary.html
#
# Example:
#   bash 01_wgs_snp/04_snpeff_annotate.sh

set -euo pipefail

GENOME_ID="${GENOME_ID:-muscovy}"
REF="${REF:-data/reference/genome.fa}"
GFF="${GFF:-data/reference/genes.gff}"
VCF="${VCF:-results/snp/qc.biallelic.maf05.vcf.gz}"
WORKDIR="${WORKDIR:-results/snpeff/db}"
OUTDIR="${OUTDIR:-results/snpeff}"

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  sed -n '2,15p' "$0"
  exit 0
fi

mkdir -p "${WORKDIR}/data/${GENOME_ID}" "${OUTDIR}"

cat > "${WORKDIR}/snpEff.config" <<EOF
data.dir = ${WORKDIR}/data
${GENOME_ID}.genome : Muscovy duck reference
EOF

cp "${GFF}" "${WORKDIR}/data/${GENOME_ID}/genes.gff"
cp "${REF}" "${WORKDIR}/data/${GENOME_ID}/sequences.fa"

snpEff build -c "${WORKDIR}/snpEff.config" -gff3 -v "${GENOME_ID}"

snpEff -Xmx16g ann \
  -c "${WORKDIR}/snpEff.config" \
  -nodownload -v \
  -stats "${OUTDIR}/qc.snpeff.summary.html" \
  "${GENOME_ID}" "${VCF}" \
  | bgzip -c > "${OUTDIR}/qc.snpeff.vcf.gz"

tabix -f -p vcf "${OUTDIR}/qc.snpeff.vcf.gz"
echo "Wrote ${OUTDIR}/qc.snpeff.vcf.gz"
