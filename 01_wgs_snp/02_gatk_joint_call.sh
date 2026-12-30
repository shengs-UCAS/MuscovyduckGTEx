#!/usr/bin/env bash
# Call SNPs with GATK4: per-sample GVCF, joint genotyping, SNP hard filters.
#
# Inputs:
#   data/reference/genome.fa
#   results/wgs/*.sorted.bam
#   data/wgs/sample.list          one sample ID per line
# Outputs:
#   results/gatk/${SAMPLE}.g.vcf.gz
#   results/gatk/joint.vcf.gz
#   results/gatk/joint.snp.filtered.vcf.gz
#
# Example:
#   bash 01_wgs_snp/02_gatk_joint_call.sh

set -euo pipefail

REF="${REF:-data/reference/genome.fa}"
SAMPLE_LIST="${SAMPLE_LIST:-data/wgs/sample.list}"
BAMDIR="${BAMDIR:-results/wgs}"
OUTDIR="${OUTDIR:-results/gatk}"

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  sed -n '2,16p' "$0"
  exit 0
fi

mkdir -p "${OUTDIR}/gvcf"

if [[ ! -s "${REF%.fa}.dict" && ! -s "${REF}.dict" ]]; then
  gatk CreateSequenceDictionary -R "${REF}"
fi

while IFS= read -r SAMPLE; do
  [[ -z "${SAMPLE}" ]] && continue
  gatk HaplotypeCaller \
    -R "${REF}" \
    -I "${BAMDIR}/${SAMPLE}.sorted.bam" \
    -O "${OUTDIR}/gvcf/${SAMPLE}.g.vcf.gz" \
    -ERC GVCF
done < "${SAMPLE_LIST}"

GVCF_ARGS=()
while IFS= read -r SAMPLE; do
  [[ -z "${SAMPLE}" ]] && continue
  GVCF_ARGS+=(-V "${OUTDIR}/gvcf/${SAMPLE}.g.vcf.gz")
done < "${SAMPLE_LIST}"

gatk GenomicsDBImport \
  -R "${REF}" \
  "${GVCF_ARGS[@]}" \
  --genomicsdb-workspace-path "${OUTDIR}/genomicsdb" \
  --intervals data/reference/chromosomes.list

gatk GenotypeGVCFs \
  -R "${REF}" \
  -V "gendb://${OUTDIR}/genomicsdb" \
  -O "${OUTDIR}/joint.vcf.gz"

gatk SelectVariants \
  -R "${REF}" \
  -V "${OUTDIR}/joint.vcf.gz" \
  --select-type-to-include SNP \
  -O "${OUTDIR}/joint.snp.vcf.gz"

# GATK hard filters commonly used before downstream frequency filtering.
gatk VariantFiltration \
  -R "${REF}" \
  -V "${OUTDIR}/joint.snp.vcf.gz" \
  --filter-expression "QD < 2.0 || FS > 60.0 || MQ < 40.0 || MQRankSum < -12.5 || ReadPosRankSum < -8.0 || SOR > 3.0" \
  --filter-name "gatk_snp_hardfilter" \
  -O "${OUTDIR}/joint.snp.filtered.vcf.gz"

echo "Wrote ${OUTDIR}/joint.snp.filtered.vcf.gz"
