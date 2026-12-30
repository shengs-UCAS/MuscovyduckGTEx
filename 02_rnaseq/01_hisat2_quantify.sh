#!/usr/bin/env bash
# Align RNA-seq reads with HISAT2 and quantify genes with featureCounts and StringTie.
#
# Inputs:
#   data/reference/genome.fa
#   data/reference/genes.gtf
#   data/rnaseq/${SAMPLE}_1.fq.gz
#   data/rnaseq/${SAMPLE}_2.fq.gz
#   data/rnaseq/sample.list
# Outputs:
#   results/rnaseq/bam/${SAMPLE}.sorted.bam
#   results/rnaseq/featurecounts/gene_counts.txt
#   results/rnaseq/stringtie/${SAMPLE}/${SAMPLE}_gene_abundance.tab
#
# Example:
#   THREADS=16 bash 02_rnaseq/01_hisat2_quantify.sh

set -euo pipefail

THREADS="${THREADS:-16}"
REF="${REF:-data/reference/genome.fa}"
GTF="${GTF:-data/reference/genes.gtf}"
INDEX="${INDEX:-data/reference/hisat2_index/genome}"
SAMPLE_LIST="${SAMPLE_LIST:-data/rnaseq/sample.list}"
FQDIR="${FQDIR:-data/rnaseq}"
OUTDIR="${OUTDIR:-results/rnaseq}"

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  sed -n '2,16p' "$0"
  exit 0
fi

mkdir -p "$(dirname "${INDEX}")" "${OUTDIR}/bam" "${OUTDIR}/featurecounts" "${OUTDIR}/stringtie"

if [[ ! -s "${INDEX}.1.ht2" && ! -s "${INDEX}.1.ht2l" ]]; then
  hisat2-build -p "${THREADS}" "${REF}" "${INDEX}"
fi

BAM_FILES=()
while IFS= read -r SAMPLE; do
  [[ -z "${SAMPLE}" ]] && continue
  BAM="${OUTDIR}/bam/${SAMPLE}.sorted.bam"
  hisat2 -p "${THREADS}" --dta \
    -x "${INDEX}" \
    -1 "${FQDIR}/${SAMPLE}_1.fq.gz" \
    -2 "${FQDIR}/${SAMPLE}_2.fq.gz" \
    | samtools sort -@ "${THREADS}" -o "${BAM}"
  samtools index -@ "${THREADS}" "${BAM}"
  BAM_FILES+=("${BAM}")

  mkdir -p "${OUTDIR}/stringtie/${SAMPLE}"
  stringtie -p "${THREADS}" -G "${GTF}" -e \
    -A "${OUTDIR}/stringtie/${SAMPLE}/${SAMPLE}_gene_abundance.tab" \
    -o "${OUTDIR}/stringtie/${SAMPLE}/${SAMPLE}.gtf" \
    "${BAM}"
done < "${SAMPLE_LIST}"

featureCounts -p -T "${THREADS}" -t exon -g gene_id \
  -a "${GTF}" \
  -o "${OUTDIR}/featurecounts/gene_counts.txt" \
  "${BAM_FILES[@]}"

echo "Wrote HISAT2 BAMs, featureCounts matrix, and StringTie abundance tables."
