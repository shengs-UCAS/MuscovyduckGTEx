#!/usr/bin/env bash
# Align 150-bp paired-end WGS reads to the Muscovy duck reference with BWA-MEM.
#
# Inputs:
#   data/reference/genome.fa
#   data/wgs/${SAMPLE}_1.fq.gz
#   data/wgs/${SAMPLE}_2.fq.gz
# Outputs:
#   results/wgs/${SAMPLE}.sorted.bam
#   results/wgs/${SAMPLE}.sorted.bam.bai
#
# Example:
#   SAMPLE=sample01 THREADS=16 bash 01_wgs_snp/01_bwa_align.sh

set -euo pipefail

SAMPLE="${SAMPLE:-sample01}"
THREADS="${THREADS:-16}"
REF="${REF:-data/reference/genome.fa}"
R1="${R1:-data/wgs/${SAMPLE}_1.fq.gz}"
R2="${R2:-data/wgs/${SAMPLE}_2.fq.gz}"
OUTDIR="${OUTDIR:-results/wgs}"

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  sed -n '2,14p' "$0"
  exit 0
fi

mkdir -p "${OUTDIR}"

if [[ ! -s "${REF}.bwt" ]]; then
  bwa index "${REF}"
fi
if [[ ! -s "${REF}.fai" ]]; then
  samtools faidx "${REF}"
fi

bwa mem -t "${THREADS}" \
  -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:BGI\tLB:${SAMPLE}" \
  "${REF}" "${R1}" "${R2}" \
  | samtools sort -@ "${THREADS}" -o "${OUTDIR}/${SAMPLE}.sorted.bam"

samtools index -@ "${THREADS}" "${OUTDIR}/${SAMPLE}.sorted.bam"
samtools flagstat "${OUTDIR}/${SAMPLE}.sorted.bam" > "${OUTDIR}/${SAMPLE}.flagstat.txt"

echo "Wrote ${OUTDIR}/${SAMPLE}.sorted.bam"
