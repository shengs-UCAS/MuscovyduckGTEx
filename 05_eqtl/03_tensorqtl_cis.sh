#!/usr/bin/env bash
# Cis-eQTL mapping with tensorQTL. Default cis window is 1 Mb from the TSS.
#
# Inputs:
#   results/gwas/gwas_qc.pgen
#   results/eqtl/${TISSUE}.expression.bed
#   results/eqtl/${TISSUE}.covariates.txt
# Outputs:
#   results/eqtl/${TISSUE}.cis_qtl.txt.gz          permutation / eGene table
#   results/eqtl/${TISSUE}.cis_qtl_pairs.*.parquet nominal cis pairs
#   results/eqtl/${TISSUE}.cis_independent_qtl.txt.gz
#
# Example:
#   bash 05_eqtl/03_tensorqtl_cis.sh adipose

set -euo pipefail

TISSUE="${1:-adipose}"
PFILE="${PFILE:-results/gwas/gwas_qc}"
BED="${BED:-results/eqtl/${TISSUE}.expression.bed}"
COVAR="${COVAR:-results/eqtl/${TISSUE}.covariates.txt}"
OUTDIR="${OUTDIR:-results/eqtl}"
WINDOW="${WINDOW:-1000000}"

if [[ "${TISSUE}" == "-h" || "${TISSUE}" == "--help" ]]; then
  sed -n '2,16p' "$0"
  exit 0
fi

mkdir -p "${OUTDIR}"

# tensorQTL 1.0.8 accepts --mod; newer releases also accept --mode.
python3 -m tensorqtl "${PFILE}" "${BED}" "${OUTDIR}/${TISSUE}" \
  --covariates "${COVAR}" \
  --mod cis \
  --window "${WINDOW}"

python3 -m tensorqtl "${PFILE}" "${BED}" "${OUTDIR}/${TISSUE}" \
  --covariates "${COVAR}" \
  --mod cis_nominal \
  --window "${WINDOW}"

python3 -m tensorqtl "${PFILE}" "${BED}" "${OUTDIR}/${TISSUE}" \
  --covariates "${COVAR}" \
  --cis_output "${OUTDIR}/${TISSUE}.cis_qtl.txt.gz" \
  --mod cis_independent \
  --window "${WINDOW}"

echo "Wrote tensorQTL cis outputs for ${TISSUE} under ${OUTDIR}"
