#!/usr/bin/env bash
# Fine-map cis-eGenes with tensorQTL SuSiE, separately by population.
#
# Inputs:
#   results/eqtl/${POP}/${TISSUE}.pgen prefix
#   results/eqtl/${POP}/${TISSUE}.expression.bed
#   results/eqtl/${POP}/${TISSUE}.covariates.txt
#   results/eqtl/${POP}/${TISSUE}.cis_qtl.txt.gz
# Output:
#   results/eqtl/${POP}/${TISSUE}.susie
#
# Example:
#   POP=jiaji TISSUE=adipose bash 05_eqtl/06_susie_finemap.sh

set -euo pipefail

POP="${POP:-jiaji}"
TISSUE="${TISSUE:-adipose}"
PFILE="${PFILE:-results/eqtl/${POP}/${TISSUE}}"
BED="${BED:-results/eqtl/${POP}/${TISSUE}.expression.bed}"
COVAR="${COVAR:-results/eqtl/${POP}/${TISSUE}.covariates.txt}"
CIS="${CIS:-results/eqtl/${POP}/${TISSUE}.cis_qtl.txt.gz}"
OUTDIR="${OUTDIR:-results/eqtl/${POP}}"
WINDOW="${WINDOW:-1000000}"

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  sed -n '2,16p' "$0"
  exit 0
fi

mkdir -p "${OUTDIR}"

# tensorQTL 1.0.8 accepts --mod; newer releases also accept --mode.
python3 -m tensorqtl "${PFILE}" "${BED}" "${OUTDIR}/${TISSUE}" \
  --covariates "${COVAR}" \
  --cis_output "${CIS}" \
  --mod cis_susie \
  --window "${WINDOW}"

echo "Wrote SuSiE outputs under ${OUTDIR}"
