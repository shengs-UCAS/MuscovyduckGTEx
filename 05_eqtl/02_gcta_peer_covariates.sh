#!/usr/bin/env bash
# Build eQTL covariates: GCTA genotype PCs and PEER hidden factors.
#
# Inputs:
#   results/gwas/gwas_qc.bed/bim/fam     PLINK binary genotypes
#   results/eqtl/${TISSUE}.expression.bed
# Outputs:
#   results/eqtl/${TISSUE}.gcta_pca.eigenvec
#   results/eqtl/${TISSUE}.peer/X.csv
#   results/eqtl/${TISSUE}.covariates.txt   covariates x samples
#
# Example:
#   TISSUE=adipose bash 05_eqtl/02_gcta_peer_covariates.sh

set -euo pipefail

TISSUE="${TISSUE:-adipose}"
BFILE="${BFILE:-results/gwas/gwas_qc}"
BED="${BED:-results/eqtl/${TISSUE}.expression.bed}"
OUTDIR="${OUTDIR:-results/eqtl}"
N_PEER="${N_PEER:-10}"
N_PC="${N_PC:-10}"

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  sed -n '2,15p' "$0"
  exit 0
fi

mkdir -p "${OUTDIR}/${TISSUE}.peer"

gcta64 --bfile "${BFILE}" --autosome --make-grm --out "${OUTDIR}/${TISSUE}.grm"
gcta64 --grm "${OUTDIR}/${TISSUE}.grm" --pca "${N_PC}" --out "${OUTDIR}/${TISSUE}.gcta_pca"

# PEER expects a samples-by-genes matrix without a header.
python3 - "${BED}" "${OUTDIR}/${TISSUE}.peer_input.csv" <<'PY'
import sys
import pandas as pd
bed = pd.read_csv(sys.argv[1], sep="\t")
expr = bed.iloc[:, 4:].T
expr.to_csv(sys.argv[2], header=False, index=False)
PY

peertool -f "${OUTDIR}/${TISSUE}.peer_input.csv" -o "${OUTDIR}/${TISSUE}.peer" -n "${N_PEER}"

python3 - "${BED}" "${OUTDIR}/${TISSUE}.gcta_pca.eigenvec" "${OUTDIR}/${TISSUE}.peer/X.csv" \
  "${OUTDIR}/${TISSUE}.covariates.txt" "${N_PC}" "${N_PEER}" <<'PY'
import sys
import pandas as pd

bed_file, pca_file, peer_file, out_file, n_pc, n_peer = sys.argv[1:]
n_pc = int(n_pc)
n_peer = int(n_peer)
samples = list(pd.read_csv(bed_file, sep="\t", nrows=0).columns[4:])
pca = pd.read_csv(pca_file, sep=r"\s+", header=None)
# GCTA eigenvec: FID IID PC1...
pca.index = pca.iloc[:, 1].astype(str)
pcs = pca.loc[samples, list(range(2, 2 + n_pc))].T
pcs.index = [f"PC{i}" for i in range(1, n_pc + 1)]
pcs.columns = samples
peer = pd.read_csv(peer_file, header=None)
peer.index = [f"PEER{i}" for i in range(1, n_peer + 1)]
peer.columns = samples
cov = pd.concat([pcs, peer], axis=0)
cov.to_csv(out_file, sep="\t")
PY

echo "Wrote ${OUTDIR}/${TISSUE}.covariates.txt"
