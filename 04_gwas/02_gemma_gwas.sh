#!/usr/bin/env bash
# GEMMA mixed-linear-model GWAS with PC1-PC10 covariates and a kinship matrix.
# External phenotype files must use NA for missing values, not -9.
#
# Inputs:
#   results/gwas/gwas_qc.pgen/.pvar/.psam
#   results/gwas/gwas_pca.eigenvec
#   data/phenotype/phenotype.tsv     header: IID plus trait columns
#   data/phenotype/trait.list
# Outputs:
#   results/gwas/gemma/${TRAIT}.assoc.txt
#
# Example:
#   bash 04_gwas/02_gemma_gwas.sh

set -euo pipefail

PFILE="${PFILE:-results/gwas/gwas_qc}"
EIGENVEC="${EIGENVEC:-results/gwas/gwas_pca.eigenvec}"
PHENO="${PHENO:-data/phenotype/phenotype.tsv}"
TRAIT_LIST="${TRAIT_LIST:-data/phenotype/trait.list}"
OUTDIR="${OUTDIR:-results/gwas/gemma}"
TMPDIR="${TMPDIR:-results/gwas/gemma_tmp}"

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  sed -n '2,16p' "$0"
  exit 0
fi

mkdir -p "${OUTDIR}" "${TMPDIR}"

plink2 --pfile "${PFILE}" --make-bed --out "${TMPDIR}/gwas_qc_bed"
# GEMMA kinship can fail if FAM phenotype is the PLINK missing code -9.
awk 'BEGIN{OFS="\t"} {$6=1; print}' "${TMPDIR}/gwas_qc_bed.fam" > "${TMPDIR}/gwas_qc_bed.fam.tmp"
mv "${TMPDIR}/gwas_qc_bed.fam.tmp" "${TMPDIR}/gwas_qc_bed.fam"

python3 - "${TMPDIR}/gwas_qc_bed.fam" "${PHENO}" "${EIGENVEC}" "${TRAIT_LIST}" \
  "${TMPDIR}/gemma.phenotypes.tsv" "${TMPDIR}/gemma.covariates.tsv" <<'PY'
import sys
import pandas as pd

fam_file, pheno_file, eigen_file, trait_file, pheno_out, covar_out = sys.argv[1:]
fam = pd.read_csv(fam_file, sep=r"\s+", header=None, usecols=[1], names=["IID"], dtype=str)
pheno = pd.read_csv(pheno_file, sep="\t", dtype=str)
eigen = pd.read_csv(eigen_file, sep=r"\s+", dtype=str)
if "IID" not in eigen.columns:
    eigen = eigen.rename(columns={eigen.columns[1]: "IID"})
traits = [x.strip() for x in open(trait_file) if x.strip()]
pc_cols = [c for c in eigen.columns if str(c).startswith("PC")][:10]
if len(pc_cols) < 10:
    raise SystemExit("Need PC1-PC10 in the eigenvec file")

ph = fam.merge(pheno[["IID"] + traits], on="IID", how="left")
cv = fam.merge(eigen[["IID"] + pc_cols], on="IID", how="left")
ph[traits] = ph[traits].replace({"NA": pd.NA, "-9": pd.NA, "-9.0": pd.NA})
ph[traits] = ph[traits].apply(pd.to_numeric, errors="coerce")
cv[pc_cols] = cv[pc_cols].apply(pd.to_numeric, errors="coerce")
if cv[pc_cols].isna().any().any():
    raise SystemExit("Missing PCA covariates after IID merge")

ph[traits].to_csv(pheno_out, sep="\t", header=False, index=False, na_rep="NA")
cv[pc_cols].to_csv(covar_out, sep="\t", header=False, index=False)
PY

gemma -bfile "${TMPDIR}/gwas_qc_bed" -gk 1 -outdir "${OUTDIR}" -o kinship

trait_idx=0
while IFS= read -r TRAIT; do
  [[ -z "${TRAIT}" ]] && continue
  trait_idx=$((trait_idx + 1))
  gemma \
    -bfile "${TMPDIR}/gwas_qc_bed" \
    -k "${OUTDIR}/kinship.cXX.txt" \
    -c "${TMPDIR}/gemma.covariates.tsv" \
    -p "${TMPDIR}/gemma.phenotypes.tsv" \
    -n "${trait_idx}" \
    -lmm 4 \
    -miss 0.95 \
    -outdir "${OUTDIR}" \
    -o "${TRAIT}"
done < "${TRAIT_LIST}"

echo "Wrote GEMMA association files under ${OUTDIR}"
