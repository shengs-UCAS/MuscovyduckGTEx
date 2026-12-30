#!/usr/bin/env bash
# Pairwise Weir-Cockerham FST among four populations with VCFtools.
#
# Inputs:
#   results/snp/qc.biallelic.maf05.autosome.vcf.gz
#   data/population/{pop}.sample.list
# Outputs:
#   results/fst/{pop1}_vs_{pop2}.weir.fst
#   results/fst/pairwise_mean_fst.tsv
#
# Example:
#   bash 01_wgs_snp/06_pairwise_fst.sh

set -euo pipefail

VCF="${VCF:-results/snp/qc.biallelic.maf05.autosome.vcf.gz}"
POPDIR="${POPDIR:-data/population}"
OUTDIR="${OUTDIR:-results/fst}"
POPS=(${POPS:-bx hx jj jx})

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  sed -n '2,14p' "$0"
  exit 0
fi

mkdir -p "${OUTDIR}"
echo -e "population_1\tpopulation_2\tmean_fst\tn_sites" > "${OUTDIR}/pairwise_mean_fst.tsv"

for ((i = 0; i < ${#POPS[@]}; i++)); do
  for ((j = i + 1; j < ${#POPS[@]}; j++)); do
    POP1="${POPS[$i]}"
    POP2="${POPS[$j]}"
    vcftools --gzvcf "${VCF}" \
      --weir-fst-pop "${POPDIR}/${POP1}.sample.list" \
      --weir-fst-pop "${POPDIR}/${POP2}.sample.list" \
      --out "${OUTDIR}/${POP1}_vs_${POP2}"

    awk -v p1="${POP1}" -v p2="${POP2}" '
      NR > 1 && $3 != "nan" && $3 != "-nan" && $3 != "NA" {
        sum += $3; n += 1
      }
      END {
        mean = (n > 0) ? sum / n : "NA"
        printf "%s\t%s\t%s\t%d\n", p1, p2, mean, n
      }
    ' "${OUTDIR}/${POP1}_vs_${POP2}.weir.fst" >> "${OUTDIR}/pairwise_mean_fst.tsv"
  done
done

echo "Wrote ${OUTDIR}/pairwise_mean_fst.tsv"
