#!/usr/bin/env python3
"""Flag RNA-seq libraries that fail FarmGTEx-style QC.

A library is excluded when:
  unique mapping rate < 60%, or
  the fraction of annotated genes with TPM >= 0.1 is < 50%.

Inputs:
  --map-stats   TSV with columns sample, unique_mapping_rate
  --tpm         gene-by-sample TPM matrix, first column gene_id
Outputs:
  --out         TSV with keep/exclude flags

Example:
  python 02_rnaseq/02_sample_qc.py \\
    --map-stats data/rnaseq/mapping_stats.tsv \\
    --tpm data/rnaseq/tpm_matrix.tsv \\
    --out results/rnaseq/sample_qc.tsv
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


EXAMPLE_COMMAND = """Example:
  python 02_rnaseq/02_sample_qc.py \\
    --map-stats data/rnaseq/mapping_stats.tsv \\
    --tpm data/rnaseq/tpm_matrix.tsv \\
    --out results/rnaseq/sample_qc.tsv
"""


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Apply RNA-seq unique-mapping and TPM detection QC.",
        epilog=EXAMPLE_COMMAND,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--map-stats", type=Path, required=True)
    parser.add_argument("--tpm", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--min-unique-map", type=float, default=0.60)
    parser.add_argument("--tpm-threshold", type=float, default=0.1)
    parser.add_argument("--min-detected-gene-frac", type=float, default=0.50)
    args = parser.parse_args()

    mapping = pd.read_csv(args.map_stats, sep="\t")
    tpm = pd.read_csv(args.tpm, sep="\t")
    gene_col = tpm.columns[0]
    samples = [c for c in tpm.columns if c != gene_col]
    detected = (tpm[samples] >= args.tpm_threshold).sum(axis=0) / float(len(tpm))

    rows = []
    map_lookup = dict(zip(mapping["sample"].astype(str), mapping["unique_mapping_rate"]))
    for sample in samples:
        unique_rate = float(map_lookup.get(str(sample), float("nan")))
        detected_frac = float(detected[sample])
        keep = (
            unique_rate >= args.min_unique_map
            and detected_frac >= args.min_detected_gene_frac
        )
        rows.append(
            {
                "sample": sample,
                "unique_mapping_rate": unique_rate,
                "detected_gene_fraction": detected_frac,
                "keep": int(keep),
            }
        )

    out = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False)
    print(f"Kept {int(out['keep'].sum())} / {len(out)} libraries")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
