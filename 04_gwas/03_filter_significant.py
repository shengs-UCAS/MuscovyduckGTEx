#!/usr/bin/env python3
"""Keep GEMMA variants with P <= 1e-6 as high-priority association candidates.

Inputs:
  --assoc-dir  directory of GEMMA *.assoc.txt files
Outputs:
  --out        concatenated significant SNP table

Example:
  python 04_gwas/03_filter_significant.py \\
    --assoc-dir results/gwas/gemma \\
    --out results/gwas/gemma/significant_p1e-6.tsv
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


EXAMPLE_COMMAND = """Example:
  python 04_gwas/03_filter_significant.py \\
    --assoc-dir results/gwas/gemma \\
    --out results/gwas/gemma/significant_p1e-6.tsv
"""


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Filter GEMMA association files at P <= 1e-6.",
        epilog=EXAMPLE_COMMAND,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--assoc-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--p-cutoff", type=float, default=1e-6)
    parser.add_argument("--p-col", default="p_wald")
    args = parser.parse_args()

    frames = []
    for path in sorted(args.assoc_dir.glob("*.assoc.txt")):
        trait = path.name.replace(".assoc.txt", "")
        df = pd.read_csv(path, sep="\t")
        if args.p_col not in df.columns:
            raise SystemExit(f"{path} is missing column {args.p_col}")
        hit = df.loc[df[args.p_col] <= args.p_cutoff].copy()
        hit.insert(0, "trait", trait)
        frames.append(hit)

    out = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False)
    print(f"Significant rows: {len(out)}")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
