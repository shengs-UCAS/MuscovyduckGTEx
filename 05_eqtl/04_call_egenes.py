#!/usr/bin/env python3
"""Call significant eGenes from tensorQTL permutation output.

Manuscript rule: permutation P < 0.05 and BH FDR Q < 0.05.

Inputs:
  --cis-qtl  ${tissue}.cis_qtl.txt.gz
Outputs:
  --out      eGene table

Example:
  python 05_eqtl/04_call_egenes.py \\
    --cis-qtl results/eqtl/adipose.cis_qtl.txt.gz \\
    --out results/eqtl/adipose.egenes.tsv
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


EXAMPLE_COMMAND = """Example:
  python 05_eqtl/04_call_egenes.py \\
    --cis-qtl results/eqtl/adipose.cis_qtl.txt.gz \\
    --out results/eqtl/adipose.egenes.tsv
"""


def bh_fdr(pvalues: np.ndarray) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
    n = p.size
    order = np.argsort(p)
    ranked = p[order]
    adj = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        prev = min(prev, ranked[i] * n / (i + 1.0))
        adj[i] = prev
    out = np.empty(n, dtype=float)
    out[order] = np.clip(adj, 0.0, 1.0)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Identify eGenes by permutation P and BH FDR.",
        epilog=EXAMPLE_COMMAND,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--cis-qtl", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--perm-cutoff", type=float, default=0.05)
    parser.add_argument("--fdr-cutoff", type=float, default=0.05)
    args = parser.parse_args()

    df = pd.read_csv(args.cis_qtl, sep="\t")
    p_col = "pval_beta" if "pval_beta" in df.columns else "pval_perm"
    df["qval"] = bh_fdr(df[p_col].to_numpy())
    egene = df.loc[(df[p_col] < args.perm_cutoff) & (df["qval"] < args.fdr_cutoff)].copy()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    egene.to_csv(args.out, sep="\t", index=False)
    print(f"eGenes: {len(egene)} / {len(df)}")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
