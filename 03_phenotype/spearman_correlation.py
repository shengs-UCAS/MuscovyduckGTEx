#!/usr/bin/env python3
"""Spearman correlations among retained traits with BH-FDR.

Inputs:
  --pheno       phenotype table with IID and trait columns
  --trait-list  optional file with one trait name per line
Outputs:
  --out-dir     pairwise table, correlation matrix, P-value matrix, FDR matrix

Example:
  python 03_phenotype/spearman_correlation.py \\
    --pheno data/phenotype/phenotype.tsv \\
    --trait-list data/phenotype/trait.list \\
    --out-dir results/phenotype/spearman
"""

from __future__ import annotations

import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


EXAMPLE_COMMAND = """Example:
  python 03_phenotype/spearman_correlation.py \\
    --pheno data/phenotype/phenotype.tsv \\
    --trait-list data/phenotype/trait.list \\
    --out-dir results/phenotype/spearman
"""


def bh_fdr(pvalues: np.ndarray) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
    n = p.size
    order = np.argsort(p)
    ranked = p[order]
    adj = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        value = ranked[i] * n / (i + 1)
        prev = min(prev, value)
        adj[i] = prev
    out = np.empty(n, dtype=float)
    out[order] = np.clip(adj, 0.0, 1.0)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Pairwise Spearman correlations with Benjamini-Hochberg FDR.",
        epilog=EXAMPLE_COMMAND,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--pheno", type=Path, required=True)
    parser.add_argument("--trait-list", type=Path, default=None)
    parser.add_argument("--id-col", default="IID")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--fdr-cutoff", type=float, default=0.05)
    args = parser.parse_args()

    pheno = pd.read_csv(args.pheno, sep="\t")
    if args.trait_list is not None:
        traits = [line.strip() for line in args.trait_list.read_text().splitlines() if line.strip()]
    else:
        traits = [c for c in pheno.columns if c != args.id_col]

    missing = [t for t in traits if t not in pheno.columns]
    if missing:
        raise SystemExit(f"Traits missing from phenotype table: {missing}")

    values = pheno[traits].apply(pd.to_numeric, errors="coerce")
    n_traits = len(traits)
    corr = pd.DataFrame(np.eye(n_traits), index=traits, columns=traits)
    pval = pd.DataFrame(np.zeros((n_traits, n_traits)), index=traits, columns=traits)
    rows = []

    for a, b in combinations(traits, 2):
        pair = values[[a, b]].dropna()
        if len(pair) < 3:
            rho, p = np.nan, np.nan
        else:
            rho, p = stats.spearmanr(pair[a], pair[b])
        corr.loc[a, b] = corr.loc[b, a] = rho
        pval.loc[a, b] = pval.loc[b, a] = p
        rows.append({"trait_1": a, "trait_2": b, "n": len(pair), "spearman_rho": rho, "p_value": p})

    pair_table = pd.DataFrame(rows)
    pair_table["fdr"] = bh_fdr(pair_table["p_value"].fillna(1.0).to_numpy())
    pair_table["significant_fdr"] = pair_table["fdr"] < args.fdr_cutoff

    fdr = pd.DataFrame(np.zeros((n_traits, n_traits)), index=traits, columns=traits)
    for rec in pair_table.itertuples(index=False):
        fdr.loc[rec.trait_1, rec.trait_2] = rec.fdr
        fdr.loc[rec.trait_2, rec.trait_1] = rec.fdr

    args.out_dir.mkdir(parents=True, exist_ok=True)
    pair_table.to_csv(args.out_dir / "pairwise_spearman.tsv", sep="\t", index=False)
    corr.to_csv(args.out_dir / "spearman_rho.tsv", sep="\t")
    pval.to_csv(args.out_dir / "spearman_pvalue.tsv", sep="\t")
    fdr.to_csv(args.out_dir / "spearman_fdr.tsv", sep="\t")
    print(f"Traits: {n_traits}; pairwise tests: {len(pair_table)}")
    print(f"Wrote {args.out_dir}")


if __name__ == "__main__":
    main()
