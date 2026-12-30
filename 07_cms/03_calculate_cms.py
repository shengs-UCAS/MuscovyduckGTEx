#!/usr/bin/env python3
"""Calculate weighted CMS scores from five selection P values.

Each P value is converted to a two-sided standard-normal Z score.
Weights: DAF 0.20, FST 0.10, pIHS 0.20, XPEHH 0.25, XPnSL 0.25.

Inputs:
  --pvalues  table with pDAF, pFST, pIHS, pXPEHH, pXPnSL
Output:
  --out      same table plus CMS_Weighted and CMS_Non_Weighted

Example:
  python 07_cms/03_calculate_cms.py \\
    --pvalues results/cms/cms_pvalues.tsv \\
    --out results/cms/cms_scores.tsv
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm


EXAMPLE_COMMAND = """Example:
  python 07_cms/03_calculate_cms.py \\
    --pvalues results/cms/cms_pvalues.tsv \\
    --out results/cms/cms_scores.tsv
"""

WEIGHTS = {
    "pDAF": 0.20,
    "pFST": 0.10,
    "pIHS": 0.20,
    "pXPEHH": 0.25,
    "pXPnSL": 0.25,
}


def p_to_z(p: pd.Series) -> pd.Series:
    clipped = p.clip(lower=1e-10, upper=1.0).fillna(1.0)
    return pd.Series(norm.ppf(1.0 - clipped / 2.0), index=p.index)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute weighted and non-weighted CMS scores.",
        epilog=EXAMPLE_COMMAND,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--pvalues", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    df = pd.read_csv(args.pvalues, sep="\t")
    missing = [c for c in WEIGHTS if c not in df.columns]
    if missing:
        raise SystemExit(f"Missing P-value columns: {missing}")

    z = {col: p_to_z(df[col]) for col in WEIGHTS}
    df["CMS_Non_Weighted"] = sum(z.values())
    df["CMS_Weighted"] = sum(WEIGHTS[col] * z[col] for col in WEIGHTS)
    df = df.sort_values("CMS_Weighted", ascending=False)
    df["Rank"] = np.arange(1, len(df) + 1)
    df["Rank_ratio"] = df["Rank"] / float(len(df))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
