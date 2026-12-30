#!/usr/bin/env python3
"""Convert DAF, FST, iHS, XPEHH, and XPnSL into P values for CMS.

Inputs:
  --daf     SNP, DAF
  --fst     SNP, FST
  --ihs     SNP, iHS
  --xpehh   SNP, XPEHH
  --xpnsl   SNP, XPnSL
Output:
  --out     SNP plus five P-value columns

Example:
  python 07_cms/02_cms_pvalues.py \\
    --daf results/cms/daf.tsv --fst results/cms/fst.tsv \\
    --ihs results/cms/ihs.tsv --xpehh results/cms/xpehh.tsv \\
    --xpnsl results/cms/xpnsl.tsv --out results/cms/cms_pvalues.tsv
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


EXAMPLE_COMMAND = """Example:
  python 07_cms/02_cms_pvalues.py \\
    --daf results/cms/daf.tsv --fst results/cms/fst.tsv \\
    --ihs results/cms/ihs.tsv --xpehh results/cms/xpehh.tsv \\
    --xpnsl results/cms/xpnsl.tsv --out results/cms/cms_pvalues.tsv
"""


def read_two_col(path: Path, value_name: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    if df.shape[1] < 2:
        raise SystemExit(f"{path} needs at least two columns")
    out = df.iloc[:, :2].copy()
    out.columns = ["SNP", value_name]
    out[value_name] = pd.to_numeric(out[value_name], errors="coerce")
    return out


def beta_upper_p(values: pd.Series) -> pd.Series:
    x = values.abs().clip(lower=0, upper=1 - 1e-8)
    valid = x.dropna()
    mu = float(valid.mean())
    var = float(valid.var(ddof=1))
    if var <= 0 or mu * (1 - mu) <= var:
        return pd.Series(np.where(values.isna(), 1.0, 0.5), index=values.index)
    alpha = mu * (mu * (1 - mu) / var - 1)
    beta = (1 - mu) * (mu * (1 - mu) / var - 1)
    p = 1.0 - stats.beta.cdf(x, alpha, beta)
    p[values.isna()] = 1.0
    return p


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute CMS component P values.",
        epilog=EXAMPLE_COMMAND,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--daf", type=Path, required=True)
    parser.add_argument("--fst", type=Path, required=True)
    parser.add_argument("--ihs", type=Path, required=True)
    parser.add_argument("--xpehh", type=Path, required=True)
    parser.add_argument("--xpnsl", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    daf = read_two_col(args.daf, "DAF")
    fst = read_two_col(args.fst, "FST")
    ihs = read_two_col(args.ihs, "IHS")
    xpehh = read_two_col(args.xpehh, "XPEHH")
    xpnsl = read_two_col(args.xpnsl, "XPnSL")

    merged = daf.merge(fst, on="SNP").merge(ihs, on="SNP").merge(xpehh, on="SNP").merge(xpnsl, on="SNP")
    merged["pDAF"] = beta_upper_p(merged["DAF"])
    merged["pFST"] = beta_upper_p(merged["FST"].clip(lower=0))
    merged["pIHS"] = 2.0 * stats.norm.sf(np.abs(merged["IHS"]))
    merged["pXPEHH"] = np.where(merged["XPEHH"] <= 0, 1.0, 2.0 * stats.norm.sf(merged["XPEHH"]))
    merged["pXPnSL"] = np.where(merged["XPnSL"] <= 0, 1.0, 2.0 * stats.norm.sf(merged["XPnSL"]))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {args.out} with {len(merged)} SNPs")


if __name__ == "__main__":
    main()
