#!/usr/bin/env python3
"""Classify fd-eQTL and he-eQTL from two-population fine-mapping tables.

fd-eQTL:
  95% credible sets of the two populations are disjoint, and MAF < 0.05 in
  one population.

he-eQTL:
  the variant belongs to a signal shared by the two populations, but the
  confidence intervals of its effect estimates do not overlap.

Inputs:
  --cs-pop1 / --cs-pop2   credible-set tables with gene, variant_id, maf
  --effects               shared-signal effects with beta/se in both populations
Outputs:
  --out-fd / --out-he

Example:
  python 05_eqtl/08_classify_fd_he.py \\
    --cs-pop1 results/eqtl/jiaji.credible_sets.tsv \\
    --cs-pop2 results/eqtl/pooled.credible_sets.tsv \\
    --effects results/eqtl/shared_signal_effects.tsv \\
    --out-fd results/eqtl/fd_eqtl.tsv \\
    --out-he results/eqtl/he_eqtl.tsv
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from scipy.stats import norm


EXAMPLE_COMMAND = """Example:
  python 05_eqtl/08_classify_fd_he.py \\
    --cs-pop1 results/eqtl/jiaji.credible_sets.tsv \\
    --cs-pop2 results/eqtl/pooled.credible_sets.tsv \\
    --effects results/eqtl/shared_signal_effects.tsv \\
    --out-fd results/eqtl/fd_eqtl.tsv \\
    --out-he results/eqtl/he_eqtl.tsv
"""


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Classify fd-eQTL and he-eQTL variants.",
        epilog=EXAMPLE_COMMAND,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--cs-pop1", type=Path, required=True)
    parser.add_argument("--cs-pop2", type=Path, required=True)
    parser.add_argument("--effects", type=Path, required=True)
    parser.add_argument("--out-fd", type=Path, required=True)
    parser.add_argument("--out-he", type=Path, required=True)
    parser.add_argument("--maf-cutoff", type=float, default=0.05)
    parser.add_argument("--ci-alpha", type=float, default=0.05)
    args = parser.parse_args()

    cs1 = pd.read_csv(args.cs_pop1, sep="\t")
    cs2 = pd.read_csv(args.cs_pop2, sep="\t")
    effects = pd.read_csv(args.effects, sep="\t")

    fd_rows = []
    genes = sorted(set(cs1["gene"]).union(set(cs2["gene"])))
    for gene in genes:
        v1 = set(cs1.loc[cs1["gene"] == gene, "variant_id"])
        v2 = set(cs2.loc[cs2["gene"] == gene, "variant_id"])
        if not v1 or not v2 or (v1 & v2):
            continue
        sub1 = cs1.loc[cs1["gene"] == gene]
        sub2 = cs2.loc[cs2["gene"] == gene]
        maf1_min = float(sub1["maf"].min()) if "maf" in sub1.columns else 1.0
        maf2_min = float(sub2["maf"].min()) if "maf" in sub2.columns else 1.0
        if maf1_min < args.maf_cutoff or maf2_min < args.maf_cutoff:
            fd_rows.append(
                {
                    "gene": gene,
                    "n_cs_pop1": len(v1),
                    "n_cs_pop2": len(v2),
                    "min_maf_pop1": maf1_min,
                    "min_maf_pop2": maf2_min,
                    "classification": "fd-eQTL",
                }
            )

    z = float(norm.ppf(1.0 - args.ci_alpha / 2.0))
    he = effects.copy()
    he["ci1_lower"] = he["beta_pop1"] - z * he["se_pop1"]
    he["ci1_upper"] = he["beta_pop1"] + z * he["se_pop1"]
    he["ci2_lower"] = he["beta_pop2"] - z * he["se_pop2"]
    he["ci2_upper"] = he["beta_pop2"] + z * he["se_pop2"]
    he["classification"] = "shared"
    he.loc[
        (he["ci1_lower"] > he["ci2_upper"]) | (he["ci2_lower"] > he["ci1_upper"]),
        "classification",
    ] = "he-eQTL"
    he = he.loc[he["classification"] == "he-eQTL"].copy()

    args.out_fd.parent.mkdir(parents=True, exist_ok=True)
    args.out_he.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(fd_rows).to_csv(args.out_fd, sep="\t", index=False)
    he.to_csv(args.out_he, sep="\t", index=False)
    print(f"fd-eQTL genes: {len(fd_rows)}")
    print(f"he-eQTL variants: {len(he)}")


if __name__ == "__main__":
    main()
