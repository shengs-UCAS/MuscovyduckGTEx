#!/usr/bin/env python3
"""Group SnpEff ANN effects into manuscript functional classes.

Inputs:
  --vcf  SnpEff-annotated VCF
Outputs:
  --out  TSV with one row per functional group and the SNP proportion

Example:
  python 01_wgs_snp/05_summarize_snpeff.py \\
    --vcf results/snpeff/qc.snpeff.vcf.gz \\
    --out results/snpeff/functional_group_summary.tsv
"""

from __future__ import annotations

import argparse
import gzip
from collections import Counter
from pathlib import Path


EXAMPLE_COMMAND = """Example:
  python 01_wgs_snp/05_summarize_snpeff.py \\
    --vcf results/snpeff/qc.snpeff.vcf.gz \\
    --out results/snpeff/functional_group_summary.tsv
"""

GROUP_ORDER = [
    "intergenic",
    "intronic",
    "flanking_upstream_downstream",
    "coding",
    "splice_region",
    "other",
]


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return path.open()


def location_group(effect: str) -> str:
    if effect == "intergenic_region":
        return "intergenic"
    if effect == "intron_variant":
        return "intronic"
    if effect in {"upstream_gene_variant", "downstream_gene_variant"}:
        return "flanking_upstream_downstream"
    if "splice" in effect:
        return "splice_region"
    if effect in {
        "synonymous_variant",
        "missense_variant",
        "stop_gained",
        "stop_lost",
        "start_lost",
        "frameshift_variant",
        "inframe_insertion",
        "inframe_deletion",
        "protein_altering_variant",
    }:
        return "coding"
    return "other"


def highest_effect(ann_field: str) -> str:
    rank = {
        "coding": 5,
        "splice_region": 4,
        "intronic": 3,
        "flanking_upstream_downstream": 2,
        "intergenic": 1,
        "other": 0,
    }
    best = "other"
    for item in ann_field.split(","):
        parts = item.split("|")
        if len(parts) < 2:
            continue
        group = location_group(parts[1].split("&")[0])
        if rank[group] > rank[best]:
            best = group
    return best


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Summarize SnpEff functional groups for annotated SNPs.",
        epilog=EXAMPLE_COMMAND,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--vcf", type=Path, required=True, help="SnpEff ANN VCF")
    parser.add_argument("--out", type=Path, required=True, help="Output TSV")
    args = parser.parse_args()

    counts: Counter[str] = Counter()
    with open_text(args.vcf) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            info = line.rstrip("\n").split("\t")[7]
            ann = ""
            for field in info.split(";"):
                if field.startswith("ANN="):
                    ann = field[4:]
                    break
            counts[highest_effect(ann) if ann else "other"] += 1

    total = sum(counts.values())
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w") as out:
        out.write("functional_group\tn_snps\tproportion\n")
        for group in GROUP_ORDER:
            n = counts[group]
            prop = (n / total) if total else 0.0
            out.write(f"{group}\t{n}\t{prop:.6f}\n")
    print(f"Annotated SNPs: {total}")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
