#!/usr/bin/env python3
"""Summarize A3M depth, coverage, and short-fragment burden."""

from __future__ import annotations

import argparse
import json

from msa_utils import (
    aligned_coverage,
    coverage_summary,
    read_fasta,
    ungapped,
)


def summarize_a3m(path: str) -> dict:
    rows = read_fasta(path)
    query = ungapped(rows[0][1])
    qlen = len(query)
    homologs = rows[1:]
    keys = [ungapped(seq) for _, seq in homologs]
    coverages = [aligned_coverage(seq, qlen) for _, seq in homologs]
    stats = {
        "path": str(path),
        "query_length": qlen,
        "rows": len(rows),
        "homolog_rows": len(homologs),
        "unique_homologs": len(set(keys)),
        **coverage_summary(coverages),
    }
    return stats


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("a3m", help="A3M file")
    parser.add_argument("--json", action="store_true", help="Print JSON")
    args = parser.parse_args()
    stats = summarize_a3m(args.a3m)
    if args.json:
        print(json.dumps(stats, indent=2))
        return
    print(f"File: {stats['path']}")
    print(f"Query length: {stats['query_length']}")
    print(
        f"Rows: {stats['rows']} total, {stats['homolog_rows']} homolog rows, "
        f"{stats['unique_homologs']} unique homolog sequences"
    )
    print(
        "Coverage: "
        f"min={stats['min']:.3f}, median={stats['median']:.3f}, "
        f"max={stats['max']:.3f}"
    )
    print(
        "Fragment burden: "
        f"{stats['fraction_below_0.5']:.1%} of homologs cover <50% of the query; "
        f"{stats['fraction_at_least_0.75']:.1%} cover >=75%"
    )


if __name__ == "__main__":
    main()
