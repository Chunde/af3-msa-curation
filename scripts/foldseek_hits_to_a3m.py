#!/usr/bin/env python3
"""Expand a base A3M with sequence rows from a Foldseek JSON result."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from foldseek_utils import add_foldseek_hits
from msa_utils import read_fasta, ungapped, write_fasta


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--base-a3m", help="Base A3M whose first row is the query")
    source.add_argument("--query-fasta", help="Query FASTA; start from a query-only row")
    parser.add_argument("--hits", required=True, help="Foldseek result JSON")
    parser.add_argument("--out", required=True, help="Output A3M")
    parser.add_argument("--max-hits", type=int, default=500, help="Maximum hits to add")
    parser.add_argument("--min-score", type=float, default=50.0, help="Minimum Foldseek score")
    parser.add_argument("--min-prob", type=float, default=0.0, help="Minimum Foldseek probability")
    parser.add_argument(
        "--min-coverage",
        type=float,
        default=0.4,
        help="Minimum query coverage after mapping (default: 0.4)",
    )
    args = parser.parse_args()

    if args.base_a3m:
        base_rows = read_fasta(args.base_a3m)
    else:
        query_rows = read_fasta(args.query_fasta)
        base_rows = [(query_rows[0][0], ungapped(query_rows[0][1]))]
    data = json.loads(Path(args.hits).read_text(encoding="utf-8"))
    rows, stats = add_foldseek_hits(
        base_rows,
        data,
        max_hits=args.max_hits,
        min_score=args.min_score,
        min_prob=args.min_prob,
        min_coverage=args.min_coverage,
    )
    write_fasta(rows, args.out)
    print(
        f"Wrote {len(rows)} rows ({stats['added']} Foldseek hits added; "
        f"{stats['skipped_duplicate']} duplicate, {stats['skipped_short']} short, "
        f"{stats['skipped_invalid']} invalid, "
        f"{stats['skipped_score_or_prob']} below score/probability threshold) "
        f"to {args.out}"
    )


if __name__ == "__main__":
    main()
