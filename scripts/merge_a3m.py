#!/usr/bin/env python3
"""Merge selected native-homolog A3Ms into a base A3M."""

from __future__ import annotations

import argparse
from pathlib import Path

from msa_utils import (
    aligned_coverage,
    ensure_query_matches,
    read_fasta,
    ungapped,
    write_fasta,
)


def merge(
    base_records: list[tuple[str, str]],
    hit_files: list[Path],
    min_coverage: float,
    max_hits: int,
    sort_by_coverage: bool,
) -> tuple[list[tuple[str, str]], dict[str, int]]:
    query = ungapped(base_records[0][1])
    qlen = len(query)
    seen = {ungapped(seq) for _, seq in base_records}
    candidates: list[tuple[str, str, float]] = []
    skipped_short = 0
    skipped_duplicate = 0
    seen_in_hits: set[str] = set()

    for hit_file in hit_files:
        rows = read_fasta(hit_file)
        ensure_query_matches(rows, query)
        for header, seq in rows[1:]:
            key = ungapped(seq)
            if key in seen or key in seen_in_hits:
                skipped_duplicate += 1
                continue
            coverage = aligned_coverage(seq, qlen)
            if coverage < min_coverage:
                skipped_short += 1
                continue
            seen_in_hits.add(key)
            candidates.append((header, seq, coverage))

    if sort_by_coverage:
        candidates.sort(key=lambda item: item[2], reverse=True)
    if max_hits and max_hits > 0:
        candidates = candidates[:max_hits]
    out = list(base_records) + [(header, seq) for header, seq, _ in candidates]
    stats = {
        "base_rows": len(base_records),
        "added": len(candidates),
        "total_rows": len(out),
        "skipped_short": skipped_short,
        "skipped_duplicate": skipped_duplicate,
    }
    return out, stats


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--base", help="Base A3M (first row is the query)")
    source.add_argument("--query-fasta", help="Query FASTA; start a query-only A3M")
    parser.add_argument("--hits", action="append", required=True, help="Hit A3M; repeatable")
    parser.add_argument("--out", required=True, help="Output A3M")
    parser.add_argument(
        "--min-coverage",
        type=float,
        default=0.75,
        help="Minimum query coverage for added homologs (default: 0.75)",
    )
    parser.add_argument(
        "--max-hits",
        type=int,
        default=0,
        help="Maximum total homologs to add; 0 means unlimited",
    )
    parser.add_argument(
        "--sort-by-coverage",
        action="store_true",
        help="Add highest-coverage hits first before applying --max-hits",
    )
    args = parser.parse_args()

    if args.base:
        base_rows = read_fasta(args.base)
    else:
        query_rows = read_fasta(args.query_fasta)
        base_rows = [(query_rows[0][0], ungapped(query_rows[0][1]))]
    out, stats = merge(
        base_rows,
        [Path(path) for path in args.hits],
        args.min_coverage,
        args.max_hits,
        args.sort_by_coverage,
    )
    write_fasta(out, args.out)
    print(
        f"Wrote {stats['total_rows']} rows "
        f"({stats['base_rows']} base + {stats['added']} added; "
        f"{stats['skipped_short']} short, {stats['skipped_duplicate']} duplicate skipped) "
        f"to {args.out}"
    )


if __name__ == "__main__":
    main()
