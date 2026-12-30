#!/usr/bin/env python3
"""Create an AlphaFold 3 input JSON with a custom protein MSA."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from msa_utils import ensure_query_matches, read_fasta, ungapped

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")


def a3m_text(records: list[tuple[str, str]]) -> str:
    return "".join(f">{header}\n{sequence}\n" for header, sequence in records)


def build_input(
    *,
    name: str,
    sequence: str,
    chain_id: str,
    a3m_records: list[tuple[str, str]],
    paired_records: list[tuple[str, str]] | None,
    seed: list[int],
    no_template_search: bool,
    description: str | None,
) -> dict:
    query = ungapped(sequence)
    if not query or not set(query) <= STANDARD_AA:
        raise ValueError("Protein input must contain only the 20 standard amino acids")
    ensure_query_matches(a3m_records, query)
    if paired_records:
        ensure_query_matches(paired_records, query)
    protein: dict[str, object] = {
        "id": chain_id,
        "sequence": query,
        "unpairedMsa": a3m_text(a3m_records),
        "pairedMsa": a3m_text(paired_records) if paired_records else "",
    }
    if no_template_search:
        protein["templates"] = []
    if description:
        protein["description"] = description
    return {
        "name": name,
        "dialect": "alphafold3",
        "version": 4,
        "modelSeeds": seed,
        "sequences": [{"protein": protein}],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--fasta", help="Query FASTA (first record is used)")
    source.add_argument("--sequence", help="Raw protein sequence")
    parser.add_argument("--header", default="query", help="Header when using --sequence")
    parser.add_argument("--a3m", required=True, help="Curated A3M for unpairedMsa")
    parser.add_argument("--paired-a3m", help="Optional paired A3M; default is empty pairedMsa")
    parser.add_argument("--out", required=True, help="Output AF3 JSON")
    parser.add_argument("--name", default="af3_msa_curation", help="AF3 job name")
    parser.add_argument("--chain-id", default="A", help="Protein chain id")
    parser.add_argument(
        "--seed",
        type=int,
        action="append",
        help="Model seed; repeatable (default: 1)",
    )
    parser.add_argument(
        "--no-template-search",
        action="store_true",
        help="Emit templates: [] to disable template search deliberately",
    )
    parser.add_argument("--description", help="Optional protein description")
    args = parser.parse_args()

    if args.fasta:
        query_rows = read_fasta(args.fasta)
        header, sequence = query_rows[0]
    else:
        header, sequence = args.header, args.sequence
    a3m_records = read_fasta(args.a3m)
    paired_records = read_fasta(args.paired_a3m) if args.paired_a3m else None
    payload = build_input(
        name=args.name,
        sequence=sequence,
        chain_id=args.chain_id,
        a3m_records=a3m_records,
        paired_records=paired_records,
        seed=args.seed or [1],
        no_template_search=args.no_template_search,
        description=args.description,
    )
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(
        f"Wrote {out}: {len(a3m_records)} unpaired-MSA rows, "
        f"pairedMsa={'custom' if paired_records else 'empty'}, "
        f"templates={'disabled' if args.no_template_search else 'AF3 auto-search'}"
    )


if __name__ == "__main__":
    main()
