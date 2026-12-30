#!/usr/bin/env python3
"""Convert a HMMER Stockholm alignment to A3M.

The first Stockholm sequence must be the query. Gaps/insertions are rewritten
relative to the gapless query, as required by AlphaFold 3 A3M inputs.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from msa_utils import write_fasta


def stockholm_to_a3m(text: str) -> list[tuple[str, str]]:
    order: list[str] = []
    rows: dict[str, str] = {}
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or line.startswith("//"):
            continue
        parts = line.split(None, 1)
        if len(parts) != 2:
            raise ValueError(f"Malformed Stockholm row: {line[:80]!r}")
        name, part = parts
        if name not in rows:
            order.append(name)
            rows[name] = ""
        rows[name] += part
    if not order:
        raise ValueError("No sequences found in Stockholm input")

    query = rows[order[0]]
    if len({len(rows[name]) for name in order}) != 1:
        raise ValueError("Stockholm rows do not all have the same alignment width")

    out: list[tuple[str, str]] = []
    for name in order:
        aligned = rows[name]
        converted: list[str] = []
        for q_char, s_char in zip(query, aligned):
            if q_char in "-.":
                # Query insertion relative to this sequence: A3M lowercase.
                if s_char not in "-.":
                    converted.append(s_char.lower())
            else:
                converted.append("-" if s_char in "-." else s_char.upper())
        out.append((name, "".join(converted)))
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="HMMER Stockholm file")
    parser.add_argument("output", help="Output A3M file")
    args = parser.parse_args()

    rows = stockholm_to_a3m(Path(args.input).read_text(encoding="utf-8"))
    write_fasta(rows, args.output)
    query_length = len(rows[0][1].replace("-", "").replace(".", ""))
    print(
        f"Wrote {len(rows)} rows ({len(rows) - 1} homologs), "
        f"query length {query_length}, to {args.output}"
    )


if __name__ == "__main__":
    main()
