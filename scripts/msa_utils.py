#!/usr/bin/env python3
"""Small, dependency-free helpers for FASTA and A3M files."""

from __future__ import annotations

from pathlib import Path
from typing import Iterable, Sequence


def read_fasta(path: str | Path) -> list[tuple[str, str]]:
    """Read a FASTA/A3M file into (header, sequence) pairs."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    text = path.read_text(encoding="utf-8")
    records: list[tuple[str, str]] = []
    header: str | None = None
    chunks: list[str] = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks)))
            header = line[1:].strip()
            chunks = []
        else:
            if header is None:
                raise ValueError(f"Sequence data before the first header in {path}")
            chunks.append("".join(line.split()))
    if header is not None:
        records.append((header, "".join(chunks)))
    if not records:
        raise ValueError(f"No FASTA records found in {path}")
    return records


def write_fasta(records: Iterable[tuple[str, str]], path: str | Path) -> None:
    """Write FASTA/A3M records with one sequence line per record."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n{sequence}\n")


def ungapped(sequence: str) -> str:
    """Return the uppercase amino-acid sequence without A3M gaps/insertions."""
    return "".join(ch for ch in sequence if ch.isalpha()).upper()


def match_residues(sequence: str) -> int:
    """Count uppercase match columns (query-aligned residues) in an A3M row."""
    return sum(1 for ch in sequence if ch.isalpha() and ch.isupper())


def aligned_coverage(sequence: str, query_length: int) -> float:
    """Fraction of query positions covered by uppercase match columns."""
    if query_length <= 0:
        return 0.0
    return match_residues(sequence) / query_length


def ensure_query_matches(records: Sequence[tuple[str, str]], query: str) -> None:
    """Fail loudly if an A3M/FASTA file was built for a different query."""
    if not records:
        raise ValueError("No records supplied")
    if ungapped(records[0][1]) != ungapped(query):
        raise ValueError(
            "The first A3M record does not match the query sequence. "
            "Every MSA merged into one file must use the same query."
        )


def coverage_summary(coverages: Sequence[float]) -> dict[str, float | int]:
    """Return compact coverage statistics for reporting."""
    if not coverages:
        return {
            "n_homologs": 0,
            "min": 0.0,
            "median": 0.0,
            "max": 0.0,
            "fraction_below_0.5": 0.0,
            "fraction_at_least_0.75": 0.0,
        }
    ordered = sorted(coverages)
    n = len(ordered)
    median = (
        ordered[n // 2]
        if n % 2
        else (ordered[n // 2 - 1] + ordered[n // 2]) / 2.0
    )
    return {
        "n_homologs": n,
        "min": ordered[0],
        "median": median,
        "max": ordered[-1],
        "fraction_below_0.5": sum(x < 0.5 for x in ordered) / n,
        "fraction_at_least_0.75": sum(x >= 0.75 for x in ordered) / n,
    }
