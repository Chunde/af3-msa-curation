#!/usr/bin/env python3
"""Parse Foldseek JSON alignments and map hits onto query A3M coordinates."""

from __future__ import annotations

import re
from typing import Any, Iterator

from msa_utils import aligned_coverage, ungapped

VALID_AA = set("ACDEFGHIKLMNPQRSTVWYX")


def iter_foldseek_hits(data: dict[str, Any]) -> Iterator[tuple[str, dict[str, Any]]]:
    """Yield (database, hit) pairs from a Foldseek structural-search JSON."""
    results = data.get("results")
    if not isinstance(results, list):
        return
    for database in results:
        if not isinstance(database, dict):
            continue
        db_name = str(database.get("db", "unknown"))
        alignments = database.get("alignments") or []
        hits: list[dict[str, Any]]
        if isinstance(alignments, list):
            if not alignments:
                continue
            if isinstance(alignments[0], list):
                hits = [hit for hit in alignments[0] if isinstance(hit, dict)]
            elif isinstance(alignments[0], dict):
                hits = [hit for hit in alignments if isinstance(hit, dict)]
            else:
                continue
        elif isinstance(alignments, dict):
            hits = [alignments]
        else:
            continue
        for hit in hits:
            yield db_name, hit


def hit_to_a3m_row(hit: dict[str, Any], query_length: int) -> str | None:
    """Map a Foldseek pairwise alignment onto the full query A3M width.

    Target insertions (columns where the query has a gap) are intentionally
    omitted. Gaps in the query alignment become '-' in the resulting A3M row.
    Returns None when the hit has inconsistent lengths or unsupported residues.
    """
    q_aln = hit.get("qAln")
    db_aln = hit.get("dbAln")
    if not isinstance(q_aln, str) or not isinstance(db_aln, str):
        return None
    if len(q_aln) != len(db_aln):
        return None
    try:
        if int(hit.get("qLen", query_length)) != query_length:
            return None
        q_start = int(hit.get("qStartPos", 0)) - 1
    except (TypeError, ValueError):
        return None
    if q_start < 0 or q_start >= query_length:
        return None
    row = ["-"] * query_length
    qi = q_start
    for q_char, target_char in zip(q_aln, db_aln):
        if q_char == "-":
            continue
        if qi >= query_length:
            return None
        if target_char != "-":
            residue = target_char.upper()
            if residue not in VALID_AA:
                return None
            row[qi] = residue
        qi += 1
    return "".join(row)


def add_foldseek_hits(
    base_records: list[tuple[str, str]],
    data: dict[str, Any],
    *,
    max_hits: int = 500,
    min_score: float = 50.0,
    min_prob: float = 0.0,
    min_coverage: float = 0.4,
) -> tuple[list[tuple[str, str]], dict[str, int]]:
    """Sort Foldseek hits by score, convert them to A3M rows, and deduplicate."""
    query = ungapped(base_records[0][1])
    qlen = len(query)
    seen = {ungapped(sequence) for _, sequence in base_records}
    hits: list[tuple[float, str, dict[str, Any]]] = []
    for db_name, hit in iter_foldseek_hits(data):
        try:
            score = float(hit.get("score", 0.0))
        except (TypeError, ValueError):
            score = 0.0
        hits.append((score, db_name, hit))
    hits.sort(key=lambda item: item[0], reverse=True)

    added: list[tuple[str, str]] = []
    stats = {
        "input_hits": len(hits),
        "added": 0,
        "skipped_score_or_prob": 0,
        "skipped_invalid": 0,
        "skipped_short": 0,
        "skipped_duplicate": 0,
    }
    for score, db_name, hit in hits:
        if max_hits > 0 and len(added) >= max_hits:
            break
        try:
            prob = float(hit.get("prob", 0.0))
        except (TypeError, ValueError):
            prob = 0.0
        if score < min_score or prob < min_prob:
            stats["skipped_score_or_prob"] += 1
            continue
        row = hit_to_a3m_row(hit, qlen)
        if row is None:
            stats["skipped_invalid"] += 1
            continue
        if aligned_coverage(row, qlen) < min_coverage:
            stats["skipped_short"] += 1
            continue
        key = ungapped(row)
        if key in seen:
            stats["skipped_duplicate"] += 1
            continue
        seen.add(key)
        target = re.sub(
            r"[^A-Za-z0-9_.-]+",
            "_",
            str(hit.get("target", "foldseek_hit")).replace(".pdb.gz", ""),
        )[:60]
        score_text = str(int(score)) if float(score).is_integer() else f"{score:g}"
        header = f"{db_name}_{len(added):03d}_{target}_score{score_text}"
        added.append((header, row))
    stats["added"] = len(added)
    return list(base_records) + added, stats
