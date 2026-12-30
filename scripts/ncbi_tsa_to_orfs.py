#!/usr/bin/env python3
"""Fetch an NCBI TSA project and translate its contigs into ORFs.

TSA projects can contain tens of thousands of short contigs. This script uses
the public E-utilities endpoints, batches requests, and six-frame translates
the contigs locally. Use --max-contigs for a smoke test.
"""

from __future__ import annotations

import argparse
import io
import os
import re
import sys
import time
from collections.abc import Iterator

import requests
from Bio import SeqIO

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def request_text(
    params: dict[str, str], *, post: bool = False, expect_fasta: bool = True
) -> str:
    api_key = os.environ.get("NCBI_API_KEY")
    if api_key:
        params = {**params, "api_key": api_key}
    last_error: Exception | None = None
    for attempt in range(4):
        try:
            if post:
                response = requests.post(EFETCH, data=params, timeout=90)
            else:
                response = requests.get(EFETCH, params=params, timeout=90)
            response.raise_for_status()
            text = response.text
            if not expect_fasta or text.lstrip().startswith(">"):
                return text
            last_error = RuntimeError(f"Unexpected efetch response: {text[:160]!r}")
        except Exception as exc:  # network/HTTP errors are retried
            last_error = exc
        time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"NCBI efetch failed after retries: {last_error}")


def tsa_range(accession: str) -> tuple[str, str]:
    text = request_text(
        {"db": "nuccore", "id": accession, "rettype": "gb", "retmode": "text"},
        expect_fasta=False,
    )
    for pattern in (
        r"TSA\s+([A-Z]+\d+)-([A-Z]+\d+)",
        r"sequences\s+([A-Z]+\d+)-([A-Z]+\d+)",
    ):
        match = re.search(pattern, text)
        if match:
            return match.group(1), match.group(2)
    raise ValueError(
        "Could not find the TSA contig accession range in the NCBI record; "
        "check that the input is a TSA master accession."
    )


def iter_accessions(start: str, end: str) -> Iterator[str]:
    start_match = re.fullmatch(r"([A-Z]+)(\d+)", start)
    end_match = re.fullmatch(r"([A-Z]+)(\d+)", end)
    if not start_match or not end_match:
        raise ValueError("TSA accessions must be a letter prefix followed by digits")
    prefix, first = start_match.groups()
    end_prefix, last = end_match.groups()
    if prefix != end_prefix or len(first) != len(last):
        raise ValueError("TSA accession range has mismatched prefixes or widths")
    for number in range(int(first), int(last) + 1):
        yield f"{prefix}{number:0{len(first)}d}"


def fetch_contig_batch(accessions: list[str]) -> list[tuple[str, str]]:
    text = request_text(
        {
            "db": "nuccore",
            "id": ",".join(accessions),
            "rettype": "fasta",
            "retmode": "text",
        },
        post=True,
    )
    return [(record.id, str(record.seq)) for record in SeqIO.parse(io.StringIO(text), "fasta")]


def six_frame_orfs(contig_id: str, sequence: str, min_orf: int) -> Iterator[tuple[str, str]]:
    from Bio.Seq import Seq

    seq = Seq(sequence)
    for strand, oriented in (("+", seq), ("-", seq.reverse_complement())):
        for frame in range(3):
            frame_seq = oriented[frame:]
            frame_seq = frame_seq[: len(frame_seq) - (len(frame_seq) % 3)]
            amino_acids = str(frame_seq.translate(to_stop=False))
            for index, fragment in enumerate(amino_acids.split("*")):
                if len(fragment) >= min_orf:
                    yield f"{contig_id}_{strand}{frame}_{index}", fragment


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--accession", required=True, help="TSA master accession, e.g. GFKK00000000")
    parser.add_argument("--out", required=True, help="Output ORF FASTA")
    parser.add_argument("--min-orf", type=int, default=80, help="Minimum ORF length in amino acids")
    parser.add_argument("--batch", type=int, default=300, help="Contigs per efetch request")
    parser.add_argument(
        "--delay",
        type=float,
        default=0.34,
        help="Delay between requests in seconds (default: 0.34, about 3 requests/s)",
    )
    parser.add_argument("--max-contigs", type=int, default=0, help="Limit contigs for a smoke test")
    parser.add_argument("--metadata-only", action="store_true", help="Print the contig range and exit")
    args = parser.parse_args()

    start, end = tsa_range(args.accession)
    accessions = list(iter_accessions(start, end))
    if args.metadata_only:
        print(f"TSA range: {start} to {end} ({len(accessions)} contigs)")
        return
    if args.max_contigs > 0:
        accessions = accessions[: args.max_contigs]

    written = 0
    contigs = 0
    with open(args.out, "w", encoding="utf-8", newline="\n") as handle:
        for start_index in range(0, len(accessions), args.batch):
            batch = accessions[start_index : start_index + args.batch]
            for contig_id, sequence in fetch_contig_batch(batch):
                contigs += 1
                for orf_id, orf in six_frame_orfs(contig_id, sequence, args.min_orf):
                    written += 1
                    handle.write(f">{orf_id}\n{orf}\n")
            if start_index % 3000 == 0:
                print(
                    f"Processed {contigs} contigs, wrote {written} ORFs",
                    file=sys.stderr,
                    flush=True,
                )
            time.sleep(args.delay)
    print(f"Wrote {written} ORFs from {contigs} contigs to {args.out}")


if __name__ == "__main__":
    main()
