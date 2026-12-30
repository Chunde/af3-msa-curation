#!/usr/bin/env python3
"""Search curated public Foldseek databases with a predicted structure model."""

from __future__ import annotations

import argparse
import json
import tempfile
import time
from pathlib import Path

import requests

BASE_URL = "https://search.foldseek.com/api"


def prepare_query(path: str | Path) -> tuple[Path, Path | None]:
    """Return a file suitable for Foldseek, converting mmCIF to PDB if needed."""
    source = Path(path)
    if source.suffix.lower() not in {".cif", ".mmcif"}:
        return source, None
    from Bio.PDB import MMCIFParser, PDBIO

    tmp = tempfile.NamedTemporaryFile(suffix=".pdb", delete=False)
    tmp.close()
    out = Path(tmp.name)
    structure = MMCIFParser(QUIET=True).get_structure("query", str(source))
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(out))
    return out, out


def submit(query: Path, databases: list[str], mode: str) -> str:
    with query.open("rb") as handle:
        response = requests.post(
            f"{BASE_URL}/ticket",
            files={"q": handle},
            data={"mode": mode, "database[]": databases},
            timeout=120,
        )
    response.raise_for_status()
    payload = response.json()
    ticket = payload.get("id")
    if not ticket:
        raise RuntimeError(f"Foldseek did not return a ticket: {payload}")
    return str(ticket)


def wait_for_ticket(ticket: str, timeout: float, poll: float) -> None:
    deadline = time.time() + timeout
    while time.time() < deadline:
        response = requests.get(f"{BASE_URL}/ticket/{ticket}", timeout=60)
        response.raise_for_status()
        status = str(response.json().get("status", "")).upper()
        if status == "COMPLETE":
            return
        if status in {"ERROR", "FAILED"}:
            raise RuntimeError(f"Foldseek job failed: {response.text[:500]}")
        time.sleep(poll)
    raise TimeoutError(f"Foldseek ticket {ticket} did not complete within {timeout} s")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--query", required=True, help="Predicted model PDB/mmCIF")
    parser.add_argument("--out", required=True, help="Output JSON result")
    parser.add_argument(
        "--databases",
        default="afdb50,mgnify_esm30",
        help="Comma-separated Foldseek database names",
    )
    parser.add_argument("--mode", default="3diaa", help="Foldseek search mode")
    parser.add_argument("--timeout", type=float, default=1800.0, help="Polling timeout in seconds")
    parser.add_argument("--poll", type=float, default=10.0, help="Polling interval in seconds")
    args = parser.parse_args()

    query, temporary = prepare_query(args.query)
    try:
        ticket = submit(query, [db.strip() for db in args.databases.split(",") if db.strip()], args.mode)
        print(f"Foldseek ticket: {ticket}")
        wait_for_ticket(ticket, args.timeout, args.poll)
        response = requests.get(f"{BASE_URL}/result/{ticket}/0", stream=True, timeout=180)
        response.raise_for_status()
        out = Path(args.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        with out.open("wb") as handle:
            for chunk in response.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    handle.write(chunk)
        data = json.loads(out.read_text(encoding="utf-8"))
        counts = []
        for db in data.get("results", []):
            alignments = db.get("alignments") or []
            hits = alignments[0] if alignments and isinstance(alignments[0], list) else alignments
            counts.append(f"{db.get('db')}: {len(hits)}")
        print(f"Saved {out} ({', '.join(counts) if counts else 'no hits'})")
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
