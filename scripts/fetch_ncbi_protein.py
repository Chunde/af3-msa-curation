#!/usr/bin/env python3
"""Download the protein FASTA for an NCBI genome assembly accession."""

from __future__ import annotations

import argparse
import gzip
import re
import shutil
from pathlib import Path
from urllib.parse import quote

import requests

NCBI_DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession"
NCBI_FTP = "https://ftp.ncbi.nlm.nih.gov/genomes/all"


def assembly_name(accession: str) -> str:
    response = requests.get(
        f"{NCBI_DATASETS}/{accession}/dataset_report", timeout=60
    )
    response.raise_for_status()
    reports = response.json().get("reports") or []
    if not reports:
        raise RuntimeError(f"No NCBI assembly report found for {accession}")
    return str(reports[0]["assembly_info"]["assembly_name"])


def assembly_directory(accession: str, name: str) -> str:
    prefix, numeric_version = accession.split("_", 1)
    digits = numeric_version.split(".", 1)[0]
    chunks = "/".join(digits[i : i + 3] for i in range(0, len(digits), 3))
    leaf = quote(f"{accession}_{name}", safe="._-")
    return f"{NCBI_FTP}/{prefix}/{chunks}/{leaf}/"


def choose_protein_file(html: str) -> str:
    matches = re.findall(
        r'href="([^"]+_protein\.faa(?:\.gz)?)"', html, flags=re.IGNORECASE
    )
    if not matches:
        matches = re.findall(
            r'href="([^"]+_translated_cds\.faa\.gz)"', html, flags=re.IGNORECASE
        )
    if not matches:
        raise RuntimeError("No protein FASTA link found in the NCBI directory")
    return matches[0]


def download(url: str, out: Path, keep_gz: bool) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    with requests.get(url, stream=True, timeout=120) as response:
        response.raise_for_status()
        if url.lower().endswith(".gz"):
            gz_path = out.with_suffix(out.suffix + ".gz")
            with gz_path.open("wb") as handle:
                shutil.copyfileobj(response.raw, handle)
            with gzip.open(gz_path, "rb") as src, out.open("wb") as dst:
                shutil.copyfileobj(src, dst)
            if not keep_gz:
                gz_path.unlink()
        else:
            with out.open("wb") as handle:
                shutil.copyfileobj(response.raw, handle)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--accession", required=True, help="NCBI assembly accession, e.g. GCA_964200555.2")
    parser.add_argument("--out", help="Output protein FASTA (default: <accession>_protein.faa)")
    parser.add_argument("--keep-gz", action="store_true", help="Keep the downloaded .gz file")
    parser.add_argument("--list-only", action="store_true", help="Resolve and print the URL without downloading")
    args = parser.parse_args()

    name = assembly_name(args.accession)
    directory = assembly_directory(args.accession, name)
    response = requests.get(directory, timeout=60)
    response.raise_for_status()
    filename = choose_protein_file(response.text)
    url = directory + filename
    if args.list_only:
        print(url)
        return
    out = Path(args.out) if args.out else Path(f"{args.accession}_protein.faa")
    download(url, out, args.keep_gz)
    print(f"Downloaded {url}\nWrote {out}")


if __name__ == "__main__":
    main()
