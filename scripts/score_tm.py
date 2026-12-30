#!/usr/bin/env python3
"""Score a predicted structure against a reference with C-alpha TM-align.

Requires Biopython and tmtools. TM-align implementations and residue matching
can differ from official CASP scores; report the scorer and both normalizations.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def load_structure(path: str):
    from Bio.PDB import MMCIFParser, PDBParser

    suffix = Path(path).suffix.lower()
    parser = MMCIFParser(QUIET=True) if suffix in {".cif", ".mmcif"} else PDBParser(QUIET=True)
    return parser.get_structure("structure", path)[0]


def ca_record(chain):
    residues = [r for r in chain if r.id[0] == " " and "CA" in r]
    coords = np.array([r["CA"].coord for r in residues], dtype=np.float64)
    sequence = "".join(AA3.get(r.resname, "X") for r in residues)
    plddt = [float(r["CA"].bfactor) for r in residues]
    return coords, sequence, plddt


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True, help="Reference PDB/mmCIF")
    parser.add_argument("--model", required=True, help="Predicted PDB/mmCIF")
    parser.add_argument("--reference-chain", help="Restrict reference chain id")
    parser.add_argument("--model-chain", help="Restrict model chain id")
    parser.add_argument("--out-json", help="Optional JSON report")
    args = parser.parse_args()

    try:
        import tmtools
    except ImportError as exc:
        raise SystemExit("score_tm.py needs tmtools: python -m pip install tmtools") from exc

    reference = load_structure(args.reference)
    model = load_structure(args.model)
    pairs = []
    for model_chain in model:
        if args.model_chain and model_chain.id != args.model_chain:
            continue
        m_coords, m_seq, m_plddt = ca_record(model_chain)
        if not len(m_coords):
            continue
        for ref_chain in reference:
            if args.reference_chain and ref_chain.id != args.reference_chain:
                continue
            r_coords, r_seq, _ = ca_record(ref_chain)
            if not len(r_coords):
                continue
            result = tmtools.tm_align(m_coords, r_coords, m_seq, r_seq)
            pairs.append(
                {
                    "model_chain": model_chain.id,
                    "reference_chain": ref_chain.id,
                    "model_residues": len(m_coords),
                    "reference_residues": len(r_coords),
                    "mean_ca_plddt": round(float(np.mean(m_plddt)), 2),
                    "tm_model": round(float(result.tm_norm_chain1), 4),
                    "tm_reference": round(float(result.tm_norm_chain2), 4),
                    "rmsd_aligned": round(float(result.rmsd), 3),
                }
            )
    if not pairs:
        raise SystemExit("No C-alpha chain pairs were found")
    best = max(pairs, key=lambda row: row["tm_reference"])
    report = {
        "model": str(args.model),
        "reference": str(args.reference),
        "scorer": "tmtools.tm_align on C-alpha coordinates",
        "pairs": pairs,
        "best": best,
    }
    if args.out_json:
        out = Path(args.out_json)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        f"Best: model {best['model_chain']} vs reference {best['reference_chain']} | "
        f"TM(model)={best['tm_model']:.4f}, TM(reference)={best['tm_reference']:.4f}, "
        f"RMSD={best['rmsd_aligned']:.3f} A, mean CA pLDDT={best['mean_ca_plddt']:.1f}"
    )


if __name__ == "__main__":
    main()
