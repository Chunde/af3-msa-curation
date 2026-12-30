from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from foldseek_utils import add_foldseek_hits, hit_to_a3m_row, iter_foldseek_hits
from make_af3_input import build_input
from merge_a3m import merge
from msa_utils import aligned_coverage, read_fasta, ungapped, write_fasta
from stockholm_to_a3m import stockholm_to_a3m


class MsaToolTests(unittest.TestCase):
    def test_stockholm_to_a3m_query_relative_insertions(self):
        text = """# STOCKHOLM 1.0
qrow AC-DE
h1   ACFDE
h2   -C-DE
//
"""
        rows = stockholm_to_a3m(text)
        self.assertEqual(rows[0], ("qrow", "ACDE"))
        self.assertEqual(rows[1], ("h1", "ACfDE"))
        self.assertEqual(rows[2], ("h2", "-CDE"))

    def test_coverage_uses_uppercase_match_columns(self):
        self.assertEqual(ungapped("ACf-D"), "ACFD")
        self.assertAlmostEqual(aligned_coverage("ACf-D", 4), 0.75)
        self.assertAlmostEqual(aligned_coverage("----", 4), 0.0)

    def test_fasta_roundtrip(self):
        records = [("query test", "ACDE"), ("hit", "ACDF")]
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "x.a3m"
            write_fasta(records, path)
            self.assertEqual(read_fasta(path), records)

    def test_foldseek_hit_projection(self):
        hit = {
            "qAln": "CD",
            "dbAln": "WX",
            "qLen": 4,
            "qStartPos": 2,
            "score": 100,
        }
        self.assertEqual(hit_to_a3m_row(hit, 4), "-WX-")
        insertion_hit = {
            "qAln": "-C",
            "dbAln": "WC",
            "qLen": 4,
            "qStartPos": 2,
            "score": 100,
        }
        self.assertEqual(hit_to_a3m_row(insertion_hit, 4), "-C--")

    def test_foldseek_json_and_deduplication(self):
        data = {
            "results": [
                {
                    "db": "toydb",
                    "alignments": [
                        [
                            {
                                "target": "hit one",
                                "score": 100,
                                "prob": 1.0,
                                "qLen": 4,
                                "qStartPos": 1,
                                "qAln": "ACDE",
                                "dbAln": "ACDF",
                            },
                            {
                                "target": "duplicate",
                                "score": 99,
                                "prob": 1.0,
                                "qLen": 4,
                                "qStartPos": 1,
                                "qAln": "ACDE",
                                "dbAln": "ACDF",
                            },
                        ]
                    ],
                }
            ]
        }
        hits = list(iter_foldseek_hits(data))
        self.assertEqual(len(hits), 2)
        base = [("query", "ACDE")]
        rows, stats = add_foldseek_hits(
            base, data, max_hits=10, min_score=50, min_coverage=0.75
        )
        self.assertEqual(len(rows), 2)
        self.assertEqual(stats["added"], 1)
        self.assertEqual(stats["skipped_duplicate"], 1)

    def test_merge_filters_short_and_keeps_query(self):
        base = [("query", "ACDE")]
        with tempfile.TemporaryDirectory() as directory:
            hit_path = Path(directory) / "hits.a3m"
            write_fasta(
                [("query", "ACDE"), ("full", "ACDF"), ("short", "AC--")],
                hit_path,
            )
            rows, stats = merge(base, [hit_path], 0.75, 0, False)
        self.assertEqual(rows, [("query", "ACDE"), ("full", "ACDF")])
        self.assertEqual(stats["added"], 1)
        self.assertEqual(stats["skipped_short"], 1)

    def test_make_af3_input_single_chain_semantics(self):
        a3m = [("query", "ACDE"), ("hit", "ACDF")]
        payload = build_input(
            name="test",
            sequence="ACDE",
            chain_id="A",
            a3m_records=a3m,
            paired_records=None,
            seed=[1],
            no_template_search=False,
            description=None,
        )
        protein = payload["sequences"][0]["protein"]
        self.assertEqual(protein["unpairedMsa"], ">query\nACDE\n>hit\nACDF\n")
        self.assertEqual(protein["pairedMsa"], "")
        self.assertNotIn("templates", protein)
        payload_no_templates = build_input(
            name="test",
            sequence="ACDE",
            chain_id="A",
            a3m_records=a3m,
            paired_records=None,
            seed=[1],
            no_template_search=True,
            description=None,
        )
        protein = payload_no_templates["sequences"][0]["protein"]
        self.assertEqual(protein["templates"], [])

    def test_make_af3_input_rejects_wrong_query(self):
        with self.assertRaises(ValueError):
            build_input(
                name="test",
                sequence="ACDE",
                chain_id="A",
                a3m_records=[("query", "AAAA")],
                paired_records=None,
                seed=[1],
                no_template_search=False,
                description=None,
            )


if __name__ == "__main__":
    unittest.main()
