from unittest import TestCase
from unittest.mock import patch
import pandas as pd
from lab import analysis, research


class ResearchTests(TestCase):
    def test_unique_human_symbols_and_evidence_filter(self):
        proteins = pd.DataFrame({"protein_key": ["alpha", "beta", "beta"],
                                 "gene": ["A", "B1", "B2"], "Entry": ["p0", "p1", "p2"]})
        raw = (b"MOL_ID,target_name,validated,SVM_score,RF_score\n"
               b"M1,Alpha,validated,,\nM1,Alpha,,0.5,\nM1,Beta,validated,,\nM1,Missing,,,\n")
        run = {"case": {"herb": "甘草", "validated_only": True},
               "compounds": pd.DataFrame({"cid": ["M1"], "name": ["compound"]})}
        with patch.object(research, "human_proteins", return_value=proteins), patch.object(research, "source", return_value=raw):
            accepted, audit = research.drug_evidence(run)
        self.assertEqual(accepted.gene.tolist(), ["A"])
        self.assertEqual(list(audit.mapping), ["matched", "matched", "ambiguous", "unmapped"])
        self.assertEqual(list(audit.included), [True, False, False, False])

    def test_background_and_zero_hits_in_bh_family(self):
        annotation = pd.DataFrame([("GO", "t1", "one", "A"), ("GO", "t1", "one", "X"),
                                   ("GO", "t2", "two", "B"), ("GO", "t3", "three", "C")],
                                  columns=["collection", "term_id", "label", "gene"])
        result = analysis.enrichment(["A", "X"], annotation, {"A", "B", "C"}).set_index("term_id")
        self.assertEqual(result.loc["t1", ["N", "n", "K", "k"]].tolist(), [3, 1, 1, 1])
        self.assertAlmostEqual(result.loc["t1", "p_value"], 1/3)
        self.assertAlmostEqual(result.loc["t1", "q_value"], 1)
        self.assertEqual(result.loc["t2", "k"], 0)

    def test_empty_network_and_offline_failure(self):
        mapping, edges = research.string_network({}, [])
        self.assertTrue(edges.empty and mapping.empty)
        with self.assertRaisesRegex(ValueError, "快照缺少"):
            research.source({"offline": True}, "missing", "https://example.org")
