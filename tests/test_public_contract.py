"""Opt-in check of upstream response formats and offline reuse of live snapshots."""
import os
from unittest import TestCase, skipUnless
from unittest.mock import patch
import pandas as pd
from lab import research


@skipUnless(os.getenv("PHARM_LIVE_SOURCES") == "1", "requires public data services")
class PublicSourceTests(TestCase):
    def test_huangqi_and_opentargets(self):
        r = {"case": {"herb":"黄芪", "ot_id":"MONDO_0005148", "ot_min_score":.7,
                      "ot_descendants":True, "disease_provider":"Open Targets"}}
        compounds = research.components(r)
        self.assertIn("MOL000098", set(compounds.cid))
        r["compounds"] = compounds.loc[compounds.passed.eq(1)]
        drug, _ = research.drug_evidence(r)
        disease, _ = research.disease_evidence(r)
        self.assertTrue(len(drug) and len(disease))
        self.assertTrue(disease.direct_score.notna().any())
        self.assertTrue(disease.including_descendants_score.notna().any())
        self.assertTrue(set(drug.source_file).issubset(r["sources"]))
        self.assertTrue(all(meta["sha256"] for _, meta in r["sources"].values()))
        print("Huangqi compounds:", len(compounds), "mapped drug genes:", drug.gene.nunique(),
              "disease genes:", disease.gene.nunique(), "OT release:", disease.release.iloc[0])
        r["offline"] = True
        with patch.object(research, "fetch", side_effect=AssertionError("unexpected network call")):
            pd.testing.assert_frame_equal(research.components(r), compounds)
            pd.testing.assert_frame_equal(research.drug_evidence(r)[0], drug)
            pd.testing.assert_frame_equal(research.disease_evidence(r)[0], disease)
