"""Opt-in check of upstream response formats and offline reuse of live snapshots."""
import os
from unittest import TestCase, skipUnless
from unittest.mock import patch
import pandas as pd
from lab import research

import _net


def setUpModule():
    # Pinned hosts intermittently exceed the embedded 30 s deadline or drop the
    # connection. Give the live-only checks a longer, retrying transport so an
    # upstream outage does not masquerade as a broken contract.
    global _relaxed
    _relaxed = _net.relaxed()
    _relaxed.__enter__()


def tearDownModule():
    _relaxed.__exit__(None, None, None)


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

    def test_structure_databases_and_worker(self):
        from lab import structure_sources as s, vina_worker
        import shutil
        receptors = s.receptor_choices(("P53355",), "5AUW")
        candidate = next(r for r in receptors if r["chain"] == "A")
        ligand = next(r for r in s.ligand_choices("Quercetin") if r["CID"] == 5280343)
        pdb, rec_source = s.receptor_file(candidate["pdb"])
        sdf, lig_source = s.ligand_file(ligand["CID"])
        center = s.nearby_ligands(pdb, "A")["QUE · A 400"]
        self.assertEqual(center, [-22.774, 3.647, -9.287])
        self.assertTrue(rec_source["sha256"] and lig_source["sha256"])
        if shutil.which("vina") and shutil.which("obabel"):
            outcome = vina_worker.run(pdb, sdf, "pdb", "sdf", {"chain":"A", "center":center,
                "size":[20.,20.,20.], "seed":2026, "structure_sources":{"receptor":rec_source,"ligand":lig_source}})
            self.assertGreater(len(outcome["poses"]), 0)
            print("Online 5AUW + CID 5280343 to Vina:", len(outcome["poses"]), "poses")
