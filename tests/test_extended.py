from hashlib import sha256
from io import BytesIO
import json
import shutil
from unittest import TestCase, skipUnless
from zipfile import ZipFile
import pandas as pd

from lab import compare, providers, vina_worker

# AppTest 默认 3 秒超时；冷启动首次导入完整教学界面会超过它，超时会伪装成失败。
APP_TIMEOUT = 30


class ProviderTests(TestCase):
    def test_paper_table_only(self):
        doc = b"<article><table-wrap><caption>Ingredients of Huangqi.</caption><table><tbody><tr><td>MOL000098</td><td>Quercetin</td><td>46.43</td><td>0.28</td></tr></tbody></table></table-wrap></article>"
        self.assertEqual(providers.huangqi_components(doc).iloc[0].cid, "MOL000098")
        with self.assertRaises(ValueError):
            providers.huangqi_components(b"<article/>")

    def test_paginated_scopes_and_empty_page(self):
        case = {"ot_id": "EFO_1", "ot_descendants": True, "ot_min_score": .5}
        def source(run, name, url, params):
            args = json.loads(params["variables"])
            members = [("A", .9), ("B", .2)]
            if args["indirect"]:
                members = [("B", .95), ("A", .95), ("C", .3)]
            i = args["idx"]
            symbol, score = members[i]
            data = {"meta": {"dataVersion": {"year": "26", "month": "09"}},
                    "disease": {"id": "EFO_1", "name": "Case", "associatedTargets": {
                        "count": len(members), "rows": [{"score": score, "target": {
                            "id": "ENSG_"+symbol, "approvedSymbol": symbol}, "datasourceScores": [{"id":"gwas","score":.8}]}]}}}
            return json.dumps({"data": data}).encode()
        tab = providers.ot_rows({"case": case}, source, page_size=1).set_index("gene_symbol")
        self.assertEqual(set(tab.index), {"A", "B"})
        self.assertEqual(tab.loc["B", "scope"], "仅含后代的查询达阈值")
        self.assertAlmostEqual(tab.loc["A", "direct_score"], .9)

    def test_added_gene_and_changed_provenance(self):
        drug = pd.DataFrame([("A","M1","validated","first.csv")], columns=["gene","cid","evidence_type","source_file"])
        disease = pd.DataFrame([("A", 1, "GWAS")], columns=["gene","entrez_gene_id","sources"])
        before = compare.evidence({"drug": drug, "disease": disease}, {})
        after = compare.evidence({"drug": drug.assign(source_file="second.csv"),
                                  "disease": pd.concat([disease, disease.assign(gene="B")])}, {})
        delta = compare.differences(before, after)
        self.assertEqual(set(delta["变化"]), {"新增","证据变化"})
        self.assertTrue(delta["仅本次证据"].str.contains("second.csv").any())


class WorkerTests(TestCase):
    @skipUnless(shutil.which("vina"), "requires AutoDock Vina")
    def test_real_executable_and_reproducible_archive(self):
        # Minimal geometry for testing process, file format and pose parsing.
        # This fixture has no biological interpretation.
        def atom(n, x, y, z):
            return (f"ATOM  {n:5d}  C   LIG A   1    {x:8.3f}{y:8.3f}{z:8.3f}"
                    "  1.00  0.00     0.000 C\n").encode()
        receptor = b"".join(atom(i+1, x,y,0.) for i,(x,y) in enumerate([(-3.,0.),(3.,0.),(0.,3.)]))
        ligand = b"ROOT\n" + atom(1,0.,0.,0.) + b"ENDROOT\nTORSDOF 0\n"
        settings = {"center":[0.,0.,0.], "size":[12.,12.,12.], "seed":42, "gene":"fixture","cid":"L"}
        result = vina_worker.submit(receptor, ligand, "pdbqt", "pdbqt", settings).result(timeout=150)
        self.assertGreater(len(result["poses"]), 0)
        with ZipFile(BytesIO(result["archive"])) as z:
            info = json.loads(z.read("run.json"))
            self.assertEqual(info["sha256"]["input_ligand.pdbqt"], sha256(ligand).hexdigest())
            self.assertIn(b"VINA RESULT", z.read("poses.pdbqt"))
            self.assertIn(b"--seed 42", z.read("run.log"))


    @skipUnless(shutil.which("vina") and shutil.which("obabel"), "requires Vina and Open Babel")
    def test_prepare_uploaded_pdb_and_sdf(self):
        # Tiny structural inputs exercise both readers and both native programs.
        receptor = (
            "ATOM      1  N   ALA A   1      -1.400   0.000   0.000  1.00 10.00           N\n"
            "ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00 10.00           C\n"
            "ATOM      3  C   ALA A   1       0.600   1.400   0.000  1.00 10.00           C\n"
            "ATOM      4  O   ALA A   1       0.000   2.400   0.000  1.00 10.00           O\n"
            "ATOM      5  CB  ALA A   1       0.500  -0.800   1.200  1.00 10.00           C\nEND\n"
        ).encode()
        ligand = ("methane\n  test            3D\n\n"
                  "  1  0  0  0  0  0  0  0  0  0999 V2000\n"
                  "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
                  "M  END\n$$$$\n").encode()
        result = vina_worker.run(receptor, ligand, "pdb", "sdf", {
            "chain":"A", "center":[0.,0.,0.], "size":[12.,12.,12.], "seed":42})
        self.assertTrue(result["info"]["openbabel_version"])
        with ZipFile(BytesIO(result["archive"])) as z:
            self.assertTrue(vina_worker.coordinates(z.read("receptor.pdbqt").decode()))
            self.assertIn(b"ROOT", z.read("ligand.pdbqt"))


class PageTests(TestCase):
    def test_new_project_controls_and_docking_form(self):
        from streamlit.testing.v1 import AppTest
        app = AppTest.from_file("app.py").run(timeout=APP_TIMEOUT)
        app.radio[1].set_value("Open Targets").run(timeout=APP_TIMEOUT)
        app.selectbox[0].select("黄芪").run(timeout=APP_TIMEOUT)
        app.button[0].click().run(timeout=APP_TIMEOUT)
        self.assertFalse(app.exception)
        case = app.session_state["results"]["case"]
        self.assertEqual(case["ot_id"], "MONDO_0005148")
        self.assertTrue(case["cross_herb"])
        self.assertEqual(case["disease_provider"], "Open Targets")
        form = AppTest.from_string("from lab.vina_view import render\nrender({}, {'M1':'sample'}, ['GENE'])").run(timeout=APP_TIMEOUT)
        self.assertFalse(form.exception)
        self.assertTrue(any(b.label == "提交后台对接" for b in form.button))
