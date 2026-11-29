from hashlib import sha256
from io import BytesIO
import json
import shutil
from unittest import TestCase, skipUnless
from zipfile import ZipFile
import pandas as pd

from lab import compare, providers, vina_worker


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


class PageTests(TestCase):
    def test_new_project_controls_and_docking_form(self):
        from streamlit.testing.v1 import AppTest
        app = AppTest.from_file("app.py").run()
        app.radio[1].set_value("Open Targets").run()
        app.selectbox[0].select("黄芪").run()
        app.button[0].click().run()
        self.assertFalse(app.exception)
        case = app.session_state["results"]["case"]
        self.assertEqual(case["ot_id"], "MONDO_0005148")
        self.assertTrue(case["cross_herb"])
        self.assertEqual(case["disease_provider"], "Open Targets")
        form = AppTest.from_string("from lab.vina_view import render\nrender({}, {'M1':'sample'}, ['GENE'])").run()
        self.assertFalse(form.exception)
        self.assertTrue(any(b.label == "提交后台对接" for b in form.button))
