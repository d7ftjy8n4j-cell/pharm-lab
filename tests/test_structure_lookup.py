from concurrent.futures import Future
from unittest import TestCase
from unittest.mock import patch

from streamlit.testing.v1 import AppTest
from lab import structure_sources as sources, vina_worker

# AppTest 默认 3 秒超时；冷启动首次导入会超过它，超时会伪装成失败。
APP_TIMEOUT = 30


class PickerTests(TestCase):
    def test_wrong_species_and_uniprot_are_excluded(self):
        ids = ["1ABC_1", "1ABC_2", "1ABC_3"]
        def entity(i, taxon, acc):
            return {"rcsb_id":i, "rcsb_entity_source_organism":[{"ncbi_taxonomy_id":taxon}],
                    "rcsb_polymer_entity_container_identifiers":{"auth_asym_ids":["A"],
                        "reference_sequence_identifiers":[{"database_name":"UniProt","database_accession":acc}]},
                    "entry":{"struct":{"title":"sample"},"exptl":[],"rcsb_entry_info":{}}}
        jsons = [{"result_set":[{"identifier":i} for i in ids]}, {"data":{"polymer_entities":[
            entity(ids[0], 9606, "P12345"), entity(ids[1], 10090, "P12345"), entity(ids[2], 9606, "Q00000")]}}]
        with patch.object(sources, "json_get", side_effect=jsons):
            rows = sources.receptor_choices(("P12345",), "1ABC")
        self.assertEqual([r["entity"] for r in rows], [ids[0]])

    def test_online_selection_to_job(self):
        script = """
import pandas as pd
import streamlit as st
from lab.vina_view import render
r = st.session_state.setdefault("r", {"drug":pd.DataFrame({"gene":["DAPK1"],"uniprot":["P53355"]})})
render(r, {"M1":"Quercetin"}, ["DAPK1","OTHER"])
"""
        rec = {"entity":"5AUW_1","pdb":"5AUW","chain":"A","title":"test","method":"X-ray",
               "resolution":1.5,"uniprot":["P53355"]}
        lig = {"CID":5280343,"Title":"Quercetin","MolecularFormula":"C15H10O7","InChIKey":"TEST"}
        center = [-22.774,3.647,-9.287]
        def widget(items, label):
            return next(item for item in items if item.label == label)
        with (patch.object(sources,"receptor_choices",return_value=[rec]),
              patch.object(sources,"ligand_choices",return_value=[lig]),
              patch.object(sources,"receptor_file",return_value=(b"pdb", {"sha256":"abc"})),
              patch.object(sources,"ligand_file",return_value=(b"sdf", {"sha256":"def"})),
              patch.object(sources,"nearby_ligands",return_value={"QUE · A 400":center}),
              patch.object(vina_worker,"submit",return_value=Future()) as worker):
            app = AppTest.from_string(script).run(timeout=APP_TIMEOUT)
            widget(app.button, "查询 RCSB PDB 和 PubChem").click().run(timeout=APP_TIMEOUT)
            widget(app.button, "载入选定结构").click().run(timeout=APP_TIMEOUT)
            widget(app.selectbox, "口袋依据").select("QUE · A 400").run(timeout=APP_TIMEOUT)
            self.assertEqual(widget(app.number_input,"中心 x（Å）").value, center[0])
            app.checkbox[0].check()
            widget(app.button, "提交后台对接").click().run(timeout=APP_TIMEOUT)
            self.assertFalse(app.exception)
            pdb,sdf,rf,lf,settings = worker.call_args.args
            self.assertEqual((pdb,sdf,rf,lf), (b"pdb",b"sdf","pdb","sdf"))
            self.assertEqual(settings["center"],center)
            self.assertEqual(settings["structure_sources"]["ligand"]["CID"],5280343)
            widget(app.selectbox,"人类受体").select("OTHER").run(timeout=APP_TIMEOUT)
            self.assertTrue(widget(app.button,"提交后台对接").disabled)
