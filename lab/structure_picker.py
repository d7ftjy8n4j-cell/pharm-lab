"""Database selection UI for the docking form."""
from requests import RequestException
import streamlit as st

from lab import structure_sources as sources


def _attempt(label, fn, *args):
    try:
        with st.spinner(label):
            return fn(*args)
    except (RequestException, ValueError, KeyError, OSError) as exc:
        st.error(f"{label}失败：{exc}")
        return None


def choose(results, gene, cid, name):
    evidence = results.get("drug")
    accessions = ()
    if evidence is not None and "uniprot" in evidence:
        values = evidence.loc[evidence.gene.eq(gene), "uniprot"].dropna()
        accessions = tuple(sorted({acc for s in values for acc in str(s).split("|") if acc}))
    with st.expander("已知 PDB ID 或 PubChem CID？可在这里指定"):
        pdb = st.text_input("PDB ID（可选）", max_chars=4).strip().upper()
        pcid = st.text_input("PubChem CID（可选，需核对与所选成分相同）", max_chars=10).strip()
    key = (gene, cid, name, accessions, pdb, pcid)
    state = results.get("structure_search")
    if state is None or state["query"] != key:
        state = results["structure_search"] = {"query":key}
    if st.button("查询 RCSB PDB 和 PubChem"):
        if not state.get("receptors"):
            state["receptors"] = _attempt("查询人类受体", sources.receptor_choices, accessions, pdb)
        if not state.get("ligands"):
            state["ligands"] = _attempt("查询化合物", sources.ligand_choices, name, pcid)
    receptors, ligands = state.get("receptors"), state.get("ligands")
    if receptors == []:
        st.info("未检索到匹配的实验结构。请检查 PDB ID 和靶点，或使用文件上传。")
    if ligands == []:
        st.info("未检索到化合物。可在上方指定 PubChem CID 再查询。")
    if not receptors or not ligands:
        return None
    def protein_label(i):
        r = receptors[i]
        resolution = f"{r['resolution']} Å" if r["resolution"] else "无分辨率记录"
        return f"{r['pdb']} · 链 {r['chain']} · {resolution} · {r['title']}"
    rec = receptors[st.selectbox("匹配受体（最多 20 个实验实体）", range(len(receptors)),
                                 format_func=protein_label, key=f"rec-choice-{key}")]
    lig = ligands[st.selectbox("PubChem 配体候选", range(len(ligands)),
                               format_func=lambda i:f"{ligands[i]['CID']} · {ligands[i]['Title']} · {ligands[i]['MolecularFormula']}",
                               key=f"lig-choice-{key}")]
    st.caption(f"{gene} · UniProt {', '.join(rec['uniprot'])} · {rec['method']}　|　InChIKey {lig['InChIKey']}")
    selected = (rec["entity"], rec["chain"], lig["CID"])
    if state.get("selected") != selected:
        state.pop("files", None)
        state["selected"] = selected
    if st.button("载入选定结构"):
        state.pop("files", None)
        pdb_file = _attempt("读取 RCSB 单模型 PDB", sources.receptor_file, rec["pdb"])
        if pdb_file is not None:
            pockets = _attempt("定位所选链附近的共晶分子", sources.nearby_ligands, pdb_file[0], rec["chain"])
            sdf = _attempt("读取 PubChem 三维 SDF", sources.ligand_file, lig["CID"])
            if pockets is not None and sdf is not None:
                state["files"] = (pdb_file, sdf, pockets)
    if "files" not in state:
        return None
    (pdb_raw, pdb_meta), (sdf_raw, sdf_meta), pockets = state["files"]
    site = st.selectbox("口袋依据", ["手动指定", *pockets], key=f"site-{key}-{selected}")
    st.caption("候选参考分子至少有 6 个重原子，且距所选链不超过 5 Å。请核对其是否位于目标口袋，列表也可能含缓冲剂或辅因子。")
    center = pockets.get(site, [0.,0.,0.])
    origin = f"RCSB {rec['pdb']} 链 {rec['chain']}；PubChem CID {lig['CID']}；"
    if site != "手动指定":
        origin += f"参考分子 {site} 重原子几何中心 {center}"
    else:
        origin += "手动口袋"
    return {"receptor":pdb_raw, "ligand":sdf_raw, "receptor_format":"pdb", "ligand_format":"sdf",
            "chain":rec["chain"], "center":center, "source":origin, "site":site,
            "provider":{"receptor":{**rec, **pdb_meta}, "ligand":{**lig, **sdf_meta},
                        "search_name":name, "specified_pdb":pdb, "specified_cid":pcid,
                        "reference_residue":site, "reference_center":pockets.get(site)}}
