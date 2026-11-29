import pandas as pd
import streamlit as st
from lab.analysis import compound_network
from lab.docking import batch_jobs, bundle
from lab.workflow import begin, table, is_research
from importlib.metadata import version
from lab import compare, vina_view

r = begin(9, "生成批量任务清单，或在科研模式提交一对结构到后台计算。")
names = dict(zip(r["compounds"].cid, r["compounds"].name))
genes = list(r["ranking"].gene)
previous = r.get("docking", {})
ligands = st.multiselect("配体（入选成分）", list(names),
                         default=previous.get("ligands", list(names)),
                         format_func=lambda cid: f"{cid} · {names[cid]}")
targets = st.multiselect("候选受体（默认取排序前三）", genes,
                         default=previous.get("targets", genes[:3]))
jobs = batch_jobs(ligands, targets)
r["docking"] = {"ligands": ligands, "targets": targets}
st.metric("待准备的对接任务", len(jobs))
st.caption("实验包包含待准备的配对清单、网格模板和中间数据。后台计算完成后可单独下载对接结果包。")
if jobs.empty:
    st.info("当前没有配对。仍可下载本次实验的中间数据。")
else:
    table("配体–受体配对", jobs, "docking_jobs")
context = {**r["case"], "dataset": "teaching-v1-synthetic", "taxon": 9606,
           "ob_min_pct": 30, "dl_min": 0.18, "tanimoto_min": 0.60,
           "ppi_min_0_1000": r["ppi_min"], "docking_status": "input_template_only"}
exports = {k: r[k] for k in ("raw", "compounds", "drug", "disease", "ppi_edges", "ranking", "enrichment")}
exports["intersection"] = pd.DataFrame({"gene": r["overlap"]["shared"]})
exports["network_nodes"], exports["network_edges"] = compound_network(
    r["case"]["herb"], r["compounds"], r["drug"]
)
filename = "teaching-experiment.zip"
if is_research(r):
    context = {**r["case"], "dataset": "public-human-v1", "pipeline_version": 2, "taxon": 9606,
               "ppi_min_0_1000": r["ppi_min"], "string_network_type": "functional",
               "background_mode": r["background_mode"], "correction": "BH within each library",
               "docking_status": "input_template_only",
               "packages": {p: version(p) for p in ("pandas", "numpy", "scipy", "networkx", "streamlit")},
               "sources": {k: meta for k, (_, meta) in r["sources"].items()}}
    exports.update({k: r[k] for k in ("drug_audit", "disease_audit", "string_mapping", "background_genes")})
    filename = "research-experiment.zip"
    vina_view.render(r, names, genes)
    task = r.get("vina_task")
    if task:
        future = task["future"]
        context["docking_status"] = ("running" if not future.done() else
                                     "failed" if future.exception() else "completed")
        context["docking_pair"] = [task["cid"], task["gene"]]
        if context["docking_status"] == "completed":
            context["docking_run"] = future.result()["info"]
    compare.render(context, exports)
st.download_button("下载本次实验 ZIP", bundle(jobs, context, exports, r.get("sources")),
                   filename, "application/zip", type="primary")
