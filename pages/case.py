from pathlib import Path
import pandas as pd
import streamlit as st
from lab import data, research
from lab.workflow import begin, finish, is_research

results = begin(1, "选择研究对象。提交后，九个步骤使用同一套数据来源。")
case = results.get("case", {})
mode = st.radio("数据模式", ["科研 · 公开数据", "教学 · 模拟数据"],
                index=1 if case and not is_research(results) else 0, horizontal=True)
if mode.startswith("科研"):
    catalogue = pd.read_csv(Path(__file__).resolve().parents[1] / "data/disease_catalogue.csv")
    catalogue = catalogue.set_index("doid_id").doid_name.to_dict()
    herb_options = list(research.HERBS)
    ids = list(catalogue)
    with st.form("research_case"):
        herb = st.selectbox("中药", herb_options, index=herb_options.index(case.get("herb"))
                            if case.get("herb") in herb_options else 0)
        doid = st.selectbox("疾病（可输入英文名检索）", ids,
                            index=ids.index(case.get("doid", "DOID:9352")),
                            format_func=lambda x: f"{catalogue[x]} · {x}")
        with st.expander("成分与证据纳入条件"):
            ob = st.number_input("最低 OB（%）", 0.0, 100.0, float(case.get("ob_min_pct", 30)))
            dl = st.number_input("最低 DL", 0.0, 1.0, float(case.get("dl_min", .18)), step=.01)
            validated = st.checkbox("仅纳入上游标记 validated 的成分–靶点记录", value=case.get("validated_only", False))
        submitted = st.form_submit_button("建立科研项目", type="primary")
    candidate = {"herb": herb, "disease": catalogue[doid], "doid": doid, "mode": "research",
                 "ob_min_pct": ob, "dl_min": dl, "validated_only": validated}
    st.caption("成分与靶点来自公开 TCMSP 快照；使用人类 UniProt 映射、Hetionet 疾病关联、STRING v12.0 功能关联及 Enrichr 基因集。进入网络步骤时会向 STRING 查询交集基因。")
else:
    herbs, diseases = data.catalogue()
    with st.form("select_case"):
        herb = st.text_input("中药名", case.get("herb", "黄芪") if not is_research(results) else "黄芪").strip()
        disease = " ".join(st.text_input("疾病英文名", case.get("disease", "type 2 diabetes")
                             if not is_research(results) else "type 2 diabetes").casefold().split())
        submitted = st.form_submit_button("建立实验", type="primary")
    candidate = {"herb": herb, "disease": disease}
    st.caption("教学模拟数据　" + "、".join(herbs) + "　/　" + "、".join(diseases))
    if submitted and (herb not in herbs or disease not in diseases):
        st.error("示例库未收录这组输入。")
        submitted = False
if submitted:
    if case != candidate:
        results.clear()
        results["case"] = candidate
    st.success("项目已就绪。")
if results.get("case") == candidate:
    finish(1)
