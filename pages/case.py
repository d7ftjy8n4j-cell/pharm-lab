from pathlib import Path
import re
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
    herb_options = [*research.HERBS, "黄芪"]
    providers = ["Hetionet", "Open Targets"]
    provider = st.radio("疾病证据来源", providers, horizontal=True,
                        index=providers.index(case.get("disease_provider", "Hetionet")))
    ids = list(catalogue)
    with st.form("research_case"):
        herb = st.selectbox("中药", herb_options, index=herb_options.index(case.get("herb"))
                            if case.get("herb") in herb_options else 0)
        if provider == "Hetionet":
            default = case.get("doid", "DOID:9352")
            doid = st.selectbox("疾病（可输入英文名检索）", ids, index=ids.index(default) if default in ids else 0,
                                format_func=lambda x: f"{catalogue[x]} · {x}")
        else:
            ot_id = st.text_input("Open Targets 疾病 ID（从疾病页面复制）", value=case.get("ot_id", "MONDO_0005148")).strip()
            descendants = st.checkbox("同时查询疾病本体后代并与直接证据并列显示", value=case.get("ot_descendants", True))
            cutoff = st.number_input("最低 Open Targets 综合分", 0.0, 1.0, float(case.get("ot_min_score", .30)), step=.05)
        cross = st.checkbox("按同一 MOL_ID 补充其他 TCMSP 导出中的化合物靶点", value=case.get("cross_herb", False))
        st.caption("黄芪取自 PMC7275212 表 1。该表已由作者预筛选，黄芪项目自动启用跨文件 MOL_ID 匹配。")
        with st.expander("成分与证据纳入条件"):
            ob = st.number_input("最低 OB（%）", 0.0, 100.0, float(case.get("ob_min_pct", 30)))
            dl = st.number_input("最低 DL", 0.0, 1.0, float(case.get("dl_min", .18)), step=.01)
            validated = st.checkbox("仅纳入上游标记 validated 的成分–靶点记录", value=case.get("validated_only", False))
        submitted = st.form_submit_button("建立科研项目", type="primary")
    candidate = {"herb": herb, "mode": "research", "ob_min_pct": ob, "dl_min": dl, "validated_only": validated,
                 "cross_herb": cross or herb == "黄芪", "disease_provider": provider}
    if provider == "Hetionet":
        candidate.update(disease=catalogue[doid], doid=doid)
    else:
        candidate.update(disease=ot_id, ot_id=ot_id, ot_min_score=cutoff, ot_descendants=descendants)
        if submitted and not re.fullmatch(r"[A-Za-z][A-Za-z0-9]*_[A-Za-z0-9]+", ot_id):
            st.error("请输入疾病本体 ID，例如 MONDO_0005148。")
            submitted = False
    st.caption("网络步骤向 STRING 查询交集基因。下载包会保存实际来源的原始记录、查询参数和摘要。")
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
