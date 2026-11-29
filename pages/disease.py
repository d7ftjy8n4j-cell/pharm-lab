import streamlit as st
from lab import data, research
from lab.workflow import begin, finish, from_public_source, is_research, table

r = begin(4, "查看疾病关联基因及可用的证据字段。")
if is_research(r):
    r["disease"], r["disease_audit"] = from_public_source(research.disease_evidence, r)
    if r["case"].get("disease_provider") == "Open Targets":
        st.caption("直接查询仅使用本疾病关联；含后代的分数可合并本体后代的证据。两列分别执行相同分数阈值；空值表示该查询未纳入。")
        if not r["disease_audit"].empty:
            st.write(r["disease_audit"].iloc[0]["disease_name"], "· Open Targets", r["disease_audit"].iloc[0]["release"])
    else:
        st.caption("Hetionet v1.0 疾病–基因关联，保留 Entrez ID、原始符号和上游来源。")
    with st.expander("查看疾病基因的符号映射"):
        table("疾病基因映射", r["disease_audit"], "disease_mapping")
else:
    r["disease"] = data.disease_targets(r["case"]["disease"])
    st.caption(f"疾病：{r['case']['disease']}　·　收录全部命中记录。relevance 为模拟分数。")
table("疾病–靶点证据", r["disease"], "disease_targets")
finish(4)
