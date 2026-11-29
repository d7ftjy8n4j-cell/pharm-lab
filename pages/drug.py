import streamlit as st
from lab import analysis, data, research
from lab.workflow import begin, finish, from_public_source, is_research, table

r = begin(3, "查看每个入选成分的人类靶点及其证据来源。")
if is_research(r):
    r["drug"], r["drug_audit"] = from_public_source(research.drug_evidence, r)
    st.caption("按人类 UniProt 主蛋白名唯一匹配；validated、预测分和未知证据保留上游标注。数据库关联不能单独证明结合。")
    if r["case"].get("cross_herb"):
        matched = r["drug"].cid.nunique()
        st.caption(f"{matched}/{len(r['compounds'])} 个入选化合物有可纳入靶点；同一 MOL_ID 跨文件出现可能重复，source_file 标识记录出处。")
    with st.expander("查看名称映射与排除记录"):
        table("全部候选记录", r["drug_audit"], "drug_mapping")
else:
    r["drug"] = analysis.predict(r["compounds"], data.reference_targets())
st.metric("去重后的药物靶点数", r["drug"].gene.nunique())
if not is_research(r):
    st.caption("相似度 = 两个指纹共有的置位数 / 至少一个指纹置位的数量。保留 ≥ 0.60 的匹配，每个成分–基因显示最相似的参考配体。该值为相似度，不能解释为预测概率。")
table("成分–靶点证据", r["drug"], "compound_targets")
finish(3)
