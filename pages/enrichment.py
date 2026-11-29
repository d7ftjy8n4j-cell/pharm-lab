import streamlit as st
from lab import analysis, charts, data, research
from lab.workflow import begin, finish, from_public_source, is_research, table

r = begin(8, "分别检验交集靶点在 GO 条目和 KEGG 通路中是否比随机抽样更集中。")
if is_research(r):
    choice = st.selectbox("富集背景", ["各库已注释基因", "本次入选成分的可映射靶点"],
                          index=int(r.get("background_mode") == "drug"))
    mode = "drug" if choice.startswith("本次") else "annotated"
    if "enrichment" not in r or r.get("background_mode") != mode:
        annotation = from_public_source(research.annotations, r)
        background = set(r["drug"].gene) if mode == "drug" else None
        tested = annotation if background is None else annotation[annotation.gene.isin(background)]
        r["background_genes"] = tested[["collection", "gene"]].drop_duplicates()
        r["enrichment"] = analysis.enrichment(r["overlap"]["shared"], tested)
        r["background_mode"] = mode
    st.caption("GO Biological Process 2023 · KEGG Human 2021（Enrichr）。检验两个库时分别与其可注释背景取交集。")
else:
    r["enrichment"] = analysis.enrichment(r["overlap"]["shared"], data.annotations())
st.caption("按所用背景做单侧超几何检验，并对该类全部条目做 BH 校正。点越大，命中越多；颜色越深，校正后的 q 值越小。")
for name, panel in zip(("GO", "KEGG"), st.tabs(["GO 条目", "KEGG 通路"])):
    with panel:
        frame = r["enrichment"].query("collection == @name")
        if frame.k.gt(0).any():
            st.plotly_chart(charts.bubbles(frame.loc[frame.k.gt(0)].head(20)), use_container_width=True, key=name)
        else:
            st.info("没有命中条目。")
        st.caption("N 为背景基因数，n 为有注释的交集基因数，K 为条目大小，k 为命中数。气泡图按 q 值、p 值展示前 20 个有命中的条目，表中保留全部检验。")
        table("检验明细（含零命中）", frame, "enrichment_"+name)
finish(8)
