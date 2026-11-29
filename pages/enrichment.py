import streamlit as st
from lab import analysis, charts, data
from lab.workflow import begin, finish, table

r = begin(8, "分别检验交集靶点在教学 GO 条目和 KEGG 通路中是否比随机抽样更集中。")
r["enrichment"] = analysis.enrichment(r["overlap"]["shared"], data.annotations())
st.caption("每类以其全部教学注释基因为背景，做单侧超几何检验，并对该类全部条目做 BH 校正。点越大，命中越多；颜色越深，校正后的 q 值越小。")
for name, panel in zip(("GO", "KEGG"), st.tabs(["GO 条目", "KEGG 通路"])):
    with panel:
        frame = r["enrichment"].query("collection == @name")
        if frame.k.gt(0).any():
            st.plotly_chart(charts.bubbles(frame), use_container_width=True, key=name)
        else:
            st.info("没有命中条目。")
        st.caption("N 为背景基因数，n 为有注释的交集基因数，K 为条目大小，k 为命中数。图中展示全部有命中的条目。")
        table("检验明细（含零命中）", frame, "enrichment_"+name)
finish(8)
