import streamlit as st
import streamlit.components.v1 as components
from lab import analysis, charts, data
from lab.workflow import begin, finish, table

r = begin(6, "只保留交集靶点之间、达到模拟置信分门槛的关联。拖动节点或悬停查看连接。")
threshold = st.slider("最低关联置信分（0–1000）", 0, 1000, r.get("ppi_min", 700), 10)
if threshold != r.get("ppi_min"):
    for key in ("ranking", "docking"):
        r.pop(key, None)
r["ppi_min"] = threshold
graph, edges = analysis.ppi_graph(r["overlap"]["shared"], data.ppi_evidence(threshold))
r["ppi"], r["ppi_edges"] = graph, edges
st.caption(f"{len(graph)} 个节点 · {len(edges)} 条无向边。灰色为孤立节点，较粗的边表示较高的模拟置信分。")
if len(graph):
    components.html(charts.network_html(graph), height=390)
if edges.empty:
    st.info("当前没有达标的关联边。可降低门槛查看变化。")
table("PPI 边表", edges, "ppi_edges")
finish(6)
