import streamlit as st
import streamlit.components.v1 as components
from lab import analysis, charts, data, research
from lab.workflow import begin, finish, from_public_source, is_research, table

r = begin(6, "只保留交集靶点之间、达到置信分门槛的关联。拖动节点或悬停查看连接。")
if is_research(r):
    if "string_all" not in r:
        r["string_mapping"], r["string_all"] = from_public_source(research.string_network, r, r["overlap"]["shared"])
    st.caption("STRING v12.0 功能关联含直接与间接证据。只接受与输入符号一致的人类映射，保留所有交集节点。")
    with st.expander("查看 STRING 映射及未匹配节点"):
        table("STRING ID", r["string_mapping"], "string_ids")
threshold = st.slider("最低关联置信分", 150 if is_research(r) else 0, 1000, r.get("ppi_min", 700), 10)
if threshold != r.get("ppi_min"):
    for key in ("ranking", "docking"):
        r.pop(key, None)
r["ppi_min"] = threshold
evidence = r["string_all"].query("score >= @threshold") if is_research(r) else data.ppi_evidence(threshold)
graph, edges = analysis.ppi_graph(r["overlap"]["shared"], evidence)
r["ppi"], r["ppi_edges"] = graph, edges
st.caption(f"{len(graph)} 个节点 · {len(edges)} 条无向边。灰色为孤立节点，较粗的边表示较高的置信分。")
if len(graph):
    components.html(charts.network_html(graph), height=390)
if edges.empty:
    st.info("当前没有达标的关联边。可降低门槛查看变化。")
table("PPI 边表", edges, "ppi_edges")
finish(6)
