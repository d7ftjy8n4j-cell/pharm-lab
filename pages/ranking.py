import streamlit as st
from lab import analysis
from lab.workflow import begin, finish, table

r = begin(7, "比较每个靶点的邻居数量、连接其他节点的桥接作用，以及到可达节点的距离。")
r["ranking"] = analysis.rank_nodes(r["ppi"])
st.caption("degree 为邻居数，betweenness 为介数中心性，closeness 为接近中心性。三项按无权无向图计算，各自降序排名后取平均；mean_rank 越小越靠前，并列节点共享名次。")
if not r["ppi"].number_of_edges():
    st.info("图中没有边，拓扑指标无法区分节点优先级。")
table("交集靶点优先级", r["ranking"], "target_ranking")
finish(7)
