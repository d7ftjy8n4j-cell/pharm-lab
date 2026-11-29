import streamlit as st
from lab import data
from lab.workflow import begin, finish, table

r = begin(4, "按疾病英文名查询本地基因关联表，并按教学相关性评分从高到低排列。")
r["disease"] = data.disease_targets(r["case"]["disease"])
st.caption(f"疾病：{r['case']['disease']}　·　收录全部命中记录。relevance 为模拟分数。")
table("疾病–靶点证据", r["disease"], "disease_targets")
finish(4)
