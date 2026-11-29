import streamlit as st
from lab import analysis, data
from lab.workflow import begin, finish, table

r = begin(3, "用入选成分的教学指纹寻找相似参考配体，再读取参考配体关联的人类基因。")
r["drug"] = analysis.predict(r["compounds"], data.reference_targets())
st.metric("去重后的药物靶点数", r["drug"].gene.nunique())
st.caption("相似度 = 两个指纹共有的置位数 / 至少一个指纹置位的数量。保留 ≥ 0.60 的匹配，每个成分–基因显示最相似的参考配体。该值为相似度，不能解释为预测概率。")
table("成分–靶点证据", r["drug"], "compound_targets")
finish(3)
