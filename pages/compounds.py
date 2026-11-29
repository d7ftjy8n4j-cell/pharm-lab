import streamlit as st
from lab import data
from lab.workflow import begin, finish, table

r = begin(2, "OB 表示口服生物利用度，DL 表示类药性。观察哪些成分同时通过两项筛选。")
raw = data.components(r["case"]["herb"])
r["raw"] = raw
r["compounds"] = raw.loc[raw.passed.eq(1)].copy()
st.metric("入选成分 / 查询成分", f"{len(r['compounds'])} / {len(raw)}")
st.caption("纳入条件　OB ≥ 30% 且 DL ≥ 0.18，等于临界值时保留。")
table("成分筛选明细", raw.drop(columns="fp").assign(passed=raw.passed.map({1: "入选", 0: "排除"})), "component_screen")
finish(2)
