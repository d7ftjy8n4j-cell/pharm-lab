import streamlit as st
from lab import data, research
from lab.workflow import begin, finish, from_public_source, is_research, table

r = begin(2, "OB 表示口服生物利用度，DL 表示类药性。观察哪些成分同时通过两项筛选。")
raw = from_public_source(research.components, r) if is_research(r) else data.components(r["case"]["herb"])
r["raw"] = raw
r["compounds"] = raw.loc[raw.passed.eq(1)].copy()
st.metric("入选成分 / 查询成分", f"{len(r['compounds'])} / {len(raw)}")
st.caption(f"纳入条件　OB ≥ {r['case'].get('ob_min_pct', 30):g}% 且 DL ≥ {r['case'].get('dl_min', .18):g}，等于临界值时保留。")
table("成分筛选明细", raw.drop(columns="fp", errors="ignore").assign(passed=raw.passed.map({1: "入选", 0: "排除"})), "component_screen")
finish(2)
