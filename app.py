import streamlit as st

from lab.workflow import STEPS, path

st.set_page_config(page_title="网络药理学实验室", page_icon="🌿", layout="centered")
pages = [st.Page(path(i), title=f"{i:02d}  {label}", default=(i == 1))
         for i, (_, label) in enumerate(STEPS, 1)]
current = st.navigation({"实验步骤": pages})
with st.sidebar:
    st.divider()
    st.subheader("本次实验")
    summary = st.empty()
    mode_label = st.empty()
current.run()
case = st.session_state.get("results", {}).get("case")
mode_label.caption(("科研 · 公开数据" if case.get("mode") == "research" else "教学 · 模拟数据") if case else "人类 · NCBI 9606")
summary.write(f"{case['herb']}　/　{case['disease']}" if case else "等待选择中药和疾病")
