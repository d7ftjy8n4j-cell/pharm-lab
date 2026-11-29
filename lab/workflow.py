import streamlit as st

STEPS = [
    ("case", "数据准备"), ("compounds", "活性成分筛选"), ("drug", "药物靶点预测"),
    ("disease", "疾病靶点获取"), ("overlap", "交集与韦恩图"), ("ppi", "PPI 网络"),
    ("ranking", "核心靶点排序"), ("enrichment", "GO 与 KEGG 富集"), ("docking", "分子对接输入"),
]


def path(step):
    return f"pages/{STEPS[step-1][0]}.py"


def begin(step, description):
    st.caption(f"网络药理学自动化体验教学平台　/　实验 {step:02d} · 共 09 步")
    st.title(STEPS[step-1][1])
    st.write(description)
    results = st.session_state.setdefault("results", {})
    missing = next((i for i, (key, _) in enumerate(STEPS[:step-1], 1) if key not in results), None)
    if missing is not None:
        st.info(f"先完成第 {missing} 步「{STEPS[missing-1][1]}」，再继续本实验。")
        st.page_link(path(missing), label="前往待完成步骤")
        st.stop()
    return results


def finish(step):
    if step < len(STEPS):
        st.divider()
        if st.button(f"下一步 · {STEPS[step][1]}", type="primary"):
            st.switch_page(path(step + 1))


def table(title, frame, filename):
    st.subheader(title)
    st.dataframe(frame, hide_index=True, width="stretch")
    st.download_button("下载 CSV", frame.to_csv(index=False).encode("utf-8-sig"),
                       file_name=filename+".csv", mime="text/csv", key="csv_"+filename)
