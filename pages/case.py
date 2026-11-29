import streamlit as st
from lab import data
from lab.workflow import begin, finish

results = begin(1, "选择一种中药和一种疾病，建立本次实验。后续各页会沿用这组输入。")
herbs, diseases = data.catalogue()
case = results.get("case", {"herb": "黄芪", "disease": "type 2 diabetes"})
with st.form("select_case", border=True):
    herb = st.text_input("中药名", case["herb"], help="示例库收录：" + "、".join(herbs)).strip()
    disease = " ".join(st.text_input("疾病英文名", case["disease"],
                                    help="示例库收录：" + " / ".join(diseases)).casefold().split())
    submitted = st.form_submit_button("建立实验", type="primary")
if submitted:
    if herb not in herbs or disease not in diseases:
        st.error("示例库未收录这组输入。请从下方列表选择名称。")
    else:
        new_case = {"herb": herb, "disease": disease}
        if results.get("case") != new_case:
            results.clear()
            results["case"] = new_case
        st.success(f"当前实验已就绪：{herb} × {disease}")
st.caption("可用中药　" + "、".join(herbs))
st.caption("可用疾病　" + "　/　".join(diseases))
st.info("本课使用人工构造的 OB、DL、指纹、靶点关联和注释。由这些数据计算出的图表仅供练习。")
if "case" in results:
    st.write("当前已保存实验", results["case"]["herb"], "×", results["case"]["disease"])
    finish(1)
