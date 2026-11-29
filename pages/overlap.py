import pandas as pd
import streamlit as st
from lab import analysis, charts
from lab.workflow import begin, finish, table

r = begin(5, "用统一的基因符号去重，找出在药物和疾病两侧都出现的靶点。")
groups = r["overlap"] = analysis.overlap(r["drug"], r["disease"])
if any(groups.values()):
    st.image(charts.venn_png(groups), caption="绿色为药物，金色为疾病。重叠区域为共有靶点。")
if not groups["shared"]:
    st.info("两组数据没有共有靶点。后续页面会保留空结果，可返回第一步更换组合。")
labels = {"drug_only": "仅药物", "shared": "交集", "disease_only": "仅疾病"}
sets = pd.DataFrame([(labels[k], g) for k, genes in groups.items() for g in genes], columns=["分区", "gene"])
table("集合成员", sets, "venn_members")
finish(5)
