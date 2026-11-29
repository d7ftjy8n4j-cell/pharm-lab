import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from lab import structure_picker, vina_worker
from hashlib import sha256


def render(results, names, genes):
    st.subheader("分子对接计算")
    if not names or not genes:
        st.info("对接计算需要至少一个入选成分和一个候选受体。")
        return
    job = results.get("vina_task")
    busy = job is not None and not job["future"].done()
    left, right = st.columns(2)
    cid = left.selectbox("配体标识", list(names), format_func=lambda c: f"{c} · {names[c]}")
    gene = right.selectbox("人类受体", genes)
    online = st.radio("结构来源", ["在线获取", "上传文件"], horizontal=True) == "在线获取"
    chosen = structure_picker.choose(results, gene, cid, names[cid]) if online else None
    if not online or chosen:
        docking_form(results, names, cid, gene, chosen, busy)
    else:
        st.button("提交后台对接", disabled=True)
    if job:
        @st.fragment(run_every=2 if not job["reported"] else None)
        def status():
            future = job["future"]
            st.write(f"当前任务　{job['cid']} × {job['gene']}")
            if not future.done():
                st.info("后台计算中，可以浏览其他步骤。")
                return
            if not job["reported"]:
                job["reported"] = True
                st.rerun()
            try:
                outcome = future.result()
            except (ValueError, OSError, UnicodeError) as exc:
                st.error(f"任务失败：{exc}")
                return
            poses = outcome["poses"]
            st.dataframe(pd.DataFrame([(i, *p[:3]) for i, p in enumerate(poses, 1)],
                         columns=["构象", "预测分数 kcal/mol", "RMSD 下界 Å", "RMSD 上界 Å"]), hide_index=True)
            i = st.selectbox("查看候选构象", range(1, len(poses)+1))
            fig = go.Figure()
            for rows, label, color, sz in [(outcome["pocket"], "受体口袋", "#91AAA3", 2),
                                            (poses[i-1][3], "配体", "#DA7B31", 5)]:
                if rows:
                    x, y, z, atom = zip(*rows)
                    fig.add_scatter3d(x=x, y=y, z=z, text=atom, name=label, mode="markers",
                                      marker={"size": sz, "color": color})
            fig.update_layout(scene_aspectmode="data", height=420, margin=dict(l=0,r=0,b=0,t=10))
            st.plotly_chart(fig, use_container_width=True)
            st.caption("坐标单位 Å。Vina 分数用于比较候选姿势；实验亲和力需独立测量。")
            with st.expander("运行日志"):
                st.code(outcome["log"], language=None)
            st.download_button("下载结构、全部构象、日志与参数", outcome["archive"], "vina-result.zip")
        status()

def docking_form(results, names, cid, gene, chosen, busy):
    origin_default = chosen["source"] if chosen else ""
    identity = (gene, cid, origin_default, chosen["provider"]["ligand"]["sha256"] if chosen else None,
                chosen["provider"]["receptor"]["sha256"] if chosen else None)
    form_key = sha256(repr(identity).encode()).hexdigest()[:16]
    with st.form("vina_submit_" + form_key):
        if chosen:
            chain = chosen["chain"]
        else:
            receptor = st.file_uploader("受体结构 · PDBQT 或单模型 PDB", type=["pdbqt", "pdb"])
            ligand = st.file_uploader("配体结构 · PDBQT 或单分子 3D SDF", type=["pdbqt", "sdf"])
            chain = st.text_input("PDB 输入选取的链（空链可留空）", "A", max_chars=1)
        origin = st.text_input("结构出处及口袋依据", origin_default)
        st.caption("PDB 转换仅保留指定链的 ATOM 记录，忽略水、金属与辅因子；若需保留这些组分，请使用已准备的 PDBQT。")
        default_center = chosen["center"] if chosen else [0.,0.,0.]
        cols = st.columns(3)
        center = [c.number_input(f"中心 {axis}（Å）", value=float(v), format="%.3f")
                  for c, axis, v in zip(cols, "xyz", default_center)]
        size = [c.number_input(f"盒长 {axis}（Å）", 1., 40., 20.) for c, axis in zip(cols, "xyz")]
        seed = st.number_input("随机种子", 1, 2147483647, 2026)
        confirmed = st.checkbox("我已核对结构身份、配体立体化学及结合口袋坐标。")
        submit = st.form_submit_button("提交后台对接", disabled=busy)
    if not submit:
        return
    if not confirmed or not origin.strip():
        st.error("请记录出处并确认配体、受体与口袋。")
        return
    settings = {"cid":cid, "compound":names[cid], "gene":gene, "chain":chain, "source":origin,
                "center":center, "size":size, "seed":seed}
    if chosen:
        raw = chosen["receptor"], chosen["ligand"]
        formats = chosen["receptor_format"], chosen["ligand_format"]
        settings["structure_sources"] = chosen["provider"]
    else:
        if not (receptor and ligand) or max(receptor.size, ligand.size) > vina_worker.MAX_BYTES:
            st.error("请提供两份结构，且每份最多 8 MiB。")
            return
        raw = receptor.getvalue(), ligand.getvalue()
        formats = receptor.name.rsplit(".", 1)[1].lower(), ligand.name.rsplit(".", 1)[1].lower()
    try:
        future = vina_worker.submit(*raw, *formats, settings)
        results["vina_task"] = {"future":future, "cid":cid, "gene":gene, "reported":False}
        st.rerun()
    except ValueError as exc:
        st.error(str(exc))
