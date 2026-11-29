import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from lab import vina_worker


def render(results, names, genes):
    st.subheader("分子对接计算")
    if not names or not genes:
        st.info("对接计算需要至少一个入选成分和一个候选受体。")
        return
    job = results.get("vina_task")
    busy = job is not None and not job["future"].done()
    with st.form("vina_submit"):
        left, right = st.columns(2)
        cid = left.selectbox("配体标识", list(names), format_func=lambda c: f"{c} · {names[c]}")
        gene = right.selectbox("人类受体", genes)
        receptor = st.file_uploader("受体结构 · PDBQT 或单模型 PDB", type=["pdbqt", "pdb"])
        ligand = st.file_uploader("配体结构 · PDBQT 或单分子 3D SDF", type=["pdbqt", "sdf"])
        origin = st.text_input("结构出处（受体条目和链、配体标识、口袋依据）")
        chain = st.text_input("PDB 输入选取的链（空链可留空）", "A", max_chars=1)
        st.caption("PDB 转换只保留指定链的 ATOM 记录，忽略水、金属和辅因子。需要这些组分时请上传已准备的 PDBQT。SDF 转换使用 pH 7.4。")
        cols = st.columns(3)
        center = [c.number_input(f"中心 {a}（Å）", value=0., format="%.3f") for c, a in zip(cols, "xyz")]
        size = [c.number_input(f"盒长 {a}（Å）", 1., 40., 20.) for c, a in zip(cols, "xyz")]
        seed = st.number_input("随机种子", 1, 2147483647, 2026)
        confirmed = st.checkbox("我已核对结构身份、配体立体化学及结合口袋坐标。")
        submit = st.form_submit_button("提交后台对接", disabled=busy)
    if submit:
        if not (confirmed and origin.strip() and ligand and receptor):
            st.error("请提供两份结构、记录出处并确认口袋。")
        elif max(ligand.size, receptor.size) > vina_worker.MAX_BYTES:
            st.error("每份结构最多 8 MiB。")
        else:
            settings = {"cid": cid, "compound": names[cid], "gene": gene, "chain": chain, "source": origin,
                        "center": center, "size": size, "seed": seed}
            try:
                future = vina_worker.submit(receptor.getvalue(), ligand.getvalue(),
                                            receptor.name.rsplit(".", 1)[1].lower(),
                                            ligand.name.rsplit(".", 1)[1].lower(), settings)
                results["vina_task"] = {"future": future, "cid": cid, "gene": gene, "reported": False}
                st.rerun()
            except ValueError as exc:
                st.error(str(exc))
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
