"""Compare exported research evidence, including v1 archives with implicit source names."""
from io import BytesIO
import json
from zipfile import ZipFile
import pandas as pd


def read_previous(upload):
    with ZipFile(upload) as archive:
        def read(name, limit):
            entry = archive.getinfo(name)
            if entry.file_size > limit:
                raise ValueError(f"{name} 超过可比较的大小。")
            return archive.read(entry)
        context = json.loads(read("experiment.json", 4_000_000))
        if context.get("dataset") != "public-human-v1":
            raise ValueError("请选择科研模式导出的实验包。")
        frames = {key: pd.read_csv(BytesIO(read(f"tables/{key}.csv", 32_000_000)), keep_default_na=False)
                  for key in ("drug", "disease")}
    return context, frames


def evidence(frames, context):
    records = {}
    def add(gene, role, detail):
        records.setdefault((gene, role), set()).add(detail)
    for row in frames["drug"].itertuples():
        file = getattr(row, "source_file", "chemical_tar.csv")
        add(row.gene, "成分", f"{row.cid} · {row.evidence_type} · {file}")
    for row in frames["disease"].fillna("").itertuples():
        if context.get("disease_provider") == "Open Targets":
            detail = (f"Open Targets {row.release} · {row.ensembl} · {row.scope} · "
                      f"直接 {row.direct_score} {row.direct_sources} · 含后代 {row.including_descendants_score} {row.including_descendants_sources}")
        else:
            detail = f"Hetionet · {row.entrez_gene_id} · {row.sources}"
        add(row.gene, "疾病", detail)
    for gene, role in list(records):
        if role == "成分" and (gene, "疾病") in records:
            records[gene, "交集"] = records[gene, "成分"] | records[gene, "疾病"]
    return records


def differences(before, after):
    rows = []
    for key in sorted(before.keys() | after.keys()):
        old, new = before.get(key, set()), after.get(key, set())
        if old != new:
            change = "新增" if not old else "移除" if not new else "证据变化"
            rows.append((*key, change, "\n".join(sorted(old-new)), "\n".join(sorted(new-old))))
    return pd.DataFrame(rows, columns=["gene", "集合", "变化", "仅旧版证据", "仅本次证据"])


def render(context, frames):
    import streamlit as st
    from zipfile import BadZipFile
    with st.expander("与上一次科研运行比较"):
        upload = st.file_uploader("上一次的 research-experiment.zip", type="zip")
        if not upload:
            return
        try:
            upload.seek(0)
            previous, old_frames = read_previous(upload)
            delta = differences(evidence(old_frames, previous), evidence(frames, context))
            keys = ("herb", "disease", "disease_provider", "cross_herb", "validated_only", "ot_descendants",
                    "ot_min_score", "ob_min_pct", "dl_min", "ppi_min_0_1000", "background_mode")
            st.dataframe(pd.DataFrame([(k, str(previous.get(k, "")), str(context.get(k, ""))) for k in keys],
                                      columns=["参数", "上次", "本次"]), hide_index=True)
            st.write(f"有差异的靶点与集合组合：{len(delta)}")
            st.dataframe(delta, hide_index=True)
            st.download_button("下载靶点差异 CSV", delta.to_csv(index=False).encode("utf-8-sig"), "target-changes.csv")
            prev_sources, sources = previous["sources"], context["sources"]
            files = []
            for name in sorted(prev_sources.keys() | sources.keys()):
                a, b = prev_sources.get(name, {}), sources.get(name, {})
                files.append((name, a.get("url", ""), b.get("url", ""), a.get("sha256", ""), b.get("sha256", "")))
            st.dataframe(pd.DataFrame(files, columns=["快照", "旧来源", "新来源", "旧 SHA-256", "新 SHA-256"]), hide_index=True)
        except (BadZipFile, KeyError, ValueError, AttributeError, OSError) as exc:
            st.error(f"无法比较实验包：{exc}")
