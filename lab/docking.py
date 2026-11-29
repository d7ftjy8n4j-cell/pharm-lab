"""File-only hand-off for a future out-of-process docking worker."""
from io import BytesIO
import json
from itertools import product
from zipfile import ZIP_DEFLATED, ZipFile

import pandas as pd


def batch_jobs(compound_ids, genes):
    rows = [(f"{cid}_{gene}", cid, gene, f"ligands/{cid}.pdbqt",
             f"receptors/{gene}.pdbqt", f"poses/{cid}_{gene}.pdbqt", "awaiting_inputs")
            for cid, gene in product(sorted(set(compound_ids)), sorted(set(genes)))]
    return pd.DataFrame(rows, columns=["job_id", "cid", "gene", "ligand", "receptor", "pose", "status"])


def bundle(jobs, context, tables, sources=None):
    buffer = BytesIO()
    with ZipFile(buffer, "w", ZIP_DEFLATED) as archive:
        for name, (raw, _) in (sources or {}).items():
            archive.writestr("sources/" + name, raw)
        archive.writestr("experiment.json", json.dumps(context, ensure_ascii=False, indent=2))
        archive.writestr("jobs.csv", jobs.to_csv(index=False).encode("utf-8-sig"))
        grids = pd.DataFrame({"gene": sorted(set(jobs.gene))})
        for axis in ("center_x", "center_y", "center_z", "size_x", "size_y", "size_z"):
            grids[axis] = ""
        archive.writestr("grids_angstrom.csv", grids.to_csv(index=False))
        for name, table in tables.items():
            archive.writestr(f"tables/{name}.csv", table.to_csv(index=False).encode("utf-8-sig"))
        archive.writestr("README.txt", "对接输入模板 · 尚未执行任何对接。\n"
                         "jobs.csv 每行是一对配体和受体。以 gene 连接 grids_angstrom.csv。\n"
                         "结构文件和结合位点坐标须另行准备；表中路径为相对路径，盒中心与尺寸单位为 Å。\n"
                         "结构、盒参数及其来源核对后，可把清单交给独立 worker。\n"
                         "当前包不含结构、亲和力、构象或动力学轨迹。\n")
    return buffer.getvalue()
