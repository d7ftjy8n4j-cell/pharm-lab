"""Bounded background Vina jobs. Files are private to a job and cleaned on exit."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from hashlib import sha256
from io import BytesIO
import json
import math
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
from threading import BoundedSemaphore
from zipfile import ZipFile, ZIP_DEFLATED

POOL = ThreadPoolExecutor(max_workers=2, thread_name_prefix="vina")
SLOTS = BoundedSemaphore(2)
MAX_BYTES = 8 * 1024 * 1024


def submit(*args):
    if not SLOTS.acquire(blocking=False):
        raise ValueError("两个后台计算槽位均在使用，请稍后提交。")
    try:
        job = POOL.submit(run, *args)
    except BaseException:
        SLOTS.release()
        raise
    job.add_done_callback(lambda _: SLOTS.release())
    return job


def capture(command, folder, logs, timeout):
    try:
        proc = subprocess.run(command, cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True, errors="replace", timeout=timeout, check=False)
    except subprocess.TimeoutExpired as exc:
        raise ValueError(f"{command[0]} 超过 {timeout} 秒，进程已结束。") from exc
    logs.append("$ " + " ".join(command) + "\n" + proc.stdout)
    if proc.returncode:
        raise ValueError(f"{command[0]} 退出码 {proc.returncode}\n" + proc.stdout[-5000:])
    return proc.stdout


def read_poses(raw):
    models = []
    for chunk in raw.split("ENDMDL"):
        score_line = next((s for s in chunk.splitlines() if s.startswith("REMARK VINA RESULT:")), None)
        if score_line:
            score, low, high = map(float, score_line.split()[3:6])
            atoms = coordinates(chunk)
            if not atoms or not all(math.isfinite(n) for n in (score, low, high)):
                raise ValueError("Vina 输出构象或分数无效。")
            models.append((score, low, high, atoms))
    if not models:
        raise ValueError("Vina 未返回可读取的候选构象。")
    return models


def coordinates(text):
    rows = []
    for line in text.splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            xyz = tuple(float(line[a:b]) for a, b in ((30, 38), (38, 46), (46, 54)))
            if not all(math.isfinite(n) for n in xyz):
                raise ValueError("结构含无效坐标。")
            rows.append((*xyz, line[12:16].strip()))
    return rows


def run(receptor, ligand, receptor_format, ligand_format, settings):
    if receptor_format not in {"pdbqt", "pdb"} or ligand_format not in {"pdbqt", "sdf"}:
        raise ValueError("不支持的结构格式。")
    if not all(0 < len(x) <= MAX_BYTES for x in (receptor, ligand)):
        raise ValueError("结构文件必须为非空文件且各不超过 8 MiB。")
    center, size = settings["center"], settings["size"]
    if len(center) != 3 or len(size) != 3 or not all(math.isfinite(v) for v in center):
        raise ValueError("结合口袋坐标无效。")
    if not all(0 < v <= 40 for v in size):
        raise ValueError("每轴搜索范围需在 0 到 40 Å 之间。")
    if not shutil.which("vina"):
        raise ValueError("服务器缺少 vina；部署时请安装 packages.txt 中的系统依赖。")
    logs = []
    with TemporaryDirectory(prefix="pharm-vina-") as tmp:
        root = Path(tmp)
        rec_input, lig_input = "input_receptor." + receptor_format, "input_ligand." + ligand_format
        (root / rec_input).write_bytes(receptor)
        (root / lig_input).write_bytes(ligand)
        engine = capture(["vina", "--version"], root, logs, 15).strip()
        prep_version = None
        if receptor_format == "pdb" or ligand_format == "sdf":
            if not shutil.which("obabel"):
                raise ValueError("服务器缺少结构转换程序 obabel。")
            prep_version = capture(["obabel", "-V"], root, logs, 15).strip()
        if receptor_format == "pdb":
            chain = settings["chain"].strip()
            if len(chain) > 1:
                raise ValueError("PDB 链标识至多一位。")
            lines = receptor.decode("ascii").splitlines()
            if sum(line.startswith("MODEL ") for line in lines) > 1:
                raise ValueError("受体含多个模型，请上传单模型结构。")
            atoms = [s for s in lines if s.startswith("ATOM  ") and s[21:22].strip() == chain
                     and s[16:17] in (" ", "A")]
            if not atoms:
                raise ValueError("所选链没有 ATOM 记录。")
            (root / "chain.pdb").write_text("\n".join(atoms) + "\nEND\n")
            capture(["obabel", "-ipdb", "chain.pdb", "-opdbqt", "-O", "receptor.pdbqt",
                     "-xr", "-p", "7.4", "--partialcharge", "gasteiger"], root, logs, 90)
        else:
            (root / "receptor.pdbqt").write_bytes(receptor)
        if ligand_format == "sdf":
            records = [v for v in ligand.decode("utf-8-sig").split("$$$$") if v.strip()]
            if len(records) != 1:
                raise ValueError("请提供单分子的三维 SDF。")
            header = records[0].splitlines()
            if len(header) < 4 or "3D" not in header[1]:
                raise ValueError("SDF 文件头必须标明 3D，请上传已确认立体化学的三维构象。")
            capture(["obabel", "-isdf", lig_input, "-opdbqt", "-O", "ligand.pdbqt",
                     "-p", "7.4", "--partialcharge", "gasteiger"], root, logs, 90)
        else:
            (root / "ligand.pdbqt").write_bytes(ligand)
        rec_coords = coordinates((root / "receptor.pdbqt").read_text())
        if not any(all(abs(atom[i] - center[i]) <= size[i]/2 for i in range(3)) for atom in rec_coords):
            raise ValueError("搜索盒内没有受体原子，请核对结构、坐标系与口袋。")
        if not coordinates((root / "ligand.pdbqt").read_text()):
            raise ValueError("配体缺少原子坐标。")
        cmd = ["vina", "--receptor", "receptor.pdbqt", "--ligand", "ligand.pdbqt",
               "--cpu", "1", "--seed", str(settings["seed"]), "--exhaustiveness", "8",
               "--num_modes", "9", "--out", "poses.pdbqt"]
        for label, values in (("center", center), ("size", size)):
            for axis, value in zip("xyz", values):
                cmd.extend([f"--{label}_{axis}", str(value)])
        capture(cmd, root, logs, 600)
        poses = read_poses((root / "poses.pdbqt").read_text())
        info = {**settings, "completed_utc": datetime.now(timezone.utc).isoformat(),
                "vina_version": engine, "openbabel_version": prep_version, "cpu": 1,
                "exhaustiveness": 8, "num_modes": 9,
                "sha256": {p.name: sha256(p.read_bytes()).hexdigest() for p in root.iterdir()}}
        log = "\n".join(logs)
        (root / "run.json").write_text(json.dumps(info, ensure_ascii=False, indent=2))
        (root / "run.log").write_text(log)
        buf = BytesIO()
        with ZipFile(buf, "w", ZIP_DEFLATED) as z:
            for file in sorted(root.iterdir()):
                z.write(file, file.name)
        pocket = [a for a in rec_coords if all(abs(a[i]-center[i]) <= size[i]/2 + 2 for i in range(3))]
        return {"poses": poses, "pocket": pocket, "log": log, "archive": buf.getvalue(), "info": info}
