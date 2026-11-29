"""Find experimental human receptor entities and PubChem 3D conformers."""
from collections import defaultdict
from datetime import datetime, timezone
from hashlib import sha256
import json
import re
from urllib.parse import quote

import numpy as np
import requests
from scipy.spatial import cKDTree
import streamlit as st

from lab.vina_worker import MAX_BYTES

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
GRAPH = "https://data.rcsb.org/graphql"
PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
ENTITY_QUERY = """
query Candidates($ids: [String!]!) {
  polymer_entities(entity_ids: $ids) {
    rcsb_id rcsb_entity_source_organism { ncbi_taxonomy_id }
    rcsb_polymer_entity_container_identifiers {
      auth_asym_ids reference_sequence_identifiers { database_accession database_name }
    }
    entry { struct { title } exptl { method } rcsb_entry_info { resolution_combined } }
  }
}"""


def json_get(url, params=None):
    with requests.get(url, params=params, timeout=(6, 25)) as response:
        if response.status_code in (204, 404):
            return {}
        response.raise_for_status()
        return response.json()


@st.cache_data(ttl=86400, max_entries=128, show_spinner=False)
def receptor_choices(accessions, pdb_hint=""):
    if not accessions:
        raise ValueError("当前靶点没有可核对的 UniProt 登录号，可使用上传模式。")
    if pdb_hint and not re.fullmatch(r"[0-9][A-Z0-9]{3}", pdb_hint):
        raise ValueError("请输入四位 PDB ID。")
    def term(attribute, operator, value):
        return {"type":"terminal", "service":"text",
                "parameters":{"attribute":attribute, "operator":operator, "value":value}}
    terms = [term("rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                  "in", list(accessions))]
    if pdb_hint:
        terms.append(term("rcsb_entry_container_identifiers.entry_id", "exact_match", pdb_hint))
    query = {"query":{"type":"group", "logical_operator":"and", "nodes":terms}, "return_type":"polymer_entity",
             "request_options":{"results_content_type":["experimental"], "paginate":{"start":0, "rows":20},
                                "sort":[{"sort_by":"rcsb_entry_info.resolution_combined", "direction":"asc"}]}}
    hits = json_get(SEARCH, {"json":json.dumps(query)})
    ids = [r["identifier"] for r in hits.get("result_set", [])]
    if not ids:
        return []
    doc = json_get(GRAPH, {"query":ENTITY_QUERY, "variables":json.dumps({"ids":ids})})
    if doc.get("errors") or not doc.get("data"):
        raise ValueError("RCSB 结构元数据查询失败。")
    choices = []
    by_id = {e["rcsb_id"]:e for e in doc["data"]["polymer_entities"] if e}
    for entity_id in ids:
        entity = by_id.get(entity_id)
        if not entity:
            continue
        identifiers = entity["rcsb_polymer_entity_container_identifiers"]
        matches = sorted({r["database_accession"] for r in identifiers.get("reference_sequence_identifiers") or []
                          if r["database_name"] == "UniProt"} & set(accessions))
        if not matches or not any(str(o["ncbi_taxonomy_id"]) == "9606" for o in entity.get("rcsb_entity_source_organism") or []):
            continue
        entry = entity["entry"]
        resolution = entry["rcsb_entry_info"].get("resolution_combined") or []
        for chain in identifiers.get("auth_asym_ids") or []:
            if len(chain) == 1:
                choices.append({"pdb":entity_id.split("_")[0], "entity":entity_id, "chain":chain,
                                "uniprot":matches, "title":entry["struct"]["title"],
                                "method":", ".join(e["method"] for e in entry.get("exptl") or []),
                                "resolution":min(resolution) if resolution else None})
    return choices


@st.cache_data(ttl=86400, max_entries=128, show_spinner=False)
def ligand_choices(name, cid_hint=""):
    if cid_hint:
        if not re.fullmatch(r"[1-9][0-9]{0,9}", cid_hint):
            raise ValueError("PubChem CID 应为正整数。")
        ids = [int(cid_hint)]
    else:
        data = json_get(f"{PUG}/name/{quote(name, safe='')}/cids/JSON")
        ids = data.get("IdentifierList", {}).get("CID", [])[:20]
    if not ids:
        return []
    path = ",".join(str(int(i)) for i in ids)
    properties = json_get(f"{PUG}/cid/{path}/property/Title,MolecularFormula,InChIKey/JSON")
    return properties.get("PropertyTable", {}).get("Properties", [])


def download(url):
    with requests.get(url, stream=True, timeout=(6, 30)) as response:
        response.raise_for_status()
        content = bytearray()
        for piece in response.iter_content(65536):
            if len(content) + len(piece) > MAX_BYTES:
                raise ValueError("下载结构超过 8 MiB，请改选结构或上传已准备的文件。")
            content.extend(piece)
    raw = bytes(content)
    return raw, {"url":url, "retrieved_utc":datetime.now(timezone.utc).isoformat(),
                 "sha256":sha256(raw).hexdigest()}


@st.cache_data(ttl=86400, max_entries=32, show_spinner=False)
def receptor_file(pdb):
    if not re.fullmatch(r"[0-9][A-Z0-9]{3}", pdb):
        raise ValueError("PDB ID 格式错误。")
    raw, meta = download(f"https://files.rcsb.org/download/{pdb}.pdb")
    lines = raw.decode("ascii").splitlines()
    if sum(s.startswith("MODEL ") for s in lines) > 1 or not any(s.startswith("ATOM  ") for s in lines):
        raise ValueError("此条目没有可用的单模型 PDB，请改选条目。")
    return raw, meta


@st.cache_data(ttl=86400, max_entries=64, show_spinner=False)
def ligand_file(cid):
    cid = int(cid)
    raw, meta = download(f"{PUG}/cid/{cid}/SDF?record_type=3d")
    lines = raw.decode("utf-8-sig").splitlines()
    if len(lines) < 4 or lines[0].strip() != str(cid) or "3D" not in lines[1] or lines.count("$$$$") != 1:
        raise ValueError("PubChem 未返回所选 CID 的单分子三维构象。")
    return raw, meta


def nearby_ligands(raw, chain):
    """Heavy-atom centroids in the downloaded coordinates; alternate A or blank only."""
    protein = []
    groups = defaultdict(list)
    for line in raw.decode("ascii").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")) or line[16:17] not in (" ", "A"):
            continue
        if line[76:78].strip() in ("H", "D"):
            continue
        xyz = [float(line[i:i+8]) for i in (30,38,46)]
        if line.startswith("ATOM  ") and line[21:22] == chain:
            protein.append(xyz)
        if line.startswith("HETATM") and line[17:20].strip() not in ("HOH", "DOD"):
            key = f"{line[17:20].strip()} · {line[21:22]} {line[22:27].strip()}"
            groups[key].append(xyz)
    if not protein:
        raise ValueError("PDB 文件缺少所选受体链的 ATOM 坐标。")
    tree = cKDTree(protein)
    return {key:np.mean(atoms, axis=0).round(3).tolist() for key, atoms in sorted(groups.items())
            if len(atoms) >= 6 and np.min(tree.query(atoms)[0]) <= 5}
