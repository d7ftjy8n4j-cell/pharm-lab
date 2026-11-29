"""Public, versioned sources for human network pharmacology."""
from datetime import datetime, timezone
from hashlib import sha256
from io import BytesIO
import re
from lab import providers

import pandas as pd
import requests
import streamlit as st

HERBS = {"甘草": "gancao", "人参": "Renshen", "白术": "Baizhu", "桔梗": "Jiegeng",
         "莲子心": "Lianzixin", "山药": "Shanyao", "砂仁": "Sharen", "薏苡仁": "Yiyiren",
         "白扁豆": "baibiandou", "茯苓": "fulin"}
TCMSP = ("https://raw.githubusercontent.com/mugpeng/Network-pharmacology-simple-tutorial/"
         "f331fe598d329a0f918d21d6b4e3e7cc581028d7/Input/")
DISEASE = ("https://raw.githubusercontent.com/dhimmel/integrate/"
           "93feba1765fbcd76fd79e22f25121f5399629148/compile/DaG-association.tsv")
STRING = "https://version-12-0.string-db.org/api/json/"
LIBRARIES = {"GO": "GO_Biological_Process_2023", "KEGG": "KEGG_2021_Human"}


@st.cache_data(ttl=86400, max_entries=100, show_spinner=False)
def fetch(url, params=None):
    # STRING accepts GET and POST. Keep a large identifier set in one request to
    # preserve between-group edges without exceeding a typical GET URL length.
    post = len(requests.Request("GET", url, params=params).prepare().url) > 6500
    if url == providers.OT:
        import json
        response = requests.post(url, json={"query": params["query"], "variables": json.loads(params["variables"])}, timeout=(6, 30))
    elif post:
        response = requests.post(url, data=params, timeout=(6, 30))
    else:
        response = requests.get(url, params=params, timeout=(6, 30))
    response.raise_for_status()
    raw = response.content
    meta = {"url": url, "method": response.request.method, "params": params or {},
            "retrieved_utc": datetime.now(timezone.utc).isoformat(), "sha256": sha256(raw).hexdigest()}
    return raw, meta


def source(r, name, url, params=None):
    # Freeze the first successful response within a case even after the shared TTL expires.
    sources = r.setdefault("sources", {})
    if name not in sources:
        if r.get("offline"):
            raise ValueError(f"快照缺少 {name}")
        sources[name] = fetch(url, params)
    return sources[name][0]


def components(r):
    if r["case"]["herb"] == "黄芪":
        frame = providers.huangqi_components(source(r, "huangqi_article.xml", providers.HUANGQI))
    else:
        herb = HERBS[r["case"]["herb"]]
        raw = source(r, "chemical_attr.csv", f"{TCMSP}TCMSP/{herb}/chemical_attr.csv")
        frame = pd.read_csv(BytesIO(raw)).rename(columns={"MOL_ID": "cid", "molecule_name": "name", "ob": "ob_pct"})
    frame = frame[["cid", "name", "ob_pct", "dl"]].drop_duplicates()
    if frame.cid.isna().any() or frame.cid.duplicated().any():
        raise ValueError("成分编号缺失或属性冲突，请检查上游记录。")
    frame["passed"] = (frame.ob_pct.ge(r["case"].get("ob_min_pct", 30)) &
                       frame.dl.ge(r["case"].get("dl_min", .18))).astype(int)
    return frame


def human_proteins(r):
    name = "uniprotkb_AND_model_organism_9606_AND_r_2024_01_22.tsv.gz"
    raw = source(r, name, TCMSP + name)
    frame = pd.read_csv(BytesIO(raw), sep="\t", compression="gzip")
    frame = frame[frame["Entry Name"].str.endswith("_HUMAN") & frame.Reviewed.eq("reviewed")].copy()
    frame["gene"] = frame["Gene Names"].str.split().str[0]
    frame["protein_key"] = frame["Protein names"].str.split(" (", regex=False).str[0].str.casefold()
    return frame.dropna(subset=["gene"])


def drug_evidence(r):
    if r["case"].get("cross_herb") or r["case"]["herb"] == "黄芪":
        frames = []
        for folder in HERBS.values():
            name = f"compound_targets_{folder}.csv"
            raw = source(r, name, f"{TCMSP}TCMSP/{folder}/chemical_tar.csv")
            rows = pd.read_csv(BytesIO(raw)).rename(columns={"MOL_ID": "cid"})
            rows = rows.loc[rows.cid.isin(r["compounds"].cid)].copy()
            rows["source_file"] = name
            frames.append(rows)
        targets = pd.concat(frames, ignore_index=True)
    else:
        herb = HERBS[r["case"]["herb"]]
        raw = source(r, "chemical_tar.csv", f"{TCMSP}TCMSP/{herb}/chemical_tar.csv")
        targets = pd.read_csv(BytesIO(raw)).rename(columns={"MOL_ID": "cid"})
    targets = targets.merge(r["compounds"][["cid", "name"]], on="cid", validate="many_to_one")
    targets["protein_key"] = targets.target_name.str.strip().str.casefold()
    proteins = human_proteins(r)
    lookup = proteins.groupby("protein_key").agg(
        gene=("gene", lambda v: "|".join(sorted(set(v)))),
        uniprot=("Entry", lambda v: "|".join(sorted(set(v)))))
    audit = targets.merge(lookup, on="protein_key", how="left")
    audit["mapping"] = "matched"
    audit.loc[audit.gene.isna(), "mapping"] = "unmapped"
    audit.loc[audit.gene.str.contains("|", regex=False, na=False), "mapping"] = "ambiguous"
    audit["evidence_type"] = audit.validated.fillna("unclassified").astype(str)
    predicted = audit.validated.isna() & audit[["SVM_score", "RF_score"]].notna().any(axis=1)
    audit.loc[predicted, "evidence_type"] = "predicted"
    audit["included"] = audit.mapping.eq("matched")
    if r["case"].get("validated_only", False):
        audit["included"] &= audit.evidence_type.eq("validated")
    return audit[audit.included].copy(), audit.drop(columns="protein_key")


def disease_evidence(r):
    if r["case"].get("disease_provider") == "Open Targets":
        rows = providers.ot_rows(r, source)
        if rows.empty:
            return rows.assign(gene=pd.Series(dtype=str), mapping=pd.Series(dtype=str)), rows.assign(gene=pd.Series(dtype=str), mapping=pd.Series(dtype=str))
    else:
        raw = source(r, "DaG-association.tsv", DISEASE)
        all_rows = pd.read_csv(BytesIO(raw), sep="\t")
        rows = all_rows.loc[all_rows.doid_id.eq(r["case"]["doid"])].copy()
        if rows.empty:
            raise ValueError("疾病标识未匹配到此版本的关联表。")
    # Same UniProt release as drug mappings. Report historical symbols that cannot be reconciled.
    proteins = human_proteins(r)
    primary = set(proteins.gene)
    synonyms = proteins[["gene", "Gene Names"]].copy()
    synonyms["symbol"] = synonyms["Gene Names"].str.split()
    grouped = synonyms.explode("symbol").groupby("symbol").gene.agg(set)
    def resolve(symbol):
        if symbol in primary:
            return symbol, "primary"
        matches = grouped.get(symbol, set())
        if len(matches) == 1:
            return next(iter(matches)), "unique_alias"
        return None, "ambiguous" if matches else "unmapped"
    rows[["gene", "mapping"]] = [resolve(s) for s in rows.gene_symbol]
    return rows.dropna(subset=["gene"]).reset_index(drop=True), rows


def string_network(r, genes):
    import json
    query = sorted(set(genes))
    mapping = pd.DataFrame({"gene": query}, dtype=str)
    mapping["string_id"] = ""
    mapping["status"] = "unmapped"
    edge_columns = ["source", "target", "score"]
    if not query:
        return mapping, pd.DataFrame(columns=edge_columns)
    common = {"species": "9606", "caller_identity": "pharm-lab-research"}
    raw = source(r, "string_mapping.json", STRING + "get_string_ids",
                 {**common, "identifiers": "\r".join(query), "limit": 1, "echo_query": 1})
    hits = json.loads(raw)
    if not isinstance(hits, list):
        raise ValueError("STRING 标识映射响应格式异常。")
    ids = {}
    for hit in hits:
        i = int(hit["queryIndex"])
        if not 0 <= i < len(query) or str(hit["ncbiTaxonId"]) != "9606":
            raise ValueError("STRING 标识映射索引或物种不符。")
        if hit["preferredName"] != query[i]:
            mapping.loc[i, "status"] = "preferred_name_mismatch"
            continue
        ids[hit["stringId"]] = query[i]
        mapping.loc[i, ["string_id", "status"]] = [hit["stringId"], "matched"]
    edges = []
    if len(ids) > 1:
        raw = source(r, "string_network.json", STRING + "network",
                     {**common, "identifiers": "\r".join(sorted(ids)), "add_nodes": 0,
                      "required_score": 150, "network_type": "functional"})
        records = json.loads(raw)
        if not isinstance(records, list):
            raise ValueError("STRING 关联网络响应格式异常。")
        for edge in records:
            a, b = ids[edge["stringId_A"]], ids[edge["stringId_B"]]
            score = float(edge["score"])
            if str(edge["ncbiTaxonId"]) != "9606" or not 0 <= score <= 1:
                raise ValueError("STRING 关联分数或物种不符。")
            if a != b:
                edges.append((*sorted([a, b]), round(score * 1000)))
    pairs = pd.DataFrame(edges, columns=edge_columns)
    return mapping, pairs.groupby(["source", "target"], as_index=False).score.max()


def annotations(r):
    frames = []
    for collection, library in LIBRARIES.items():
        raw = source(r, library + ".gmt", "https://maayanlab.cloud/Enrichr/geneSetLibrary",
                     {"mode": "text", "libraryName": library})
        rows = []
        for line in raw.decode("utf-8-sig").splitlines():
            label, _, *members = line.split("\t")
            match = re.search(r"\((GO:\d+)\)$", label)
            term_id = match.group(1) if match else label
            rows.extend((collection, term_id, label, g.strip()) for g in members if g.strip())
        if not rows:
            raise ValueError(f"{library} 返回了空注释。")
        frames.append(pd.DataFrame(rows, columns=["collection", "term_id", "label", "gene"]))
    return pd.concat(frames, ignore_index=True).drop_duplicates()
