"""Additional research sources. All bytes pass through the experiment snapshot store."""
import json
import re
from xml.etree import ElementTree
import pandas as pd

HUANGQI = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7275212/fullTextXML"
OT = "https://api.platform.opentargets.org/api/v4/graphql"
OT_QUERY = """
query Associations($id: String!, $idx: Int!, $size: Int!, $indirect: Boolean!) {
  meta { dataVersion { year month iteration } }
  disease(efoId: $id) {
    id name associatedTargets(enableIndirect: $indirect, orderByScore: "score desc",
                              page: {index: $idx, size: $size}) {
      count rows { score target { id approvedSymbol } datasourceScores { id score } }
    }
  }
}
"""


def huangqi_components(raw):
    try:
        root = ElementTree.fromstring(raw)
    except ElementTree.ParseError as exc:
        raise ValueError("欧洲 PMC 返回的文献 XML 无法读取。") from exc
    def contents(node):
        return " ".join("".join(node.itertext()).split())
    for table in root.findall(".//table-wrap"):
        caption = table.find("caption")
        if caption is None or "ingredients of huangqi" not in contents(caption).lower():
            continue
        records = []
        for row in table.findall(".//tr"):
            cells = [contents(c) for c in row.findall("td")]
            if cells and re.fullmatch(r"MOL\d+", cells[0]):
                cid, name, ob, dl = cells
                records.append((cid, name, float(ob), float(dl)))
        if records:
            return pd.DataFrame(records, columns=["cid", "name", "ob_pct", "dl"])
    raise ValueError("未找到 PMC7275212 黄芪成分表，已停止以避免使用错误表格。")


def ot_rows(run, source, page_size=100):
    case = run["case"]
    dataset_version = None
    output = {}
    scopes = [False, True] if case["ot_descendants"] else [False]
    cutoff = case["ot_min_score"]
    for indirect in scopes:
        scope = "including_descendants" if indirect else "direct"
        index, consumed, expected = 0, 0, None
        previous_score = 1.0
        seen = set()
        while True:
            variables = {"id": case["ot_id"], "idx": index, "size": page_size, "indirect": indirect}
            key = f"ot_{scope}_{index:04d}.json"
            raw = source(run, key, OT, {"query": OT_QUERY, "variables": json.dumps(variables)})
            doc = json.loads(raw)
            if doc.get("errors") or not doc.get("data"):
                raise ValueError("Open Targets 查询失败：" + str(doc.get("errors", "空响应"))[:500])
            data = doc["data"]
            disease = data["disease"]
            if not disease or disease["id"] != case["ot_id"]:
                raise ValueError("Open Targets 未找到此疾病标识。")
            ver = data["meta"]["dataVersion"]
            release = ".".join(str(ver[k]) for k in ("year", "month", "iteration") if ver.get(k))
            group = disease["associatedTargets"]
            if dataset_version not in (None, release) or expected not in (None, group["count"]):
                raise ValueError("查询期间 Open Targets 数据发生变化，请重新建立项目。")
            dataset_version, expected = release, group["count"]
            rows = group["rows"]
            if not rows and consumed < expected:
                raise ValueError("Open Targets 分页不完整。")
            for row in rows:
                target = row["target"]
                tid, score = target["id"], float(row["score"])
                if not 0 <= score <= previous_score or tid in seen:
                    raise ValueError("Open Targets 排序或分页重复，请重新查询。")
                previous_score = score
                seen.add(tid)
                if score < cutoff:
                    continue
                record = output.setdefault(tid, {"ensembl": tid, "gene_symbol": target["approvedSymbol"],
                    "disease_id": disease["id"], "disease_name": disease["name"], "release": release})
                record[scope + "_score"] = score
                record[scope + "_sources"] = "|".join(sorted(p["id"] for p in row["datasourceScores"] if p["score"] > 0))
            consumed += len(rows)
            if consumed >= expected or previous_score < cutoff:
                break
            index += 1
    columns = ["ensembl", "gene_symbol", "disease_id", "disease_name", "release", "direct_score",
               "direct_sources", "including_descendants_score", "including_descendants_sources"]
    frame = pd.DataFrame(output.values(), columns=columns)
    frame["scope"] = frame.direct_score.notna().map({True: "直接证据达阈值", False: "仅含后代的查询达阈值"})
    return frame
