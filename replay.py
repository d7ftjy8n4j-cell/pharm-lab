"""Replay a downloaded research experiment without contacting providers."""
import argparse
from hashlib import sha256
from io import BytesIO, StringIO
import json
from zipfile import ZipFile

import pandas as pd
from lab import analysis, research


def verify(path):
    with ZipFile(path) as archive:
        case = json.loads(archive.read("experiment.json"))
        if case.get("dataset") != "public-human-v1" or case.get("pipeline_version") not in (1, 2):
            raise ValueError("需要 public-human-v1 版本的科研结果包。")
        sources = {}
        for name, metadata in case["sources"].items():
            raw = archive.read("sources/" + name)
            if sha256(raw).hexdigest() != metadata["sha256"]:
                raise ValueError(f"来源校验失败：{name}")
            sources[name] = (raw, metadata)
        run = {"case": case, "sources": sources, "offline": True}
        raw = research.components(run)
        run["compounds"] = raw[raw.passed.eq(1)].copy()
        drug, drug_audit = research.drug_evidence(run)
        disease, disease_audit = research.disease_evidence(run)
        shared = analysis.overlap(drug, disease)["shared"]
        mapping, all_edges = research.string_network(run, shared)
        graph, edges = analysis.ppi_graph(shared, all_edges[all_edges.score >= case["ppi_min_0_1000"]])
        annotations = research.annotations(run)
        if case["background_mode"] == "drug":
            annotations = annotations[annotations.gene.isin(drug.gene)]
        tables = {"raw": raw, "compounds": run["compounds"], "drug": drug, "drug_audit": drug_audit,
                  "disease": disease, "disease_audit": disease_audit,
                  "intersection": pd.DataFrame({"gene": shared}), "string_mapping": mapping,
                  "ppi_edges": edges, "ranking": analysis.rank_nodes(graph),
                  "background_genes": annotations[["collection", "gene"]].drop_duplicates(),
                  "enrichment": analysis.enrichment(shared, annotations)}
        for name, frame in tables.items():
            observed = pd.read_csv(StringIO(frame.to_csv(index=False)))
            expected = pd.read_csv(BytesIO(archive.read(f"tables/{name}.csv")))
            pd.testing.assert_frame_equal(observed, expected, check_dtype=False, obj=name,
                                          rtol=1e-10, atol=1e-14)
        return len(tables)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", help="research-experiment.zip")
    print(f"已核对来源 SHA-256，离线复算通过 {verify(parser.parse_args().archive)} 张结果表。")
