"""Deterministic teaching algorithms independent of Streamlit."""
import networkx as nx
import pandas as pd
from scipy.stats import false_discovery_control, hypergeom


def predict(compounds, references, minimum=0.60):
    """Use the closest annotated reference per compound/gene. Ties break by ref ID."""
    rows = []
    for c in compounds.itertuples():
        for r in references.itertuples():
            union = (c.fp | r.fp).bit_count()
            score = (c.fp & r.fp).bit_count() / union if union else 0
            if score >= minimum:
                rows.append((c.cid, c.name, r.gene, r.ref, score))
    pairs = pd.DataFrame(rows, columns=["cid", "name", "gene", "ref", "similarity"])
    return (pairs.sort_values(["cid", "gene", "similarity", "ref"], ascending=[True, True, False, True])
            .drop_duplicates(["cid", "gene"]).reset_index(drop=True))


def overlap(drug, disease):
    a, b = set(drug.gene), set(disease.gene)
    return {"drug_only": sorted(a - b), "shared": sorted(a & b), "disease_only": sorted(b - a)}


def compound_network(herb, compounds, predictions):
    """Cytoscape import tables with stable IDs in disjoint namespaces."""
    nodes = [(f"herb:{herb}", herb, "herb")]
    edges = []
    for row in compounds.itertuples():
        nodes.append((row.cid, row.name, "compound"))
        edges.append((f"herb:{herb}", row.cid, "contains"))
    for gene in sorted(set(predictions.gene)):
        nodes.append((f"gene:{gene}", gene, "gene"))
    edges.extend((row.cid, f"gene:{row.gene}", getattr(row, "evidence_type", "predicted_target"))
                 for row in predictions.itertuples())
    edges = list(dict.fromkeys(edges))
    return (pd.DataFrame(nodes, columns=["id", "label", "type"]),
            pd.DataFrame(edges, columns=["source", "target", "interaction"]))


def ppi_graph(genes, evidence):
    graph = nx.Graph()
    graph.add_nodes_from(genes)
    pairs = evidence[evidence.source.isin(genes) & evidence.target.isin(genes)]
    for row in pairs.itertuples():
        graph.add_edge(row.source, row.target, score=row.score)
    return graph, pairs.reset_index(drop=True)


def rank_nodes(graph):
    degree = dict(graph.degree())
    metrics = [degree, nx.betweenness_centrality(graph), nx.closeness_centrality(graph)]
    result = pd.DataFrame(metrics, index=["degree", "betweenness", "closeness"]).T
    result.index.name = "gene"
    # Equal-weight mean of within-network ranks. Ties receive the average rank.
    result["mean_rank"] = result.rank(ascending=False, method="average").mean(axis=1)
    return result.reset_index().sort_values(["mean_rank", "gene"]).reset_index(drop=True)


def enrichment(genes, annotations, background=None):
    columns = ["collection", "term_id", "label", "N", "n", "K", "k", "gene_ratio",
               "p_value", "q_value", "hit_genes"]
    if background is not None:
        annotations = annotations[annotations.gene.isin(background)]
    rows = []
    for collection, terms in annotations.groupby("collection"):
        universe = set(terms.gene)
        query = set(genes) & universe
        family = []
        for (term_id, label), records in terms.groupby(["term_id", "label"]):
            members = set(records.gene)
            hits = query & members
            N, n, K, k = len(universe), len(query), len(members), len(hits)
            p = float(hypergeom.sf(k - 1, N, K, n)) if k else 1.0
            family.append([collection, term_id, label, N, n, K, k, k/n if n else 0,
                           p, 1.0, ", ".join(sorted(hits))])
        for row, q in zip(family, false_discovery_control([item[8] for item in family])):
            row[9] = float(q)
        rows.extend(family)
    return pd.DataFrame(rows, columns=columns).sort_values(["collection", "q_value", "p_value", "term_id"])
