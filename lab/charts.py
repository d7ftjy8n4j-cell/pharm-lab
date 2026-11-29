from pathlib import Path
from threading import Lock

import numpy as np
import plotly.express as px
from jinja2 import ChoiceLoader, FileSystemLoader
from matplotlib.figure import Figure
from matplotlib_venn import venn2
from pyvis.network import Network
from io import BytesIO

_plot_lock = Lock()


def venn_png(groups):
    sizes = [len(groups[key]) for key in ("drug_only", "disease_only", "shared")]
    with _plot_lock:
        fig = Figure(figsize=(5.2, 2.6), layout="constrained")
        venn2(subsets=sizes, set_labels=("Herb targets", "Disease targets"),
              set_colors=("#388876", "#EAB364"), alpha=0.72, ax=fig.subplots())
        output = BytesIO()
        fig.savefig(output, format="png", dpi=150, transparent=True)
    return output.getvalue()


def network_html(graph):
    net = Network(height="380px", width="100%", cdn_resources="in_line")
    for gene, degree in graph.degree():
        net.add_node(gene, label=gene, title=f"{gene} · 相邻节点 {degree}",
                     size=14 + 4 * degree, color="#328579" if degree else "#B6C4C1")
    for source, target, attrs in graph.edges(data=True):
        score = attrs["score"]
        net.add_edge(source, target, width=1 + 4*score/1000,
                     color="#86A49F", title=f"关联置信分 {score}/1000")
    net.set_options('{"layout":{"randomSeed":17},"interaction":{"hover":true},"nodes":{"font":{"size":16}}}')
    net.templateEnv.loader = ChoiceLoader([
        FileSystemLoader(str(Path(__file__).parent)), net.templateEnv.loader
    ])
    net.path = "network.html"
    return net.generate_html()


def bubbles(table):
    hits = table.loc[table.k > 0].copy()
    hits["log_q"] = -np.log10(hits.q_value.clip(lower=np.finfo(float).tiny))
    fig = px.scatter(hits, x="gene_ratio", y="label", size="k", color="log_q",
                     size_max=30, color_continuous_scale="Teal",
                     hover_data=["term_id", "hit_genes", "q_value"],
                     labels={"gene_ratio": "命中数 / 已注释交集靶点数", "label": "",
                             "log_q": "−log₁₀(q)", "k": "命中数", "hit_genes": "命中基因"})
    fig.update_layout(height=300, margin=dict(l=10, r=10, t=15, b=10))
    return fig
