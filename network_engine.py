"""
network_engine.py
Assignment 1, Task 3: build the interaction network and compute centralities (NetworkX).
"""

import networkx as nx
import pandas as pd

CENTRALITY_MEASURES = ["Degree", "Betweenness", "Closeness", "Eigenvector", "PageRank"]


def generate_network(dataframe, nodes=None):
    """Build an undirected NetworkX graph from a STRING interaction DataFrame.

    Each row becomes one edge between preferredName_A and preferredName_B.
    The STRING combined score is stored on the edge as 'score' (not used as a distance).
    `nodes` (optional) adds proteins that have no edge, so all 21 always appear.
    """
    graph = nx.Graph()
    if nodes is not None:
        graph.add_nodes_from(nodes)
    for row in dataframe.itertuples(index=False):
        a, b = row.preferredName_A, row.preferredName_B
        if a == b:
            continue
        graph.add_edge(a, b, score=float(row.score))
    return graph


def get_centralities(network_graph):
    """Return the five centrality measures for every protein as a DataFrame.

    All measures are computed on the unweighted graph: a STRING score is a confidence,
    not a distance, so it should not lengthen or shorten shortest paths.
    """
    g = network_graph
    degree = nx.degree_centrality(g)
    betweenness = nx.betweenness_centrality(g)
    closeness = nx.closeness_centrality(g)
    try:
        eigenvector = nx.eigenvector_centrality(g, max_iter=2000)
    except nx.PowerIterationFailedConvergence:
        eigenvector = nx.eigenvector_centrality_numpy(g)
    pagerank = nx.pagerank(g)

    table = pd.DataFrame({
        "Partners": dict(g.degree()),
        "Degree": degree,
        "Betweenness": betweenness,
        "Closeness": closeness,
        "Eigenvector": eigenvector,
        "PageRank": pagerank,
    })
    table.index.name = "Protein"
    return table.sort_values("Degree", ascending=False)
