import networkx as nx
import pandas as pd

def generate_network(df):
    """Task 3.1: Build NetworkX graph."""
    G = nx.Graph()
    for _, row in df.iterrows():
        G.add_edge(row['preferredName_A'], row['preferredName_B'], weight=float(row['score']))
    return G

def get_centralities(G):
    """Task 3.2: Calculate 5 centralities."""
    if len(G) == 0: return pd.DataFrame()
    
    centrality_data = {
        "Degree": nx.degree_centrality(G),
        "Betweenness": nx.betweenness_centrality(G),
        "Closeness": nx.closeness_centrality(G),
        "Eigenvector": nx.eigenvector_centrality(G, max_iter=1000),
        "PageRank": nx.pagerank(G)
    }
    
    df = pd.DataFrame(centrality_data)
    df.index.name = "Protein"
    return df