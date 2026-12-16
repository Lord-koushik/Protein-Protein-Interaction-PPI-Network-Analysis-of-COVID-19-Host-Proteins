#!/usr/bin/env python3
"""
COVID-19 Host Protein–Protein Interaction (PPI) Network Analysis
---------------------------------------------------------------
Reads a list of DE host proteins and their interactions,
builds the network, computes centrality metrics,
and saves all results and plots automatically.
"""

import pandas as pd
import networkx as nx
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm, colors
import os

# ---------- 1. CONFIGURATION ----------
DE_FILE = "COVID_Host_DE.csv"       # input: DE genes
EDGE_FILE = "covid_edges.csv"       # input: interaction pairs
OUTPUT_DIR = "outputs_covid"        # output folder
os.makedirs(OUTPUT_DIR, exist_ok=True)

# ---------- 2. LOAD DATA ----------
de = pd.read_csv(DE_FILE)
edges = pd.read_csv(EDGE_FILE)

# If you ever have confidence scores, include them as "weight"
# Example edge file columns: protein_a, protein_b, weight (optional)
has_weights = "weight" in edges.columns

# ---------- 3. BUILD GRAPH ----------
G = nx.Graph()  # use nx.DiGraph() if you have directed edges
for _, r in edges.iterrows():
    if has_weights:
        G.add_edge(r["protein_a"], r["protein_b"], weight=r["weight"])
    else:
        G.add_edge(r["protein_a"], r["protein_b"], weight=1.0)

print(f"✅ Network built with {G.number_of_nodes()} nodes and {G.number_of_edges()} edges.")

# ---------- 4. COMPUTE CENTRALITIES ----------
deg_cent = nx.degree_centrality(G)
bet_cent = nx.betweenness_centrality(G, normalized=True, weight="weight")
clo_cent = nx.closeness_centrality(G)
try:
    eig_cent = nx.eigenvector_centrality(G, max_iter=1000)
except nx.PowerIterationFailedConvergence:
    eig_cent = {n: float("nan") for n in G.nodes()}

centrality_df = pd.DataFrame({
    "protein": list(G.nodes()),
    "degree": [deg_cent[n] for n in G.nodes()],
    "betweenness": [bet_cent[n] for n in G.nodes()],
    "closeness": [clo_cent[n] for n in G.nodes()],
    "eigenvector": [eig_cent[n] for n in G.nodes()]
}).sort_values("betweenness", ascending=False)

centrality_df.to_csv(f"{OUTPUT_DIR}/centrality_results.csv", index=False)
print("📊 Centrality results saved.")

# ---------- 5. NETWORK VISUALIZATION ----------
fig, ax = plt.subplots(figsize=(9, 7))
pos = nx.spring_layout(G, seed=42)

# Sizes and colors driven by centrality
centrality_idx = centrality_df.set_index("protein")
node_sizes  = [3000 * centrality_idx.loc[n, "degree"] for n in G.nodes()]
node_colors = [centrality_idx.loc[n, "betweenness"] for n in G.nodes()]

# Draw nodes/edges/labels on the SAME axes
nodes = nx.draw_networkx_nodes(
    G, pos=pos, ax=ax,
    node_size=node_sizes,
    node_color=node_colors,
    cmap="coolwarm"
)
nx.draw_networkx_edges(G, pos=pos, ax=ax, width=1.2, alpha=0.6)
nx.draw_networkx_labels(G, pos=pos, ax=ax, font_size=8, font_weight="bold")

ax.set_title("COVID-19 Host PPI Network", fontsize=14)
ax.axis("off")

# Proper colorbar: give both a Normalize and the target axes
norm = colors.Normalize(vmin=min(node_colors), vmax=max(node_colors))
sm = cm.ScalarMappable(norm=norm, cmap="coolwarm")
sm.set_array([])  # needed for Matplotlib
cbar = fig.colorbar(sm, ax=ax, fraction=0.046, pad=0.04)
cbar.set_label("Betweenness Centrality")

fig.tight_layout()
fig.savefig(f"{OUTPUT_DIR}/ppi_network.png", dpi=300)
plt.close(fig)
print("🧬 Network figure saved.")
# ---------- 6. DEGREE DISTRIBUTION ----------
plt.figure(figsize=(6,4))
degrees = [d for _, d in G.degree()]
plt.hist(degrees, bins=range(1, max(degrees)+2), color="steelblue", edgecolor="black")
plt.xlabel("Degree")
plt.ylabel("Number of Proteins")
plt.title("Degree Distribution of COVID-19 Host PPI")
plt.tight_layout()
plt.savefig(f"{OUTPUT_DIR}/degree_distribution.png", dpi=300)
plt.close()
print("📈 Degree histogram saved.")

# ---------- 7. EXAMPLE SHORTEST PATH ----------
src, dst = "ACE2", "CXCL10"
try:
    sp = nx.shortest_path(G, src, dst, weight="weight")
    pd.DataFrame({"path_nodes": sp}).to_csv(f"{OUTPUT_DIR}/example_shortest_path.csv", index=False)
    print(f"🔗 Shortest path {src} → {dst}: {' → '.join(sp)}")
except nx.NetworkXNoPath:
    print(f"⚠️ No path found between {src} and {dst}")

print(f"\n✅ All outputs written to folder: {OUTPUT_DIR}")
