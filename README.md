# Protein–Protein Interaction (PPI) Network Analysis of COVID-19 Host Proteins

A small bioinformatics pipeline that builds a **host protein–protein interaction network** from proteins that change expression during SARS-CoV-2 infection. It then uses **graph theory** to find the hub and bottleneck proteins that drive viral entry and immune signalling.

> Built for **22BIO201 – Intelligence of Biological Systems I** (B.Tech CSE – AI, Amrita Vishwa Vidyapeetham, Coimbatore).

---

## Overview

COVID-19 affects more than the lungs. The infection triggers wide changes in interferon signalling, cytokine release and inflammation in the host. This project models that response as a network:

- **Nodes** are differentially expressed (DE) host proteins.
- **Edges** are known interactions between them.
- **Centrality metrics** show which proteins control the flow of signals.

The DE proteins fall into two groups:

| Role | Proteins |
|---|---|
| Viral entry | `ACE2`, `TMPRSS2` |
| Antiviral / interferon response | `IFITM3`, `JAK1`, `STAT1`, `IRF9` |
| Inflammation / cytokine storm | `NFKB1`, `IL6`, `TNF`, `CXCL10` |

---

## Repository structure

```
.
├── Bio_Assi/
│   ├── covid_ppi_analysis.py     # main pipeline
│   ├── COVID_Host_DE.csv         # DE proteins (gene, log2FC, p_adj)
│   ├── covid_edges.csv           # interaction pairs (protein_a, protein_b)
│   └── outputs_covid/            # generated results
│       ├── centrality_results.csv
│       ├── example_shortest_path.csv
│       ├── ppi_network.png
│       └── degree_distribution.png
├── LICENSE
└── README.md
```

---

## Input data

**`COVID_Host_DE.csv`**: 10 DE host proteins, all upregulated (log2FC 1.3–2.4, adjusted p < 0.01).

| gene | log2FC | p_adj |
|---|---|---|
| IL6 | 2.4 | 0.0005 |
| CXCL10 | 2.2 | 0.002 |
| STAT1 | 2.1 | 0.001 |
| TNF | 2.0 | 0.002 |
| NFKB1 | 1.9 | 0.003 |
| IFITM3 | 1.7 | 0.004 |
| ACE2 | 1.6 | 0.002 |
| JAK1 | 1.5 | 0.008 |
| IRF9 | 1.4 | 0.006 |
| TMPRSS2 | 1.3 | 0.005 |

**`covid_edges.csv`**: 15 undirected interactions. You can add an optional `weight` column (for example, STRING confidence scores) and the script will use it automatically.

---

## Pipeline

`covid_ppi_analysis.py` runs these steps:

1. **Load** the DE protein list and the edge list.
2. **Build** an undirected graph with NetworkX (weighted if a `weight` column exists).
3. **Compute centralities** for every protein:
   - *Degree*: how many direct partners a protein has.
   - *Betweenness*: how often it lies on shortest paths between other proteins (bottlenecks).
   - *Closeness*: how quickly it can reach every other protein.
   - *Eigenvector*: how well connected its neighbours are.
4. **Visualise** the network: node size shows degree and node colour shows betweenness.
5. **Plot** the degree distribution.
6. **Find the shortest path** from the viral receptor `ACE2` to the inflammatory chemokine `CXCL10`.

All results are saved to `outputs_covid/`.

---

## Getting started

```bash
git clone https://github.com/Lord-koushik/Protein-Protein-Interaction-PPI-Network-Analysis-of-COVID-19-Host-Proteins.git
cd Protein-Protein-Interaction-PPI-Network-Analysis-of-COVID-19-Host-Proteins/Bio_Assi

pip install pandas networkx numpy matplotlib
python covid_ppi_analysis.py
```

Output:

```
✅ Network built with 10 nodes and 15 edges.
📊 Centrality results saved.
🧬 Network figure saved.
📈 Degree histogram saved.
🔗 Shortest path ACE2 → CXCL10: ACE2 → IFITM3 → IRF9 → CXCL10
✅ All outputs written to folder: outputs_covid
```

To analyse another disease, replace the two CSV files and change `src, dst` in section 7 of the script.

---

## Results

### PPI network

![COVID-19 Host PPI Network](Bio_Assi/outputs_covid/ppi_network.png)

### Centrality ranking

| Protein | Degree | Betweenness | Closeness | Eigenvector |
|---|---|---|---|---|
| **STAT1** | 0.444 | **0.285** | **0.643** | 0.384 |
| **IRF9** | 0.444 | **0.285** | **0.643** | 0.384 |
| NFKB1 | 0.444 | 0.160 | 0.563 | **0.423** |
| CXCL10 | 0.444 | 0.160 | 0.563 | **0.423** |
| TMPRSS2 | 0.222 | 0.097 | 0.474 | 0.140 |
| IFITM3 | 0.222 | 0.097 | 0.474 | 0.140 |
| JAK1 | 0.333 | 0.069 | 0.529 | 0.335 |
| IL6 | 0.333 | 0.042 | 0.474 | 0.354 |
| ACE2 | 0.222 | 0.028 | 0.391 | 0.084 |
| TNF | 0.222 | 0.000 | 0.429 | 0.253 |

### Degree distribution

![Degree Distribution](Bio_Assi/outputs_covid/degree_distribution.png)

Four proteins have 2 partners, two have 3 and four have 4. The network is small and fairly dense (density ≈ 0.33), so there is no strong scale-free hub structure at this size.

### Shortest path: viral entry to inflammation

```
ACE2 → IFITM3 → IRF9 → CXCL10
```

The receptor reaches the inflammatory chemokine in only three steps, through the interferon arm (IFITM3, IRF9).

---

## Key findings

- **STAT1 and IRF9 are the main bottlenecks.** They have the highest betweenness and closeness. Together they form the core of the ISGF3 interferon complex, so it makes sense that they connect viral sensing to the downstream response.
- **NFKB1 and CXCL10 sit at the centre of the inflammatory cluster.** They have the highest eigenvector centrality because their neighbours are also well connected.
- **ACE2 and TMPRSS2 are on the edge of the network.** They start infection, but they are not where signals get routed.
- **TNF has zero betweenness.** Its partners (NFKB1 and CXCL10) are already directly linked, so no shortest path needs to go through TNF.

Proteins with high betweenness, such as STAT1 and IRF9, are good candidates for further study as therapeutic targets: disrupting them would cut off the most signalling routes.

---

## Limitations

- **Undirected edges.** Real signalling has a direction (receptor → kinase → transcription factor), so a shortest path in this graph can run backwards compared with biology.
- **Unweighted edges.** Every interaction counts equally. Adding STRING or BioGRID confidence scores as `weight` would make the paths more realistic.
- **Static snapshot.** Early infection and the later hyper-inflammatory phase use different interactions, and a single graph cannot show that change over time.
- **Small curated network.** With only 10 proteins, the centrality rankings depend heavily on which edges are included.

---

## Tech stack

Python · pandas · NetworkX · NumPy · Matplotlib

## License

This project is released under the [MIT License](LICENSE).
