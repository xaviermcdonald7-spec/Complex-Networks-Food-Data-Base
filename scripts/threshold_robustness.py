"""
Threshold comparison: do the community results hold at nearby Jaccard cutoffs?

Run AFTER flavor_pipeline.py, from the repository folder:
    python scripts/threshold_robustness.py

For each cutoff it rebuilds the ingredient network from analysis/ingredient_projection_full.csv
(same rule and same node order as flavor_pipeline.py: Jaccard >= cutoff and at least 3 shared
compounds, isolated ingredients removed), runs Louvain with Jaccard weights, and compares the
communities with FlavorDB's food categories using normalized mutual information (NMI).

Louvain depends on its random seed (and on the order nodes are added), so each cutoff is run
with 20 seeds and the table reports the range. The single run in flavor_pipeline.py (NMI 0.38
at Jaccard >= 0.15) falls inside the range reported here for that cutoff.

Output: analysis/threshold_robustness.csv
"""
import math
from collections import Counter

import networkx as nx
import pandas as pd

OUT = "analysis"
MIN_SHARED = 3
CUTS = [0.10, 0.15, 0.20]


def nmi(a, b):
    """Normalized mutual information (arithmetic-mean normalization) of two labelings."""
    n = len(a)
    ca, cb, cab = Counter(a), Counter(b), Counter(zip(a, b))
    h = lambda c: -sum(v / n * math.log(v / n) for v in c.values())
    mi = sum(v / n * math.log((v / n) / ((ca[x] / n) * (cb[y] / n))) for (x, y), v in cab.items())
    denom = (h(ca) + h(cb)) / 2
    return mi / denom if denom > 0 else 0.0


pairs = pd.read_csv(f"{OUT}/ingredient_projection_full.csv")
cat = dict(zip(pairs.ing_a, pairs.cat_a)) | dict(zip(pairs.ing_b, pairs.cat_b))
n_all = len(cat)
# node order as in flavor_pipeline.py (order of the FlavorDB node file)
meta = pd.read_csv("data/flavordb_nodes_metadata.csv")
order = [v for v in meta.node_id if v in cat]


def communities(G, seed):
    louv = nx.community.louvain_communities(G, weight="weight", seed=seed)
    member = {v: k for k, c in enumerate(louv) for v in c}
    nodes = list(G.nodes())
    return louv, nmi([member[v] for v in nodes], [cat[v] for v in nodes])


rows = []
for cut in CUTS:
    sub = pairs[(pairs.jaccard >= cut) & (pairs.shared >= MIN_SHARED)]
    G = nx.Graph()
    G.add_nodes_from(order)
    G.add_weighted_edges_from(zip(sub.ing_a, sub.ing_b, sub.jaccard))
    G.remove_nodes_from(list(nx.isolates(G)))
    comps = sorted((len(c) for c in nx.connected_components(G)), reverse=True)
    runs = [communities(G, s) for s in range(20)]
    nmis = [r[1] for r in runs]
    counts = [len(r[0]) for r in runs]
    mods = [nx.community.modularity(G, r[0], weight="weight") for r in runs]
    rows.append(dict(
        jaccard_cut=cut,
        ingredients_connected=G.number_of_nodes(),
        edges=G.number_of_edges(),
        density_all_319=round(G.number_of_edges() / (n_all * (n_all - 1) / 2), 4),
        giant_component=comps[0],
        avg_clustering=round(nx.average_clustering(G), 3),
        communities_min=min(counts),
        communities_max=max(counts),
        modularity_mean=round(sum(mods) / len(mods), 3),
        nmi_mean=round(sum(nmis) / len(nmis), 3),
        nmi_min=round(min(nmis), 3),
        nmi_max=round(max(nmis), 3),
    ))

res = pd.DataFrame(rows)
res.to_csv(f"{OUT}/threshold_robustness.csv", index=False)
print(res.to_string(index=False))
