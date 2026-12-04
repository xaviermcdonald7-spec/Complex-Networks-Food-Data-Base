"""
FlavorDB ingredient-projection pipeline (steps 1-5 of the project plan).

Run from the repository folder:
    python scripts/flavor_pipeline.py

Inputs : data/flavordb_bipartite_edges.csv, data/flavordb_nodes_metadata.csv
Outputs: an  analysis/  folder containing
    ingredient_projection_full.csv   every ingredient pair: shared count + Jaccard
    threshold_sweep.csv              density / components for a range of Jaccard cutoffs
    ingredient_projection_thresholded.csv   edges kept at the chosen cutoff (Cytoscape-ready)
    ingredient_metrics.csv           degree / strength / betweenness / eigenvector / Louvain community
    community_vs_category.csv        crosstab of Louvain community x FlavorDB category
    (optional) community_infomap     if the `infomap` package is installed
"""
import os
import itertools
import numpy as np
import pandas as pd
import networkx as nx
from scipy import sparse

# --------------------------------------------------------------------------
# Parameters you will want to tune
# --------------------------------------------------------------------------
TEMPLATE_PREVALENCE = 0.30  # drop compounds found in more than this fraction of ingredients (see 1a)
MIN_COMPOUNDS = 5        # drop ingredients with fewer informative compounds (Jaccard is noise below this)
JACCARD_CUT = 0.15       # keep ingredient pairs whose Jaccard >= this  (see threshold_sweep.csv)
MIN_SHARED = 3           # ...and that share at least this many compounds
CATEGORY_WHITELIST = None  # e.g. {"Fruit","Vegetable","Herb","Spice","Dairy","Meat","Fish","Seafood",
                           #       "Nut","Legume","Cereal","Berry","Fungus","Fruit Citrus"}  or None = keep all
CATEGORY_BLACKLIST = {"Dish", "Additive", "Essential Oil", "Beverage Alcoholic",
                      "Beverage", "Beverage Caffeinated", "Fruit Essence", "Plant Derivative"}
# ^ composite / processed items: they are not single ingredients, so they blur
#   both the chemistry and the later RecipeDB co-occurrence comparison.
OUT = "analysis"
os.makedirs(OUT, exist_ok=True)

# --------------------------------------------------------------------------
# Step 1 - load, validate, filter
# --------------------------------------------------------------------------
E = pd.read_csv("data/flavordb_bipartite_edges.csv")
N = pd.read_csv("data/flavordb_nodes_metadata.csv")

assert E.source.str.startswith("ing_").all() and E.target.str.startswith("mol_").all()
E = E.drop_duplicates(subset=["source", "target"])
ids = set(N.node_id)
E = E[E.source.isin(ids) & E.target.isin(ids)]

ing = N[N.type == "Ingredient"].set_index("node_id")
mol = N[N.type == "Molecule"].set_index("node_id")

# --- Remove stub ingredients (FooDB-import tail, roughly ing_427 and above) -----------------
# About half of the 935 ingredients carry a copy-pasted compound profile: e.g. ~90 fish
# species that list only "thiamine + CID 644104", and ~170 plants that all share one
# identical 93-compound template. They are not measured flavor profiles and would form a
# giant artificial clique in the projection. We drop any ingredient whose compound set is
# (a) identical to another ingredient's, or (b) >80% Jaccard-similar to the template set.
# --- 1a. Remove "template" compounds ---------------------------------------------------------
# Compound prevalence (fraction of ingredients containing it) is strongly bimodal:
# the median compound is in <1% of ingredients, but ~95 compounds sit in 60-75% of ALL
# ingredients (2-Phenylethanol, Isobutyraldehyde, 3-Methyl-1-butanol, ...). That block is a
# generic profile pasted onto hundreds of FooDB-imported entries. It makes Garlic look like
# Rose hip and inflates projection density to ~85%. Ubiquitous compounds carry no pairing
# information anyway (same logic as IDF weighting), so we drop them.
deg0 = E.groupby("source").size()
E = E[E.source.isin(deg0[deg0 >= MIN_COMPOUNDS].index)]
prevalence = E.groupby("target").source.nunique() / E.source.nunique()
template_mols = prevalence[prevalence > TEMPLATE_PREVALENCE].index
pd.DataFrame({"node_id": template_mols, "label": mol.loc[template_mols, "label"].values,
              "prevalence": prevalence[template_mols].round(3).values}
             ).sort_values("prevalence", ascending=False).to_csv(f"{OUT}/dropped_template_compounds.csv", index=False)
print(f"Step 1: dropping {len(template_mols)} template compounds present in >{TEMPLATE_PREVALENCE:.0%} of ingredients")
E = E[~E.target.isin(template_mols)]

# --- 1b. Remove stub ingredients -------------------------------------------------------------
# ~250 ingredients (mostly ing_488+, e.g. 90 fish species) list only 2-4 compounds such as
# "thiamine" - these are nutrient placeholders, not flavor profiles. Jaccard on sets that
# small is noise, so anything left with < MIN_COMPOUNDS compounds is dropped.
deg1 = E.groupby("source").size()
stub = ing.index[~ing.index.isin(deg1[deg1 >= MIN_COMPOUNDS].index)]
pd.DataFrame({"node_id": stub, "label": ing.loc[stub, "label"].values,
              "category": ing.loc[stub, "category"].values,
              "n_informative_compounds": deg1.reindex(stub).fillna(0).astype(int).values}
             ).to_csv(f"{OUT}/dropped_stub_ingredients.csv", index=False)
print(f"Step 1: dropping {len(stub)} stub ingredients with < {MIN_COMPOUNDS} informative compounds")
E = E[~E.source.isin(stub)]

deg = E.groupby("source").size()
keep = deg[deg >= MIN_COMPOUNDS].index
if CATEGORY_BLACKLIST:
    keep = [i for i in keep if ing.loc[i, "category"] not in CATEGORY_BLACKLIST]
if CATEGORY_WHITELIST:
    keep = [i for i in keep if ing.loc[i, "category"] in CATEGORY_WHITELIST]
E = E[E.source.isin(keep)]
ing = ing.loc[sorted(set(E.source))]
print(f"Step 1: {len(ing)} ingredients, {E.target.nunique()} molecules, {len(E)} edges after filtering")

# --------------------------------------------------------------------------
# Step 2 - ingredient-only projection, weight = shared compound count
#   (sparse matrix multiply: B (ing x mol) . B^T  ->  shared counts)
# --------------------------------------------------------------------------
ing_idx = {n: k for k, n in enumerate(ing.index)}
mol_idx = {m: k for k, m in enumerate(sorted(E.target.unique()))}
B = sparse.csr_matrix(
    (np.ones(len(E)), (E.source.map(ing_idx), E.target.map(mol_idx))),
    shape=(len(ing_idx), len(mol_idx)),
)
shared = (B @ B.T).toarray()
n_comp = np.asarray(B.sum(axis=1)).ravel()

# --------------------------------------------------------------------------
# Step 3 - Jaccard = shared / (|A| + |B| - shared)
# --------------------------------------------------------------------------
union = n_comp[:, None] + n_comp[None, :] - shared
with np.errstate(divide="ignore", invalid="ignore"):
    jacc = np.where(union > 0, shared / union, 0.0)

iu = np.triu_indices(len(ing_idx), k=1)
names = np.array(ing.index)
pairs = pd.DataFrame({
    "ing_a": names[iu[0]], "ing_b": names[iu[1]],
    "label_a": ing.label.values[iu[0]], "label_b": ing.label.values[iu[1]],
    "cat_a": ing.category.values[iu[0]], "cat_b": ing.category.values[iu[1]],
    "n_a": n_comp[iu[0]].astype(int), "n_b": n_comp[iu[1]].astype(int),
    "shared": shared[iu].astype(int), "jaccard": jacc[iu].round(4),
})
pairs = pairs[pairs.shared > 0]
pairs.to_csv(f"{OUT}/ingredient_projection_full.csv", index=False)
n = len(ing_idx)
print(f"Step 2/3: {len(pairs)} connected pairs of {n*(n-1)//2} possible -> density {len(pairs)/(n*(n-1)/2):.2%}")

# --------------------------------------------------------------------------
# Step 4 - threshold sweep, then apply the chosen cutoff
# --------------------------------------------------------------------------
rows = []
for cut in [0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50]:
    sub = pairs[(pairs.jaccard >= cut) & (pairs.shared >= MIN_SHARED)]
    g = nx.Graph(); g.add_nodes_from(ing.index)
    g.add_edges_from(zip(sub.ing_a, sub.ing_b))
    comps = sorted((len(c) for c in nx.connected_components(g)), reverse=True)
    rows.append(dict(jaccard_cut=cut, edges=len(sub), density=len(sub)/(n*(n-1)/2),
                     isolated=sum(1 for c in comps if c == 1), giant_component=comps[0],
                     n_components=len(comps)))
sweep = pd.DataFrame(rows); sweep.to_csv(f"{OUT}/threshold_sweep.csv", index=False)
print("Step 4: threshold sweep\n", sweep.to_string(index=False))

kept = pairs[(pairs.jaccard >= JACCARD_CUT) & (pairs.shared >= MIN_SHARED)].copy()
kept["interaction"] = "shares_compounds"
kept.to_csv(f"{OUT}/ingredient_projection_thresholded.csv", index=False)
print(f"Step 4: kept {len(kept)} edges at Jaccard >= {JACCARD_CUT}, shared >= {MIN_SHARED}")

# --------------------------------------------------------------------------
# Step 5 - centrality + communities on the thresholded, Jaccard-weighted graph
# --------------------------------------------------------------------------
G = nx.Graph()
for i, r in ing.iterrows():
    G.add_node(i, label=r.label, category=r.category, n_compounds=int(n_comp[ing_idx[i]]))
for r in kept.itertuples():
    G.add_edge(r.ing_a, r.ing_b, weight=r.jaccard, shared=r.shared)
G.remove_nodes_from(list(nx.isolates(G)))

metrics = pd.DataFrame({
    "label": pd.Series(nx.get_node_attributes(G, "label")),
    "category": pd.Series(nx.get_node_attributes(G, "category")),
    "n_compounds": pd.Series(nx.get_node_attributes(G, "n_compounds")),
    "degree": pd.Series(dict(G.degree())),
    "strength": pd.Series(dict(G.degree(weight="weight"))),
    "betweenness": pd.Series(nx.betweenness_centrality(G, weight=None)),
    "eigenvector": pd.Series(nx.eigenvector_centrality(G, weight="weight", max_iter=2000)),
})
louv = nx.community.louvain_communities(G, weight="weight", seed=42)
for k, c in enumerate(louv):
    for v in c: metrics.loc[v, "louvain"] = k
metrics["louvain"] = metrics.louvain.astype(int)
print(f"Step 5: Louvain found {len(louv)} communities, modularity = "
      f"{nx.community.modularity(G, louv, weight='weight'):.3f}")

try:  # optional - pip install infomap
    from infomap import Infomap
    im = Infomap(silent=True); idx = {v: k for k, v in enumerate(G.nodes)}
    for u, v, d in G.edges(data=True): im.add_link(idx[u], idx[v], d["weight"])
    im.run()
    inv = {k: v for v, k in idx.items()}
    for node in im.tree:
        if node.is_leaf: metrics.loc[inv[node.node_id], "infomap"] = node.module_id
    print(f"Step 5: Infomap found {im.num_top_modules} modules")
except ImportError:
    print("Step 5: infomap not installed (pip install infomap) - skipping")

metrics.index.name = "node_id"
metrics.sort_values("eigenvector", ascending=False).to_csv(f"{OUT}/ingredient_metrics.csv")
pd.crosstab(metrics.louvain, metrics.category).to_csv(f"{OUT}/community_vs_category.csv")

print("\nTop 15 by eigenvector centrality:")
print(metrics.sort_values("eigenvector", ascending=False).head(15)[["label","category","degree","eigenvector","louvain"]].to_string())
print("\nTop 15 by betweenness (bridges between flavor regions):")
print(metrics.sort_values("betweenness", ascending=False).head(15)[["label","category","degree","betweenness","louvain"]].to_string())
print("\nCommunity composition (top categories per community):")
for k in sorted(metrics.louvain.unique()):
    sub = metrics[metrics.louvain == k]
    print(f"  C{k} (n={len(sub)}): {sub.category.value_counts().head(4).to_dict()}  e.g. {', '.join(sub.sort_values('eigenvector',ascending=False).label.head(5))}")
