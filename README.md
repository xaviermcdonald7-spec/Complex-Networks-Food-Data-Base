# Investigating Food Flavor Pairings by Chemical Composition Through Complex Network Analysis

Final project for CSCI 4430 Complex Networks (Fall 2026), Saint Mary's University.

**Authors:** Natalia Plaka and Xavier Mcdonald.

## Research question

Why do certain food combinations fail culinarily despite sharing similar chemical compound
compositions?

We build a network of food ingredients linked by shared flavor compounds (FlavorDB), then compare
chemical similarity with how often ingredients are actually used together in recipes
(Ahn et al., 2011).

## What is in this repository

| Folder | Contents |
| --- | --- |
| `scripts/` | Python scripts: data collection, network construction, recipe comparison, threshold check, scatter plot |
| `data/` | Input data collected from FlavorDB |
| `analysis/` | Result tables produced by the scripts |
| `cytoscape/` | Cytoscape command script used to style the cheese network |
| `figures/` | The figures used in the report |

## Data

| Data | Source | In this repository |
| --- | --- | --- |
| Ingredients and their flavor molecules | FlavorDB (Garg et al., 2018), collected with `scripts/Scrape.py` | `data/flavordb_bipartite_edges.csv`, `data/flavordb_nodes_metadata.csv` |
| 56,498 recipes | Ahn et al. (2011), archived at https://zenodo.org/records/11449658 | Not included; rebuilt with `scripts/build_recipe_file.py` (see below) |

The raw FlavorDB network has 935 ingredients, 1,788 molecules and 60,208 ingredient-molecule links.

## How to run

Python 3.9 or later. Run every command from the top folder of the repository.

```bash
pip install -r requirements.txt
```

1. **(Optional) Re-collect the FlavorDB data.** The two FlavorDB CSVs are already in `data/`.
   ```bash
   python scripts/Scrape.py
   ```
2. **Build the ingredient network.** Cleans the data, computes Jaccard similarity between every
   pair of ingredients, applies the threshold (Jaccard >= 0.15), and computes centrality and
   Louvain communities.
   ```bash
   python scripts/flavor_pipeline.py
   ```
3. **Get the recipe data.** Download `flavor_network_data.zip` from
   https://zenodo.org/records/11449658 and unzip it in the top folder. Then:
   ```bash
   python scripts/build_recipe_file.py scirep-cuisines-detail data/srep00196-s3.csv
   ```
4. **Compare chemical similarity with recipe co-occurrence.**
   ```bash
   python scripts/recipe_cooccurrence.py
   ```
5. **Check the results at nearby thresholds.**
   ```bash
   python scripts/threshold_robustness.py
   ```
6. **Draw the scatter plot.**
   ```bash
   python scripts/make_scatter_plot.py
   ```

Result tables are written to `analysis/` and the scatter plot to `figures/`.

## Files

### Scripts (`scripts/`)

| File | What it does |
| --- | --- |
| `Scrape.py` | Collects ingredients and their flavor molecules from FlavorDB |
| `flavor_pipeline.py` | Cleaning, ingredient projection, Jaccard similarity, thresholding, centrality, community detection |
| `build_recipe_file.py` | Combines the three recipe files from the Zenodo archive into one file, one recipe per line |
| `recipe_cooccurrence.py` | Matches FlavorDB ingredients to recipe ingredients and compares similarity with co-occurrence |
| `threshold_robustness.py` | Repeats community detection at Jaccard cutoffs 0.10, 0.15 and 0.20 with 20 random seeds |
| `make_scatter_plot.py` | Draws `figures/similarity_vs_cooccurrence.png` |

### Results (`analysis/`)

| File | Contents |
| --- | --- |
| `ingredient_projection_full.csv` | Every ingredient pair: shared compound count and Jaccard similarity |
| `ingredient_projection_thresholded.csv` | Pairs kept at Jaccard >= 0.15 (ready to import into Cytoscape) |
| `ingredient_metrics.csv` | Per ingredient: category, degree, strength, betweenness, eigenvector centrality, community |
| `community_vs_category.csv` | Louvain community against FlavorDB food category |
| `threshold_sweep.csv` | Edges, density and components at a range of Jaccard cutoffs |
| `threshold_robustness.csv` | Community count, modularity and NMI against food category at three cutoffs |
| `dropped_template_compounds.csv` | Compounds removed because they appear in more than 30% of ingredients |
| `dropped_stub_ingredients.csv` | Ingredients removed for having too few informative compounds |
| `ingredient_name_map.csv` | How each FlavorDB ingredient was matched to a recipe ingredient name |
| `pair_chem_vs_recipe.csv` | Every matched pair: Jaccard, recipes together, expected recipes, observed/expected |
| `candidate_antagonistic_pairs.csv` | Chemically similar pairs that appear together less than 25% as often as expected |
| `cheese_link_groups.csv` | The 66 pairs among twelve cheeses, each sorted into a co-occurrence group |

### Figures (`figures/`)

| File | Contents | Made with |
| --- | --- | --- |
| `community_network.png` | Ingredient network at Jaccard >= 0.15, grouped by Louvain community. Eight ingredients in three small groups are not labelled. | Cytoscape; community labels added afterwards |
| `cheese_network.png` | Twelve cheeses. Link colour shows how often each pair appears in the same recipe compared with chance. | Cytoscape, styled with `cytoscape/cheese_link_colours.txt`; legend added afterwards |
| `similarity_vs_cooccurrence.png` | Chemical similarity against recipe co-occurrence for the 6,810 pairs with at least 5 expected recipes | Python, `scripts/make_scatter_plot.py` |

### Cytoscape (`cytoscape/`)

| File | Contents |
| --- | --- |
| `cheese_link_colours.txt` | Command script (Tools > Execute Command File) that colours and sizes the links of the cheese network by co-occurrence group |

## Summary of the data produced

- After cleaning: 319 ingredients, 1,537 molecules, 16,643 ingredient-molecule links.
- At Jaccard >= 0.15: 3,684 links among 269 ingredients, grouped into 8 Louvain communities.
- 166 ingredients could be matched to the recipe data, giving 12,139 pairs to compare.
- Spearman correlation between Jaccard similarity and observed/expected co-occurrence: 0.056
  over all 12,139 pairs, and 0.02 over the 6,810 pairs with at least 5 expected recipes.
- 607 chemically similar pairs appear together less than 25% as often as expected; 261 of them
  have an expected count of at least 5 recipes.

## Notes

- Expected co-occurrence for a pair is (recipes with A x recipes with B) / total recipes.
- Recipe co-occurrence measures whether two ingredients are used together. It does not measure
  whether one can replace the other.
- FlavorDB records whether a compound is present, not its concentration.

## References

1. Y.-Y. Ahn, S. E. Ahnert, J. P. Bagrow, and A.-L. Barabási. 2011. Flavor network and the
   principles of food pairing. Scientific Reports 1, 196. https://doi.org/10.1038/srep00196
2. N. Garg et al. 2018. FlavorDB: a database of flavor molecules. Nucleic Acids Research 46, D1,
   D1210-D1216. https://doi.org/10.1093/nar/gkx957
3. V. D. Blondel, J.-L. Guillaume, R. Lambiotte, and E. Lefebvre. 2008. Fast unfolding of
   communities in large networks. Journal of Statistical Mechanics: Theory and Experiment 2008,
   P10008. https://doi.org/10.1088/1742-5468/2008/10/P10008
