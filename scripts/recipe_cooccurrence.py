"""
Step 6 - compare chemical similarity with real recipe co-occurrence.

Recipe data: Ahn et al. (2011), 56,498 recipes.
   Download flavor_network_data.zip from https://zenodo.org/records/11449658 and unzip it in the repository folder, next
   to the scripts folder. The archive holds three recipe files (scirep-cuisines-detail/), not
   srep00196-s3.csv itself, so build that file first:
        python scripts/build_recipe_file.py scirep-cuisines-detail data/srep00196-s3.csv
   Each line of data/srep00196-s3.csv is:
        region,ingredient_1,ingredient_2,...   e.g.  African,chicken,cinnamon,soy_sauce,onion
   (RecipeDB itself has no bulk download; the Ahn data is the standard benchmark and is what
    your proposal cites. If you later obtain a RecipeDB export, write it to the same format.)

Run AFTER flavor_pipeline.py, from the repository folder:
    python scripts/recipe_cooccurrence.py

Outputs (in analysis/):
    ingredient_name_map.csv       FlavorDB label -> recipe ingredient name (CHECK THIS BY HAND)
    pair_chem_vs_recipe.csv       every matched pair: jaccard, shared, recipe co-occurrence, PMI
    candidate_antagonistic_pairs.csv   high chemical similarity, zero/low recipe co-occurrence
"""
import os, re, itertools, math
import numpy as np
import pandas as pd
from difflib import get_close_matches

OUT = "analysis"
RECIPE_FILE = "data/srep00196-s3.csv"
JACCARD_HIGH = 0.15      # "chemically similar" = at least this Jaccard (same cutoff as the projection)
MIN_RECIPES_EACH = 20    # ignore ingredients that appear in fewer recipes than this (too rare to judge)
MIN_PROFILE = 15         # both ingredients need at least this many compounds to be a candidate
                         # (two 8-compound profiles sharing 6 give Jaccard 0.6 but mean little)

# --------------------------------------------------------------------------
# 1. Load recipes
# --------------------------------------------------------------------------
recipes = []
with open(RECIPE_FILE, encoding="utf-8") as f:
    for line in f:
        parts = [p.strip() for p in line.strip().split(",") if p.strip()]
        if len(parts) > 1:
            recipes.append(set(parts[1:]))       # parts[0] is the cuisine
n_recipes = len(recipes)
ing_count = pd.Series([i for r in recipes for i in r]).value_counts()
print(f"{n_recipes} recipes, {len(ing_count)} distinct recipe ingredients")

# --------------------------------------------------------------------------
# 2. Map FlavorDB labels to recipe ingredient names  (snake_case, lowercase)
#    Exact match first, then a few manual fixes, then fuzzy; review the CSV output!
# --------------------------------------------------------------------------
metrics = pd.read_csv(f"{OUT}/ingredient_metrics.csv")
pairs = pd.read_csv(f"{OUT}/ingredient_projection_full.csv")

MANUAL = {  # FlavorDB label -> recipe name; extend this as you review ingredient_name_map.csv
    "Beef Processed": "beef", "Green Beans": "green_bean", "Kidney Beans": "kidney_bean",
    "Lima Beans": "lima_bean", "Peas": "pea", "Pecans": "pecan", "Capsicum": "bell_pepper",
    "Black Currant": "black_currant", "Lavendar": "lavender", "Filbert": "hazelnut",
    "Beans": "bean", "Nuts": "nut", "Meat": "meat", "Cheese": "cheese",
    # added after reviewing ingredient_name_map.csv (v2)
    "Sesame": "sesame_seed", "Kiwifruit": "kiwi", "Beetroot": "beet", "Mandarin Orange": "mandarin",
    "Cashew nut": "cashew", "Liqourice": "licorice", "Citrus Fruits": "citrus",
    "Green zucchini": "zucchini", "Summer savory": "savory", "Rye": "rye_flour",
    "Passionfruit": "passion_fruit", "Wheaten Bread": "wheat_bread",
    "Ricotta Cheese": None,   # fuzzy matching paired it with cottage_cheese, which is a different cheese
    "Green Beans": None,      # the recipe data has no green bean entry (only "bean")
}
def norm(label):
    s = label.lower().strip()
    s = re.sub(r"\s+cheese$", "_cheese", s)
    s = re.sub(r"[^a-z0-9]+", "_", s).strip("_")
    return s

rows = []
names = list(ing_count.index)
for lab in metrics.label:
    if lab in MANUAL:
        rows.append((lab, MANUAL[lab], "manual")); continue
    n = norm(lab)
    if n in ing_count.index:
        rows.append((lab, n, "exact")); continue
    sing = n[:-1] if n.endswith("s") else n + "s"      # plural / singular
    if sing in ing_count.index:
        rows.append((lab, sing, "plural")); continue
    close = get_close_matches(n, names, n=1, cutoff=0.85)
    rows.append((lab, close[0] if close else None, "fuzzy" if close else "unmatched"))
name_map = pd.DataFrame(rows, columns=["flavordb_label", "recipe_name", "match_type"])
name_map["recipe_count"] = name_map.recipe_name.map(ing_count).fillna(0).astype(int)
name_map.to_csv(f"{OUT}/ingredient_name_map.csv", index=False)
print(name_map.match_type.value_counts().to_dict(), "-> review analysis/ingredient_name_map.csv")

usable = name_map[(name_map.recipe_count >= MIN_RECIPES_EACH)].drop_duplicates("recipe_name")
lab2rec = dict(zip(usable.flavordb_label, usable.recipe_name))
print(f"{len(lab2rec)} FlavorDB ingredients usable (matched and in >= {MIN_RECIPES_EACH} recipes)")

# --------------------------------------------------------------------------
# 3. Recipe co-occurrence counts for every usable pair
# --------------------------------------------------------------------------
rec_names = set(lab2rec.values())
co = {}
for r in recipes:
    present = sorted(r & rec_names)
    for a, b in itertools.combinations(present, 2):
        co[(a, b)] = co.get((a, b), 0) + 1

def cooc(a, b):
    return co.get((a, b), co.get((b, a), 0))

df = pairs[pairs.label_a.isin(lab2rec) & pairs.label_b.isin(lab2rec)].copy()
df["rec_a"] = df.label_a.map(lab2rec); df["rec_b"] = df.label_b.map(lab2rec)
df["count_a"] = df.rec_a.map(ing_count); df["count_b"] = df.rec_b.map(ing_count)
df["cooccur"] = [cooc(a, b) for a, b in zip(df.rec_a, df.rec_b)]
# expected co-occurrence if independent, and pointwise mutual information
df["expected"] = df.count_a * df.count_b / n_recipes
df["obs_over_exp"] = (df.cooccur / df.expected).round(3)
df["pmi"] = np.log2((df.cooccur + 0.5) / (df.expected + 0.5)).round(3)   # smoothed
df = df.sort_values("jaccard", ascending=False)
df.to_csv(f"{OUT}/pair_chem_vs_recipe.csv", index=False)

# --------------------------------------------------------------------------
# 4. The target set: chemically similar, culinarily avoided
# --------------------------------------------------------------------------
cand = df[(df.jaccard >= JACCARD_HIGH) & (df.obs_over_exp < 0.25)
          & (df.n_a >= MIN_PROFILE) & (df.n_b >= MIN_PROFILE)].copy()
cand["same_category"] = cand.cat_a == cand.cat_b
cand = cand.sort_values(["cooccur", "jaccard"], ascending=[True, False])
cand.to_csv(f"{OUT}/candidate_antagonistic_pairs.csv", index=False)

print(f"\n{len(df)} pairs with both ingredients in recipes;"
      f" Spearman(jaccard, obs/exp) = {df[['jaccard','obs_over_exp']].corr('spearman').iloc[0,1]:.3f}")
print(f"{len(cand)} candidate antagonistic pairs (Jaccard >= {JACCARD_HIGH}, observed < 25% of expected).")
print("Cross-category candidates (the interesting ones):")
print(cand[~cand.same_category].head(25)[["label_a","label_b","cat_a","cat_b","shared","jaccard","cooccur","expected","pmi"]].to_string(index=False))
