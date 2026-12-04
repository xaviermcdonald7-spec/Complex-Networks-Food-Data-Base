"""
Build srep00196-s3.csv (the Ahn et al. 2011 recipe file) from the Zenodo archive.

The archive at https://zenodo.org/records/11449658 (flavor_network_data.zip) does not
contain srep00196-s3.csv itself. It contains the three source files that the paper combined,
in the folder scirep-cuisines-detail/:

    allr_recipes.txt   recipes from allrecipes.com
    epic_recipes.txt   recipes from epicurious
    menu_recipes.txt   recipes from menupan.com
    map.txt            detailed cuisine -> one of 11 regions

Each recipe line is tab-separated:  cuisine <TAB> ingredient_1 <TAB> ingredient_2 ...

This script maps each cuisine to its region with map.txt and writes one line per recipe as
    region,ingredient_1,ingredient_2,...
which is the format recipe_cooccurrence.py reads.

Recipes whose cuisine has no region in map.txt (the generic "asian" / "Asian" label, 1,193
recipes) are left out. That leaves 56,498 recipes, the number reported in the paper.

Usage (from the repository folder, after unzipping the archive there):
    python scripts/build_recipe_file.py scirep-cuisines-detail data/srep00196-s3.csv
"""
import os
import sys

src = sys.argv[1] if len(sys.argv) > 1 else "scirep-cuisines-detail"
out = sys.argv[2] if len(sys.argv) > 2 else "data/srep00196-s3.csv"

region = {}
with open(os.path.join(src, "map.txt"), encoding="utf-8") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) == 2:
            region[parts[0].strip()] = parts[1].strip()

written = skipped_no_region = skipped_empty = 0
with open(out, "w", encoding="utf-8") as o:
    for name in ["allr_recipes.txt", "epic_recipes.txt", "menu_recipes.txt"]:
        with open(os.path.join(src, name), encoding="utf-8") as f:
            for line in f:
                parts = [p.strip() for p in line.rstrip("\n").split("\t") if p.strip()]
                if len(parts) < 2:
                    skipped_empty += 1
                    continue
                reg = region.get(parts[0], "")
                if not reg:
                    skipped_no_region += 1
                    continue
                o.write(",".join([reg] + parts[1:]) + "\n")
                written += 1

print(f"{written} recipes written to {out}")
print(f"{skipped_no_region} recipes skipped (cuisine has no region in map.txt)")
print(f"{skipped_empty} lines skipped (no ingredients)")
