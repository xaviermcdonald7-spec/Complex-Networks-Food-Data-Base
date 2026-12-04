import json
import time
import requests
import pandas as pd

BASE_URL = "https://cosylab.iiitd.edu.in/flavordb2/entities_json?id={}"
HEADERS = {
    "User-Agent": "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36"
}
START_ID = 1
END_ID = 1050

bipartite_edges = []
ingredient_nodes = []
molecule_nodes = {}

session = requests.Session()
session.headers.update(HEADERS)


def clean_str(val, default=""):
    """Safely extracts, falls back, and strips strings from JSON values that may be None."""
    if val is None:
        return default
    return str(val).strip()


print(f"Beginning crawl from ID {START_ID} to {END_ID}...")

for entity_id in range(START_ID, END_ID + 1):
    url = BASE_URL.format(entity_id)
    try:
        response = session.get(url, timeout=10)

        if response.status_code != 200 or not response.text.strip():
            continue

        data = response.json()
        if not isinstance(data, dict) or "entity_id" not in data:
            continue

        # Extract Ingredient Metadata
        ing_id = data["entity_id"]
        ing_name = clean_str(data.get("entity_alias_readable"))
        ing_category = clean_str(data.get("category_readable"), default="Unknown")
        natural_source = clean_str(
            data.get("natural_source_name"), default="Unknown"
        )

        if not ing_name:
            continue

        ingredient_nodes.append({
            "node_id": f"ing_{ing_id}",
            "label": ing_name,
            "type": "Ingredient",
            "category": ing_category,
            "natural_source": natural_source,
        })

        # Extract Compounds and Edges
        molecules = data.get("molecules")
        if not isinstance(molecules, list):
            continue

        for mol in molecules:
            if not isinstance(mol, dict):
                continue

            pubchem_id = mol.get("pubchem_id")
            if not pubchem_id:
                continue

            mol_id = f"mol_{pubchem_id}"
            mol_name = clean_str(mol.get("common_name"), default="Unknown")
            flavor_profile = clean_str(mol.get("flavor_profile"), default="")

            if mol_id not in molecule_nodes:
                molecule_nodes[mol_id] = {
                    "node_id": mol_id,
                    "label": mol_name,
                    "type": "Molecule",
                    "category": "Compound",
                    "flavor_profile": flavor_profile,
                }

            bipartite_edges.append({
                "source": f"ing_{ing_id}",
                "target": mol_id,
                "interaction": "contains",
            })

    except (requests.exceptions.RequestException, json.JSONDecodeError):
        continue

    time.sleep(0.1)

print("Scrape complete. Formatting data...")

df_edges = pd.DataFrame(bipartite_edges)
df_ing_nodes = pd.DataFrame(ingredient_nodes)
df_mol_nodes = pd.DataFrame(list(molecule_nodes.values()))
df_all_nodes = pd.concat([df_ing_nodes, df_mol_nodes], ignore_index=True)

df_edges.to_csv("data/flavordb_bipartite_edges.csv", index=False)
df_all_nodes.to_csv("data/flavordb_nodes_metadata.csv", index=False)

print(f"Exported {len(df_all_nodes)} nodes and {len(df_edges)} edges.")
