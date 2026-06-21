"""export_registry_csv.py

Export backbone_c.csv from lipid_registry.yml for use by the MATLAB re-SLIMEr.

The file registry/backbone_c.csv lists the cytoplasm [c] backbone metabolite
for each lipid class (and ergosterol, which participates in r_4063 directly).

Usage:
  python unslimer/export_registry_csv.py
"""
from pathlib import Path
from ruamel.yaml import YAML

REPO     = Path(__file__).resolve().parent.parent
REGISTRY = REPO / "registry" / "lipid_registry.yml"
OUT_CSV  = REPO / "registry" / "backbone_c.csv"

yaml = YAML()
with open(REGISTRY, encoding="utf-8") as fh:
    reg = yaml.load(fh)

rows = []

# backbone_pseudometabolites_original and _slimer where compartment == 'c'
all_bb = (
    reg["slime_layer_mets"]["backbone_pseudometabolites_original"]
    + reg["slime_layer_mets"]["backbone_pseudometabolites_slimer"]
)
bb_c_by_class = {}   # class_name -> met_id
for entry in all_bb:
    if entry.get("compartment") != "c":
        continue
    raw = entry.get("name", "")
    cls = raw[: -len(" backbone")] if raw.endswith(" backbone") else raw
    bb_c_by_class[cls] = entry["met_id"]

# Map each lipid class to its [c] backbone met and naming convention
for class_name, info in reg["lipid_classes"].items():
    conv = info.get("naming_convention", "")
    bb_c_id = bb_c_by_class.get(class_name, "")
    if bb_c_id:
        rows.append((class_name, conv, bb_c_id))

# Ergosterol participates directly in r_4063 (it is not a lipid class)
rows.append(("ergosterol", "direct", "s_0666"))

OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
with open(OUT_CSV, "w", encoding="utf-8") as fh:
    fh.write("class_name,naming_convention,backbone_c_met_id\n")
    for cls, conv, met_id in rows:
        fh.write(f"{cls},{conv},{met_id}\n")

print(f"Wrote {len(rows)} rows to {OUT_CSV}")
