"""Survey chain-specific mets not covered by SLIME backbone mapping."""
import re
from raven_toolbox.io import read_yaml_model

POSITIONAL_CLASSES = {
    "1-phosphatidyl-1D-myo-inositol", "sn-2-acyl-1-lysophosphatidylinositol",
    "phosphatidyl-L-serine", "phosphatidylcholine", "phosphatidylethanolamine",
    "phosphatidate", "phosphatidylglycerol", "cardiolipin", "diglyceride", "triglyceride"
}
SPHINGO_CLASSES = {
    "ceramide", "inositol-P-ceramide",
    "inositol phosphomannosylinositol phosphoceramide",
    "mannosylinositol phosphorylceramide"
}

# Additional classes in non-SLIME compartments (phosphoinositides etc.)
EXTRA_POSITIONAL = {
    "1-phosphatidyl-1D-myo-inositol 3,5-bisphosphate",
    "1-phosphatidyl-1D-myo-inositol 3-phosphate",
    "1-phosphatidyl-1D-myo-inositol 4,5-bisphosphate",
    "1-phosphatidyl-1D-myo-inositol 4-phosphate",
    "1,2-diacylglycerol 3-diphosphate",
    "CDP-diacylglycerol",
    "monolysocardiolipin",
    "phosphatidyl-N,N-dimethylethanolamine",
    "phosphatidyl-N-methylethanolamine",
    "3-",  # what is this?
}

ALL_CLASSES = POSITIONAL_CLASSES | SPHINGO_CLASSES | EXTRA_POSITIONAL

GENERIC_LAYER_MET_IDS = {"s_3746", "s_3747", "s_1096"}

POSITIONAL_RE = re.compile(r"\([\d]-\d+:\d+")
SPHINGO_RE = re.compile(r"\(C\d+\)")


def get_class(name):
    """Extract lipid class from a met name, or return None."""
    if not name or "backbone" in name:
        return None
    if POSITIONAL_RE.search(name) or SPHINGO_RE.search(name):
        base = re.sub(r"\s*\(.*", "", name).strip()
        # Match longest class name first
        for cls in sorted(ALL_CLASSES, key=len, reverse=True):
            if base == cls:
                return cls
    return None


slime = read_yaml_model(r"C:\Work\GitHub\yeast-GEM\model\yeast-GEM.yml")

# Build backbone_for from SLIME rxns
backbone_for = {}   # (class_name, compartment) -> backbone_met_id
backbone_formula = {}  # class_name -> formula
slime_species_ids = set()

for rxn in slime.reactions:
    if "SLIME rxn" not in (rxn.name or ""):
        continue
    species_mets = [m for m, c in rxn.metabolites.items()
                    if c < 0 and m.name != "H+"]
    backbone_mets = [m for m, c in rxn.metabolites.items()
                     if c > 0 and "backbone" in (m.name or "")
                     and m.id not in GENERIC_LAYER_MET_IDS]
    if len(species_mets) != 1 or len(backbone_mets) != 1:
        continue
    sp = species_mets[0]
    bk = backbone_mets[0]
    bk_name = (bk.name or "").replace(" backbone", "")
    if bk_name in POSITIONAL_CLASSES or bk_name in SPHINGO_CLASSES:
        backbone_for[(bk_name, bk.compartment)] = bk.id
        if bk_name not in backbone_formula:
            backbone_formula[bk_name] = bk.formula
        slime_species_ids.add(sp.id)

print(f"SLIME backbone mets (class, comp): {len(backbone_for)}")
print(f"SLIME specific species: {len(slime_species_ids)}")

# Find non-SLIME chain-specific mets
not_slimed = {}  # (class, comp) -> list of met_ids
unknown_class = []

for m in slime.metabolites:
    if m.id in slime_species_ids:
        continue
    cls = get_class(m.name or "")
    if cls is None:
        continue
    key = (cls, m.compartment)
    not_slimed.setdefault(key, []).append(m.id)

print(f"\nNon-SLIME chain-specific (class, compartment) pairs: {len(not_slimed)}")
total_mets = 0
new_bk_needed = []
for key in sorted(not_slimed.keys()):
    cls, comp = key
    ids = not_slimed[key]
    total_mets += len(ids)
    in_backbone = key in backbone_for
    bk_id = backbone_for.get(key, "NEED_NEW")
    formula = backbone_formula.get(cls, "?")
    print(f"  {cls[:45]:45s}  comp={comp}  n={len(ids):3d}  bk={bk_id}  formula={formula}")
    if not in_backbone:
        new_bk_needed.append((cls, comp, formula))

print(f"\nTotal non-SLIME chain-specific mets: {total_mets}")
print(f"New backbone mets needed: {len(new_bk_needed)}")
for cls, comp, formula in new_bk_needed:
    print(f"  class={cls}  comp={comp}  formula={formula}")
