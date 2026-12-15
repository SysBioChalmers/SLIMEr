"""harvest_registry.py

Parse all SLIME reactions from yeast-GEM and write a structured registry that
captures which lipid species are SLIME-able, which backbone and chain pseudo-
metabolites they use, and which stoichiometric coefficients to reproduce.

Outputs (written to <repo>/registry/):
  lipid_registry.yml        – authoritative YAML registry
  slime_reactions.tsv       – one row per SLIME reaction
  chain_mets.tsv            – acyl-chain pseudo-metabolites
  backbone_mets.tsv         – backbone pseudo-metabolites
  backbone_transports.tsv   – backbone transport reactions (part of the SLIME layer)

Usage:
  python unslimer/harvest_registry.py [path-to-yeast-GEM.yml]

Requires: raven_toolbox (pip install raven-toolbox==3.0.0b3), ruamel.yaml
"""
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

from ruamel.yaml import YAML
from raven_toolbox.io import read_yaml_model

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO = Path(__file__).resolve().parent.parent
DEFAULT_MODEL = REPO.parent / "yeast-GEM" / "model" / "yeast-GEM.yml"
REGISTRY_DIR = REPO / "registry"

MODEL_PATH = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_MODEL

# ---------------------------------------------------------------------------
# Molecular weight from formula (g/mol → g/mmol by dividing by 1000)
# ---------------------------------------------------------------------------
# Atomic masses matching MATLAB SLIMEr getMWfromFormula.m
_ATOM_MASS = {
    "C": 12.011, "H": 1.00794, "N": 14.00674,
    "O": 15.9994, "P": 30.973762, "S": 32.066,
}
_FORMULA_RE = re.compile(r"([A-Z][a-z]?)(\d*)")


def mw_g_per_mmol(formula: str) -> float | None:
    """Return MW in g/mmol (= MW in g/mol / 1000)."""
    if not formula:
        return None
    total = 0.0
    for elem, n_str in _FORMULA_RE.findall(formula):
        mass = _ATOM_MASS.get(elem)
        if mass is None:
            continue
        total += mass * (int(n_str) if n_str else 1)
    return round(total / 1000, 8) if total else None


# ---------------------------------------------------------------------------
# Naming conventions (mirrors addSLIMErxn.m switch/case)
# ---------------------------------------------------------------------------
POSITIONAL_CLASSES = {
    "1-phosphatidyl-1D-myo-inositol",
    "sn-2-acyl-1-lysophosphatidylinositol",
    "phosphatidyl-L-serine",
    "phosphatidylcholine",
    "phosphatidylethanolamine",
    "phosphatidate",
    "phosphatidylglycerol",
    "cardiolipin",
    "diglyceride",
    "triglyceride",
}
SPHINGO_CLASSES = {
    "ceramide",
    "inositol-P-ceramide",
    "inositol phosphomannosylinositol phosphoceramide",
    "mannosylinositol phosphorylceramide",
}
NAME_LOOKUP_CLASSES = {
    "fatty acid",
    "ergosterol ester",
    "long-chain base",
    "long-chain base phosphate",
}

_CHAIN_RE = re.compile(r"^C(\d+):(\d+) chain$")


def _naming_convention(class_name: str) -> str:
    if class_name in POSITIONAL_CLASSES:
        return "positional"
    if class_name in SPHINGO_CLASSES:
        return "sphingo"
    if class_name in NAME_LOOKUP_CLASSES:
        return "name_lookup"
    return "unknown"


# ---------------------------------------------------------------------------
# Main harvest
# ---------------------------------------------------------------------------

def harvest():
    REGISTRY_DIR.mkdir(parents=True, exist_ok=True)

    print(f"Loading {MODEL_PATH} ...")
    model = read_yaml_model(str(MODEL_PATH))
    print(f"  {model.id}: {len(model.metabolites)} mets, {len(model.reactions)} rxns")

    # -- acyl-chain pseudo-metabolites (Cxx:y chain, cytoplasm only) ----------
    chain_mets = {}  # met_id -> {label, formula, mw, met_obj}
    for met in model.metabolites:
        m = _CHAIN_RE.match(met.name or "")
        if m and met.compartment == "c":
            label = f"C{m.group(1)}:{m.group(2)}"
            mw = mw_g_per_mmol(met.formula)
            chain_mets[met.id] = {
                "label": label,
                "formula": met.formula,
                "mw": mw,
                "met": met,
            }

    # generic chain/backbone pseudo-mets
    generic_chain = model.metabolites.get_by_id("s_3747")   # lipid chain
    generic_backbone = model.metabolites.get_by_id("s_3746")  # lipid backbone

    # -- SLIME reactions -------------------------------------------------------
    slime_rxns = [r for r in model.reactions if "SLIME rxn" in (r.name or "")]
    print(f"  SLIME reactions: {len(slime_rxns)}")

    records = []      # one dict per SLIME rxn
    for rxn in slime_rxns:
        reactants = {m: abs(c) for m, c in rxn.metabolites.items() if c < 0}
        products  = {m: c      for m, c in rxn.metabolites.items() if c > 0}

        # H+ is a co-reactant in fatty acid and LCB-phosphate SLIME reactions;
        # exclude it when identifying the lipid species.
        lipid_reactants = {m: c for m, c in reactants.items()
                           if m.name != "H+" and m.formula != "H"}
        assert len(lipid_reactants) == 1, (
            f"{rxn.id}: expected 1 lipid reactant, found {len(lipid_reactants)}: "
            f"{[m.name for m in lipid_reactants]}"
        )
        species_met    = next(iter(lipid_reactants))
        species_stoich = next(iter(lipid_reactants.values()))   # always 1.0

        backbones_prod = {m: c for m, c in products.items()
                          if "backbone" in (m.name or "") and m.id != generic_backbone.id}
        chains_prod    = {m: c for m, c in products.items()
                          if m.id in chain_mets}

        assert len(backbones_prod) == 1, f"{rxn.id}: expected 1 backbone product"
        backbone_met    = next(iter(backbones_prod))
        backbone_stoich = next(iter(backbones_prod.values()))   # = species MW

        class_name = (backbone_met.name or "").replace(" backbone", "").strip()

        # chain config: n_copies = stoich / chain_mw  (should be integer)
        chain_config = []
        for cm, stoich in chains_prod.items():
            mw = chain_mets[cm.id]["mw"]
            n_copies = round(stoich / mw) if mw else 0
            chain_config.append({
                "label":    chain_mets[cm.id]["label"],
                "met_id":   cm.id,
                "n_copies": int(n_copies),
                "stoich":   round(stoich, 8),
            })
        chain_config.sort(key=lambda x: x["label"])

        species_mw = mw_g_per_mmol(species_met.formula)

        records.append({
            "rxn_id":           rxn.id,
            "rxn_name":         rxn.name,
            "species_met_id":   species_met.id,
            "species_name":     species_met.name,
            "species_formula":  species_met.formula,
            "species_mw":       species_mw,
            "backbone_stoich":  round(backbone_stoich, 8),
            "compartment":      species_met.compartment,
            "class_name":       class_name,
            "backbone_met_id":  backbone_met.id,
            "backbone_formula": backbone_met.formula,
            "naming_convention": _naming_convention(class_name),
            "chain_config":     chain_config,
        })

    # -- backbone transport reactions (part of the SLIME layer) ---------------
    # A backbone transport moves a non-cytoplasm backbone met → cytoplasm backbone met.
    backbone_transport_ids = []
    for rxn in model.reactions:
        if "SLIME rxn" in (rxn.name or ""):
            continue
        met_list = list(rxn.metabolites.keys())
        if len(met_list) == 2:
            names = [(m.name or "") for m in met_list]
            if all("backbone" in n and n != "lipid backbone" for n in names):
                comps = [m.compartment for m in met_list]
                if "c" in comps and comps[0] != comps[1]:
                    backbone_transport_ids.append(rxn.id)

    # -- backbone pseudo-metabolites (added by SLIMEr, not original model) ----
    # Original class mets that SLIMEr renamed to "X backbone":
    #   s_0089 PI, s_0666 ergosterol, s_0672 erg-ester, s_0694 FA,
    #   s_1337 PS, s_1346 PC, s_1351 PE, s_1352 PE(er), s_1524 TAG
    # These stay in the restrictive model (just renamed back).
    # All OTHER backbone mets (s_37xx series) were added by SLIMEr.
    ORIGINAL_CLASS_MET_IDS = {
        "s_0089", "s_0666", "s_0672", "s_0694",
        "s_1337", "s_1346", "s_1351", "s_1352", "s_1524",
    }

    backbone_mets_slimer = []   # added by SLIMEr, to be removed
    backbone_mets_original = [] # original class mets renamed to backbone
    for met in model.metabolites:
        if "backbone" in (met.name or "") and met.id != generic_backbone.id:
            entry = {
                "met_id": met.id,
                "name":   met.name,
                "formula": met.formula,
                "compartment": met.compartment,
            }
            if met.id in ORIGINAL_CLASS_MET_IDS:
                backbone_mets_original.append(entry)
            else:
                backbone_mets_slimer.append(entry)

    # -- build per-class structure for YAML -----------------------------------
    classes_map = defaultdict(lambda: {
        "naming_convention": None,
        "compartments": {},   # comp -> {backbone_met_id, backbone_formula}
        "species": [],
    })
    for rec in records:
        cn = rec["class_name"]
        entry = classes_map[cn]
        entry["naming_convention"] = rec["naming_convention"]
        comp = rec["compartment"]
        if comp not in entry["compartments"]:
            entry["compartments"][comp] = {
                "backbone_met_id": rec["backbone_met_id"],
                "backbone_formula": rec["backbone_formula"],
            }
        entry["species"].append({
            "met_id":          rec["species_met_id"],
            "name":            rec["species_name"],
            "formula":         rec["species_formula"],
            "mw_g_per_mmol":   rec["species_mw"],
            "slime_rxn_id":    rec["rxn_id"],
            "chains":          rec["chain_config"],
        })

    # ---------------------------------------------------------------------------
    # Round-trip validation
    # ---------------------------------------------------------------------------
    print("\nRound-trip validation ...")
    warnings = []  # backbone_stoich vs current formula MW (may differ due to post-SLIMEr formula corrections)
    errors   = []  # chain stoich vs n_copies × chain_mw (must be exact)

    for rec in records:
        # backbone_stoich should equal MW(species_formula) — warn if not, because
        # yeast-GEM formulas were corrected after SLIMEr was applied.
        if rec["species_mw"] is not None:
            diff = abs(rec["backbone_stoich"] - rec["species_mw"])
            if diff > 1e-4:
                warnings.append(
                    f"{rec['rxn_id']} ({rec['class_name']}): backbone_stoich "
                    f"{rec['backbone_stoich']:.6f} != formula MW {rec['species_mw']:.6f} "
                    f"(diff={diff*1000:+.3f} g/mol — formula corrected post-SLIMEr)"
                )

        # chain stoich must equal n_copies × chain_mw exactly
        for cc in rec["chain_config"]:
            expected = cc["n_copies"] * chain_mets[cc["met_id"]]["mw"]
            diff = abs(cc["stoich"] - expected)
            if diff > 1e-4:
                errors.append(
                    f"{rec['rxn_id']} chain {cc['label']}: stoich {cc['stoich']:.6f} "
                    f"!= {cc['n_copies']} × {chain_mets[cc['met_id']]['mw']:.6f} "
                    f"(expected {expected:.6f}, diff={diff:.2e})"
                )

    if warnings:
        print(f"  WARN – {len(warnings)} backbone_stoich / formula-MW mismatches "
              f"(post-SLIMEr formula corrections):")
        for w in warnings[:5]:
            print("   ", w)
        if len(warnings) > 5:
            print(f"    … and {len(warnings)-5} more")
    if errors:
        print(f"  ERROR – {len(errors)} chain stoich discrepancies:")
        for e in errors:
            print("   ", e)
    if not errors:
        print(f"  Chain stoich OK – all {len(records)} reactions verified")

    # ---------------------------------------------------------------------------
    # Write YAML
    # ---------------------------------------------------------------------------
    yaml = YAML()
    yaml.default_flow_style = False
    yaml.width = 120

    registry = {
        "metadata": {
            "model_id":          model.id,
            "n_slime_reactions": len(slime_rxns),
            "n_lipid_classes":   len(classes_map),
            "source_model":      MODEL_PATH.name,
            "notes": (
                "backbone_stoich equals the molecular weight of the specific lipid "
                "species (g/mmol). chain stoich = n_copies × chain_mw (g/mmol). "
                "This registry is consumed by reslimer.py to reconstruct SLIME "
                "reactions for any future model version."
            ),
        },
        "slime_layer_mets": {
            "chain_pseudometabolites": [
                {
                    "met_id":  cid,
                    "label":   info["label"],
                    "formula": info["formula"],
                    "mw_g_per_mmol": info["mw"],
                }
                for cid, info in sorted(chain_mets.items())
            ] + [
                {
                    "met_id":  generic_chain.id,
                    "label":   "lipid chain (generic aggregate)",
                    "formula": None,
                    "mw_g_per_mmol": None,
                    "role": "aggregate",
                }
            ],
            "backbone_pseudometabolites_slimer": sorted(
                backbone_mets_slimer, key=lambda x: x["met_id"]
            ),
            "backbone_pseudometabolites_original": sorted(
                backbone_mets_original, key=lambda x: x["met_id"]
            ),
            "generic_backbone_met_id": generic_backbone.id,
            "generic_chain_met_id":    generic_chain.id,
        },
        "slime_layer_reactions": {
            "lipid_backbone_pseudoreaction": "r_4063",
            "lipid_chain_pseudoreaction":    "r_4065",
            "lipid_merge_pseudoreaction":    "r_2108",
            "lipid_backbone_exchange":       "r_4062",
            "lipid_chain_exchange":          "r_4064",
            "backbone_transport_reactions":  sorted(backbone_transport_ids),
        },
        "lipid_classes": {
            cn: {
                "naming_convention": info["naming_convention"],
                "compartments": {
                    comp: {
                        "backbone_met_id":   cd["backbone_met_id"],
                        "backbone_formula":  cd["backbone_formula"],
                    }
                    for comp, cd in sorted(info["compartments"].items())
                },
                "species": sorted(info["species"], key=lambda s: s["met_id"]),
            }
            for cn, info in sorted(classes_map.items())
        },
    }

    yml_path = REGISTRY_DIR / "lipid_registry.yml"
    with open(yml_path, "w", encoding="utf-8") as fh:
        yaml.dump(registry, fh)
    print(f"\nWrote {yml_path}")

    # ---------------------------------------------------------------------------
    # Write TSV – one row per SLIME reaction
    # ---------------------------------------------------------------------------
    tsv_path = REGISTRY_DIR / "slime_reactions.tsv"
    fieldnames = [
        "rxn_id", "class_name", "naming_convention", "compartment",
        "species_met_id", "species_name", "species_formula", "species_mw_g_per_mmol",
        "backbone_met_id", "backbone_stoich", "chain_config",
    ]
    with open(tsv_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for rec in sorted(records, key=lambda r: (r["class_name"], r["species_met_id"])):
            chain_str = ",".join(
                f"{cc['label']}:{cc['n_copies']}" for cc in rec["chain_config"]
            )
            w.writerow({
                "rxn_id":                    rec["rxn_id"],
                "class_name":                rec["class_name"],
                "naming_convention":         rec["naming_convention"],
                "compartment":               rec["compartment"],
                "species_met_id":            rec["species_met_id"],
                "species_name":              rec["species_name"],
                "species_formula":           rec["species_formula"] or "",
                "species_mw_g_per_mmol":     rec["species_mw"] or "",
                "backbone_met_id":           rec["backbone_met_id"],
                "backbone_stoich":           rec["backbone_stoich"],
                "chain_config":              chain_str,
            })
    print(f"Wrote {tsv_path}")

    # ---------------------------------------------------------------------------
    # Write TSV – chain mets
    # ---------------------------------------------------------------------------
    chain_tsv = REGISTRY_DIR / "chain_mets.tsv"
    with open(chain_tsv, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["met_id", "label", "formula", "mw_g_per_mmol", "role"])
        for cid, info in sorted(chain_mets.items()):
            w.writerow([cid, info["label"], info["formula"], info["mw"], "specific"])
        w.writerow([generic_chain.id, "lipid chain", "", "", "aggregate"])
    print(f"Wrote {chain_tsv}")

    # ---------------------------------------------------------------------------
    # Write TSV – backbone mets
    # ---------------------------------------------------------------------------
    backbone_tsv = REGISTRY_DIR / "backbone_mets.tsv"
    with open(backbone_tsv, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["met_id", "name", "formula", "compartment", "origin"])
        for entry in sorted(backbone_mets_slimer, key=lambda x: x["met_id"]):
            w.writerow([entry["met_id"], entry["name"], entry["formula"] or "", entry["compartment"], "slimer_added"])
        for entry in sorted(backbone_mets_original, key=lambda x: x["met_id"]):
            w.writerow([entry["met_id"], entry["name"], entry["formula"] or "", entry["compartment"], "original_renamed"])
        w.writerow([generic_backbone.id, generic_backbone.name, generic_backbone.formula or "", generic_backbone.compartment, "slimer_added"])
    print(f"Wrote {backbone_tsv}")

    # ---------------------------------------------------------------------------
    # Write TSV – backbone transport reactions
    # ---------------------------------------------------------------------------
    bt_tsv = REGISTRY_DIR / "backbone_transports.tsv"
    with open(bt_tsv, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["rxn_id", "rxn_name"])
        for rid in sorted(backbone_transport_ids):
            rxn = model.reactions.get_by_id(rid)
            w.writerow([rid, rxn.name])
    print(f"Wrote {bt_tsv} ({len(backbone_transport_ids)} reactions)")

    # Summary
    print(f"\nSummary:")
    print(f"  SLIME reactions:        {len(slime_rxns)}")
    print(f"  Lipid classes:          {len(classes_map)}")
    print(f"  Specific chain mets:    {len(chain_mets)}")
    print(f"  Backbone mets (SLIMEr): {len(backbone_mets_slimer)}")
    print(f"  Backbone mets (orig):   {len(backbone_mets_original)}")
    print(f"  Backbone transports:    {len(backbone_transport_ids)}")

    return registry, records


if __name__ == "__main__":
    harvest()
