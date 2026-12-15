"""reslimer.py

Add a SLIME tracking layer to a restrictive-formulation yeast-GEM.

Starting from the restrictive (C) model produced by unslimer.py, this script
recreates the SLIME (D) formulation by:

  0. Undoing the acyl-CoA pooling (registry/acyl_pool_rxns.tsv) and the per-class
     g -> mmol conversion (registry/biomass_class_mw.tsv) that unslimer.py applied.
     The SLIME layer constrains the acyl distribution through r_4065, so leaving
     the pools in place would pin it twice.
  1. Adding chain pseudo-metabolites (C16:0, C16:1, C18:0, C18:1, C24:0, C26:0 [c]).
  2. Adding backbone pseudo-metabolites (one per lipid class, in [c]).
  3. For every positional/sphingo lipid class:
       a. Adding specific lipid species as metabolites (in [c]).
       b. Adding ISA reactions  : class_backbone[c] → specific_i[c]   (lb=0, ub=1000)
       c. Adding SLIME reactions: specific_i[c]     → backbone_pseudo[c] + chain_mets
                                  (stoichs from registry)
  4. For name_lookup classes (FA, SE, LCB, LCBP):
       - Replacing existing drain reactions with SLIME reactions that also produce chain
         pseudo-mets.
  5. Adding pseudo-reactions:
       r_4063: backbone_pseudo_mets → s_3746  (stoichs = biomass backbone fractions)
       r_4065: chain_mets           → s_3747  (stoichs = composition-weighted averages)
       r_2108: s_3746 + s_3747     → s_1096
       r_4062: s_3746 exchange
       r_4064: s_3747 exchange
  6. Updating the biomass reaction (r_4041): replacing per-class backbone terms with
       -1 × s_1096.

Specific species and backbone pseudo-mets are placed in the cytoplasm [c] for
simplicity.  Backbone-transport reactions from the restrictive model continue to
move real class-backbone mets between compartments; the SLIME pseudo-backbone
mets are a separate, parallel tracking layer.

Usage:
  python unslimer/reslimer.py [input.yml] [output.yml]

  input.yml  – restrictive model (default: models/yeast-GEM-restrictive.yml)
  output.yml – SLIME output     (default: models/yeast-GEM-reslimed.yml)

Requires: raven_toolbox (pip install raven-toolbox==3.0.0b3), ruamel.yaml
"""
import sys
from pathlib import Path

import cobra
from ruamel.yaml import YAML
from raven_toolbox.io import read_yaml_model, write_yaml_model

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO        = Path(__file__).resolve().parent.parent
DEFAULT_IN  = REPO / "models" / "yeast-GEM-restrictive.yml"
DEFAULT_OUT = REPO / "models" / "yeast-GEM-reslimed.yml"
REGISTRY    = REPO / "registry" / "lipid_registry.yml"

MODEL_IN  = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_IN
MODEL_OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else DEFAULT_OUT

# ---------------------------------------------------------------------------
# Naming convention sets (mirrors unslimer.py)
# ---------------------------------------------------------------------------
POSITIONAL_CLASSES = frozenset({
    "1-phosphatidyl-1D-myo-inositol", "sn-2-acyl-1-lysophosphatidylinositol",
    "phosphatidyl-L-serine", "phosphatidylcholine", "phosphatidylethanolamine",
    "phosphatidate", "phosphatidylglycerol", "cardiolipin", "diglyceride", "triglyceride",
})
SPHINGO_CLASSES = frozenset({
    "ceramide", "inositol-P-ceramide",
    "inositol phosphomannosylinositol phosphoceramide",
    "mannosylinositol phosphorylceramide",
})
NAME_LOOKUP_CLASSES = frozenset({
    "fatty acid", "ergosterol ester", "long-chain base", "long-chain base phosphate",
})


# ---------------------------------------------------------------------------
def _load_registry(path):
    yaml = YAML()
    with open(path, encoding="utf-8") as fh:
        return yaml.load(fh)


def _slug(name):
    """Convert class name to a safe identifier fragment."""
    return name.replace(" ", "_").replace("-", "_").replace("(", "").replace(")", "").replace(",", "")


def _read_tsv(path):
    """Rows of a registry TSV as dicts; empty list if the file is absent."""
    if not path.exists():
        return []
    with path.open(encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t")))
                for line in fh if line.strip()]


def _unpool_acyl_chains(model):
    """
    Undo the acyl-CoA pooling that unslimer.py applied for formulation C.

    The SLIME layer constrains the acyl distribution through r_4065, so leaving
    the pools in place would pin it twice.  registry/acyl_pool_rxns.tsv records
    which specific acyl-CoA each reaction used before pooling, which is what
    makes the round trip exact.
    """
    rows = _read_tsv(REPO / "registry" / "acyl_pool_rxns.tsv")
    if not rows:
        print("  INFO: no acyl_pool_rxns.tsv — model has no acyl-CoA pools to undo")
        return

    restored, missing = 0, 0
    for row in rows:
        try:
            rxn  = model.reactions.get_by_id(row["rxn_id"])
            pool = model.metabolites.get_by_id(row["pool_met_id"])
            spec = model.metabolites.get_by_id(row["specific_met_id"])
        except KeyError:
            missing += 1
            continue
        if pool not in rxn.metabolites:
            missing += 1
            continue
        coeff = float(row["stoich"])
        rxn.subtract_metabolites({pool: coeff})
        rxn.add_metabolites({spec: coeff}, combine=True)
        restored += 1

    pool_rxns = [r for r in model.reactions if r.id.startswith("r_pool_acyl_")]
    model.remove_reactions(pool_rxns)
    pool_mets = [m for m in model.metabolites
                 if m.id.startswith("s_acoa_") and not m.reactions]
    model.remove_metabolites(pool_mets)

    print(f"  Un-pooled {restored} acyl-CoA terms; removed {len(pool_rxns)} pooling "
          f"rxns and {len(pool_mets)} pool mets"
          + (f" ({missing} rows no longer applicable)" if missing else ""))


# ---------------------------------------------------------------------------
def reslimer(model, registry):
    print(f"Model: {model.id}  rxns={len(model.reactions)}  mets={len(model.metabolites)}")

    # Undo the acyl-CoA pooling before rebuilding the SLIME layer
    _unpool_acyl_chains(model)

    # Per-class g -> mmol factors applied by unslimer.py when it wrote the
    # biomass reaction; the SLIME layer works in grams, so they get undone.
    class_mw = {row["class_name"]: float(row["mean_species_mw_g_per_mmol"])
                for row in _read_tsv(REPO / "registry" / "biomass_class_mw.tsv")}
    if class_mw:
        print(f"  Read g/mmol factors for {len(class_mw)} classes from "
              f"biomass_class_mw.tsv")

    # Identify existing drain reactions for name_lookup species.  In the
    # restrictive (C) model the drains of one class are merged into a single
    # pooled reaction, so a drain may carry several species.
    drain_ids = {r.id for r in model.reactions
                 if r.id.startswith(("r_drain_", "r_pool_drain_"))}

    # Map name_lookup species -> (backbone_met_id, backbone_stoich) from drains.
    # A pooled drain no longer carries the per-species coefficient, so that comes
    # from the registry instead (species MW == backbone stoich, by construction).
    registry_mw = {}
    for class_info in registry["lipid_classes"].values():
        if class_info["naming_convention"] != "name_lookup":
            continue
        for sp_info in class_info["species"]:
            registry_mw[sp_info["met_id"]] = sp_info.get("mw_g_per_mmol")

    name_lookup_info = {}   # sp_met_id -> {bk_met, bk_stoich}
    for rxn in model.reactions:
        if rxn.id not in drain_ids:
            continue
        sp_mets = [m for m, c in rxn.metabolites.items() if c < 0]
        bk_mets = [m for m, c in rxn.metabolites.items() if c > 0]
        if len(bk_mets) != 1:
            continue
        bk = bk_mets[0]
        for sp in sp_mets:
            bk_stoich = (rxn.metabolites[bk] if len(sp_mets) == 1
                         else registry_mw.get(sp.id))
            if bk_stoich:
                name_lookup_info[sp.id] = {"bk_met": bk, "bk_stoich": bk_stoich}

    # ------------------------------------------------------------------
    # Step 1. Add chain pseudo-metabolites [c]
    #         Use new IDs (rslm_chain_<orig_id>) to avoid collisions.
    # ------------------------------------------------------------------
    chain_met_map = {}  # original_chain_id (e.g. s_3740) -> new cobra.Metabolite
    for info in registry["slime_layer_mets"]["chain_pseudometabolites"]:
        if info.get("role") == "aggregate":
            continue   # skip generic s_3747
        orig_id = info["met_id"]
        label   = info["label"]
        cm = cobra.Metabolite(
            id=f"rslm_chain_{orig_id}",
            name=f"{label} chain",
            formula=info["formula"],
            compartment="c",
        )
        chain_met_map[orig_id] = cm

    model.add_metabolites(list(chain_met_map.values()))
    print(f"  Added {len(chain_met_map)} chain pseudo-mets")

    # ------------------------------------------------------------------
    # Step 2. Add generic aggregate pseudo-mets (s_3746, s_3747, s_1096)
    # ------------------------------------------------------------------
    s_3746 = cobra.Metabolite(id="s_3746", name="lipid backbone", formula=None, compartment="c")
    s_3747 = cobra.Metabolite(id="s_3747", name="lipid chain",    formula=None, compartment="c")
    s_1096 = cobra.Metabolite(id="s_1096", name="lipid",          formula=None, compartment="c")
    model.add_metabolites([s_3746, s_3747, s_1096])

    # ------------------------------------------------------------------
    # Step 3. Add backbone pseudo-mets, specific species,
    #         ISA reactions and SLIME reactions for positional/sphingo classes
    # ------------------------------------------------------------------
    backbone_pseudo_met = {}   # class_name -> cobra.Metabolite (backbone pseudo, in [c])
    r4063_stoichs       = {}   # backbone_pseudo_met_obj -> stoich (positive, for r_4063)
    r4065_accum         = {}   # chain_met_obj -> accumulated stoich (summed over classes/species)
    real_backbone_c_ids = set()  # IDs of real class backbone mets now handled by SLIME layer
    n_specific          = 0
    n_isa               = 0
    n_slime             = 0

    biomass = model.reactions.get_by_id("r_4041")

    # Build class_name -> backbone_c_met_id mapping from registry backbone lists.
    # Backbone mets in [c] come from two sources:
    #   backbone_pseudometabolites_original  (IDs like s_1346 PC[c], s_0089 PI[c])
    #   backbone_pseudometabolites_slimer    where compartment == 'c'  (s_3722 Cer[c], etc.)
    backbone_c_map = {}   # class_name -> met_id in model for the [c] backbone
    for bk_info in (
        registry["slime_layer_mets"]["backbone_pseudometabolites_original"]
        + registry["slime_layer_mets"]["backbone_pseudometabolites_slimer"]
    ):
        if bk_info.get("compartment") != "c":
            continue
        met_id = bk_info["met_id"]
        # name pattern: "<class_name> backbone"
        raw_name = bk_info.get("name", "")
        if raw_name.endswith(" backbone"):
            cls = raw_name[: -len(" backbone")]
        else:
            cls = raw_name
        if met_id in {m.id for m in model.metabolites}:
            backbone_c_map[cls] = met_id

    for class_name, class_info in registry["lipid_classes"].items():
        if class_info["naming_convention"] not in ("positional", "sphingo"):
            continue

        # Find the class backbone met in [c] using the pre-built mapping
        backbone_c_id = backbone_c_map.get(class_name)

        if backbone_c_id is None:
            print(f"  INFO: class '{class_name}' has no [c] backbone in model — skipping")
            continue

        backbone_c_met = model.metabolites.get_by_id(backbone_c_id)

        # Biomass stoich for this class (used as r_4063 stoich).  unslimer.py
        # stored it in mmol/gDW; the SLIME layer counts backbones in grams.
        bm_stoich = abs(biomass.metabolites.get(backbone_c_met, 0.0))
        bm_stoich *= class_mw.get(class_name, 1.0)
        if bm_stoich == 0.0:
            print(f"  INFO: class '{class_name}' not in biomass — skipping SLIME layer")
            continue

        # Add backbone pseudo-met for this class in [c]
        bb_formula = list(class_info["compartments"].values())[0].get("backbone_formula")
        bb_pseudo = cobra.Metabolite(
            id=f"rslm_bb_{_slug(class_name)}",
            name=f"{class_name} backbone",
            formula=bb_formula,
            compartment="c",
        )
        model.add_metabolites([bb_pseudo])
        backbone_pseudo_met[class_name] = bb_pseudo
        r4063_stoichs[bb_pseudo] = bm_stoich
        real_backbone_c_ids.add(backbone_c_id)

        # Add specific species, ISA reactions, and SLIME reactions
        n_sp = len(class_info["species"])
        for sp_info in class_info["species"]:
            sp_id   = sp_info["met_id"]
            sp_name = sp_info["name"]

            # Add specific species met in [c]
            sp_met = cobra.Metabolite(
                id=f"rslm_sp_{sp_id}",
                name=sp_name,
                formula=sp_info["formula"],
                compartment="c",
            )
            model.add_metabolites([sp_met])
            n_specific += 1

            # ISA reaction: backbone_c_met → specific_met (stub source)
            isa = cobra.Reaction(
                id=f"rslm_isa_{sp_id}",
                name=f"{sp_name} ISA reaction",
                lower_bound=0.0,
                upper_bound=1000.0,
            )
            isa.add_metabolites({backbone_c_met: -1.0, sp_met: +1.0})
            model.add_reactions([isa])
            n_isa += 1

            # SLIME reaction: specific → backbone_pseudo + chain_mets
            sp_mw = sp_info.get("mw_g_per_mmol") or 0.0
            slime_stoichs = {sp_met: -1.0, bb_pseudo: sp_mw}
            for chain_info in sp_info["chains"]:
                orig_chain_id = chain_info["met_id"]
                if orig_chain_id not in chain_met_map:
                    continue
                cm = chain_met_map[orig_chain_id]
                chain_stoich = chain_info["stoich"]
                slime_stoichs[cm] = slime_stoichs.get(cm, 0.0) + chain_stoich
                # Accumulate r_4065 stoichs: uniform species fraction within class
                r4065_accum[cm] = r4065_accum.get(cm, 0.0) + (bm_stoich / n_sp) * chain_stoich

            slime_rxn = cobra.Reaction(
                id=f"rslm_slime_{sp_id}",
                name=f"{sp_name} SLIME rxn",
                lower_bound=0.0,
                upper_bound=1000.0,
            )
            slime_rxn.add_metabolites(slime_stoichs)
            model.add_reactions([slime_rxn])
            n_slime += 1

    print(f"  Added {n_specific} specific species, {n_isa} ISA, {n_slime} SLIME reactions")

    # ------------------------------------------------------------------
    # Step 4. Handle name_lookup classes (FA, SE, LCB, LCBP):
    #         Replace drain reactions with SLIME reactions that also produce chains.
    # ------------------------------------------------------------------
    n_nl_slime = 0
    drains_to_remove = []

    for class_name, class_info in registry["lipid_classes"].items():
        if class_info["naming_convention"] != "name_lookup":
            continue

        for sp_info in class_info["species"]:
            sp_id = sp_info["met_id"]
            if sp_id not in name_lookup_info:
                continue   # species not in model (drain not found)

            info     = name_lookup_info[sp_id]
            bk_met   = info["bk_met"]
            bk_stoich = info["bk_stoich"]

            # Remove the drain this species came through.  A pooled drain serves
            # several species, so only queue it once.
            for rxn in list(model.reactions):
                if rxn.id in drain_ids and any(m.id == sp_id
                                               for m in rxn.metabolites):
                    if rxn not in drains_to_remove:
                        drains_to_remove.append(rxn)
                    break

            # Add SLIME reaction: specific → backbone_met + chain_mets
            sp_met  = model.metabolites.get_by_id(sp_id)
            sp_name = sp_info["name"]
            slime_stoichs = {sp_met: -1.0, bk_met: bk_stoich}

            for chain_info in sp_info["chains"]:
                orig_chain_id = chain_info["met_id"]
                if orig_chain_id not in chain_met_map:
                    continue
                cm = chain_met_map[orig_chain_id]
                chain_stoich = chain_info["stoich"]
                slime_stoichs[cm] = slime_stoichs.get(cm, 0.0) + chain_stoich

            # Accumulate r_4065 stoichs for name_lookup chains.
            # Use the [c] backbone met for the biomass stoich lookup (the drain
            # target may be in a non-cytoplasm compartment, e.g. SE → s_3709[erm]).
            bk_c_id_nl = backbone_c_map.get(class_name) or bk_met.id
            bk_c_met_nl = model.metabolites.get_by_id(bk_c_id_nl)
            bm_stoich_nl = abs(biomass.metabolites.get(bk_c_met_nl, 0.0))
            n_sp_nl = sum(
                1 for s in class_info["species"]
                if s["met_id"] in name_lookup_info
            )
            if n_sp_nl > 0:
                for chain_info in sp_info["chains"]:
                    orig_chain_id = chain_info["met_id"]
                    if orig_chain_id not in chain_met_map:
                        continue
                    cm = chain_met_map[orig_chain_id]
                    chain_stoich = chain_info["stoich"]
                    r4065_accum[cm] = r4065_accum.get(cm, 0.0) + (bm_stoich_nl / n_sp_nl) * chain_stoich

            slime_rxn = cobra.Reaction(
                id=f"rslm_slime_{sp_id}",
                name=f"{sp_name} SLIME rxn",
                lower_bound=0.0,
                upper_bound=1000.0,
            )
            slime_rxn.add_metabolites(slime_stoichs)
            model.add_reactions([slime_rxn])
            n_nl_slime += 1

    model.remove_reactions(drains_to_remove)
    print(f"  Replaced {len(drains_to_remove)} drain rxns with {n_nl_slime} name-lookup SLIME rxns")

    # ------------------------------------------------------------------
    # Step 4b. Extend r_4063 with name_lookup [c] backbone mets and ergosterol.
    #          These are real mets (not pseudo-backbone), consumed directly by r_4063
    #          and must be removed from biomass together with the pseudo-backbone mets.
    # ------------------------------------------------------------------
    # Name_lookup backbone mets in [c] (FA → s_0694, SE → s_0672, LCB → s_3727, LCBP → s_3729)
    for nl_class in NAME_LOOKUP_CLASSES:
        bk_c_id = backbone_c_map.get(nl_class)
        if bk_c_id is None:
            continue
        bk_c_met = model.metabolites.get_by_id(bk_c_id)
        bm_stoich = abs(biomass.metabolites.get(bk_c_met, 0.0))
        if bm_stoich > 0:
            r4063_stoichs[bk_c_met] = bm_stoich
            real_backbone_c_ids.add(bk_c_id)

    # Ergosterol (s_0666) is not a lipid class but participates directly in r_4063
    ergo_met = model.metabolites.get_by_id("s_0666")
    ergo_bm_stoich = abs(biomass.metabolites.get(ergo_met, 0.0))
    if ergo_bm_stoich > 0:
        r4063_stoichs[ergo_met] = ergo_bm_stoich
        real_backbone_c_ids.add("s_0666")

    # ------------------------------------------------------------------
    # Step 5. Add r_4063 (backbone → s_3746)
    # ------------------------------------------------------------------
    r4063 = cobra.Reaction(
        id="r_4063",
        name="lipid pseudoreaction - backbone",
        lower_bound=0.0,
        upper_bound=1000.0,
    )
    stoichs_4063 = {m: -s for m, s in r4063_stoichs.items()}
    stoichs_4063[s_3746] = 1.0
    r4063.add_metabolites(stoichs_4063)
    model.add_reactions([r4063])
    print(f"  Added r_4063 with {len(r4063_stoichs)} backbone pseudo-mets")

    # ------------------------------------------------------------------
    # Step 6. Add r_4065 (chains → s_3747)
    #         Stoichs = uniform-composition-weighted average over classes × species
    # ------------------------------------------------------------------
    stoichs_4065 = {cm: -cum for cm, cum in r4065_accum.items()}

    r4065 = cobra.Reaction(
        id="r_4065",
        name="lipid pseudoreaction - chains",
        lower_bound=0.0,
        upper_bound=1000.0,
    )
    stoichs_4065[s_3747] = 1.0
    r4065.add_metabolites(stoichs_4065)
    model.add_reactions([r4065])
    print(f"  Added r_4065 with {len(r4065_accum)} chain terms")

    # ------------------------------------------------------------------
    # Step 7. Add r_2108 (s_3746 + s_3747 → s_1096)
    # ------------------------------------------------------------------
    r2108 = cobra.Reaction(
        id="r_2108",
        name="lipid pseudoreaction - merge",
        lower_bound=0.0,
        upper_bound=1000.0,
    )
    r2108.add_metabolites({s_3746: -1.0, s_3747: -1.0, s_1096: +1.0})
    model.add_reactions([r2108])

    # ------------------------------------------------------------------
    # Step 8. Add r_4062 (s_3746 exchange) and r_4064 (s_3747 exchange)
    # ------------------------------------------------------------------
    r4062 = cobra.Reaction(id="r_4062", name="lipid backbone exchange",
                           lower_bound=0.0, upper_bound=1000.0)
    r4062.add_metabolites({s_3746: -1.0})
    r4064 = cobra.Reaction(id="r_4064", name="lipid chain exchange",
                           lower_bound=0.0, upper_bound=1000.0)
    r4064.add_metabolites({s_3747: -1.0})
    model.add_reactions([r4062, r4064])
    print("  Added r_4062, r_4064, r_4065, r_2108")

    # ------------------------------------------------------------------
    # Step 9. Update biomass: replace class backbone terms with s_1096
    # ------------------------------------------------------------------
    # real_backbone_c_ids now covers positional/sphingo pseudo-backbone mets,
    # name_lookup [c] backbone mets (FA, SE), and ergosterol — all added in steps 3 and 4b.
    remove_from_biomass = {}
    for bm_met, bm_coeff in list(biomass.metabolites.items()):
        if bm_met.id in real_backbone_c_ids:
            remove_from_biomass[bm_met] = bm_coeff

    # subtract_metabolites({met: c}) does stoich -= c, so pass negative stoichs
    # to effectively zero out these terms (coeff was negative, subtract negative = add positive = 0)
    biomass.subtract_metabolites({m: c for m, c in remove_from_biomass.items()})
    # Add s_1096 with coeff -1 (the lipid aggregate)
    biomass.add_metabolites({s_1096: -1.0}, combine=True)
    print(f"  Biomass: removed {len(remove_from_biomass)} class backbone terms, added s_1096 (-1.0)")

    # ------------------------------------------------------------------
    # Sanity checks
    # ------------------------------------------------------------------
    print(f"\nResult: {model.id}  rxns={len(model.reactions)}  mets={len(model.metabolites)}")

    slime_rxns = [r for r in model.reactions if "SLIME rxn" in (r.name or "")]
    print(f"  SLIME reactions: {len(slime_rxns)}")
    print(f"  s_1096 in biomass: {s_1096 in biomass.metabolites}")
    bm_1096_stoich = biomass.metabolites.get(s_1096, None)
    print(f"  s_1096 biomass stoich: {bm_1096_stoich}")

    drain_remain = [r for r in model.reactions
                    if r.id.startswith(("r_drain_", "r_pool_drain_"))]
    if drain_remain:
        print(f"  WARN: {len(drain_remain)} drain reactions remain: "
              f"{[r.id for r in drain_remain][:5]}")
    else:
        print("  OK: all drain reactions replaced")

    pool_remain = [r for r in model.reactions if r.id.startswith("r_pool_acyl_")]
    if pool_remain:
        print(f"  WARN: {len(pool_remain)} acyl-CoA pooling reactions remain")
    else:
        print("  OK: acyl-CoA pools removed — chains constrained by r_4065 only")

    return model


# ---------------------------------------------------------------------------
def main():
    print(f"Loading registry {REGISTRY} ...")
    registry = _load_registry(REGISTRY)
    print(f"  Classes: {len(registry['lipid_classes'])}")

    print(f"\nLoading {MODEL_IN} ...")
    model = read_yaml_model(str(MODEL_IN))
    model = reslimer(model, registry)

    MODEL_OUT.parent.mkdir(parents=True, exist_ok=True)
    print(f"\nWriting {MODEL_OUT} ...")
    write_yaml_model(model, str(MODEL_OUT))
    print("Done.")


if __name__ == "__main__":
    main()
