"""unslimer.py

Convert a SLIME-formulated (D) yeast-GEM to the restrictive (C) formulation.

Strategy:
  For ALL positional and sphingo class lipids (not just SLIME species):
    Replace every chain-specific metabolite with a single generic backbone
    pseudo-met for its (class, compartment) pair.  This covers:
      - The 176 SLIME-species in erm/mm/er/g compartments
      - The ~472 non-SLIME chain-specific mets in lp, ce, gm, vm, n, m, c
        (phosphoinositides, DAG, CDP-DAG, etc.)
    Both groups must be collapsed to prevent atom-imbalanced reactions
    (e.g. backbone[erm] C3H2 -> specific_TAG[lp] C57H...) that would
    inflate the FBA objective by generating carbon from nothing.

  "name_lookup" class species (FA, SE, LCB, LCBP) participate in many
  non-lipid-assembly reactions (transport, activation, kinase, desaturase).
  These are NOT replaced; instead a drain reaction is added:
    specific_species -[backbone_stoich]-> backbone_met  (lb=0, ub=1000)
  so that flux through specific species still contributes to the backbone
  pool consumed by biomass.

Steps:
  1. Build full {species->backbone} mapping; create new backbone mets for
     class/compartment pairs not already present in the SLIME layer.
  2. Add new backbone mets to model.
  3. Replace ALL chain-specific positional/sphingo species in ALL reactions.
  4. Update biomass (remove generic lipid s_1096; add per-class backbone stoichs
     from r_4063).
  5. Remove SLIME reactions.
  6. Add drain reactions for name_lookup species.
  7. Remove SLIME-layer pseudo-reactions.
  8. Remove orphaned specific-species mets.
  9. Remove chain pseudo-mets and generic layer mets.
  10. Rename backbone mets (strip " backbone" suffix).

Backbone transport reactions are KEPT as generic lipid-class transports.

Usage:
  python unslimer/unslimer.py [input.yml] [output.yml]

Requires: raven_toolbox (pip install raven-toolbox)
"""
import re
import sys
from pathlib import Path

import cobra
from raven_toolbox.io import read_yaml_model, write_yaml_model

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO = Path(__file__).resolve().parent.parent
DEFAULT_IN  = REPO.parent / "yeast-GEM" / "model" / "yeast-GEM.yml"
DEFAULT_OUT = REPO / "models" / "yeast-GEM-restrictive.yml"

MODEL_IN  = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_IN
MODEL_OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else DEFAULT_OUT

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
SLIME_LAYER_RXNS    = {"r_4062", "r_4063", "r_4064", "r_4065", "r_2108"}
GENERIC_LAYER_MET_IDS = {"s_3746", "s_3747", "s_1096"}

CHAIN_MET_RE = re.compile(r"^C\d+:\d+ chain$")

# Lipid classes handled by SLIME rxns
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

# Additional chain-specified lipid classes found in non-SLIME compartments
EXTRA_CLASSES = frozenset({
    "1-phosphatidyl-1D-myo-inositol 3,5-bisphosphate",
    "1-phosphatidyl-1D-myo-inositol 3-phosphate",
    "1-phosphatidyl-1D-myo-inositol 4,5-bisphosphate",
    "1-phosphatidyl-1D-myo-inositol 4-phosphate",
    "1,2-diacylglycerol 3-diphosphate",
    "CDP-diacylglycerol",
    "monolysocardiolipin",
    "phosphatidyl-N,N-dimethylethanolamine",
    "phosphatidyl-N-methylethanolamine",
})

# All classes that should be collapsed to backbone mets
ALL_REPLACE_CLASSES = (
    POSITIONAL_CLASSES | SPHINGO_CLASSES | EXTRA_CLASSES
)

# Backbone met names indicating name_lookup class (these species get DRAIN reactions)
_NAME_LOOKUP_BACKBONE_NAMES = frozenset({
    "fatty acid backbone",
    "ergosterol ester backbone",
    "long-chain base backbone",
    "long-chain base phosphate backbone",
})

# Pre-sorted class list for longest-match (avoids prefix collisions)
_CLASS_LIST = sorted(ALL_REPLACE_CLASSES, key=len, reverse=True)

# Regex for detecting positional and sphingo chain spec in name
_POSITIONAL_RE = re.compile(r"\([\d]-\d+:\d+")
_SPHINGO_RE    = re.compile(r"\(C\d+\)")


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _class_of(name):
    """Return lipid class name if met name is a chain-specific species, else None."""
    if not name or "backbone" in name:
        return None
    if not (_POSITIONAL_RE.search(name) or _SPHINGO_RE.search(name)):
        return None
    base = re.sub(r"\s*\(.*", "", name).strip()
    for cls in _CLASS_LIST:
        if base == cls:
            return cls
    return None


# ---------------------------------------------------------------------------
def _build_full_backbone_mapping(model):
    """
    Build a comprehensive {species_met_id: backbone_met_id} mapping covering
    ALL chain-specific positional/sphingo lipid species in the model.

    Returns:
        mapping              {species_met_id: backbone_met_id}
        name_lookup_drains   {species_met_id: (backbone_met_id, stoich)} for FA/SE/LCB/LCBP
        new_backbone_mets    list of cobra.Metabolite to add to model
    """
    mapping         = {}
    name_lookup_drains = {}
    backbone_for    = {}   # (class_name, compartment) -> backbone_met_id
    backbone_formula= {}   # class_name -> formula (from SLIME-defined mets)
    new_backbone_mets = []
    new_bb_counter  = [0]  # mutable counter

    # ---- Phase 1: parse SLIME reactions ----
    for rxn in model.reactions:
        if "SLIME rxn" not in (rxn.name or ""):
            continue
        species_mets  = [m for m, c in rxn.metabolites.items()
                         if c < 0 and m.name != "H+"]
        backbone_mets = [m for m, c in rxn.metabolites.items()
                         if c > 0 and "backbone" in (m.name or "")
                         and m.id not in GENERIC_LAYER_MET_IDS]
        if len(species_mets) != 1 or len(backbone_mets) != 1:
            continue
        sp_met  = species_mets[0]
        bk_met  = backbone_mets[0]
        bk_stoich = rxn.metabolites[bk_met]
        bk_name   = (bk_met.name or "").replace(" backbone", "")

        mapping[sp_met.id] = bk_met.id
        backbone_for[(bk_name, bk_met.compartment)] = bk_met.id
        if bk_name not in backbone_formula and bk_met.formula:
            backbone_formula[bk_name] = bk_met.formula

        if (bk_met.name or "") in _NAME_LOOKUP_BACKBONE_NAMES:
            name_lookup_drains[sp_met.id] = (bk_met.id, bk_stoich)

    # ---- Phase 2: scan for non-SLIME chain-specific mets ----
    for m in model.metabolites:
        if m.id in mapping:
            continue   # already covered by SLIME
        cls = _class_of(m.name or "")
        if cls is None:
            continue
        if cls in NAME_LOOKUP_CLASSES:
            continue   # name_lookup: handled via drain

        key = (cls, m.compartment)
        if key not in backbone_for:
            # Create a new backbone met for this (class, compartment)
            new_bb_counter[0] += 1
            bb_id = f"s_bb{new_bb_counter[0]:04d}"
            bb = cobra.Metabolite(
                id=bb_id,
                name=f"{cls} backbone",
                formula=backbone_formula.get(cls, None),
                compartment=m.compartment,
            )
            backbone_for[key] = bb_id
            new_backbone_mets.append(bb)

        mapping[m.id] = backbone_for[key]

    all_backbone_ids = set(mapping.values()) | {bb.id for bb in new_backbone_mets}
    return mapping, name_lookup_drains, new_backbone_mets, all_backbone_ids


def _get_biomass_lipid_coefficients(model):
    """Read per-class stoichs from r_4063. Returns {met_id: stoich (positive)}."""
    r4063 = model.reactions.get_by_id("r_4063")
    return {m.id: abs(c)
            for m, c in r4063.metabolites.items()
            if c < 0}


# ---------------------------------------------------------------------------
def unslimer(model):
    print(f"Model: {model.id}  rxns={len(model.reactions)}  mets={len(model.metabolites)}")

    # ------------------------------------------------------------------
    # Step 1. Build full backbone mapping
    # ------------------------------------------------------------------
    species_to_backbone, name_lookup_drains, new_backbone_mets, backbone_met_ids = (
        _build_full_backbone_mapping(model)
    )
    specific_ids    = set(species_to_backbone.keys())
    name_lookup_ids = set(name_lookup_drains.keys())
    replace_ids     = specific_ids - name_lookup_ids

    slime_rxn_ids = {r.id for r in model.reactions
                     if "SLIME rxn" in (r.name or "")}
    chain_met_ids = {m.id for m in model.metabolites
                     if CHAIN_MET_RE.match(m.name or "") and m.compartment == "c"}

    print(f"  SLIME species (positional/sphingo):    {len(replace_ids) - len([m for m in new_backbone_mets])}")
    print(f"  Non-SLIME chain-specific:              {len(new_backbone_mets)} new backbone mets")
    print(f"  Total to replace:                      {len(replace_ids)}")
    print(f"  name_lookup species (drain):           {len(name_lookup_ids)}")
    print(f"  SLIME reactions:                       {len(slime_rxn_ids)}")

    # Read biomass lipid-class stoichiometries from r_4063 BEFORE removing it
    biomass_lipid_stoichs = _get_biomass_lipid_coefficients(model)
    print(f"  Biomass lipid classes (from r_4063):   {len(biomass_lipid_stoichs)}")

    # ------------------------------------------------------------------
    # Step 2. Add new backbone mets to model
    # ------------------------------------------------------------------
    model.add_metabolites(new_backbone_mets)
    print(f"  Added {len(new_backbone_mets)} new backbone mets to model")

    # ------------------------------------------------------------------
    # Step 3. Replace ALL positional/sphingo specific species in ALL rxns
    #         (both SLIME and non-SLIME species, excluding name_lookup)
    # ------------------------------------------------------------------
    replaced_count = 0
    for rxn in model.reactions:
        if rxn.id in slime_rxn_ids:
            continue
        met_coeff_pairs = [(met, coeff) for met, coeff in rxn.metabolites.items()
                           if met.id in replace_ids]
        for met, coeff in met_coeff_pairs:
            bk_id  = species_to_backbone[met.id]
            bk_met = model.metabolites.get_by_id(bk_id)
            rxn.subtract_metabolites({met: coeff})
            rxn.add_metabolites({bk_met: coeff}, combine=True)
            replaced_count += 1

    print(f"  Non-SLIME stoich replacements: {replaced_count}")

    # ------------------------------------------------------------------
    # Step 3b. Fix backbone-mixed-with-FA reactions.
    #
    # Some reactions mix backbone pseudo-mets (minimal formula, e.g. C3H2
    # for TAG) with real free-FA mets (e.g. stearate C18H35O2).  Example:
    #   r_3294 TAG lipase[lp]: TAG backbone → DAG backbone + stearate[lp]
    # In FBA this creates stearate (18 C) from a 3-C pseudo-met — free carbon.
    # Fix: replace free FA mets in those reactions with FA backbone[compartment].
    # The new FA backbone met has no consumption route → reaction is forced to 0.
    # ------------------------------------------------------------------

    # Collect FA met names from the name_lookup c-FA species
    fa_met_names_lower = set()
    for sp_id, (bk_id, _) in name_lookup_drains.items():
        bk_met = model.metabolites.get_by_id(bk_id)
        if "fatty acid" in (bk_met.name or "").lower():
            sp_met = model.metabolites.get_by_id(sp_id)
            fa_met_names_lower.add((sp_met.name or "").lower())

    fa_bb_for_comp = {}   # compartment -> FA backbone met id
    fa_mix_count   = 0
    for rxn in model.reactions:
        if not any(m.id in backbone_met_ids for m in rxn.metabolites):
            continue
        # Find free FA mets in non-c compartments in this reaction
        fa_hits = [(m, c) for m, c in list(rxn.metabolites.items())
                   if (m.name or "").lower() in fa_met_names_lower
                   and m.compartment != "c"]
        for fa_met, coeff in fa_hits:
            comp = fa_met.compartment
            if comp not in fa_bb_for_comp:
                bb_id = f"s_fa_bb_{comp}"
                bb = cobra.Metabolite(id=bb_id, name="fatty acid backbone",
                                      formula=None, compartment=comp)
                model.add_metabolites([bb])
                fa_bb_for_comp[comp] = bb_id
                backbone_met_ids.add(bb_id)
            fa_bb = model.metabolites.get_by_id(fa_bb_for_comp[comp])
            rxn.subtract_metabolites({fa_met: coeff})
            rxn.add_metabolites({fa_bb: coeff}, combine=True)
            fa_mix_count += 1

    if fa_mix_count:
        print(f"  Fixed {fa_mix_count} free-FA occurrences in backbone-mixed rxns "
              f"(comps: {sorted(fa_bb_for_comp)})")
    else:
        print("  No backbone-mixed free-FA reactions found")

    # ------------------------------------------------------------------
    # Step 4. Modify biomass reaction (r_4041)
    # ------------------------------------------------------------------
    biomass   = model.reactions.get_by_id("r_4041")
    lipid_met = model.metabolites.get_by_id("s_1096")
    biomass.subtract_metabolites({lipid_met: 1.0})
    for class_met_id, stoich in biomass_lipid_stoichs.items():
        class_met = model.metabolites.get_by_id(class_met_id)
        biomass.add_metabolites({class_met: -stoich}, combine=True)
    print(f"  Biomass updated — consuming {len(biomass_lipid_stoichs)} class mets directly")

    # ------------------------------------------------------------------
    # Step 5. Remove SLIME reactions
    # ------------------------------------------------------------------
    rxns_to_remove = [r for r in model.reactions if r.id in slime_rxn_ids]
    model.remove_reactions(rxns_to_remove)
    print(f"  Removed {len(rxns_to_remove)} SLIME reactions")

    # ------------------------------------------------------------------
    # Step 6. Add drain reactions for name_lookup class species
    # ------------------------------------------------------------------
    added_drains = 0
    for sp_id, (bk_id, bk_stoich) in name_lookup_drains.items():
        sp_met = model.metabolites.get_by_id(sp_id)
        bk_met = model.metabolites.get_by_id(bk_id)
        drain  = cobra.Reaction(
            id=f"r_drain_{sp_id}",
            name=f"{sp_met.name} drain to {bk_met.name}",
            lower_bound=0.0,
            upper_bound=1000.0,
        )
        model.add_reactions([drain])
        drain.add_metabolites({sp_met: -1.0, bk_met: bk_stoich})
        added_drains += 1
    print(f"  Added {added_drains} drain reactions for name-lookup species")

    # ------------------------------------------------------------------
    # Step 7. Remove SLIME-layer pseudo-reactions
    # ------------------------------------------------------------------
    layer_rxns = [r for r in model.reactions if r.id in SLIME_LAYER_RXNS]
    model.remove_reactions(layer_rxns)
    print(f"  Removed {len(layer_rxns)} SLIME-layer pseudo-reactions")

    # ------------------------------------------------------------------
    # Step 8. Remove orphaned specific-species mets
    #         name_lookup species are intentionally kept
    # ------------------------------------------------------------------
    orphaned = [m for m in model.metabolites
                if m.id in replace_ids and len(m.reactions) == 0]
    model.remove_metabolites(orphaned)
    print(f"  Removed {len(orphaned)} orphaned specific-species mets")

    # ------------------------------------------------------------------
    # Step 9. Remove chain pseudo-mets and generic layer mets
    # ------------------------------------------------------------------
    layer_mets = [m for m in model.metabolites
                  if m.id in chain_met_ids | GENERIC_LAYER_MET_IDS]
    model.remove_metabolites(layer_mets)
    print(f"  Removed {len(layer_mets)} chain/generic pseudo-mets")

    # ------------------------------------------------------------------
    # Step 10. Rename backbone mets → generic class mets
    # ------------------------------------------------------------------
    renamed = 0
    for met in model.metabolites:
        if met.name and met.name.endswith(" backbone"):
            met.name = met.name[: -len(" backbone")]
            renamed += 1
    print(f"  Renamed {renamed} backbone mets to generic class names")

    # ------------------------------------------------------------------
    # Sanity checks
    # ------------------------------------------------------------------
    print(f"\nResult: {model.id}  rxns={len(model.reactions)}  mets={len(model.metabolites)}")

    slime_remain = [r for r in model.reactions if "SLIME rxn" in (r.name or "")]
    print(f"  {'OK' if not slime_remain else 'WARN'}: "
          f"{len(slime_remain)} SLIME reactions remain")

    # Any chain-specific positional/sphingo mets still in model?
    remaining_chain = [m for m in model.metabolites
                       if _class_of(m.name or "") is not None]
    if remaining_chain:
        print(f"  WARN: {len(remaining_chain)} chain-specific mets still in model:")
        for m in remaining_chain[:5]:
            print(f"    {m.id}  {m.name}  comp={m.compartment}")
    else:
        print("  OK: No chain-specific lipid mets remain")

    drain_mets = [m for m in model.metabolites if m.id in name_lookup_ids]
    print(f"  OK: {len(drain_mets)} name-lookup species retained (with drain rxns)")

    if "s_1096" in {m.id for m in model.metabolites}:
        print("  WARN: s_1096 (generic lipid) still in model!")

    return model


# ---------------------------------------------------------------------------
def main():
    print(f"Loading {MODEL_IN} ...")
    model = read_yaml_model(str(MODEL_IN))
    model = unslimer(model)

    MODEL_OUT.parent.mkdir(parents=True, exist_ok=True)
    print(f"\nWriting {MODEL_OUT} ...")
    write_yaml_model(model, str(MODEL_OUT))
    print("Done.")


if __name__ == "__main__":
    main()
