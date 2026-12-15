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
  6b. Pool the acyl chains at the measured FAME ratio (see below).
  7. Remove SLIME-layer pseudo-reactions.
  8. Remove orphaned specific-species mets.
  9. Remove chain pseudo-mets and generic layer mets.
  10. Rename backbone mets (strip " backbone" suffix).

Backbone transport reactions are KEPT as generic lipid-class transports.

Why step 6b matters:
  Collapsing the species is only half of C.  With the chain layer gone and
  nothing put in its place, the acyl distribution becomes a free variable —
  the model can build every lipid from one acyl-CoA — which is the permissive
  (B) formulation, not the restrictive one.  Step 6b restores the constraint
  the way iYali and the other published C models do it: a generic acyl-CoA
  metabolite per compartment, fed by a fixed-ratio pooling reaction whose
  composition comes from r_4065, with the acylation reactions rewired onto it.
  The transformation is recorded in registry/acyl_pool*.tsv so reslimer.py can
  undo it.

Usage:
  python unslimer/unslimer.py [input.yml] [output.yml]

Requires: raven_toolbox (pip install raven-toolbox==3.0.0b3)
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

# Acyl chains constrained by r_4065, and the metabolites that carry them.
# Pooling these at their measured molar ratio is what makes the output model
# restrictive (C) rather than permissive (B): every lipid class then draws its
# acyl groups from one distribution instead of choosing chains freely.
CHAIN_ACYL_COA = {
    "C16:0": ("palmitoyl-CoA",),
    "C16:1": ("palmitoleoyl-CoA", "palmitoleoyl-CoA(4-)"),
    "C18:0": ("stearoyl-CoA",),
    "C18:1": ("oleoyl-CoA",),
}
# Free fatty acid name -> chain, used to pool the name_lookup drains.
# Matched as a name suffix, so this also covers e.g. "ergosteryl oleate".
FA_NAME_CHAIN = {
    "palmitate": "C16:0", "palmitoleate": "C16:1",
    "stearate": "C18:0",  "oleate": "C18:1",
}
_FA_NAMES_BY_LEN = sorted(FA_NAME_CHAIN, key=len, reverse=True)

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

    # ---- Phase 0: register every existing backbone met by (class, compartment),
    # so Phase 2 reuses it instead of creating a second met with the same name ----
    for m in model.metabolites:
        name = m.name or ""
        if name.endswith(" backbone") and m.id not in GENERIC_LAYER_MET_IDS:
            backbone_for.setdefault((name[:-len(" backbone")], m.compartment), m.id)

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


def _class_mean_species_mw(model):
    """
    Mean species molecular weight per lipid class, {class_name: g/mmol}.

    In a SLIME reaction the backbone coefficient is the *whole species* MW
    (see registry/slime_reactions.tsv, where backbone_stoich ==
    species_mw_g_per_mmol), so one unit of a backbone pseudo-met is one gram
    of lipid.  Once the species are collapsed, the class metabolite is made by
    ordinary reactions and is therefore counted in mmol, so the r_4063
    coefficients — which are g/gDW — have to be divided by this weight to stay
    the same amount of lipid.  Without that the model demands 20-40% less
    lipid than the SLIME model it came from.
    """
    sums, counts = {}, {}
    for rxn in model.reactions:
        if "SLIME rxn" not in (rxn.name or ""):
            continue
        for m, c in rxn.metabolites.items():
            if c > 0 and (m.name or "").endswith(" backbone"):
                cls = m.name[: -len(" backbone")]
                sums[cls] = sums.get(cls, 0.0) + c
                counts[cls] = counts.get(cls, 0) + 1
    return {cls: sums[cls] / counts[cls] for cls in sums}, counts


def _get_chain_molar_amounts(model):
    """
    Molar amount of each acyl chain in the FAME constraint, {label: mmol/gDW}.

    r_4065 coefficients are mass fractions (g chain / gDW); each SLIME reaction
    carries the chain's molecular weight (g/mmol) as its stoichiometric
    coefficient.  Dividing one by the other gives the molar amount, which is
    what a pooling reaction needs.  Must be called before r_4065 is removed.
    """
    r4065 = model.reactions.get_by_id("r_4065")
    mass  = {m: abs(c) for m, c in r4065.metabolites.items() if c < 0}

    mw = {}
    for rxn in model.reactions:
        if "SLIME rxn" not in (rxn.name or ""):
            continue
        for m, c in rxn.metabolites.items():
            if c > 0 and m in mass:
                mw.setdefault(m, c)

    return {(m.name or "").replace(" chain", "").strip(): g / mw[m]
            for m, g in mass.items() if mw.get(m)}


def _chain_of_species_name(name):
    """Chain label for a species named after its fatty acid, else None."""
    low = (name or "").lower()
    for fa in _FA_NAMES_BY_LEN:
        if low.endswith(fa):
            return FA_NAME_CHAIN[fa]
    return None


def _renormalise(molar, labels):
    """Molar fractions of `labels`, renormalised to sum to 1."""
    total = sum(molar[l] for l in labels)
    return {l: molar[l] / total for l in labels}


# ---------------------------------------------------------------------------
def _pool_acyl_chains(model, chain_molar, backbone_met_ids, drain_rxn_ids):
    """
    Constrain the acyl distribution to the measured FAME profile (formulation C).

    Two things happen, mirroring iYali's xPOOL_AC_* / xPOOL_FA_* reactions:

      1. Every compartment where acyl-CoA is incorporated into a lipid class gets
         a generic `acyl-CoA` metabolite fed by a fixed-ratio pooling reaction,
         and the acylation reactions there are rewired onto it.
      2. Drain reactions whose species differ only in their acyl chain (free
         fatty acids, ergosterol esters) are merged into one pooled drain at the
         same fixed ratio.

    Without this the converted model constrains lipid classes but leaves the
    chain distribution free, which is the permissive (B) formulation.

    Returns (pool_rows, rxn_rows) describing the transformation, so that
    reslimer.py can reverse it.
    """
    coa_label = {}
    for label, names in CHAIN_ACYL_COA.items():
        if label not in chain_molar:
            continue
        for n in names:
            coa_label[n] = label

    # Which specific acyl-CoA carries which chain, per compartment
    available = {}
    for met in model.metabolites:
        label = coa_label.get(met.name or "")
        if label:
            available.setdefault(met.compartment, {}).setdefault(label, met)

    # Reactions where an acyl-CoA meets a lipid-class backbone.  Both directions
    # count: a reversible acyltransferase run backwards releases acyl-CoA, and
    # that release must follow the same distribution.
    targets = []
    for rxn in model.reactions:
        if rxn.id in drain_rxn_ids:
            continue
        acyl = [(m, c) for m, c in rxn.metabolites.items()
                if (m.name or "") in coa_label]
        if not acyl:
            continue
        if not any(m.id in backbone_met_ids for m in rxn.metabolites):
            continue
        targets.append((rxn, acyl))

    pool_rows, rxn_rows = [], []
    pool_met_for = {}
    n_swapped = 0

    for comp in sorted({m.compartment for _, acyl in targets for m, _ in acyl}):
        labels = sorted(available.get(comp, {}))
        if len(labels) < 2:
            print(f"  NOTE: [{comp}] carries only {labels} — left unpooled")
            continue

        fracs = _renormalise(chain_molar, labels)
        pool  = cobra.Metabolite(id=f"s_acoa_{comp}", name="acyl-CoA",
                                 formula=None, compartment=comp)
        model.add_metabolites([pool])
        pool_met_for[comp] = pool

        pooling = cobra.Reaction(id=f"r_pool_acyl_{comp}",
                                 name=f"acyl-CoA pool ({comp})",
                                 lower_bound=-1000.0, upper_bound=1000.0)
        model.add_reactions([pooling])
        pooling.add_metabolites(
            {available[comp][l]: -fracs[l] for l in labels} | {pool: 1.0}
        )

        missing = sorted(set(chain_molar) - set(labels))
        note = f"  (renormalised — {', '.join(missing)} absent)" if missing else ""
        print(f"  Pooled acyl-CoA in [{comp}]: "
              + ", ".join(f"{l} {fracs[l]:.4f}" for l in labels) + note)

        for l in labels:
            pool_rows.append((pool.id, comp, l, available[comp][l].id,
                              available[comp][l].name, f"{fracs[l]:.8f}"))

    # Rewire the acylation reactions onto the pool
    for rxn, acyl in targets:
        for met, coeff in acyl:
            pool = pool_met_for.get(met.compartment)
            if pool is None:
                continue
            rxn.subtract_metabolites({met: coeff})
            rxn.add_metabolites({pool: coeff}, combine=True)
            rxn_rows.append((rxn.id, pool.id, met.id, f"{coeff:.10g}"))
            n_swapped += 1
    print(f"  Rewired {n_swapped} acyl-CoA terms in "
          f"{len({r.id for r, _ in targets})} reactions onto the pools")

    # Pool the name_lookup drains that differ only in acyl chain
    groups = {}
    for rxn in model.reactions:
        if rxn.id not in drain_rxn_ids:
            continue
        subs  = [m for m, c in rxn.metabolites.items() if c < 0]
        prods = [(m, c) for m, c in rxn.metabolites.items() if c > 0]
        if len(subs) != 1 or len(prods) != 1:
            continue
        label = _chain_of_species_name(subs[0].name)
        if label in chain_molar:
            groups.setdefault(prods[0][0], []).append((rxn, subs[0], prods[0][1], label))

    for bk_met, members in groups.items():
        if len(members) < 2:
            continue
        fracs = _renormalise(chain_molar, [lab for *_, lab in members])
        stoichs = {sp: -fracs[lab] for _, sp, _, lab in members}
        stoichs[bk_met] = sum(fracs[lab] * bk_stoich
                              for _, _, bk_stoich, lab in members)

        pooled = cobra.Reaction(id=f"r_pool_drain_{bk_met.id}",
                                name=f"{bk_met.name} pooled drain",
                                lower_bound=0.0, upper_bound=1000.0)
        model.add_reactions([pooled])
        pooled.add_metabolites(stoichs)
        model.remove_reactions([rxn for rxn, *_ in members])
        print(f"  Pooled {len(members)} drains into {pooled.id} "
              f"({bk_met.name}): "
              + ", ".join(f"{lab} {fracs[lab]:.4f}" for *_, lab in members))

    return pool_rows, rxn_rows


def _write_pool_registry(pool_rows, rxn_rows, class_mw_rows):
    """Record the pooling and the g->mmol conversion so reslimer.py can undo them."""
    reg = REPO / "registry"
    reg.mkdir(parents=True, exist_ok=True)

    mw_file = reg / "biomass_class_mw.tsv"
    with mw_file.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("class_name\tmet_id\tmean_species_mw_g_per_mmol\tn_species\n")
        for row in class_mw_rows:
            fh.write("\t".join(row) + "\n")
    print(f"  Wrote {mw_file.relative_to(REPO)} ({len(class_mw_rows)} rows)")

    comp_file = reg / "acyl_pool.tsv"
    with comp_file.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("pool_met_id\tcompartment\tchain_label\tspecific_met_id\t"
                 "specific_name\tmolar_fraction\n")
        for row in pool_rows:
            fh.write("\t".join(row) + "\n")

    rxn_file = reg / "acyl_pool_rxns.tsv"
    with rxn_file.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("rxn_id\tpool_met_id\tspecific_met_id\tstoich\n")
        for row in rxn_rows:
            fh.write("\t".join(row) + "\n")

    print(f"  Wrote {comp_file.relative_to(REPO)} ({len(pool_rows)} rows) and "
          f"{rxn_file.relative_to(REPO)} ({len(rxn_rows)} rows)")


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

    # Read the FAME distribution from r_4065 BEFORE removing it — it becomes the
    # composition of the acyl-CoA pools in step 6b
    chain_molar = _get_chain_molar_amounts(model)
    class_species_mw, class_species_n = _class_mean_species_mw(model)
    total_molar = sum(chain_molar.values())
    print(f"  Chain distribution (from r_4065):      "
          + ", ".join(f"{l} {v / total_molar:.1%}"
                      for l, v in sorted(chain_molar.items())))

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
    class_mw_rows = []
    for class_met_id, stoich in biomass_lipid_stoichs.items():
        class_met = model.metabolites.get_by_id(class_met_id)
        cls = (class_met.name or "").replace(" backbone", "")
        # Name-lookup classes keep their drain reactions, which carry the species
        # MW as their coefficient, so those mets stay gram-scaled.  Ergosterol is
        # a real metabolite and is already in mmol.  Everything else is now made
        # by ordinary reactions and has to be converted g -> mmol.
        mw = None
        if (class_met.name or "") not in _NAME_LOOKUP_BACKBONE_NAMES:
            mw = class_species_mw.get(cls)
        if mw:
            stoich = stoich / mw
            class_mw_rows.append((cls, class_met_id, f"{mw:.8f}",
                                  str(class_species_n[cls])))
        biomass.add_metabolites({class_met: -stoich}, combine=True)
    print(f"  Biomass updated — consuming {len(biomass_lipid_stoichs)} class mets directly")
    if class_mw_rows:
        print("  Converted g/gDW -> mmol/gDW for "
              + ", ".join(f"{c} (/{float(mw):.4f})" for c, _, mw, _ in class_mw_rows))

    # ------------------------------------------------------------------
    # Step 5. Remove SLIME reactions
    # ------------------------------------------------------------------
    rxns_to_remove = [r for r in model.reactions if r.id in slime_rxn_ids]
    model.remove_reactions(rxns_to_remove)
    print(f"  Removed {len(rxns_to_remove)} SLIME reactions")

    # ------------------------------------------------------------------
    # Step 6. Add drain reactions for name_lookup class species
    # ------------------------------------------------------------------
    added_drains  = 0
    drain_rxn_ids = set()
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
        drain_rxn_ids.add(drain.id)
        added_drains += 1
    print(f"  Added {added_drains} drain reactions for name-lookup species")

    # ------------------------------------------------------------------
    # Step 6b. Pool the acyl chains → formulation C
    # ------------------------------------------------------------------
    pool_rows, pool_rxn_rows = _pool_acyl_chains(
        model, chain_molar, backbone_met_ids, drain_rxn_ids
    )
    _write_pool_registry(pool_rows, pool_rxn_rows, class_mw_rows)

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

    # Every acyl group entering a lipid must now come from a pool, or the model
    # is permissive (B) rather than restrictive (C).
    pooled_comps = {r.id.rsplit("_", 1)[1] for r in model.reactions
                    if r.id.startswith("r_pool_acyl_")}
    coa_names = {n for names in CHAIN_ACYL_COA.values() for n in names}
    leaked = [r.id for r in model.reactions
              if any((m.name or "") in coa_names and m.compartment in pooled_comps
                     for m in r.metabolites)
              and any(m.id in backbone_met_ids for m in r.metabolites)
              and not r.id.startswith("r_pool_acyl_")]
    if leaked:
        print(f"  WARN: {len(leaked)} lipid reactions still draw on a specific "
              f"acyl-CoA: {leaked[:5]}")
    else:
        print("  OK: all lipid acylation draws on the pooled acyl-CoA")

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
