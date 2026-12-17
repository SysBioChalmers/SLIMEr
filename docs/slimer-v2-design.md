# slimer v2: design

Status: draft for review. Targets **yeast-GEM 9.1.2** (`develop`, built against raven-toolbox and RAVEN 3.0.0b3). Supersedes the ad-hoc
`unslimer.py` / `reslimer.py` pair, which was built to convert one model once and does not
survive repeated use.

The lipid layer is identical in 9.1.0, 9.1.1 and `develop` (186 SLIME reactions, identical `r_4063`
and `r_4065` coefficients, C24:0 and C26:0 still dead ends), so every measurement in this
document holds for the current release.

**Terms.** A *pooled model* has one metabolite per lipid class and draws all acyl chains from
a pooled acyl-CoA at a fixed ratio (category C in `lipid-formulation-survey-2020-2026.md`). A
*SLIME model* has chain-specific lipid species and SLIME reactions (category D).

## Design principle: the pooled model is the one most people use

Most work, including curation, uses the pooled model. Where the pooled and the SLIME side
pull in different directions, the pooled model's usability decides. In practice:

- **No chain-specific lipid metabolites**, in any compartment and in any class (lyso classes
  included). Special cases are decided one at a time; the current ones are the sphingolipids
  and the esters of sterols other than ergosterol, see "Excluded classes".
- **No SLIME artefacts:** no backbone or chain pseudo-metabolites, no SLIME split reactions,
  no `slm_`, `slr_` or `sls_` ids.
- **The pooled model is complete on its own.** It simulates without the config; the config is
  needed only to run `slimer` and to change the lipid composition.
- **Readable names and R-group formulas are preferred.** Merged reactions get names without
  chain annotation, pooling reactions get readable names, and class metabolites carry
  R-group formulas so that lipid reactions are element-balanced. This is a preference, not a
  hard rule.

## What 9.1.1 settles

9.1.1 ships `yeastgem`, a cobrapy-based Python interface with a CI pipeline, and
`UPSTREAM_CANDIDATES.md` states the architecture explicitly: **organism-agnostic engines move
upstream to raven-toolbox; yeast-GEM holds the organism-specific data files and configures
them.** That decides several things this document had left open.

- **The slimer engine belongs in `raven_toolbox`, not here.** The lipid config belongs in
  `yeast-GEM/data/`, beside the `lipidData_*.csv` and `chainData_*.csv` files it replaces.
  This repository becomes the reference implementation and the paper, not the home of the
  tooling. (Answers the old open question 4.)
- **Do not build a model hash.** `raven_toolbox.comparison.diff_models` returns a
  `DiffReport` with semantic equality, and `code/python/tests/ci/check_round_trip.py` already
  uses it as a CI gate. Reuse it.
- **Do not build a duplicate-reaction check.** `raven_toolbox.manipulation.find_duplicate_reactions`
  and `yeastgem/model_tests/find_duplicated_rxns.py` exist, which means the 16 identical
  PC-producing reactions in the pooled model will fail an existing test. That makes it a release
  blocker, not a deferral.
- **Setting the lipid composition of the pooled model overlaps `raven_toolbox.biomass`**, which already has `BiomassConfig`,
  `BiomassComponent`, `sum_biomass` and `rescale_pseudoreaction`. Whatever we build should be
  a lipid-aware configuration of that engine rather than a parallel one.
- **A MATLAB counterpart is not a third implementation.** The established pattern is generic
  code upstream in raven-toolbox (Python) and RAVEN `develop` (MATLAB), with yeast-GEM
  depending on both. Earlier advice in review to "drop the MATLAB port" should be read as:
  do not maintain an independent implementation *in this repo*.

**Biomass coupling.** yeast-GEM `develop` (the 9.1.2 line) reads its biomass layout from
`data/yeastgem/config.yml`. In the SLIME model the `lipid_backbone` component lists the lipid
chain pseudoreaction under `scale_with`, so `raven_toolbox.biomass.scale_biomass` and
`rescale_pseudoreaction` scale both pseudoreactions together. The pooled model uses the
layout in "Pooled model biomass layout", so its lipid component is `r_2108` instead.

## Decisions taken

| # | question | decision |
|---|---|---|
| 1 | Is the SLIME model derived or editable? | **Derived.** Regenerate, never merge edits back. |
| 2 | Embedded species or additive layer? | **Embedded**, with the reaction expansion *derived* from chain balance rather than configured. |
| 3 | Canonical yeast-GEM ids in the output? | **Kept where they exist.** The config stores the 9.1.x id of every species and SLIME-related reaction, and `slimer` reuses them. |
| 4 | What happens to the acyl-CoA pool? | **Deleted** in the SLIME model; it is an artefact of the pooled model. |
| 5 | Which format is developed? | **Pooled.** The pooled model is the development version of yeast-GEM; lipid curation that concerns chains is done in the config. |
| 6 | Role of `unslimer` | **One-off migration**, also available to users: converts a SLIME model to a pooled model and writes the config that `slimer` reads. |
| 7 | Compartments | **Per-compartment**, as the templates already express. |
| 8 | Default ids for objects `slimer` creates | Content-addressed, see "Id policy". |
| 9 | Ids for objects `unslimer` adds to the pooled model | Next free numeric `s_` and `r_` ids. |
| 10 | Equality test | `slimer(unslimer(published))` against `published`, with `raven_toolbox.comparison.diff_models`. |
| 11 | Lipid biomass layout of the pooled model | A lipid pseudoreaction in mmol, as in yeast-GEM 8.0.2, see "Pooled model biomass layout". |
| 12 | Where the config lives | A `lipids:` section in yeast-GEM's `data/yeastgem/config.yml`, plus TSV files it references. |
| 13 | Ergosterol coefficient in `r_4063` | Migrated unchanged, then corrected in a separate curation. |
| 14 | Free fatty acids released by lipases | A reversible fatty acid pool per compartment, like the acyl-CoA pools. |
| 15 | Esters of sterols other than ergosterol | Excluded: kept chain-specific. |
| 16 | SLIME layer of classes not in biomass | Not rebuilt; expected differences. |

## Roles of the two tools

The two tools are not inverses that a user chains repeatedly. They have different jobs:

```
unslimer(SLIME model)                    ->  pooled model + config   (once per SLIME model)
slimer(pooled model, config, condition)  ->  SLIME model             (whenever a SLIME model is wanted)
```

- **The pooled model is the source of truth for metabolism.** Curators edit it like any other
  yeast-GEM version.
- **The config is the source of truth for chains.** It lists the lipid classes, the allowed
  chain configurations, the chains, the exceptions and the measured abundances. Chain-related
  curation edits the config, not a model.
- **The SLIME model is derived.** `slimer` builds it from the pooled model and the config. Nothing edits a SLIME
  model, so a SLIME model can always be rebuilt.
- **`unslimer` records everything the collapse removes**, so that `slimer` can restore it:
  species ids, names and formulas, SLIME reaction ids, the original ids, names and GPRs of
  reactions that the merge in the pooled model combines, and the reactions the chain-balance rule cannot
  expand (written to `lipids/exceptions.tsv`).
- `unslimer` may transform in place. It runs once on a known model, and its result is checked
  by rebuilding the SLIME model from it (see "Acceptance tests").

## Id policy

**Ids from the config always take precedence.** Every config row that creates an object has
an id column. `unslimer` fills it with the published 9.1.x id, and a curator may fill it for a
new row. A default id is generated only for an empty cell.

**Default ids are content-addressed.** They are built from the parent object in the pooled model
and the chain configuration, so the same pooled model and config always give the same ids, and
adding a row never changes the id of another object.

| object | format | example |
|---|---|---|
| species | `slm_<parent met number>_<chain codes>` | `slm_1346_160_181` |
| expanded reaction | `slr_<parent rxn number>_<chain codes>` | `slr_0961_160_181` |
| SLIME split reaction | `sls_<species tail>` | `sls_1346_160_181` |

- The parent number is the numeric part of the pooled-model id (`s_1346` gives `1346`). This
  requires numeric `s_` and `r_` ids in the pooled model (decision 9).
- A chain code is the carbon count in two digits followed by the number of double bonds in
  one digit (`16:0` gives `160`). The `code` field of a chain in `config.yml` overrides it
  for chains outside that pattern, for example hydroxylated or branched chains.
- Chain codes are written in positional order (sn-1, sn-2, ...) and are never sorted, because
  PC(1-16:0, 2-18:1) and PC(1-18:1, 2-16:0) are different species.
- An expanded reaction takes the chain configuration of its participant with the most acyl
  positions. When two participants have the same number of positions and different chains,
  both configurations are appended.
- The compartment is not part of the id; the parent metabolite already belongs to one
  compartment.
- The species tail is shared by a species and its SLIME split reaction, so either id gives
  the other by exchanging the prefix.
- No prefix starts with `s_` or `r_`, so RAVEN `generateNewIds` ignores these ids. It takes
  the last id in text order and restarts at `0001` when that id is not a number.
- Ids carry the marker; names do not.

**Ids of class metabolites in the pooled model.** A backbone metabolite of 9.1.x that lies
on the biomass path, or that a reaction outside the SLIME layer uses, keeps its id as the class
metabolite of its compartment. These are the 14 ids that were class metabolites in yeast-GEM
8.0.2, with the same class, compartment and R-group formula: `s_0089`, `s_0672`, `s_0694`,
`s_1337`, `s_1346`, `s_1351` and `s_1524` in [c], `s_3709` to `s_3713` in [erm], and `s_0620`
and `s_1352` in [er].

**Other ids `unslimer` adds to the pooled model** (the remaining 83 class metabolites, the
pooled acyl-CoA and fatty acid metabolites, and the pooling reactions) are the next free
numeric `s_` and `r_` ids, assigned in a fixed order so that a rerun gives the same ids.

**Reserved ids.** The config distinguishes two kinds of id columns:

- *created* ids: species, split reactions and expanded reactions that `slimer` adds;
- *referenced* ids: the parent metabolites and reactions in the pooled model.

A test in yeast-GEM checks every model version against the config: no created id is in the
model, and every referenced id is. The first check keeps a curation from reusing an id that
`slimer` will add; the second catches a parent that was renamed or deleted without updating
the config. Until the config moves to yeast-GEM, the test runs in this repository against
yeast-GEM `develop`.

## Reaction expansion is derived, not configured

Writing 57 reaction templates by hand is the worst part of the existing format, and it turns
out not to be necessary. Grouping yeast-GEM 9.1.0's chain-specific reactions into generic
families and asking whether the chain assignment is determined by **chain-multiset balance**
alone:

| | families |
|---|---|
| substrate chains == product chains → expansion is mechanical | **297** |
| does not balance → needs a hint | 53 |

And most of the 53 are not lipid-assembly reactions at all: acyl-CoA oxidase, acetyl-CoA
C-acyltransferase, elongases, desaturases, fatty-acyl-CoA synthase, fatty acid exchanges.
They touch acyl-CoA but never a lipid class, and they already exist chain-resolved in the
model. One rule excludes all of them:

> Expand a reaction only if it touches at least one metabolite belonging to a configured
> lipid class.

Of the remainder, the sterol-ester acyltransferases and hydrolases balance too: they encode
the chain in the metabolite *name* (`ergosteryl palmitoleate`) rather than a parenthesised
configuration, which is the existing `name_lookup` convention. What is genuinely left is
sphingolipid entry (ceramide synthases, ceramidases, serine palmitoyltransferase), GPI
inositol acylation, and one putative esterase, under ten reactions.

**So the algorithm is:** for each reaction touching a configured lipid class, match the
substrate and product chain multisets, and pick each product's configuration from the list
allowed for its class. Where a class has two allowed configurations with the same multiset,
the match is ambiguous; the builder must **fail loudly and name the reaction** rather than
guess. The exceptions file exists to resolve exactly those cases, and it should stay near
empty.

As implemented in `slimer/slimer.py`, the match runs in three steps. All assignments of
configurations that balance are listed. For the same substrates, the products are kept that
keep chain positions best (a lyso lipid keeps the chain of position 1; a diacylglycerol made
from a triacylglycerol keeps positions 1 and 2). Then one expansion is kept per configuration
of the participant with the most chains (the `chains` column of `reactions.tsv`), again the
one with the fewest position changes; as many as `reactions.tsv` has rows for that
configuration are kept. Anything left over is ambiguous. For yeast-GEM this resolves 139 of the
148 pooled lipid reactions; the other 9 are in `exceptions.tsv`.

Two conventions the model already follows, which the builder needs to know:

- **Chain configurations are a curated list, not a cartesian product.** Every two-chain class
  in yeast-GEM has exactly 8 configurations, not the 16 that four chains would allow, and only
  one pair appears in both orderings. So the allowed combinations come from the config, and
  position assignment follows from them.
- **Lyso products lose the sn-2 chain.** All lyso classes in the model are `1-acyl…`, with one
  exception (`sn-2-acyl-1-lysophosphatidylinositol`, 2 species). Default to sn-2 removal,
  override in the exceptions file.

**`lipid_transport.tsv` disappears entirely.** A transport never changes chains, so it is the
purest case of the propagation rule; the generic transports already in the model expand 1:1.

## Pooled model biomass layout

```
r_2108  lipid pseudoreaction:  a PC[c] + b PE[c] + ... + e ergosterol[c] + ...  ->  lipid[c]   (mmol/gDW)
r_4041  biomass pseudoreaction:  ... + 1 lipid[c] + ...  ->  biomass
```

- This is the layout of yeast-GEM 8.0.2, the last release before SLIME, with the same ids
  `r_2108` and `s_1096`. It is also the pattern of every other biomass component in yeast-GEM
  (protein, carbohydrate, RNA, DNA, cofactor, ion: real metabolites in mmol, one component
  metabolite, consumed once by `r_4041`) and of `xLIPID` in iYali.
- Class metabolites carry R-group formulas, as in 8.0.2 (PC `C10H18NO8PR2`, TAG `C6H5O6R3`,
  fatty acid `CO2R`). The pooled acyl-CoA and fatty acid carry R as well, so acylation and
  lipase reactions are element-balanced; only the pooling reactions convert R into atoms.
- The fatty acid term is the pooled fatty acid in [c] (`s_0694`), made from the free fatty
  acids by the [c] fatty acid pool.
- Coefficients are the class abundances (g/gDW) divided by the mean species MW of the class.
  The mean species MW is the class formula without R, plus one mean R per acyl position, where
  the mean R is weighted by the molar chain ratio of `chain_abundance.tsv`; it is never stored.
  `slimer` writes the same abundances into `r_4063` in g/gDW.
- R-group formulas give no MW, so `sum_biomass` cannot count lipid mass from formulas.
  `yeastgem.config` and `yeastConfig.m` compute the mean species MW from the `lipids:` section
  and pass it to the biomass functions. This requires `raven_toolbox.biomass` and RAVEN's
  biomass functions to accept a MW per metabolite from the caller.
- **Ergosterol.** In the SLIME model, `r_4063` gives ergosterol (`s_0666`, a real metabolite
  in mmol) its g/gDW abundance, 0.026583, as the original SLIMEr does for every term. The model
  makes 10.5 mg ergosterol per gDW and counts 26.6 mg. `unslimer` carries the value over
  unchanged, so that the acceptance test compares like with like; a separate curation then
  converts it (0.0670 mmol/gDW, growth 0.082843 to 0.080326 in `develop`).

## Config

The config is part of yeast-GEM: a `lipids:` section in `data/yeastgem/config.yml`, plus TSV
files under `data/yeastgem/lipids/` that the section references. Until the config moves to
yeast-GEM, this repository uses the same folder layout. `python -m slimer.unslimer` writes all
of it from a SLIME model.

`unslimer` needs to know how the SLIME model names its parts: the ids of the pseudoreactions,
the excluded classes, the chain and fatty acid names, the classes found by name lookup, and the
reactions that merge. These are a profile, kept in a separate `lipid_conversion:` section of the
same `config.yml` (`slimer/profile.py`). `write_config` keeps that section when it regenerates
the `lipids:` section.

Structure and measured data are in separate files: structure is curated once per organism;
abundances change per strain, condition and dataset.

### `config.yml`, section `lipids:`

```yaml
lipids:
  tables: lipids/                  # TSV folder, relative to data/yeastgem/
  default_condition: REF           # column of the abundance files used by default
  pooled_biomass_rxn: r_2108       # mmol lipid pseudoreaction in the pooled model
  slime_layer:                     # ids slimer uses for the SLIME biomass layer
    backbone_rxn: r_4063
    chain_rxn: r_4065
    merge_rxn: r_2108
    backbone_exchange: r_4062
    chain_exchange: r_4064
    backbone_met: s_3746
    chain_met: s_3747
    lipid_met: s_1096
  chains:
    - label: "16:0"
      formula: C16H32O2
      chain_met: s_3740
      acyl_coa: [s_1302, s_1303, s_1305, s_2789, s_2847]
      fatty_acid: [s_1286, s_1288, s_1291, s_2836, s_2846, s_3271, s_3463]
    - ...                          # 16:1, 18:0, 18:1
  excluded_classes:
    - ceramide
    - ...                          # 10 classes, see "Excluded classes"
  pools:                           # referenced: pooled metabolites and pooling reactions
    acyl_coa:
      erm: {met: s_4419, rxn: r_4789}
      ...                          # lp, mm
    fatty_acid:
      c: {met: s_0694, rxn: r_4792}
      ...                          # ce, erm, lp, m, mm
```

- `chains[].label` is quoted, because YAML 1.1 readers parse `16:0` as a base-60 integer.
- `chains[].formula` is the formula of the free fatty acid in its neutral form. Molecular
  weights are computed from formulas, never configured.
- `chains[].code` (optional) overrides the chain code used in default ids; without it, `16:0`
  gives `160`.
- `acyl_coa` and `fatty_acid` list the metabolites of the chain in every compartment.
- `pools` lists, per compartment, the pooled acyl-CoA or fatty acid metabolite and the
  reversible reaction that converts the chain-specific metabolites into it at the molar chain
  ratio of `chain_abundance.tsv`. Free fatty acids stay chain-specific in the pooled model,
  because metabolism outside the lipid classes (exchange, transport, beta-oxidation, activation)
  uses them; lipases release the pooled fatty acid of their compartment. In [c] the pooled
  fatty acid is `s_0694`, the fatty acid term of the lipid pseudoreaction.
- A compartment that lacks a chain-specific metabolite for some chains gets a pool of the
  remaining chains, at their ratio renormalised to 1. In yeast-GEM this applies to acyl-CoA in
  [mm] (16:1, 18:1), fatty acid in [mm] (16:0, 18:0) and fatty acid in [m] (18:1).

### `lipids/classes.tsv`: one row per lipid class

| column | meaning |
|---|---|
| `class` | class name, e.g. `phosphatidylcholine` |
| `positions` | number of acyl positions; 0 for a lipid without chains, e.g. ergosterol |
| `name_style` | how species names are built: `positional` (`(1-16:0, 2-18:1)`), `single` (`(18:1)`), `lookup` (the name identifies the chain through the fatty acid name, e.g. `ergosteryl oleate`; `species.tsv` gives every name), or `metabolite` (the species are metabolites of the pooled model, e.g. the free fatty acids) |
| `formula` | R-group formula of the class metabolite, e.g. `C10H18NO8PR2` |
| `split_comp` | compartment of the SLIME split reactions; empty means none |
| `backbone_met` | *referenced*: the class metabolite in `split_comp`, which `slimer` turns into the backbone pseudo-metabolite |
| `backbone_formula` | formula of that backbone pseudo-metabolite in the SLIME model |
| `transport_rxn` | *referenced*: transport from `backbone_met` to `biomass_met`, when they differ |
| `biomass_met` | *referenced*: class metabolite in the lipid pseudoreaction; empty if the class is not in biomass |

30 rows for yeast-GEM: 29 classes with chains and ergosterol. Seven classes have a SLIME
layer: PI, PS, PC, PE, TAG, ergosterol ester and fatty acid.

### `lipids/species.tsv`: one row per species

One row per class, compartment and chain configuration (700 rows for yeast-GEM). This is also
the list of allowed chain configurations.

| column | meaning |
|---|---|
| `class` | lipid class, as in `classes.tsv` |
| `comp` | compartment |
| `chains` | chain labels in positional order, e.g. `16:0;18:1`; an empty label marks an unoccupied position, e.g. `16:0;18:1;;16:1` for a monolysocardiolipin |
| `parent_met` | *referenced*: the class metabolite in the pooled model |
| `met_id` | *created*: species id; empty means the default id. For `name_style` `metabolite` the id is *referenced* |
| `name` | species name; empty means the name built from class and chains |
| `formula` | species formula; empty means the class formula with each R replaced by its chain |
| `split_rxn_id` | *created*: id of the SLIME split reaction; empty when the class has no SLIME layer |

### `lipids/reactions.tsv`: one row per chain-specific reaction

`unslimer` writes a row for every chain-specific reaction of the published model (1504 rows
for yeast-GEM), including the reaction whose id the merged reaction keeps.

| column | meaning |
|---|---|
| `parent_rxn` | *referenced*: the reaction in the pooled model |
| `chains` | chain configuration that selects this expansion: that of its species with the most chains; two configurations are separated by `\|` |
| `rxn_id` | *created*: reaction id; equal to `parent_rxn` for the expansion that keeps the parent id |
| `name` | reaction name |
| `gpr` | gene association, when it differs from the parent |
| `note` | the `note` field, when it differs from the parent |

### `lipids/unexpanded.tsv`: class metabolites without species

| column | meaning |
|---|---|
| `class` | lipid class |
| `comp` | compartment |
| `met` | *referenced*: the class metabolite in the pooled model |

A class metabolite in a compartment where the class has no species (yeast-GEM: diglyceride and
phosphatidylethanolamine in [er]) is used by reactions outside the lipid layer, for example GPI
anchor assembly. `slimer` does not expand those reactions and turns the metabolite into the
backbone of its class (name `<class> backbone`, formula `backbone_formula` of the class).

### `lipids/exceptions.tsv`: reactions the expander cannot resolve

| column | meaning |
|---|---|
| `parent_rxn` | *referenced*: the reaction in the pooled model |
| `action` | `skip` (do not expand) or `map` |
| `mapping` | for `map`: `<metabolite id>=<chains>` pairs separated by commas, one per lipid class metabolite and pooled acyl-CoA or fatty acid of the reaction, e.g. `s_1346=16:0;18:1,s_4419=18:1`; participants that are not named follow from chain balance |

One `map` row is one expanded reaction; a reaction with several rows is expanded into exactly
those. `unslimer` writes the rows by expanding its pooled model with `slimer` and comparing the
result with the input: a reaction gets rows for all its input expansions when `slimer` fails on
it (ambiguity or unbalanced chains) or expands it into other configurations than the input.
For yeast-GEM 9.1.x that is 9 reactions and 400 rows: the cardiolipin synthase and
phospholipase, the MLCL:PC acyltransferase, the PC and PE diacylglycerol acyltransferases,
lysoPI and lysoPE acyltransferase, and the sterol acyltransferase pair `r_0127` and `r_0132`.
The published model contains a hand-picked subset of the combinations of chains for these
reactions, which no rule can derive.

### Measured data: `lipids/class_abundance.tsv` and `lipids/chain_abundance.tsv`

One row per class or chain, one column per condition, values in g/gDW, in the layout of
`data/lipidData_Lahtvee2017.csv` and `data/chainData_Lahtvee2017.csv`. A new dataset adds
columns. Both files name classes and chains only, so the same data apply to the pooled and the
SLIME model.

The ergosterol value is 0.010544 g/gDW: the mass that the `r_4063` coefficient of 9.1.x
(0.026583 mmol/gDW) makes. With this value both models migrate unchanged. The correction is
the measured 0.026583 g/gDW in this cell; it changes both models (growth -3.0%).

### Excluded classes

Classes in `excluded_classes` are not collapsed, pooled or expanded: their species and
reactions stay as they are in the pooled model. For yeast-GEM these are:

- the sphingolipids and the long-chain bases and their phosphates. In 9.1.x their 44 SLIME
  reactions carry no flux, their cytoplasmic backbones (`s_3722` to `s_3725`, `s_3727`,
  `s_3729`) have no consuming reaction, and sphingolipids are not in biomass. The sphingolipid
  layer needs curation first; this is recorded in yeast-GEM issue #289.
- the esters of episterol, fecosterol, lanosterol and zymosterol (18 species, 28 reactions).
  They are not part of the SLIME layer and not in biomass. Their acyltransferases use the
  chain-specific acyl-CoA, which the pooled model also contains.

The acceptance test reports these differences as expected:

- the SLIME layer of the excluded classes, and the C24:0 and C26:0 chain metabolites;
- the SLIME layer of PA, DAG, sn-2-acyl lyso-PI, PG and CL: 72 split reactions, the
  transports `r_4057` to `r_4061` and 10 backbone metabolites. The [c] backbones have no
  consuming reaction, so none of it carries flux in 9.1.x. `slimer` builds a SLIME layer only
  for classes with a `biomass_met`.

### Formula rule

Every class has one R-group formula: for all 700 species, replacing the alkyl part
C(n-1)H(2n-1-2d) of each chain n:d by R gives the class formula, in every compartment. The
`formula` column of `species.tsv` is therefore empty for yeast-GEM.

### Merges the chain annotation does not explain

- CL phospholipase (1-position) and (3-position) become one reaction, `CL phospholipase,
  mitochondrial membrane`, because both monolysocardiolipin forms collapse into one class
  metabolite. `reactions.tsv` keeps both names.
- `r_0127` (oleoyl, irreversible) and `r_0132` (palmitoleoyl, reversible), the
  acyl-CoA:sterol acyltransferases of ergosterol, have identical stoichiometry in the pooled
  model and different bounds. `unslimer` leaves them unmerged and reports them, so the pooled
  model has one duplicate reaction pair that the conversion creates; see "Still open".

## Functions

```
unslimer(model, profile)                        -> pooled model, config
slimer(model, config, condition)                -> SLIME model
```

`unslimer`:

1. Collapses chain-specific species onto their class metabolites, and adds the acyl-CoA and
   fatty acid pools of the compartments where lipid reactions use them.
2. Merges the reactions that become identical (see "Merge specification").
3. Replaces the SLIME biomass layer (`r_4063`, `r_4065`, the merge reaction) with the mmol
   lipid pseudoreaction `r_2108` (see "Pooled model biomass layout").
4. Writes the config: structure files from the model, abundance files from `r_4063` and
   `r_4065`, and `lipids/exceptions.tsv` by expanding the pooled model again and comparing the
   result with the input.

`slimer`:

1. Refuses to run if the model already contains an id the config would create.
2. Removes the artefacts of the pooled model: the acyl-CoA pools and their pooling and drain reactions.
3. Expands every reaction that touches a configured lipid class, adds the species and the
   SLIME split reactions, adds `r_4063` and `r_4065`, and rewrites `r_2108` as the reaction
   that merges lipid backbone and lipid chain into lipid.
4. Writes the abundances for `condition` into `r_4063` and `r_4065`.

A new lipidomics dataset is a new column in the abundance files. It needs no change to the pooled
model and no rerun of `unslimer`.
`slimer/composition.py` writes such a column into a pooled model (the pooling reactions and
`r_2108`) without a rerun of `unslimer`.

## Acceptance tests

On the published SLIME model `published` (yeast-GEM 9.1.x):

```
diff_models(slimer(unslimer(published), config), published)  ->  no differences
```

`diff_models` is `raven_toolbox.comparison.diff_models`, which already backs the round-trip
gate in yeast-GEM's CI. A difference means the config is missing information, and the fix
goes into `unslimer`. Plus, on the SLIME model:

- growth within a stated tolerance of the pooled model;
- chain distribution pinned to the configured FAME profile (FVA width at optimum);
- no chain-mass generation: total `r_4065` inflow is bounded at fixed growth.

## Migration

The step from yeast-GEM 9.1.x to the first pooled version is one `unslimer` run on the
released model. It writes the pooled model and the initial config, so the config rows do not have
to be typed. For a new organism the config is written by hand, with the rhto-GEM and
lista-GEM configs as examples.

## What shipping v10 as a pooled model costs

Relative to yeast-GEM `develop` (4105 reactions, 2749 metabolites), the pooled model has 2557
reactions and 2114 metabolites. Growth is 0.082834 against 0.082843 in the SLIME model. Scripts
that reference a species id such as `s_3545`, a SLIME reaction id, or the id of a merged
reaction, will break. Reaction ids for the rest of metabolism are unaffected. Anyone needing
the old shape runs `slimer` and gets a SLIME model back with the 9.1.x ids of all species and
SLIME reactions.

## Resolved

1. **Duplicate reactions in the pooled model: merge, unioning GPRs.**
2. **The pooled model collapses the backbone into the class metabolite**: no separate backbone
   metabolites in the pooled model. Biomass uses the mmol layout in "Pooled model biomass
   layout".
3. **Sphingolipids and long-chain bases are excluded** from the config until curated; see
   "Excluded classes" and yeast-GEM issue #289.
4. **Config lives in this repo first, moving into `data/yeastgem/` of yeast-GEM once stable.**
5. **Ambiguity gets a switch**: `--strict` fails and names the reaction, `--first-match`
   takes the first allowed configuration. Strict is the default.
6. **`unslimer` generates `lipids/exceptions.tsv`** by diffing its own expansion against the
   published model, so exceptions are discovered rather than hunted for.

### Merge specification

Measured on yeast-GEM `develop`: the 1511 reactions that touch a collapsed species or a pooled
metabolite merge into 155.

- **Group key:** identical stoichiometry plus identical bounds.
- **Surviving id:** the lowest-sorted id in the group, so the result does not depend on
  iteration order.
- **Name:** strip the chain annotation, and replace the name of a `lookup` species by its
  class name. Names that still differ fail the merge, unless `unslimer` lists the merged name
  for that set of names (for yeast-GEM: the CL phospholipases).
- **GPR:** union with `or`; 6 groups contain distinct GPRs.
- **Confidence score:** must agree within a group, or the merge fails.
- **Notes:** the surviving reaction keeps its own; `reactions.tsv` keeps the others.

## Still open

- `r_0127` and `r_0132` (acyl-CoA:sterol acyltransferase, ergosterol, ER membrane) are a
  duplicate pair in the pooled model, because their bounds differ. Of the 10 sterol
  acyltransferases in 9.1.x, 8 are reversible; `r_0127` and `r_0129` are not. Resolving this
  is a curation of their reversibility.
- Does the SLIME model ship as a release artefact built in CI, so no user ever runs a converter?
