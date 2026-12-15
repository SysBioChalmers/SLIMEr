# slimer v2 — design

Status: draft for review. Targets **yeast-GEM 9.1.2** (`develop`, built against raven-toolbox 3.0.0b and RAVEN `develop3`). Supersedes the ad-hoc
`unslimer.py` / `reslimer.py` pair, which was built to convert one model once and does not
survive repeated use.

The lipid layer is identical in 9.1.0, 9.1.1 and `develop` — 186 SLIME reactions, identical `r_4063`
and `r_4065` coefficients, C24:0 and C26:0 still dead ends — so every measurement in this
document holds for the current release.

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
  PC-producing reactions in C-mode will fail an existing test. That makes it a release
  blocker, not a deferral.
- **`set_composition` overlaps `raven_toolbox.biomass`**, which already has `BiomassConfig`,
  `BiomassComponent`, `sum_biomass` and `rescale_pseudoreaction`. Whatever we build should be
  a lipid-aware configuration of that engine rather than a parallel one.
- **A MATLAB counterpart is not a third implementation.** The established pattern is generic
  code upstream in raven-toolbox (Python) and RAVEN `develop3` (MATLAB), with yeast-GEM
  depending on both. Earlier advice in review to "drop the MATLAB port" should be read as:
  do not maintain an independent implementation *in this repo*.

**Biomass coupling.** yeast-GEM `develop` (the 9.1.2 line) reads its biomass layout from
`data/yeastgem/config.yml`. The `lipid_backbone` component lists the lipid chain pseudoreaction
under `scale_with`, so `raven_toolbox.biomass.scale_biomass` and `rescale_pseudoreaction` scale
both pseudoreactions together and `yeastgem/biomass.py` no longer special-cases them. A C-mode
model has neither `r_4063` nor `r_4065`, so a lipid component configured for the D-mode
layout does not apply to it; a C-mode `config.yml` has to name the class terms of `r_4041`
instead. `set_composition` has to cover both layouts.

## Decisions taken

| # | question | decision |
|---|---|---|
| 1 | Is D derived or editable? | **Derived.** Regenerate, never merge edits back. |
| 2 | Embedded species or additive layer? | **Embedded**, with the reaction expansion *derived* from chain balance rather than configured. |
| 3 | Canonical yeast-GEM ids in the output? | Not required — ships as **version 10**. |
| 4 | What happens to the acyl-CoA pool? | **Deleted** in D-mode; it is a C-mode artefact. |
| 5 | Scope of `unslimer` | Only models this toolchain produced. |
| 6 | Equality test | id set + stoichiometry hash, 9 significant figures. |
| 7 | Compartments | **Per-compartment**, as the templates already express. |

## The architecture: strip and build, in both directions

The failure mode of the current pair is that both functions *transform in place*. Every
transformation has to be inverted exactly, and anything they touch outside their own
namespace — the biomass reaction, the acyl pool, the acylation reactions — is a place where
the inverse can drift. Three round trips reduced the model to an infeasible stub.

v2 does not transform. Both directions are:

```
strip everything in the reserved namespace  ->  chain-agnostic core
build the lipid network from the config     ->  C-mode or D-mode artefact
```

`slimer(model, config)` and `unslimer(model, config)` differ only in which mode they build.
Reproducibility is then structural rather than a property to be tested for: any sequence of
`slimer` and `unslimer` calls passes through the same core and rebuilds from the same config,
so `slimer(unslimer(slimer(C)))` is byte-identical to `slimer(C)` by construction.

The consequence is that **`unslimer` needs the config too.** The reserved-namespace suffix
tells it what to delete; it cannot tell it what the deleted objects displaced. Given the
config is one small directory that ships with the model, this is a good trade for making the
round trip correct by construction rather than by careful inversion.

### C-mode and D-mode from one template set

The two modes are the same templates evaluated over different chain sets:

- **D-mode** evaluates each template once per chain combination listed for it, producing
  chain-specific species, the SLIME reactions that split them, and `r_4063` / `r_4065` /
  `r_2108`.
- **C-mode** evaluates each template exactly once with a single pooled pseudo-chain: the
  species name loses its `(1-CHAIN1, 2-CHAIN2)` suffix, `CHAINn_COA` resolves to the pooled
  `acyl-CoA` metabolite rather than a specific acyl-CoA, and `CHAINn_ATE` to generic
  `fatty acid`. The pooling reactions themselves are generated from the chain abundances.

So the acyl pool is not something `slimer` deletes and `unslimer` reconstructs — it is simply
what C-mode emits and D-mode does not.

## Reserved namespace and id policy

- Marker lives in **metabolite and reaction ids only, never in names**. `phosphatidylcholine
  backbone_slm` reads badly in a model; `s_1346` staying `phosphatidylcholine backbone` while
  its id carries the marker does not.
- Prefix `slm_`, not a suffix — the whole lipid layer then sorts together in any id-ordered
  listing, which matters when reading a 4000-reaction model.
- **The config assigns ids where it can.** A template row may name the id to use, so the
  generated model can carry stable, meaningful ids (including yeast-GEM's originals where we
  want them). The `slm_` namespace is the deterministic fallback for anything unnamed:
  `slm_<class-slug>_<chain-config>_<comp>`, never a counter, so ids never depend on
  iteration order.
- Both functions **refuse to run** if the input already contains `slm_` ids that the config
  does not account for.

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

Of the remainder, the sterol-ester acyltransferases and hydrolases balance too — they encode
the chain in the metabolite *name* (`ergosteryl palmitoleate`) rather than a parenthesised
configuration, which is the existing `name_lookup` convention. What is genuinely left is
sphingolipid entry (ceramide synthases, ceramidases, serine palmitoyltransferase), GPI
inositol acylation, and one putative esterase — under ten reactions.

**So the algorithm is:** for each reaction touching a configured lipid class, match the
substrate and product chain multisets, and pick each product's configuration from the list
allowed for its class. Where a class has two allowed configurations with the same multiset,
the match is ambiguous — the builder must **fail loudly and name the reaction** rather than
guess. The exceptions file exists to resolve exactly those cases, and it should stay near
empty.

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

## Config

Structure and measured data are separate, because they change on completely different
timescales. Structure is curated once per organism; abundances change per strain, per
condition, per paper.

### Structure — changes rarely

**`lipid_classes.tsv`** — one row per lipid class:

| column | meaning |
|---|---|
| `class` | `phosphatidylcholine` |
| `backbone_met` | id of the backbone metabolite, e.g. `s_1346` |
| `backbone_formula` | pseudo-formula of the backbone |
| `formula_offset` | per-class correction, see below |
| `n_positions` | how many acyl positions the class carries |
| `comps` | compartments this class exists in |
| `chains` | the allowed chain combinations, one per column — this *is* the species list |

**`lipid_chains.tsv`** — one row per acyl chain:

| column | meaning |
|---|---|
| `label` | `16:0`, `18:1`, … |
| `formula` | chain formula as a free fatty acid, e.g. `C16H32O2` |
| `coa_met` | the model's acyl-CoA metabolite name, e.g. `palmitoyl-CoA` |
| `fa_met` | the free fatty acid name, e.g. `palmitate` |

Molecular weights are computed from formulas, never configured.

**`lipid_exceptions.tsv`** — optional, one row per reaction the expander cannot resolve:
reaction id, and either an explicit chain mapping or `skip`. Also carries explicit formulas
for the species whose formula rule does not hold. Expected to be short; for yeast-GEM, the
sphingolipid entry reactions and their species.

**Formula offset.** Species formula is backbone + Σ chains for 138 of yeast-GEM's 186 SLIME
species. The rest need one constant per class: PC `+O`, fatty acid `−H`, sn-2-acyl-lyso-PI
`+H6`. The four sphingolipid classes are the exception — their offset varies *within* the
class, because the long-chain base is hydroxylated independently of the acyl chain, so those
species carry explicit formulas in `lipid_exceptions.tsv`.

### Measured data — changes often, applies to either mode

Mirrors the per-condition layout already in `data/lipidData_Lahtvee2017.csv` and
`data/chainData_Lahtvee2017.csv`: one row per component, one column per condition.

**`lipid_abundance.tsv`** — class abundances, g/gDW, one column per condition.
**`chain_abundance.tsv`** — chain (FAME) abundances, g/gDW, one column per condition.

Neither file knows anything about model structure beyond the class or chain name, so the same
dataset applies to a C-mode or a D-mode model unchanged. That is the point of separating them:
refitting a model to a new lipidomics dataset should never touch the structure files, and
should not require regenerating anything.

## Functions

```
slimer(model, structure)                        -> D-mode model
unslimer(model, structure)                      -> C-mode model
set_composition(model, abundances, condition)   -> same model, new lipid numbers
```

Equality is `raven_toolbox.comparison.diff_models`, not a hash of our own.

Both conversion functions:

1. Refuse to run on an input with unaccounted `slm_` ids.
2. Strip every reserved-namespace metabolite and reaction, leaving the chain-agnostic core.
3. Rebuild the lipid network in the requested mode from the structure config.
4. Report the resulting `model_hash`.

Neither reads a number off the model, so `x/mw*mw` round-trip drift never arises.

`set_composition` is the third function and the reason abundances are separate files. It
detects which mode the model is in and writes the numbers accordingly — `r_4063` and `r_4065`
in D-mode, the biomass class terms and the pooling ratios in C-mode — and touches nothing
else. This is the same split as `changeLipidComp.m` / `changeChainComp.m` in the original
SLIMEr, and it means swapping in a new lipidomics dataset is one call against whichever model
you already have, with no regeneration.

## Acceptance tests

```
hash(unslimer(slimer(C)))          == hash(C)
hash(slimer(unslimer(slimer(C))))  == hash(slimer(C))
```

Implemented with `raven_toolbox.comparison.diff_models`, which already backs the round-trip
gate in yeast-GEM's CI. Plus, on the D-mode model:

- growth within a stated tolerance of the C-mode model;
- chain distribution pinned to the configured FAME profile (FVA width at optimum);
- no chain-mass generation: total `r_4065` inflow is bounded at fixed growth.

## Migration

`unslimer` no longer converts a foreign SLIME model, so the yeast-GEM 9.1.0 → v10 step is a
**separate one-off tool**, `import_slime`. It takes the published model and emits both the
C-mode model and the initial config, which is how the ~90 config rows get written without
anyone typing them. Hand-authoring is only for a new organism, and there the existing
rhto-GEM/lista-GEM configs are the worked examples.

## What shipping v10 as C costs

Worth stating plainly, since it is the visible consequence for users: relative to 9.1.0, the
C-mode model drops 642 chain-specific metabolites and 186 SLIME reactions (2748 → 2160 mets,
4102 → 3920 reactions in the current prototype). Scripts that reference a species id such as
`s_3545`, or a SLIME reaction id, will break. Reaction ids for the rest of metabolism are
unaffected. Anyone needing the old shape runs `slimer` and gets a D model back — structurally
similar to 9.1.0, though not id-identical.

## Resolved

1. **Duplicate reactions in C-mode — merge, unioning GPRs.**
2. **C-mode collapses the backbone into the class metabolite** — no separate backbone
   metabolites in C-mode. See the caveat below.
3. **Sphingolipids** — not fixed here; raised as a yeast-GEM issue for curation.
4. **Config lives in this repo first, moving into `yeast-GEM/data/` once stable.**
5. **Ambiguity gets a switch** — `--strict` fails and names the reaction, `--first-match`
   takes the first allowed configuration. Strict is the default.
6. **The importer generates `lipid_exceptions.tsv`** by diffing its own expansion against the
   published model, so exceptions are discovered rather than hunted for.

### Merge specification

Measured on the C model built from 9.1.1: **144 duplicate groups covering 1272 reactions.**
Merging takes C-mode from 3923 to **2651 reactions** — a third of the model, far more than the
16 PC producers first noticed.

- **Group key:** identical stoichiometry plus identical bounds.
- **Surviving id:** the lowest-sorted id in the group, so the result does not depend on
  iteration order.
- **Name:** strip the chain annotation. 142 of the 144 groups have names that agree exactly
  once stripped, which is the check that the merge is sound.
- **GPR:** union with `or`. Only 7 groups actually contain distinct GPRs, so this is nearly a
  no-op — but it has to be done, or gene associations are silently lost.
- **Do not merge a group whose stripped names still differ** — fail and report it.

Two groups fail that last test, and both are sphingolipid reactions: `inositolphosphotransferase`
over MIPC-A / MIPC-B / MIPC-B′, and `IPC synthase` over ceramide-1 / ceramide-2 / ceramide-2′.
They are genuinely different reactions that became identical only because collapsing the
chain-specific species also erased the distinction between those sphingolipid subtypes. That is
an over-collapse, not a duplicate, and it belongs in the sphingolipid issue (3).

Separately: **1434 reactions in the current C model still carry a chain configuration in their
name** while their metabolites are generic. Stripping names during the merge fixes this.

### Caveat on decision 2

Collapsing the backbone into the class metabolite pulls against the "unified biomass
structure" proposed in review — the one that gives C-mode the same `r_4063` / `r_4065` /
`r_2108` layout as D-mode and thereby deletes the g→mmol conversion and
`biomass_class_mw.tsv`. With the backbone collapsed, biomass consumes the class metabolite in
mmol, so the conversion stays, and the two abundance files stay coupled through the mean
species MW.

A middle option exists: collapse the *metabolite* but keep a per-class drain
(`PC[c] -> 0.7511 lipid_backbone[c]`), which is the pattern the name-lookup classes already
use (`oleate -> 0.28146 fatty acid backbone`). Biomass then works in grams, the conversion
disappears, and no per-class backbone metabolite is introduced. Undecided.

## Still open

- Does D ship as a release artefact built in CI, so no user ever runs a converter?
- Unified biomass structure, per the caveat above.
