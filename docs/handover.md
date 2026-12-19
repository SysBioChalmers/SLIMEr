# slimer v2: handover

Status as of 2026-12-17, branch `feat/slimer-enable-disable-64ca49`.

slimer v2 converts yeast-GEM between two lipid formulations. The *pooled model* has one
metabolite per lipid class and is the format in which yeast-GEM is developed. The *SLIME
model* has chain-specific lipid species and SLIME reactions; it is derived from the pooled
model and a lipid config. The design, all decisions taken and the config format are in
[`slimer-v2-design.md`](slimer-v2-design.md). This document gives the state of the work and
the steps that remain.

## Status

| part | state |
|---|---|
| Design and config format | Written down in `slimer-v2-design.md`, decisions 1 to 16. |
| `unslimer` (SLIME model to pooled model and config) | Implemented in Python in `slimer/unslimer.py`. |
| Config for yeast-GEM | Generated from yeast-GEM `develop` into `data/yeastgem/`, with `exceptions.tsv` (400 rows) and `unexpanded.tsv`. |
| `lipids/exceptions.tsv` | Written by `unslimer`: 9 pooled reactions that the expansion rules do not resolve, listed with the configuration of every published expansion. |
| `slimer` (pooled model and config to SLIME model) | Implemented in `slimer/slimer.py`. |
| Acceptance test `slimer(unslimer(published))` against `published` | Passes in `tests/test_slimer.py` with the expected differences; see "Acceptance test" below. |
| Lipid composition of the pooled model | `slimer/composition.py`: writes the pooling reactions and `r_2108` for a condition. |
| MATLAB implementation | Not started for v2. |
| Move of the engine to raven-toolbox and RAVEN | Not started. |

The pooled model that `unslimer` makes from yeast-GEM `develop` (commit 7c5b184) has 2557
reactions and 2114 metabolites, against 4105 and 2749 in the SLIME model. Growth on the
default medium is 0.082834 in the pooled model and 0.082843 in the SLIME model.

## Repository layout

| path | content |
|---|---|
| `slimer/` | The v2 package: `formula.py` (formulas with R groups, molar masses), `lipids.py` (classes, chains, species, their names), `config.py` (reading and writing the config), `unslimer.py` (SLIME to pooled), `slimer.py` (pooled to SLIME), `composition.py` (lipid composition of a pooled model). |
| `tests/test_slimer.py` | Unit tests, and tests on a yeast-GEM model when `SLIMER_TEST_MODEL` is set. |
| `data/yeastgem/` | The generated config: `config.yml` with the `lipids:` section, and `lipids/*.tsv`. |
| `docs/slimer-v2-design.md` | Design record. |
| `docs/lipid-formulation-survey-2020-2026.md` | Survey of lipid formulations in published models (categories A to E). |
| `models/*.m`, `data/*.csv`, `simulations/` | The original 2018 SLIMEr pipeline and data. These have not been run with RAVEN 3.0.0b3. |

## Running

Requirements: Python (tested with 3.14), raven-toolbox 3.0.0b3, cobrapy, ruamel.yaml and pytest.
Check that Python imports raven-toolbox 3.0.0b3 and not a development checkout:

```powershell
python -c "import raven_toolbox; print(raven_toolbox.__version__, raven_toolbox.__file__)"
```

Convert a SLIME model in YAML format; the command writes the pooled model, `config.yml` and
the `lipids/` tables beside it:

```powershell
python -m slimer.unslimer path\to\yeast-GEM.yml models\yeast-GEM-pooled.yml data\yeastgem\config.yml
```

The command prints what it changed and every point that needs attention (pools with fewer
chains than configured, reactions left unmerged). An existing `config.yml` keeps its other
sections.

Build the SLIME model from a pooled model and the config (`--condition=<column>` picks the
abundance column; `--first-match` takes the first configuration where the expansion is
ambiguous instead of stopping):

```powershell
python -m slimer.slimer models\yeast-GEM-pooled.yml models\yeast-GEM-slime.yml data\yeastgem\config.yml
```

Write the lipid composition of a condition (a column of `class_abundance.tsv` and
`chain_abundance.tsv`) into a pooled model; the pooling reactions and `r_2108` are rewritten:

```powershell
python -m slimer.composition models\yeast-GEM-pooled.yml data\yeastgem\config.yml NEW models\yeast-GEM-pooled-new.yml
```

A SLIME model needs no such step: `slimer` takes the condition directly. The chain masses of a
condition must stay consistent with the class abundances, because the SLIME model counts chain
mass in both pseudoreactions; a profile with a different total chain mass gives zero growth in
the SLIME model, while the pooled model still grows.

Run the tests; the tests on a model need a yeast-GEM SLIME model in YAML format:

```powershell
$env:SLIMER_TEST_MODEL = "C:\Work\GitHub\yeast-GEM\model\yeast-GEM.yml"; python -m pytest tests -q
```

The tests check that the pooled model has no chain-specific lipids outside the excluded
classes, that all its ids are numeric, that growth agrees with the SLIME model within 0.1%,
that created and referenced ids in the config are absent from or present in the pooled model,
and that the config reads back unchanged.

## Acceptance test

`diff_models(slimer(unslimer(published)), published)` reports only these differences, all
checked in `test_slimer_reproduces_published_model`:

- 127 reactions and 24 metabolites that exist only in the published model: the SLIME layer of
  the excluded classes (116 split reactions) and the transports of backbones off the biomass
  path (11), with their backbone and chain metabolites. This is the list in the design doc,
  section "Excluded classes".
- The backbone coefficient of four phosphatidylcholine split reactions (`r_3990`, `r_3991`,
  `r_3994`, `r_3995`: species with 18:0 or 18:1 at position 1 and 16:1 or 18:1 at position 2)
  is 0.016 below the mass of the species formula in the published model; `slimer` writes the
  mass of the formula. This looks like a data error in yeast-GEM and not in the converter. It is not
  yet checked against yeast-GEM's issues.

Growth of the rebuilt model agrees with the published model within 0.1%.

## Prototype converters

The prototype converters of August 2026 (`unslimer/` with Python and MATLAB versions, the files in
`registry/`, and `models/yeast-GEM-restrictive.yml` and `models/yeast-GEM-reslimed.yml`) were
removed after the acceptance test passed. Commit `67c7f01` is the last that has them. The MATLAB
versions were the only MATLAB converters; v2 has none yet, because the design puts that code
upstream in RAVEN.

## Decisions on moving the engine upstream (2026-12-17)

- `unslimer` moves upstream together with `slimer`, composition and the config schema, into a
  `lipids` subpackage of raven-toolbox, with a MATLAB port in RAVEN. Its yeast-GEM defaults
  are now a profile (`slimer/profile.py`), stored in the `lipid_conversion:` section of
  `data/yeastgem/config.yml` and passed to `unslimer`.
- Modern atomic masses are used everywhere, in raven-toolbox and RAVEN alike. The lipid
  coefficients of yeast-GEM then shift by about 1e-4 relative, and the published SLIME model
  is regenerated in a version bump. The acceptance test compares to a SLIME model built with
  the same masses, or with a looser tolerance; this is not decided. `slimer/formula.py` keeps
  the legacy table until the move.
- Molar masses of metabolites with R-group formulas reach the biomass functions through an
  optional per-metabolite mapping (metabolite id to molar mass) in `BiomassConfig` and in the
  RAVEN biomass config struct. `slimer` supplies the mean species masses.
- Targets: `develop` in both raven-toolbox and RAVEN (there is no `develop3` branch).
- Not decided: where the raven-toolbox checkout lives. Work there goes in its own worktree per
  branch; nothing is pushed and no pull request is opened without asking.

## Next steps

1. **Upstream.** Move the engine to raven-toolbox and RAVEN `develop`; yeast-GEM keeps the
   config. `raven_toolbox.biomass` and the RAVEN biomass functions need to accept a molar mass
   per metabolite, because R-group formulas have no molar mass.
2. **yeast-GEM.** A test that checks each model version against the config (created ids
   absent, referenced ids present), and the migration of `develop` to the pooled model once
   9.1.2 is released.

## Open curation items

These concern yeast-GEM and are independent of the converter:

- **Ergosterol in `r_4063`.** The coefficient 0.026583 is the measured 0.013991 g/gDW times the
  scaling factor 1.9 of the lipid classes, entered as mmol on a metabolite without chains.
  `lipids/class_abundance.tsv` holds the measured value 0.013990808 g/gDW (reference condition of
  the lipid data), so the pooled lipid reaction has 0.0353 mmol/gDW ergosterol (growth -0.7 %).
  The scaling code multiplies every reactant of the backbone reaction by the factor, ergosterol
  included, although ergosterol has no chains and cannot influence the fit; the paper converts the
  measured mg/gDW of ergosterol directly to mmol/gDW. The published SLIME model keeps the scaled
  gram value as mmol; the SLIME layout builds ergosterol as a class without chains and without a
  backbone, and the pooled model is the main one. Reported in yeast-GEM issue #289.
- **Sterol acyltransferases.** `r_0127` and `r_0132` are reversible in the curated model, so they
  merge into one pooled reaction; the profile names the merged reaction in `merge_names`. The
  config of this directory matches the curated model, in which `r_0127` and `r_0129` are
  reversible, and fails the id test on the earlier release.
- **Sphingolipids and long-chain bases.** Excluded from the config until their layer is
  curated. Reported in yeast-GEM issue #289.
- **GPI anchor assembly.** `r_0520` and `r_0523` use phosphatidylethanolamine [er] (`s_1352`),
  which no reaction produces, so both carry no flux in either model.

## References

- yeast-GEM issue #289, "feat: have SLIMEr as option", with comments on the exclusion of
  sphingolipids and long-chain bases and on the ergosterol coefficient:
  <https://github.com/SysBioChalmers/yeast-GEM/issues/289>
- raven-toolbox: <https://github.com/CompMetEng/raven-toolbox>
- RAVEN: <https://github.com/CompMetEng/RAVEN>
