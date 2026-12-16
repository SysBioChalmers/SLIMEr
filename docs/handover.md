# slimer v2: handover

Status as of 2026-12-16, branch `feat/slimer-enable-disable-64ca49`.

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
| Config for yeast-GEM | Generated from yeast-GEM `develop` into `data/yeastgem/`. |
| `lipids/exceptions.tsv` | Header only. It is filled by expanding the pooled model, which needs `slimer`. |
| `slimer` (pooled model and config to SLIME model) | Not started. |
| Acceptance test `slimer(unslimer(published))` against `published` | Not started; needs `slimer`. |
| MATLAB implementation | Not started for v2. |
| Move of the engine to raven-toolbox and RAVEN | Not started. |

The pooled model that `unslimer` makes from yeast-GEM `develop` (commit 7c5b184) has 2557
reactions and 2114 metabolites, against 4105 and 2749 in the SLIME model. Growth on the
default medium is 0.082834 in the pooled model and 0.082843 in the SLIME model.

## Repository layout

| path | content |
|---|---|
| `slimer/` | The v2 package: `formula.py` (formulas with R groups, molar masses), `lipids.py` (classes, chains, species, their names), `config.py` (reading and writing the config), `unslimer.py` (the conversion). |
| `tests/test_slimer.py` | Unit tests, and tests on a yeast-GEM model when `SLIMER_TEST_MODEL` is set. |
| `data/yeastgem/` | The generated config: `config.yml` with the `lipids:` section, and `lipids/*.tsv`. |
| `docs/slimer-v2-design.md` | Design record. |
| `docs/lipid-formulation-survey-2020-2026.md` | Survey of lipid formulations in published models (categories A to E). |
| `unslimer/`, `registry/` | The prototype converters of August 2026 and the files they write. `slimer/` replaces them; they are kept until `slimer` passes the acceptance test. |
| `models/yeast-GEM-restrictive.yml`, `models/yeast-GEM-reslimed.yml` | Output of the prototype converters, not of `slimer/`. |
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

Run the tests; the tests on a model need a yeast-GEM SLIME model in YAML format:

```powershell
$env:SLIMER_TEST_MODEL = "C:\Work\GitHub\yeast-GEM\model\yeast-GEM.yml"; python -m pytest tests -q
```

The tests check that the pooled model has no chain-specific lipids outside the excluded
classes, that all its ids are numeric, that growth agrees with the SLIME model within 0.1%,
that created and referenced ids in the config are absent from or present in the pooled model,
and that the config reads back unchanged.

## Next steps

In this order, because each step uses the previous one:

1. **`slimer`.** Expand every reaction that touches a configured lipid class by chain
   balance, add the species and split reactions, turn `backbone_met` of each class into the
   backbone, add `r_4063` and `r_4065`, and remove the pools. The design doc, sections
   "Functions" and "Reaction expansion is derived, not configured", gives the algorithm.
2. **`exceptions.tsv`.** Let `unslimer` expand its own pooled model with `slimer` and write a
   row for every reaction whose expansion differs from the published model.
3. **Acceptance test.** `diff_models(slimer(unslimer(published), config), published)` from
   `raven_toolbox.comparison` must report only the expected differences listed in the design
   doc, section "Excluded classes".
4. **Lipid composition of the pooled model.** A function that writes the pooling reactions and
   `r_2108` from the abundance files for a condition, so that a new dataset needs no rerun of
   `unslimer`.
5. **Upstream.** Move the engine to raven-toolbox and RAVEN `develop3`; yeast-GEM keeps the
   config. `raven_toolbox.biomass` and the RAVEN biomass functions need to accept a molar mass
   per metabolite, because R-group formulas have no molar mass.
6. **yeast-GEM.** A test that checks each model version against the config (created ids
   absent, referenced ids present), and the migration of `develop` to the pooled model once
   9.1.2 is released.

## Open curation items

These concern yeast-GEM and are independent of the converter:

- **Ergosterol in `r_4063`.** The coefficient 0.026583 is a g/gDW value on a metabolite in
  mmol. The fix is the value 0.026583 in the ergosterol row of `lipids/class_abundance.tsv`
  (growth -3.0%). Reported in yeast-GEM issue #289.
- **Sterol acyltransferases.** `r_0127` and `r_0132` differ only in bounds in the pooled model
  and form a duplicate pair there. Resolving it is a curation of the reversibility of the
  sterol acyltransferases.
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
