# How genome-scale models formulate lipid metabolism (2020–2026)

*Basis: an automated multi-agent literature survey — 229 distinct GEMs triaged by web
search, 26 deep-read against their primary papers with adversarial citation-checking.
**This revision (2026-08-20)** completes the oleaginous-yeast deep-reads that a rate limit
had cut short, and does so by inspecting the published model files directly rather than
the papers. That inspection turned up a systematic mis-triage of the B/C boundary, so the
taxonomy below is stated far more precisely than in the first draft, and several verdicts
are corrected.*

*Note (2026-12-17): the prototype files this survey names (`unslimer/`, `registry/`,
`models/yeast-GEM-restrictive.yml`, `models/yeast-GEM-reslimed.yml`) were removed from the
repository; commit `67c7f01` is the last one that has them.*

---

## 1. The five formulations, concretely

The distinguishing question for every model is **what the biomass equation actually pins
down**: the amount of each lipid *class*, the distribution of *acyl chains*, both, or
neither. Everything else is implementation detail.

| | Approach | Class amounts pinned? | Acyl distribution pinned? | Chain flexibility |
|---|---|---|---|---|
| **A** | Single lumped pool | no (one pool) | no | n/a — chains not represented |
| **B** | Classes, chains unspecified (*permissive*) | yes | **no** | unlimited — FBA invents a distribution |
| **C** | Classes + one fixed acyl pool (*restrictive*) | yes | yes, but **one** profile for all classes | none |
| **D** | SLIME split | yes | yes, independently | free *within* the measured totals |
| **E** | Explicit molecular species | implied | implied | none (fully specified) |

*(F = hybrid/tooling: BOFdat-generated, context-specific, ME-models, reviews.)*

"Permissive" and "restrictive" are the SLIMEr paper's own terms. It defines the permissive
approach as one that allows "any of the specific lipids to form a corresponding generic
lipid class", and the restrictive one as enforcing "the experimental FAME distribution to
every single specific lipid species"
([Sánchez 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6330394/)).

### A — single lumped pool

One generic `lipid` pseudo-metabolite with one fixed elemental formula, one biomass
coefficient. No class resolution, no acyl resolution. Used where lipids are a mass sink
rather than a subject: `ecAraCore` (Arabidopsis central metabolism), most core models.

### B — lipid classes, acyl chains unspecified (*permissive*)

Biomass (or a lipid pseudo-reaction) draws on one pseudo-metabolite per class with
measured coefficients. The class metabolite has an R-group formula (`C10H18NO8PR2` for PC)
or no formula at all — **the acyl chains are simply not represented in any constraint**.

Example — `yeast-GEM-restrictive.yml`, the current un-SLIMEr output, biomass `r_4041`:

```
0.0069103 PI[c] + 0.0265829 ergosterol[c] + 0.0068058 SE[c] + 0.0014801 FA[c]
+ 0.0059508 PS[c] + 0.0257830 PC[c] + 0.0069293 PE[c] + 0.0068571 TAG[c] + ... --> biomass
```

(coefficients in g/gDW, carried over verbatim from `r_4063`). No `C16:0 chain` metabolites
survive anywhere in the model, and PA is producible from several different acyl-CoAs.

**What goes wrong:** the solver picks whichever chain distribution is cheapest. It is the
formulation SLIMEr was written to replace, and the one that overestimates growth — here by
1.9% relative to the SLIME model.

### C — lipid classes + one fixed acyl distribution (*restrictive*)

Chains *are* represented, but pinned to a single measured FAME profile that every class
shares. Two implementations are in use, and they are functionally identical:

**(i) An explicit pooling reaction** — the *Yarrowia* iYali lineage. Specific acyl-CoAs and
free fatty acids are pooled at fixed measured ratios, once per compartment, and every
downstream acyltransferase then consumes the *generic* pool metabolite:

```
xPOOL_AC_LP:  0.003 lauroyl-CoA + 0.002 myristoyl-CoA + 0.19 palmitoyl-CoA
            + 0.042 stearoyl-CoA + 0.515 oleoyl-CoA + 0.199 linoleoyl-CoA
          <=> 0.951 acyl-CoA[lp]

xLIPID:  21.176 ergosterol + 0.1 ergosteryl palmitoleate + 0.305 ergosteryl oleate
       + 1.967 PS + 12.51 TAG + 3.152 fatty acid + 3.6 PI + 0.842 CL + 3.399 PA
       + 10.101 PE + 14.24 PC  =>  1000 lipids[c]
```

iYali carries eight such pooling reactions (`xPOOL_AC_*`, `xPOOL_FA_*`), one per
compartment where acylation happens.

**(ii) The distribution inlined into the acyltransferase** — the BiGG/iMM904 lineage
(`iYLI647` → `iRhto1108` → `iLst996`). There is no separate pool metabolite; the measured
FAME weights sit directly in the stoichiometry of the acylation step:

```
iYLI647  AGAT_SC:   0.01 1ag3p_SC + 0.27 palmitoyl-CoA + 0.17 palmitoleoyl-CoA
                  + 0.05 stearoyl-CoA + 0.24 oleoyl-CoA + 0.09 linoleoyl-CoA
                  + 0.02 decanoyl-CoA + 0.06 dodecanoyl-CoA + 0.10 tetradecanoyl-CoA
               --> 0.01 pa_SC

iLst996  LPCATer_LS: 0.45 oleoyl-CoA + 0.37 palmitoyl-CoA + 0.12 stearoyl-CoA
                   + 0.04 palmitoleoyl-CoA + 0.02 linoleoyl-CoA + 0.01 1agpc_LS
                --> 0.01 pc_LS + CoA
```

The `0.01` coefficients are the giveaway: class metabolites in this lineage are ×100
averages (PC carries the formula `C4040H7844N100O800P100`), so one "molecule" of `pc_LS`
is a hundred averaged PC molecules.

**What goes wrong:** no flexibility at all. A real cell shifts its FAME profile with
temperature, C/N ratio and growth rate, and TAG is not acylated like PC — a C model can
represent none of that without being re-parameterised.

### D — SLIME split

Each *specific* lipid species is split into its backbone plus its measurable acyl chains,
with molecular weights as coefficients, so the split conserves mass:

```
r_3988:  PC(1-16:0, 2-16:1)[erm]
      => 0.73204 PC backbone[erm] + 0.25643 C16:0 chain[c] + 0.25441 C16:1 chain[c]
```

yeast-GEM 9.1.0 carries 186 such reactions. Two pseudo-reactions then constrain the two
measurable data types *independently*:

```
r_4063 (lipid profiling, g/gDW):  0.0069103 PI bb + 0.0265829 ergosterol + 0.0068058 SE bb
                                + 0.0014801 FA bb + 0.0059508 PS bb + 0.0257830 PC bb
                                + 0.0069293 PE bb + 0.0068571 TAG bb  =>  lipid backbone[c]

r_4065 (FAME, g/gDW):  0.0080858 C16:0 + 0.0237300 C16:1
                     + 0.0022663 C18:0 + 0.0087066 C18:1  =>  lipid chain[c]

r_2108:  lipid backbone[c] + lipid chain[c]  =>  lipid[c]
```

**The point:** total mass per class and total mass per chain are both fixed to data, but
*which* chain sits on *which* backbone is left to the solver. That is the degree of freedom
B throws away by not constraining chains at all, and C throws away by fixing the pairing.

### E — explicit molecular species

Every molecular species carries its own biomass coefficient — `PC(16:0/18:1)`,
`PC(18:1/18:1)`, … — straight from lipidomics. Maximum fidelity, and a biomass equation
that is valid for exactly one strain in one condition. Used by lipidomics-driven microalgal
models (`iSO1949`, `iMgadit23`) and by BOFdat-style tooling.

### Telling B from C in thirty seconds

1. Grep the model for chain-resolved metabolites (`C16:0`, `pmtcoa`, `16:1`). None → **A or B**.
2. Find the reaction that acylates a lyso-lipid or G3P. If its acyl substrate is a *single*
   generic metabolite, or a fixed-coefficient mixture of several acyl-CoAs → **C**.
3. If specific species are split into backbone + chains, with two pseudo-reactions
   downstream → **D**. If specific species appear in biomass directly → **E**.

---

## 2. Corrections from this round

All four corrections run the same way — B → C — and all were found by reading model files
rather than papers. The automated triage saw "lipid classes with fixed coefficients in
biomass" and stopped there, without checking whether an acyl distribution was pinned
somewhere upstream. It usually was.

| Model | Was | Is | Evidence |
|---|---|---|---|
| **iYLI647** *Y. lipolytica* (2017) | B | **C** | `AGAT_SC` carries the 8-component FAME distribution inline (model file `iYLI647_corr.mat`) |
| **iRhto1108 / Rt_IFO0880** *R. toruloides* (2019) | B | **C** | `LPCATer_RT`: 0.37/0.32/0.10/0.09/0.07 acyl-CoA mixture → `0.01 pc_RT` |
| **iLst996 / Lst** *L. starkeyi* (2024) | B / E / F (conflicting) | **C** | `LPCATer_LS`; same ×100 pooled-class scaffold, inherited from Rt_IFO0880 |
| **iYli21** *Y. lipolytica* W29 (2022) | B | **C** | `Acyl-CoAs pool` / `Fatty acids pool` subsystems; R-group class metabolites in biomass |

**The lista-GEM conflict is resolved: there are two different *Lipomyces starkeyi* models.**
The earlier deep-reads returned D, B, E and F for what they took to be one model.

- **lista-GEM** ([LabFisUFV/lista-GEM](https://github.com/LabFisUFV/lista-GEM), 2023) — built
  from the yeast-GEM/rhto-GEM/iYali templates with `code/addSLIMEreactions.m` and
  `data/reconstruction/SLIMERtemplates.txt` → **D**.
- **iLst996 / LstarkeyiGSM** ([AgileBioFoundry](https://github.com/AgileBioFoundry/LstarkeyiGSM),
  Czajka et al. 2024) — built from the `Rt_IFO0880` scaffold, COBRApy JSON → **C**.

Also worth flagging: **the 229-model percentages in the first draft are not trustworthy for
the B/C split specifically.** Every B/C call that has now been checked against a model file
moved to C. The A/D/E calls have held up.

---

## 3. The oleaginous set, completed

This is the subset the rate limit interrupted. All entries below are now verified against
either the model file or a quoted passage in the paper.

| Model | Organism | Year | Verdict | Evidence |
|---|---|---|---|---|
| **iYali4 / iYali 4.2.0** | *Y. lipolytica* | 2016– | **C** | `xPOOL_AC_*`, `xPOOL_FA_*`, `xLIPID` (model file) |
| **iYLI647** | *Y. lipolytica* | 2017 | **C** *(corrected)* | `AGAT_SC` (model file) |
| **iYli21** | *Y. lipolytica* W29 | 2022 | **C** *(corrected)* | pool subsystems (model file) |
| **eciYali5** | *Y. lipolytica* | 2026 | **C** | prior deep-read; GECKO 3 layer over iYali |
| **iyali26_gem** | *Y. lipolytica* | 2026 | **C** | `xPOOL_AC_*` / `xLIPID` retained ([Wheeldon-Lab](https://github.com/Wheeldon-Lab/iyali26_gem)) |
| **iNP636** | *C. oleaginosus* | 2021 | **C** | "an artificial acyl-CoA pool for lipid synthesis"; 25% C16:0 / 10% C18:0 / 57% C18:1 / 7% C18:2 |
| **iRhto1108** | *R. toruloides* IFO0880 | 2019 | **C** *(corrected)* | `LPCATer_RT` (model file) |
| **iLst996** | *L. starkeyi* | 2024 | **C** *(corrected)* | `LPCATer_LS` (model file) |
| **rhto-GEM** | *R. toruloides* | 2019 | **D** | `ComplementaryScripts/reconstruction/addSLIMEreactions.m` |
| **ecRhtoGEM** | *R. toruloides* CCT 7815 | 2023 | **D** | `data/lipidChain.csv`, `code/scaleLipidsRhto.m` |
| **lista-GEM** | *L. starkeyi* | 2023 | **D** | `code/addSLIMEreactions.m`, `SLIMERtemplates.txt` |
| **papla-GEM** | *P. laurentii* | 2022 | **D** | `code/lipidMetabolism/addSLIMEreactions.m` |

**The split is not by organism — it is by reconstruction toolchain.** Every oleaginous-yeast
model built from the RAVEN / yeast-GEM template family is D. Every model built from the
COBRA / BiGG / iMM904 family is C. Both groups model the same organisms, for the same
lipid-accumulation questions, and arrive at different formulations largely by inheritance.

---

## 4. Who actually uses SLIME

A code search for `addSLIMEreactions` across GitHub gives a repository-level census of
category D, independent of what any paper claims:

| Repository | Organism |
|---|---|
| `SysBioChalmers/rhto-GEM` | *Rhodotorula toruloides* |
| `SysBioChalmers/hanpo-GEM` | *Ogataea (Hansenula) polymorpha* |
| `SysBioChalmers/papla-GEM` | *Papiliotrema laurentii* |
| `SysBioChalmers/dha-GEM` | *Debaryomyces hansenii* |
| `LabFisUFV/lista-GEM` | *Lipomyces starkeyi* |
| `alinarekena/ecRhtoGEM` | *R. toruloides*, enzyme-constrained |

Plus yeast-GEM / Yeast8 / Yeast9 / ecYeast9 themselves, and — the one genuinely independent
adoption — the **Plant Lipid Module for AraCore**
([Correa Cordoba et al. 2023, *Nat Commun*](https://pmc.ncbi.nlm.nih.gov/articles/PMC10425450/)),
which states it "includes constraints on both lipid classes and acyl chain distributions
following the SLIME approach, which we expanded to allow modeling of glycerolipids,
glycerophospholipids, and wax monomers", assigning coefficients per Sánchez 2019.

This revises the first draft's claim that SLIME is "largely a SysBioChalmers signature".
More precisely: **SLIME travels with the RAVEN/yeast-GEM reconstruction protocol.** Where
that protocol is used, D follows — including outside Chalmers (LabFisUFV). Where it is not,
adoption is one plant model. The barrier looks like tooling, not disagreement.

---

## 5. Revised reading of the field

1. **General-purpose models stay at B or A.** Bacterial, mammalian, CHO, *Pichia*,
   *Drosophila* and most consensus reconstructions keep classes-with-representative-composition
   for tractability. Human1/Recon3D carry rich lipid networks but drain to a pooled biomass
   lipid. Unchanged from the first draft.
2. **Lipid-focused organisms split by toolchain, not by ambition.** The first draft read the
   oleaginous field as "pushing toward more resolution (D and E)". With the deep-reads done,
   the accurate statement is that oleaginous-yeast modellers are split roughly evenly
   between C and D, and that **C is far better represented than the triage suggested** —
   including in models published in 2026.
3. **E stays confined to lipidomics-driven single-organism studies** (*Nannochloropsis*,
   *Microchloropsis*) and BOFdat tooling. No consensus model uses it, for the obvious
   reason: an explicit-species biomass is valid for one strain in one condition.
4. **Nobody else has built a converter.** Every model surveyed picks one formulation and
   ships it. The un-SLIMEr/re-SLIMEr pair has no precedent in the surveyed set.

---

## 6. Implications for the yeast-GEM decision

### The current un-SLIMEr output is B, not C

This is the actionable finding. `yeast-GEM-restrictive.yml` has no acyl-chain metabolites,
no chain pseudo-reaction, and multiple acyl-CoAs able to feed the same generic backbone.
By the SLIMEr paper's own definitions that is the **permissive** formulation — the one the
paper was written to argue against — not the restrictive one the filename claims. The +1.9%
FBA increase is the signature: constraints were removed, not substituted.

Holding growth at 99.9% of optimum and asking how far each chain's contribution can move
makes it unambiguous:

| chain | SLIME model (g chain/gDW·h) | restrictive model (mmol acyl-CoA/gDW·h) |
|---|---|---|
| C16:0 | 0.000654 – 0.000654 | **0.000000** – 0.000566 |
| C16:1 | 0.001919 – 0.001921 | 0.003081 – 0.004891 |
| C18:0 | 0.000183 – 0.000183 | **0.000000** – 0.000565 |
| C18:1 | 0.000704 – 0.000705 | **0.000000** – 0.001595 |

(Units differ between the two columns — the SLIME layer meters chains in grams, the
converted model has only acyl-CoA left to count. The comparison of interest is the width of
the interval, not its magnitude.) In the SLIME model every chain is pinned by `r_4065`; in
the converted model three of the four can be driven to zero at full growth.

That matters because *"restrictive" is the well-precedented choice and "permissive" is not*.
iYali, iYli21, iyali26, iYLI647, iRhto1108, iLst996 and iNP636 are all C. If the goal is to
land yeast-GEM where the rest of the field is, the target should be C, and the gap is small:
keep the chain pseudo-metabolites and add one fixed-ratio acyl pooling reaction per
compartment (iYali's `xPOOL_AC_*` is the pattern to copy), instead of deleting the chain
layer outright.

### On "C + E, applied and removed dynamically"

Two halves, and they deserve separate answers.

**The registry half is right, and it is the genuinely novel part.** `registry/` holds
species → backbone + chains + molecular weights — that is E-level information, and keeping
it *beside* the model as data rather than *inside* it as stoichiometry is the correct call.
It is what makes the conversion bidirectional and re-applicable to a future yeast-GEM, and
no surveyed model does anything equivalent.

**The base-formulation half deserves a harder look.** The survey does not support shipping
a downgraded base model:

- yeast-GEM is the reference implementation of D. It is where SLIME came from, and it is
  what hanpo-, papla-, dha-, rhto- and lista-GEM were all templated on. Shipping C would
  make the reference model the odd one out in its own family.
- D strictly dominates C on information content: C's single FAME profile is recoverable
  from D's `r_4065` at any time, so shipping C discards data that shipping D retains.
- The +1.9% and +0.4% FBA differences show the formulation is not free — a permissive base
  quietly buys growth the organism cannot achieve.

The alternative ordering — ship D and offer C (and, given lipidomics, E) on demand — keeps
the reference model at the formulation it defined, and is what the arguments above favour on
information content alone.

### Direction taken: C by default, D applied on demand

The decision is to make **C** the shipped formulation and have the SLIME layer applied as a
step. That is a defensible reading of the survey: C is what every comparable published model
does, including two released in 2026, and it makes yeast-GEM structurally consistent with
iYali and with the wider COBRA/BiGG world that consumes it.

What it requires, given that the converter currently produces B:

1. **A generic `acyl-CoA[comp]` metabolite** for each compartment where acylation happens
   (iYali carries eight such pools, split across acyl-CoA and free fatty acid).
2. **A fixed-ratio pooling reaction** feeding it. The coefficients need no new measurement —
   they are already in the model being converted, as `r_4065`. Normalised to mass, the
   yeast-GEM 9.1.0 chain distribution is C16:0 18.9%, C16:1 55.5%, C18:0 5.3%, C18:1 20.3%.
3. **Rewriting the acylation reactions** to draw on the pool instead of specific acyl-CoAs.
4. **Reversing all three in re-SLIMEr** — delete the pooling reactions, restore specific
   acyl-CoA usage, re-expand species from the registry, which already holds the chain data.

**Implemented 2026-08-20.** All four steps are in `unslimer/unslimer.py` (step 6b) and
`unslimer/unslimer.m`, reversed in the re-SLIMEr pair, with both languages producing
byte-identical registry files and identical FBA:

| model | growth | ratio vs SLIME |
|---|---|---|
| SLIME (D, input) | 0.080938 | — |
| restrictive (C) | 0.081130 | **1.0024** (was 1.019) |
| reslimed (D) | 0.081256 | 1.0039 |

Two things had to change, not one. The pooling alone left the ratio at 1.019: the residual
came from a separate unit error, in which the r_4063 coefficients — grams per gDW, because a
SLIME backbone coefficient is the whole species MW — were reused unchanged on class
metabolites that are counted in mmol once the species are collapsed. That under-demanded the
glycerolipid classes by 20–44%. Dividing by the class's mean species MW fixes it.

Chain distribution in the C model is now pinned (FVA width < 0.5% at optimal growth), at
16.7 / 57.5 / 4.7 / 21.1% mass for C16:0 / C16:1 / C18:0 / C18:1 against a target of
19.3 / 57.0 / 4.9 / 18.8%. The gap is structural, not a converter bug: the mitochondrial
membrane carries only palmitoleoyl- and oleoyl-CoA, and yeast-GEM has no saturated sterol
esters, so those two pools are renormalised over the chains that exist there.

---

## Caveats

- Percentages from the original 229-model triage are directional at best, and specifically
  **unreliable for the B/C split** (see §2).
- The oleaginous verdicts in §3 rest on model files and quoted passages; where a model file
  was inspected, the reaction is named so the call can be rechecked.
- A `potato-GEM`-as-SLIME claim was refuted during verification and excluded.
- GitHub code search indexes default branches only; the §4 census is a lower bound.
- Raw extracted rows from the original survey are archived in `survey-data/`.

## Sources (key verified)

- SLIMEr — Sánchez 2019, *BMC Syst Biol* — https://doi.org/10.1186/s12918-018-0673-8
- Yeast8 — Lu 2019, *Nat Commun* — https://doi.org/10.1038/s41467-019-11581-3
- Yeast9 — Zhang 2024, *Mol Syst Biol* — https://doi.org/10.1038/s44320-024-00060-7
- iYali4 — Kerkhoven 2016, *npj Syst Biol Appl* — https://doi.org/10.1038/npjsba.2016.5
- iYli21 — Guo 2022, *Comput Struct Biotechnol J* — https://doi.org/10.1016/j.csbj.2022.05.018
- rhto-GEM — Tiukova 2019, *Biotechnol Bioeng* — https://doi.org/10.1002/bit.27162
- ecRhtoGEM — Dahal 2023, *PLoS Comput Biol* — https://doi.org/10.1371/journal.pcbi.1011009
- iNP636 *C. oleaginosus* — Pham 2021 — https://pmc.ncbi.nlm.nih.gov/articles/PMC7788717/
- Plant Lipid Module / AraCore — Correa Cordoba 2023, *Nat Commun* — https://doi.org/10.1038/s41467-023-40644-9
- iML1515 — Monk 2017, *Nat Biotechnol* — https://doi.org/10.1038/nbt.3956
