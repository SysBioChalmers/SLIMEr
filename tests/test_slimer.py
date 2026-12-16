"""Tests for the slimer package.

The tests on a model need a yeast-GEM SLIME model; set SLIMER_TEST_MODEL to its YAML
file. Without it they are skipped.
"""
import os
import re
from pathlib import Path

import pytest

from slimer import formula as F
from slimer.config import read_config, write_config
from slimer.lipids import (LipidClass, build_species_name, parse_species_name,
                           strip_chain_annotation)


# ---------------------------------------------------------------------------
# formula
# ---------------------------------------------------------------------------
def test_generic_and_specific_formula_are_inverse():
    pc = "C40H78NO8P"                                   # PC (1-16:0, 2-16:1)
    generic = F.to_generic(pc, ["16:0", "16:1"])
    assert generic == "C10H18NO8PR2"
    assert F.to_specific(generic, ["16:0", "16:1"]) == pc


def test_mass_reproduces_slime_coefficients():
    assert round(F.mass(F.parse("C40H78NO8P")) / 1000, 9) == 0.732035022
    assert round(F.mass(F.parse("C16H32O2")) / 1000, 8) == 0.25642888


def test_parse_rejects_malformed_formula():
    with pytest.raises(ValueError):
        F.parse("C16h32")


# ---------------------------------------------------------------------------
# names
# ---------------------------------------------------------------------------
def test_parse_positional_with_gap():
    assert parse_species_name("monolysocardiolipin (1-16:0, 2-18:1, 4-16:1)") == (
        "monolysocardiolipin", "positional", ("16:0", "18:1", "", "16:1"))


def test_parse_single_and_plain_names():
    assert parse_species_name("1-monoglyceride (16:0)") == ("1-monoglyceride", "single", ("16:0",))
    assert parse_species_name("ergosterol") is None
    assert parse_species_name("inositol-P-ceramide B' (C24)") is None


def test_build_name_round_trips():
    pc = LipidClass(name="phosphatidylcholine", positions=2, name_style="positional", formula="")
    name = "phosphatidylcholine (1-16:0, 2-18:1)"
    cls, _, chains = parse_species_name(name)
    assert build_species_name(pc, chains) == name


def test_strip_chain_annotation():
    assert strip_chain_annotation("TAG lipase (1-16:0, 2-16:1, 3-16:0), lipid particle") == \
        "TAG lipase, lipid particle"
    assert strip_chain_annotation("glycerol-3-phosphate acyltransferase (16:0), ER membrane") == \
        "glycerol-3-phosphate acyltransferase, ER membrane"


# ---------------------------------------------------------------------------
# conversion of yeast-GEM
# ---------------------------------------------------------------------------
MODEL = os.environ.get("SLIMER_TEST_MODEL", "")
needs_model = pytest.mark.skipif(not Path(MODEL).is_file(), reason="SLIMER_TEST_MODEL not set")


@pytest.fixture(scope="module")
def converted(tmp_path_factory):
    from raven_toolbox.io import read_yaml_model
    from slimer.unslimer import unslimer

    slime = read_yaml_model(MODEL)
    growth = slime.slim_optimize()
    pooled = read_yaml_model(MODEL)
    config = unslimer(pooled, log=lambda *_: None)
    out = tmp_path_factory.mktemp("config") / "config.yml"
    write_config(config, out)
    return slime, growth, pooled, config, out


@needs_model
def test_pooled_model_has_no_chain_specific_lipids(converted):
    _, _, pooled, config, _ = converted
    for met in pooled.metabolites:
        parsed = parse_species_name(met.name)
        assert parsed is None or parsed[0] in config.excluded_classes, met.id
        assert not met.name.endswith(" backbone"), met.id
        assert not re.match(r"^C\d+:\d+ chain$", met.name), met.id


@needs_model
def test_pooled_model_ids_are_numeric(converted):
    _, _, pooled, _, _ = converted
    for obj in list(pooled.metabolites) + list(pooled.reactions):
        assert re.match(r"^[sr]_\d{4}$", obj.id), obj.id


@needs_model
def test_pooled_growth_matches_slime_model(converted):
    _, growth, pooled, _, _ = converted
    assert pooled.slim_optimize() == pytest.approx(growth, rel=1e-3)


@needs_model
def test_config_ids_against_pooled_model(converted):
    """Created ids are absent from the pooled model; referenced ids are present."""
    _, _, pooled, config, _ = converted
    mets, rxns = {m.id for m in pooled.metabolites}, {r.id for r in pooled.reactions}
    kept = {c.name for c in config.classes if c.name_style == "metabolite"}
    for s in config.species:
        assert s.parent_met in mets
        assert (s.met_id in mets) == (s.lipid_class in kept), s.met_id
        assert not s.split_rxn_id or s.split_rxn_id not in rxns
    for r in config.reactions:
        assert r.parent_rxn in rxns
        assert r.rxn_id == r.parent_rxn or r.rxn_id not in rxns
    for c in config.classes:
        for met_id in (c.backbone_met, c.biomass_met):
            assert not met_id or met_id in mets
        assert not c.transport_rxn or c.transport_rxn in rxns


@needs_model
def test_config_round_trip(converted):
    _, _, _, config, out = converted
    again = read_config(out)
    assert again.chains == config.chains
    assert again.classes == config.classes
    assert again.species == config.species
    assert again.reactions == config.reactions
    assert again.pools == config.pools
    assert again.class_abundance == config.class_abundance
    assert again.chain_abundance == config.chain_abundance
