"""HAMP coordinate recovery.

The domtbl tests exist to pin the selection rule. Three different rules were in
use across this project's history (longest hit, best-scoring hit, and
best-scoring hit over a permissive profile set); on a multi-HAMP kinase they
pick different domains and move the junction by hundreds of residues without
raising any flag. These tests make a change to that rule fail loudly.
"""
from __future__ import annotations

import pytest

from tcschimera import hamp

from .conftest import FIXTURES

DOMTBL = FIXTURES / "hamp_domtbl.txt"


def test_domtbl_default_rule_is_longest():
    hits = hamp.from_domtbl(DOMTBL)
    # PROT_MULTI: hit A is 100-150 (51 aa, score 40); hit B is 300-330 (31 aa, score 55)
    assert hits["PROT_MULTI"].coords == (100, 150)
    assert hits["PROT_MULTI"].provenance == "pfam_domtbl"


def test_domtbl_best_score_rule_picks_the_other_hit():
    hits = hamp.from_domtbl(DOMTBL, select="best_score")
    assert hits["PROT_MULTI"].coords == (300, 330)


def test_the_two_rules_actually_disagree():
    """If this ever stops being true the fixture has lost its purpose."""
    longest = hamp.from_domtbl(DOMTBL, select="longest")
    best = hamp.from_domtbl(DOMTBL, select="best_score")
    assert longest["PROT_MULTI"].coords != best["PROT_MULTI"].coords


def test_single_hit_is_rule_independent():
    for rule in ("longest", "best_score"):
        hits = hamp.from_domtbl(DOMTBL, select=rule)
        assert hits["PROT_SINGLE"].coords == (180, 231)


def test_non_hamp_profiles_are_ignored():
    hits = hamp.from_domtbl(DOMTBL)
    # PROT_SINGLE also has a HisKA hit; PROT_NO_HAMP has only Response_reg.
    assert hits["PROT_SINGLE"].coords == (180, 231)
    assert "PROT_NO_HAMP" not in hits


def test_hamp_variants_are_opt_in():
    strict = hamp.from_domtbl(DOMTBL)
    assert "PROT_VARIANT" not in strict
    permissive = hamp.from_domtbl(DOMTBL, profiles=hamp.HAMP_PROFILES_PERMISSIVE)
    assert permissive["PROT_VARIANT"].coords == (205, 250)
    assert permissive["PROT_VARIANT"].profile == "HAMP_2"


def test_bad_select_is_rejected():
    with pytest.raises(ValueError, match="select must be"):
        hamp.from_domtbl(DOMTBL, select="highest")


def test_coords_map_shape():
    hits = hamp.from_domtbl(DOMTBL)
    coords = hamp.coords_map(hits)
    assert coords["PROT_SINGLE"] == (180, 231)
    assert all(isinstance(v, tuple) and len(v) == 2 for v in coords.values())


def test_hit_length_is_inclusive():
    hit = hamp.HampHit(100, 150, "test")
    assert hit.length == 51


# ------------------------------------------------------- sequence-check guard

ENTRY = {
    "sequence": {"value": "MKLVTAAHAMP"},
    "features": [
        {"type": "Domain", "description": "HAMP",
         "location": {"start": {"value": 4}, "end": {"value": 9}}},
    ],
}


def test_entry_coords_returns_bounds_on_sequence_match():
    assert hamp.entry_coords(ENTRY, "MKLVTAAHAMP") == (4, 9)


def test_entry_coords_refuses_on_sequence_mismatch():
    """The guard that matters: never transfer coordinates onto a different sequence."""
    assert hamp.entry_coords(ENTRY, "MKLVTAAHAMPX") is None
    assert hamp.entry_coords(ENTRY, "TOTALLYDIFFERENT") is None


def test_entry_coords_skips_check_when_expect_seq_is_none():
    assert hamp.entry_coords(ENTRY, None) == (4, 9)


def test_entry_coords_none_without_hamp_feature():
    entry = {"sequence": {"value": "MKLV"},
             "features": [{"type": "Domain", "description": "HisKA",
                           "location": {"start": {"value": 1}, "end": {"value": 2}}}]}
    assert hamp.entry_coords(entry, "MKLV") is None


def test_expect_seq_is_keyword_only():
    """Positional use would make it easy to omit the check by accident."""
    with pytest.raises(TypeError):
        hamp.from_uniprot("P0AFA2", "MKLV")  # type: ignore[misc]


def test_fasta_roundtrip(tmp_path):
    p = tmp_path / "x.faa"
    p.write_text(">A desc here\nMKLV\nAAQQ\n>B\nGGSS\n")
    assert hamp.load_fasta(p) == {"A": "MKLVAAQQ", "B": "GGSS"}


@pytest.mark.network
def test_uniprot_lookup_live():
    """Deselected by default; run with `pytest -m network`."""
    hit = hamp.from_uniprot("P0AFA2", expect_seq=None)
    assert hit is not None and hit.start < hit.end
    assert hit.provenance == "uniprot_accession"


def test_phoq_hamp_is_recognised_by_default():
    """Regression. HAMP_PhoQ (PF26769) was outside the default profile set, so
    the PhoQ subfamily read as having no HAMP at all. On a 4,161-kinase mined
    set that hid coordinates for 31 proteins, four of which were parents of
    top-ranked candidates."""
    hits = hamp.from_domtbl(DOMTBL)
    assert "PROT_PHOQ" in hits
    assert (hits["PROT_PHOQ"].start, hits["PROT_PHOQ"].end) == (189, 234)
    assert hits["PROT_PHOQ"].profile == "HAMP_PhoQ"


def test_phoq_is_excluded_when_the_profile_set_is_narrowed():
    """The narrow set stays available, so the old behaviour is reproducible."""
    assert "PROT_PHOQ" not in hamp.from_domtbl(DOMTBL, profiles=("HAMP",))


def test_adding_a_profile_can_change_an_existing_call():
    """Documents the cost of widening the set: with select='longest', a longer
    PhoQ hit outranks a shorter PF00672 hit on the same protein, which moves
    that protein's junction. Two proteins in the real mined set shifted this
    way. Pin the behaviour so the shift is deliberate, not discovered later."""
    narrow = hamp.from_domtbl(DOMTBL, profiles=("HAMP",))
    wide = hamp.from_domtbl(DOMTBL)
    for pid in narrow:
        if pid in wide and narrow[pid] != wide[pid]:
            assert wide[pid].profile == "HAMP_PhoQ", pid
