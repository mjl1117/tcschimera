"""Structural screening. Offline: pLDDT comes from synthetic PDB text."""
from __future__ import annotations

import pytest

from tcschimera import screen
from tcschimera.candidates import Pair


def make_pdb(plddt_by_res: dict[int, float]) -> str:
    """Minimal AlphaFold-shaped PDB: one CA per residue, pLDDT in the B-factor."""
    lines = []
    for res, val in sorted(plddt_by_res.items()):
        lines.append(
            f"ATOM  {res * 4:5d}  CA  ALA A{res:4d}    "
            f"{0.0:8.3f}{0.0:8.3f}{0.0:8.3f}{1.0:6.2f}{val:6.2f}           C")
    lines.append("TER")
    return "\n".join(lines)


@pytest.fixture
def pdb_file(tmp_path):
    def _write(plddt):
        p = tmp_path / "model.pdb"
        p.write_text(make_pdb(plddt))
        return p
    return _write


# ------------------------------------------------------------- parse_plddt

def test_parse_plddt_reads_b_factor_of_ca_atoms(pdb_file):
    p = pdb_file({1: 55.5, 2: 88.25, 3: 91.0})
    assert screen.parse_plddt(p) == {1: 55.5, 2: 88.25, 3: 91.0}


def test_parse_plddt_ignores_non_ca_atoms(tmp_path):
    p = tmp_path / "m.pdb"
    p.write_text(
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 11.11           N\n"
        "ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00 77.77           C\n"
        "HETATM    3  CA  ALA A   2       0.000   0.000   0.000  1.00 99.99           C\n")
    assert screen.parse_plddt(p) == {1: 77.77}


def test_parse_plddt_empty_file(tmp_path):
    p = tmp_path / "e.pdb"
    p.write_text("")
    assert screen.parse_plddt(p) == {}


# ----------------------------------------------------------- domain_plddt

#: TM 1-99 low (as AlphaFold always gives), HAMP 100-150 high, kinase 151-300 high
CONFIDENT = {**{r: 40.0 for r in range(1, 100)},
             **{r: 90.0 for r in range(100, 151)},
             **{r: 85.0 for r in range(151, 301)}}
DOMAINS = {"hamp": (100, 150), "dhp": (160, 220), "ca": (230, 300)}


def test_tm_is_excluded_from_the_verdict():
    """The point of the whole design: a kinase with a large low-confidence TM
    region must still pass if its junction and core are confident."""
    c = screen.domain_plddt(CONFIDENT, junction=125, domains=DOMAINS)
    assert c.tm.mean == 40.0                      # reported...
    assert c.hamp.confident() and c.kinase.confident()   # ...but not consulted


def test_low_hamp_confidence_fails():
    plddt = {**CONFIDENT, **{r: 35.0 for r in range(100, 151)}}
    c = screen.domain_plddt(plddt, junction=125, domains=DOMAINS)
    assert not c.hamp.confident()
    assert c.kinase.confident()


def test_low_kinase_confidence_fails():
    plddt = {**CONFIDENT, **{r: 30.0 for r in range(151, 301)}}
    c = screen.domain_plddt(plddt, junction=125, domains=DOMAINS)
    assert c.hamp.confident()
    assert not c.kinase.confident()


def test_annotated_regions_are_marked_as_such():
    c = screen.domain_plddt(CONFIDENT, junction=125, domains=DOMAINS)
    assert c.hamp_from_annotation and c.kinase_from_annotation
    assert not c.inferred_regions


def test_missing_annotation_is_recorded_not_hidden():
    """An estimated window can sit over the wrong residues entirely, so a
    confident-looking mean may not describe the domain it is labelled with.
    The earlier screen substituted junction-30 silently."""
    c = screen.domain_plddt(CONFIDENT, junction=125, domains=None)
    assert not c.hamp_from_annotation
    assert c.inferred_regions


def test_unknown_region_is_not_confident():
    c = screen.domain_plddt({}, junction=125, domains=DOMAINS)
    assert not c.hamp.known
    assert not c.hamp.confident()


def test_frac_high_is_reported():
    plddt = {r: (90.0 if r % 2 else 50.0) for r in range(100, 150)}
    c = screen.domain_plddt(plddt, junction=125, domains={"hamp": (100, 149)})
    assert c.hamp.frac_high == pytest.approx(0.5, abs=0.02)


# ---------------------------------------------------------- select_candidates

def _pair(motif, seam=0.9, jid=50.0, a="A", b="B"):
    return Pair(acceptor=a, donor=b, junction_acceptor=100, junction_donor=100,
                junction_identity=jid, sensor_identity=10.0, motif_score=motif,
                seam_fraction=seam, seam_compatible=seam >= 0.6)


def test_motif_min_is_a_filter_not_a_preference():
    """Regression. The earlier screen refilled the top-N from pairs that had
    failed the same threshold, so asking for motif>=5 silently returned pairs
    scoring below 5."""
    pairs = [_pair(9), _pair(7), _pair(2), _pair(1), _pair(0)]
    kept = screen.select_candidates(pairs, motif_min=5, top_n=50)
    assert len(kept) == 2
    assert all(p.motif_score >= 5 for p in kept)


def test_shortfall_is_not_refilled():
    pairs = [_pair(9)] + [_pair(1) for _ in range(20)]
    kept = screen.select_candidates(pairs, motif_min=5, top_n=10)
    assert len(kept) == 1


def test_top_n_truncates_after_ranking():
    pairs = [_pair(m) for m in (5, 9, 7, 6)]
    kept = screen.select_candidates(pairs, motif_min=5, top_n=2)
    assert [p.motif_score for p in kept] == [9, 7]


def test_top_n_none_keeps_everything():
    pairs = [_pair(m) for m in (5, 9, 7)]
    assert len(screen.select_candidates(pairs, motif_min=5, top_n=None)) == 3


def test_require_seam_filters_on_compatibility():
    pairs = [_pair(9, seam=0.9), _pair(9, seam=0.1)]
    assert len(screen.select_candidates(pairs, motif_min=5, require_seam=True)) == 1


# -------------------------------------------------------------- screen_pairs

def test_missing_structure_fails_rather_than_passes():
    """Absence of evidence must not be a pass."""
    s = screen.screen_pairs([_pair(9)], plddt={})[0]
    assert not s.structures_available
    assert not s.structural_ok()
    assert any("no structure" in n for n in s.notes)


def test_both_structures_confident_passes():
    s = screen.screen_pairs([_pair(9)],
                            plddt={"A": CONFIDENT, "B": CONFIDENT},
                            domains={"A": DOMAINS, "B": DOMAINS})[0]
    assert s.structures_available
    assert s.structural_ok()
    assert not s.regions_inferred


def test_one_bad_parent_fails_the_pair():
    bad = {**CONFIDENT, **{r: 20.0 for r in range(100, 151)}}
    s = screen.screen_pairs([_pair(9)],
                            plddt={"A": CONFIDENT, "B": bad},
                            domains={"A": DOMAINS, "B": DOMAINS})[0]
    assert not s.structural_ok()


def test_inferred_regions_are_surfaced_in_the_row():
    s = screen.screen_pairs([_pair(9)], plddt={"A": CONFIDENT, "B": CONFIDENT})[0]
    assert s.regions_inferred
    assert any("estimated from the junction" in n for n in s.notes)


def test_as_dict_is_serialisable_and_carries_the_pair():
    import json
    s = screen.screen_pairs([_pair(9)],
                            plddt={"A": CONFIDENT, "B": CONFIDENT},
                            domains={"A": DOMAINS, "B": DOMAINS},
                            uniprot={"A": "P12345"})[0]
    row = s.as_dict()
    assert row["acceptor"] == "A" and row["motif_score"] == 9
    assert row["acceptor_uniprot"] == "P12345"
    assert row["structural_ok"] is True
    json.dumps(row)


def test_as_dict_has_no_phase_column():
    s = screen.screen_pairs([_pair(9)], plddt={})[0]
    assert not any("phase" in k for k in s.as_dict())


def test_summarise_counts():
    good = _pair(9)
    rows = screen.screen_pairs([good], plddt={"A": CONFIDENT, "B": CONFIDENT},
                               domains={"A": DOMAINS, "B": DOMAINS})
    summary = screen.summarise(rows)
    assert summary["pairs"] == 1
    assert summary["structural_ok"] == 1
    assert summary["structural_ok_and_seam"] == 1


def test_threshold_is_honoured():
    mid = {**{r: 40.0 for r in range(1, 100)},
           **{r: 65.0 for r in range(100, 301)}}
    s = screen.screen_pairs([_pair(9)], plddt={"A": mid, "B": mid},
                            domains={"A": DOMAINS, "B": DOMAINS})[0]
    assert not s.structural_ok(threshold=70.0)
    assert s.structural_ok(threshold=60.0)


@pytest.mark.network
def test_af2_fetch_live(tmp_path):
    """Deselected by default; run with `pytest -m network`."""
    p = screen.fetch_af2("P0AFA2", tmp_path)
    if p is not None:
        assert screen.parse_plddt(p)
