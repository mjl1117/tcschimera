"""Target identification, and the annotation-keyword bugs found while porting."""
from __future__ import annotations

import pytest

from tcschimera import targets


# ------------------------------------------------- the keyword bugs, as tests

def test_lowercase_narl_keywords_actually_match():
    """Regression. narP, gacA and regA were spelled with capitals in the
    upstream list while being compared against a lower-cased string, so they
    could never fire. These three assertions were impossible to satisfy before."""
    for gene in ("narP", "gacA", "regA"):
        title = f"Response regulator protein OS=Escherichia coli GN={gene}"
        assert targets.classify_rr_family(title) == "NarL_FixJ", gene


def test_all_keyword_tables_are_lowercase():
    """The comparison lower-cases its input, so an upper-case keyword is dead
    code. Guards every table at once rather than one gene at a time."""
    for table in (targets.OMPR_PHOB_KEYWORDS, targets.NARL_FIXJ_KEYWORDS,
                  targets.CHEY_KEYWORDS):
        for k in table:
            assert k == k.lower(), k


def test_no_duplicate_keywords():
    """`phob` appeared twice in the upstream OmpR list."""
    for table in (targets.OMPR_PHOB_KEYWORDS, targets.NARL_FIXJ_KEYWORDS,
                  targets.CHEY_KEYWORDS):
        assert len(table) == len(set(table)), table


def test_histidine_kinases_are_not_given_a_regulator_family():
    """Regression. phoq and envz were in the OmpR list and chea/narq in the
    NarL list, so a kinase reaching this function was assigned a DBD family it
    does not have."""
    for kinase in ("phoQ", "envZ", "cheA", "narQ"):
        title = f"Sensor histidine kinase OS=Escherichia coli GN={kinase}"
        fam = targets.classify_rr_family(title)
        assert fam in ("Unknown", "CheY_standalone"), (kinase, fam)


def test_kinase_lists_contain_no_kinase_names():
    for bad in ("phoq", "envz", "chea", "narq", "narx", "cuss"):
        assert bad not in targets.OMPR_PHOB_KEYWORDS
        assert bad not in targets.NARL_FIXJ_KEYWORDS


# ------------------------------------------------------------- classification

def test_ompr_family():
    assert targets.classify_rr_family("Response regulator OmpR") == "OmpR_PhoB"
    assert targets.classify_rr_family("GN=phoB") == "OmpR_PhoB"


def test_narl_family():
    assert targets.classify_rr_family("Nitrate/nitrite response regulator NarL") == "NarL_FixJ"


def test_chey_is_tested_first():
    """CheY has no DBD, so it must not fall through into a family implying one."""
    assert targets.classify_rr_family("Chemotaxis protein CheY") == "CheY_standalone"


def test_unknown_is_a_real_answer():
    assert targets.classify_rr_family("hypothetical protein") == "Unknown"
    assert targets.classify_rr_family("") == "Unknown"
    assert targets.classify_rr_family(None) == "Unknown"


def test_classification_is_case_insensitive():
    assert targets.classify_rr_family("RESPONSE REGULATOR OMPR") == "OmpR_PhoB"


def test_gene_name_extraction():
    assert targets.gene_name("sp|P0AF28|NARL_ECOLI ... GN=narL PE=1 SV=1") == "narl"
    assert targets.gene_name("no gene here") == ""
    assert targets.gene_name("") == ""


# ------------------------------------------------------------------- loading

ANN_TSV = (
    "WP_001.1\tsp|P0AF28|NARL\t88.0\t216\t99.0\t1e-99\t400\t"
    "Nitrate/nitrite response regulator NarL OS=E. coli GN=narL PE=1 SV=1\n"
    "WP_001.1\tsp|OTHER|X\t40.0\t100\t50.0\t1e-10\t100\tworse hit GN=other\n"
    "WP_002.1\tsp|P0AA16|OMPR\t75.0\t239\t98.0\t1e-80\t350\t"
    "Response regulator OmpR OS=E. coli GN=ompR PE=1 SV=1\n"
)


def test_load_annotation_keeps_only_the_best_hit(tmp_path):
    f = tmp_path / "ann.tsv"
    f.write_text(ANN_TSV)
    ann = targets.load_annotation(f)
    assert set(ann) == {"WP_001.1", "WP_002.1"}
    assert ann["WP_001.1"]["gene"] == "narl"
    assert ann["WP_001.1"]["bitscore"] == 400.0


def test_load_clusters_both_directions(tmp_path):
    f = tmp_path / "c.tsv"
    f.write_text("repA\tm1\nrepA\tm2\nrepB\tm3\n")
    rep_to_members, member_to_rep = targets.load_clusters(f)
    assert rep_to_members == {"repA": ["m1", "m2"], "repB": ["m3"]}
    assert member_to_rep["m2"] == "repA"


REF_TSV = (
    "system_name\thk_swiss_prot_keywords\trr_swiss_prot_keywords\t"
    "working_in_user_system\n"
    "NarXL\tnarx;nitrate sensor\tnarl\tyes\n"
    "PhoRB\tphor\tphob\tno\n"
    "Unused\tnan\tnull\tno\n"
)


def test_load_reference_systems(tmp_path):
    f = tmp_path / "ref.tsv"
    f.write_text(REF_TSV)
    systems = targets.load_reference_systems(f)
    by_name = {s.name: s for s in systems}
    assert by_name["NarXL"].working is True
    assert by_name["PhoRB"].working is False
    assert by_name["Unused"].hk_keywords == ()      # nan/null dropped


def test_match_prefers_a_working_system(tmp_path):
    f = tmp_path / "ref.tsv"
    f.write_text(REF_TSV)
    systems = targets.load_reference_systems(f)
    name, working = targets.match_reference_system(
        "Nitrate sensor NarX, also mentions phoR", systems, "HK")
    assert name == "NarXL" and working is True


def test_match_returns_none_when_nothing_matches(tmp_path):
    f = tmp_path / "ref.tsv"
    f.write_text(REF_TSV)
    systems = targets.load_reference_systems(f)
    assert targets.match_reference_system("hypothetical", systems) == (None, False)


# ------------------------------------------------------------------- targets

def test_sensor_swap_requires_more_than_one_gene():
    """A cluster of one system's homologues rewires nothing."""
    rep = {"c1": ["a", "b"], "c2": ["c", "d"]}
    ann = {"a": {"gene": "narx"}, "b": {"gene": "narx"},
           "c": {"gene": "narx"}, "d": {"gene": "cuss"}}
    found = targets.sensor_swap_targets(rep, ann)
    assert [t.cluster for t in found] == ["c2"]
    assert found[0].cross_sensor


def test_sensor_swap_can_keep_homologue_clusters():
    rep = {"c1": ["a", "b"]}
    ann = {"a": {"gene": "narx"}, "b": {"gene": "narx"}}
    assert len(targets.sensor_swap_targets(rep, ann, cross_sensor_only=False)) == 1


def test_sensor_swap_respects_min_members():
    rep = {"c1": ["a"]}
    ann = {"a": {"gene": "narx"}}
    assert targets.sensor_swap_targets(rep, ann, min_members=2) == []


def test_sensor_swap_target_dict_is_flat():
    rep = {"c1": ["a", "b"]}
    ann = {"a": {"gene": "narx"}, "b": {"gene": "cuss"}}
    d = targets.sensor_swap_targets(rep, ann)[0].as_dict()
    assert d["cross_sensor"] is True
    assert d["distinct_genes"] == "cuss;narx"


def test_regulator_targets_mark_chey_unswappable():
    ann = {"r1": {"title": "Chemotaxis protein CheY", "gene": "chey"},
           "r2": {"title": "Response regulator NarL", "gene": "narl"}}
    by_id = {t.part_id: t for t in targets.regulator_targets(ann)}
    assert by_id["r1"].family == "CheY_standalone"
    assert not by_id["r1"].swappable
    assert by_id["r2"].swappable


def test_regulator_targets_keep_unknowns_visible():
    ann = {"r1": {"title": "hypothetical protein", "gene": ""}}
    t = targets.regulator_targets(ann)[0]
    assert t.family == "Unknown" and not t.swappable


# --------------------------------------------------- crossover columns, not 125/130

def test_crossover_columns_come_from_the_published_definitions():
    """The upstream script cut at a fixed 125 (OmpR/PhoB) or 130 (NarL/FixJ).
    Neither is in the published functional sets."""
    narl = targets.crossover_columns_for("NarL_FixJ")
    ompr = targets.crossover_columns_for("OmpR_PhoB")
    assert 159 in narl
    assert 130 not in narl
    assert 125 not in ompr


def test_crossover_columns_reject_unknown_family():
    with pytest.raises(KeyError):
        targets.crossover_columns_for("Unknown")
