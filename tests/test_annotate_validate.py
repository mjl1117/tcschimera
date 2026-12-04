"""Sensor-type inference and the ground-truth checks."""
from __future__ import annotations

import pytest

from tcschimera import annotate, targets, validate


# =========================================================== annotate

def test_gene_map_wins_over_keywords():
    """PhoQ senses Mg2+ and antimicrobial peptides, not phosphate. The curated
    gene map must take precedence over any keyword that mentions 'pho'."""
    assert annotate.infer_sensor_type(title="GN=phoQ") == "Mg2+/antimicrobial_peptide"


def test_phoq_is_not_routed_to_phosphate_by_keyword():
    """Regression. The upstream keyword pattern was pho[rpq], so phoQ matched
    'phosphate' and contradicted the gene map for the same protein."""
    assert "q" not in dict(annotate.SENSOR_KEYWORDS)["phosphate"][1]
    # reached via keywords only, with no GN= to short-circuit on
    assert annotate.infer_sensor_type(product="sensor phoQ") != "phosphate"


def test_phor_still_reaches_phosphate():
    assert annotate.infer_sensor_type(product="phosphate regulon sensor phoR") \
        == "phosphate"


def test_uvrb_is_not_a_carbon_sensor():
    """Regression. UvrB is a DNA-repair excinuclease subunit and senses
    nothing; the carbon/energy sensor with a similar name is UvrY."""
    assert "uvrb" not in annotate.GENE_SENSOR_MAP
    assert annotate.GENE_SENSOR_MAP["uvry"] == "carbon_energy"


def test_vans_is_the_vancomycin_sensor():
    """Regression. The upstream key was 'vars' (a Vibrio carbon regulator)
    mapped to vancomycin; VanS is the vancomycin sensor."""
    assert annotate.GENE_SENSOR_MAP["vans"] == "vancomycin/cell-wall"
    assert annotate.GENE_SENSOR_MAP["vars"] == "carbon_energy"


def test_word_boundaries_prevent_substring_false_positives():
    """'kinA' must not fire inside 'histidine kinase'."""
    assert annotate.infer_sensor_type(
        product="sensor histidine kinase") == "two-component" or \
        annotate.infer_sensor_type(product="histidine kinase") == \
        annotate.UNCHARACTERIZED


def test_known_signals_classify():
    cases = {
        "Nitrate/nitrite sensor protein NarX": "nitrate/nitrite",
        "Copper-sensing histidine kinase CusS": "metal_copper",
        "Vancomycin resistance sensor VanS": "vancomycin/cell-wall",
        "Aerobic respiration control sensor ArcB": "redox/oxygen",
    }
    for product, expected in cases.items():
        assert annotate.infer_sensor_type(product=product) == expected, product


def test_generic_two_component_is_last_resort():
    assert annotate.infer_sensor_type(
        product="two-component system sensor protein") == "two-component"


def test_uncharacterized_is_returned_honestly():
    assert annotate.infer_sensor_type(product="hypothetical protein") \
        == annotate.UNCHARACTERIZED
    assert annotate.infer_sensor_type() == annotate.UNCHARACTERIZED


def test_pfam_fallback_only_uses_sensing_domains():
    # HAMP/DHp/HATPase_c are shared by every kinase and say nothing about input
    assert annotate.infer_sensor_type(pfam_hits={"PF00672", "PF00512"}) \
        == annotate.UNCHARACTERIZED
    assert "PAS" in annotate.infer_sensor_type(pfam_hits={"PF01261"})


def test_pfam_table_has_no_junk_entries():
    """The upstream table carried a 'PF01NaN': '' entry."""
    for acc, label in annotate.SENSOR_PFAM.items():
        assert acc.startswith("PF") and acc[2:].isdigit(), acc
        assert label


def test_pfam_versions_are_stripped():
    assert "PAS" in annotate.infer_sensor_type(pfam_hits={"PF01261.20"})


def test_cross_sensor_requires_two_known_labels():
    assert annotate.cross_sensor("nitrate/nitrite", "metal_copper")
    assert not annotate.cross_sensor("nitrate/nitrite", "nitrate/nitrite")


def test_uncharacterized_is_not_evidence_of_difference():
    """Otherwise unlabelled proteins masquerade as interesting pairings and
    flood the top of a ranking."""
    assert not annotate.cross_sensor(annotate.UNCHARACTERIZED, "metal_copper")
    assert not annotate.cross_sensor("", "metal_copper")


def test_entrez_refuses_a_placeholder_email():
    """NCBI's policy requires a real contact; the upstream script defaulted to
    researcher@example.com, which gets the caller's IP throttled."""
    with pytest.raises(ValueError, match="contact email"):
        annotate.fetch_ncbi_summaries(["WP_1"], email="researcher@example.com")
    with pytest.raises(ValueError, match="contact email"):
        annotate.fetch_ncbi_summaries(["WP_1"], email="")


def test_entrez_email_has_no_default():
    import inspect
    sig = inspect.signature(annotate.fetch_ncbi_summaries)
    assert sig.parameters["email"].default is inspect.Parameter.empty


# =========================================================== validate

class _J:
    def __init__(self, junction, clean=True, flag=None):
        self.junction = junction
        # A real Junction derives clean from flag; keep the two consistent
        # whenever a flag is supplied so a stub cannot assert something the
        # real class could never produce.
        self.flag = "" if flag is None else flag
        self.clean = (self.flag == "") if flag is not None else clean


def test_contaminant_in_kinase_annotation_fails():
    ann = {"WP_1": {"gene": "ftsz", "title": "Cell division protein FtsZ"}}
    c = validate.check_no_contaminants(ann)
    assert c.status == validate.FAIL
    assert validate.exit_code([c]) == 1


def test_clean_annotation_passes():
    ann = {"WP_1": {"gene": "narx", "title": "Nitrate sensor NarX"}}
    assert validate.check_no_contaminants(ann).status == validate.PASS


def test_missing_annotation_warns_rather_than_crashing():
    assert validate.check_no_contaminants({}).status == validate.WARN


def test_published_junction_drift_fails():
    c = validate.check_published_junction({"NarX": _J(205)})
    assert c.status == validate.FAIL
    assert "drifted" in c.message


def test_published_junction_correct_passes():
    assert validate.check_published_junction({"NarX": _J(218)}).status == validate.PASS


def test_absent_reference_kinase_warns():
    assert validate.check_published_junction({}).status == validate.WARN


def test_total_flag_rate_fails():
    js = {f"p{i}": _J(100, clean=False) for i in range(10)}
    c = validate.check_junction_flag_rate(js)
    assert c.status == validate.FAIL


def test_realistic_flag_rate_passes():
    """Real mined sets run ~70-75% flagged; that is expected, not a failure."""
    js = {f"p{i}": _J(100, clean=(i < 3)) for i in range(10)}
    assert validate.check_junction_flag_rate(js).status == validate.PASS


def test_unannotated_parents_do_not_count_against_the_caller():
    """Without a HAMP annotation every call is flagged by construction.

    Counting those parents made the check fail on a correct run: on 4,161
    mined kinases with annotations withheld the rate is exactly 100%.
    """
    js = {f"p{i}": _J(100, flag="no-HAMP-annotation") for i in range(90)}
    js.update({f"a{i}": _J(100, flag="" if i < 3 else "junction-outside-annotated-HAMP")
               for i in range(10)})
    c = validate.check_junction_flag_rate(js)
    assert c.status == validate.PASS
    assert "7/10" in c.message
    assert "90 unannotated parents excluded" in c.message


def test_all_unannotated_warns_rather_than_passing_or_failing():
    js = {f"p{i}": _J(100, flag="no-HAMP-annotation") for i in range(10)}
    c = validate.check_junction_flag_rate(js)
    assert c.status == validate.WARN
    assert "says nothing about the caller" in c.message


def test_broken_caller_is_still_caught_among_annotated_parents():
    js = {f"a{i}": _J(100, flag="junction-outside-annotated-HAMP") for i in range(10)}
    js.update({f"p{i}": _J(100, flag="no-HAMP-annotation") for i in range(50)})
    assert validate.check_junction_flag_rate(js).status == validate.FAIL


def test_product_not_containing_cds_fails():
    plan = [{"chimera_id": "C1", "product_contains_cds": True},
            {"chimera_id": "C2", "product_contains_cds": False}]
    c = validate.check_products_contain_cds(plan)
    assert c.status == validate.FAIL
    assert "C2" in c.message


def test_all_products_good_passes():
    plan = [{"chimera_id": "C1", "product_contains_cds": True}]
    assert validate.check_products_contain_cds(plan).status == validate.PASS


def test_warn_is_not_a_failure():
    """The PASS/WARN/FAIL distinction is the point: a missing organism must not
    break CI, a classifier regression must."""
    warns = [validate.check_no_contaminants({}),
             validate.check_published_junction({})]
    assert all(c.status == validate.WARN for c in warns)
    assert validate.exit_code(warns) == 0


def test_annotation_coverage_warns_on_missing_system(tmp_path):
    f = tmp_path / "ref.tsv"
    f.write_text("system_name\thk_swiss_prot_keywords\trr_swiss_prot_keywords\t"
                 "working_in_user_system\nNarXL\tnarx\tnarl\tyes\n")
    systems = targets.load_reference_systems(f)
    c = validate.check_annotation_coverage(
        systems, {"WP_1": {"title": "something else"}}, "HK")
    assert c.status == validate.WARN
    assert "NarXL" in c.message


def test_annotation_coverage_passes_when_found(tmp_path):
    f = tmp_path / "ref.tsv"
    f.write_text("system_name\thk_swiss_prot_keywords\trr_swiss_prot_keywords\t"
                 "working_in_user_system\nNarXL\tnarx\tnarl\tyes\n")
    systems = targets.load_reference_systems(f)
    c = validate.check_annotation_coverage(
        systems, {"WP_1": {"title": "Nitrate sensor NarX"}}, "HK")
    assert c.status == validate.PASS


def test_run_all_and_report():
    checks = validate.run_all(
        annotation={"WP_1": {"gene": "narx", "title": "NarX"}},
        junctions={"NarX": _J(218)},
        plan=[{"chimera_id": "C1", "product_contains_cds": True}])
    assert len(checks) == 5
    text = validate.report(checks)
    assert "GT-" in text
    # failures must sort to the top
    bad = validate.run_all(annotation={"WP_1": {"gene": "ftsz"}})
    assert validate.report(bad).splitlines()[2].startswith("[FAIL]")


def test_check_as_dict_is_serialisable():
    import json
    c = validate.check_no_contaminants({"WP_1": {"gene": "ftsz"}})
    json.dumps(c.as_dict())


def test_coverage_check_does_not_pass_vacuously():
    """A check that verified nothing must not report PASS. With no working
    system in the reference table there is no criterion to meet."""
    c = validate.check_annotation_coverage([], {"WP_1": {"title": "x"}}, "HK")
    assert c.status == validate.WARN
    assert "not checked" in c.message


def test_coverage_check_ignores_non_working_systems(tmp_path):
    f = tmp_path / "ref.tsv"
    f.write_text("system_name\thk_swiss_prot_keywords\trr_swiss_prot_keywords\t"
                 "working_in_user_system\nOther\tnarx\tnarl\tno\n")
    systems = targets.load_reference_systems(f)
    c = validate.check_annotation_coverage(
        systems, {"WP_1": {"title": "Nitrate sensor NarX"}}, "HK")
    assert c.status == validate.WARN
