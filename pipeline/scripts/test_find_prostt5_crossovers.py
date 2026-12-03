#!/usr/bin/env python3
"""Checks for the parts of find_prostt5_crossovers.py that need no model.

Run with ``python scripts/test_find_prostt5_crossovers.py`` (or under pytest).
The ProstT5 translation itself is not covered here — it needs torch and a
2.5 GB download — but everything that indexes residues is, because that is
where the previous version went wrong.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from find_prostt5_crossovers import score_crossover_points, three_di_match  # noqa: E402


def test_match_is_binary():
    assert three_di_match("d", "d") == 1.0
    assert three_di_match("d", "v") == 0.0


def test_windows_align_on_the_called_junction():
    """Two parents whose junctions sit at different residue numbers must be
    compared junction to junction. Identical 3Di around each junction must
    score 1.0 across the window even though the absolute numbers differ."""
    motif = "dvvqpkl" * 20
    acceptor = "a" * 50 + motif
    donor = "a" * 120 + motif
    df = score_crossover_points("A", "D", acceptor, donor, 51, 121,
                                half_window=20)
    assert len(df) == 41                      # -20..+20 inclusive
    assert (df["three_di_match"] == 1.0).all()
    # the junction itself is offset 0, and the reported residues differ
    centre = df[df["offset_from_junction"] == 0].iloc[0]
    assert centre["acceptor_residue"] == 51
    assert centre["donor_residue"] == 121
    assert df["acceptor_residue"].iloc[0] == 31
    assert df["acceptor_residue"].iloc[-1] == 71


def test_offset_zero_is_the_called_junction():
    """Regression against an off-by-one: anchors are 1-based residue numbers,
    so offset 0 must report the anchor residue itself, not its neighbour."""
    seq = "abcdefghij" * 20
    df = score_crossover_points("A", "D", seq, seq, 100, 100, half_window=3)
    centre = df[df["offset_from_junction"] == 0].iloc[0]
    assert centre["acceptor_residue"] == 100
    assert centre["acceptor_3di_state"] == seq[99]


def test_divergent_states_score_zero():
    df = score_crossover_points("A", "D", "a" * 200, "v" * 200, 100, 100,
                                half_window=15)
    assert (df["three_di_match"] == 0.0).all()


def test_window_running_off_a_terminus_is_skipped_not_clamped():
    """The old code clamped with max(0, start - 10), which misaligned one
    parent against the other. Skipping is the honest option."""
    # too close to the N-terminus
    assert score_crossover_points("A", "D", "a" * 200, "a" * 200, 5, 100).empty
    # ...and to the C-terminus
    assert score_crossover_points("A", "D", "a" * 200, "a" * 200, 100, 195).empty


def test_both_parents_are_checked_for_room():
    """A window that fits the acceptor but not the donor must still be
    skipped — checking only one parent is how a misalignment creeps in."""
    assert score_crossover_points("A", "D", "a" * 400, "a" * 110, 200, 100,
                                  half_window=20).empty


def test_wrong_input_table_is_refused_not_reported_as_empty():
    """The defect this rewiring fixes: pointed at the regulator DBD-swap
    table, the old script filtered out every row and announced 'no candidates
    found'. A table without acceptor/donor columns must now be an error."""
    import subprocess
    import tempfile

    script = Path(__file__).with_name("find_prostt5_crossovers.py")
    with tempfile.TemporaryDirectory() as tmp:
        wrong = Path(tmp) / "chimera_candidates.tsv"
        wrong.write_text("protein_id\tchimera_type\nWP_1\tRR_DBD_swap\n")
        fasta = Path(tmp) / "hk.faa"
        fasta.write_text(">WP_1\nMACDEFGHIK\n")
        proc = subprocess.run(
            [sys.executable, str(script), "--pairs", str(wrong),
             "--hk_fasta", str(fasta), "--outdir", str(Path(tmp) / "out")],
            capture_output=True, text=True)
    assert proc.returncode != 0, "the wrong table was accepted"
    assert "acceptor" in (proc.stdout + proc.stderr)
    # and it must not have written a reassuring empty result
    assert not (Path(tmp) / "out" / "prostt5_crossover_scores.tsv").exists()


def test_no_mod_7_phase_term_survives():
    """Regression. The phase penalty could never fire, and absolute-position
    %7 is not a heptad register. Assert it has not come back, structurally
    rather than by text search — the docstring explains the removal and so
    contains the expression."""
    import ast
    src = Path(__file__).with_name("find_prostt5_crossovers.py").read_text()
    for node in ast.walk(ast.parse(src)):
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Mod):
            right = node.right
            assert not (isinstance(right, ast.Constant) and right.value == 7), \
                "a mod-7 phase term has been reintroduced"


def test_old_phase_penalty_was_dead_code():
    """Documents the arithmetic claim made in the module docstring: with both
    windows offset by -10 from their own HAMP start, the two deltas are equal
    by construction, so the penalty never fired."""
    def old_phase_ok(i, c_hamp, d_hamp):
        c_pos = max(0, c_hamp - 10) + i
        d_pos = max(0, d_hamp - 10) + i
        return ((c_pos + 1) - c_hamp) % 7 == ((d_pos + 1) - d_hamp) % 7

    assert all(old_phase_ok(i, c, d)
               for c in range(11, 300)
               for d in range(11, 300)
               for i in range(60))
    # It fired only where max(0, ...) clamped one window and not the other,
    # i.e. exactly where the comparison had already become meaningless.
    assert not old_phase_ok(0, 3, 5)


if __name__ == "__main__":
    failed = 0
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
                print(f"PASS {name}")
            except AssertionError as exc:
                failed += 1
                print(f"FAIL {name}: {exc}")
    print(f"\n{failed} failed")
    sys.exit(1 if failed else 0)
