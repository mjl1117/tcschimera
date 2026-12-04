#!/usr/bin/env python3
"""Checks for the parts of find_prostt5_crossovers.py that need no model.

Run with ``python scripts/test_find_prostt5_crossovers.py`` (or under pytest).
The ProstT5 translation itself is not covered here — it needs torch and an
11 GB download — but everything that indexes residues is, because that is
where the previous version went wrong.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from find_prostt5_crossovers import (load_sequences,  # noqa: E402
                                     score_crossover_points, shuffled_baseline,
                                     three_di_match)

SCRIPT = Path(__file__).resolve().parent / "find_prostt5_crossovers.py"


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


def test_several_fastas_merge_with_first_file_winning():
    """The screen's parents are split across FASTAs, so the loader takes
    several. Precedence must be the order given, and the source of each
    sequence must be recoverable — that is what makes a later disagreement
    between a pairs table and a re-curated FASTA diagnosable."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "a.faa").write_text(">P1\nAAAA\n>P2\nCCCC\n")
        (tmp / "b.faa").write_text(">P2\nDDDD\n>P3\nEEEE\n")
        seqs, source = load_sequences([tmp / "a.faa", tmp / "b.faa"])
        assert seqs == {"P1": "AAAA", "P2": "CCCC", "P3": "EEEE"}
        assert source["P2"].endswith("a.faa")       # first file wins
        assert source["P3"].endswith("b.faa")
        # A single path, not in a list, must still work.
        single, _ = load_sequences(tmp / "b.faa")
        assert single == {"P2": "DDDD", "P3": "EEEE"}


def test_parents_missing_from_the_fasta_are_refused_not_quietly_dropped():
    """A pairs table whose parents are absent used to cost rows silently.

    As wired, this stage was given ``hk_reps.faa``, which held 12 of the 50-
    pair screen's 56 parents; it would have written a plausible-looking table
    covering a fraction of the pairs under the same filename a full run uses.
    The run must fail and name what is missing instead.
    """
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "pairs.tsv").write_text(
            "acceptor\tdonor\tjunction_pos_a\tjunction_pos_b\n"
            "P1\tP2\t30\t30\n"
            "P1\tGONE\t30\t30\n")
        (tmp / "seqs.faa").write_text(">P1\n" + "A" * 80 + "\n>P2\n" + "C" * 80 + "\n")
        cmd = [sys.executable, str(SCRIPT),
               "--pairs", str(tmp / "pairs.tsv"),
               "--hk_fasta", str(tmp / "seqs.faa"),
               "--outdir", str(tmp / "out")]
        p = subprocess.run(cmd, capture_output=True, text=True)
        assert p.returncode != 0, "a missing parent must fail the run"
        assert "GONE" in p.stdout + p.stderr
        assert "1 of 3 pairs" in p.stdout + p.stderr or "costs 1 of 2" in p.stdout + p.stderr
        # and no output file was written under the name a full run would use
        assert not (tmp / "out" / "prostt5_crossover_scores.tsv").exists()


def test_a_position_everyone_agrees_on_scores_zero_excess():
    """The defect the excess score exists to fix.

    Build a pool where every protein carries the same conserved block around
    its own anchor and differs elsewhere. At the anchor the real partner
    matches — but so does everyone, so the baseline is 1.0 and the excess must
    be 0. Away from the anchor only the real partner matches, the baseline is
    0, and the excess must be 1. The raw three_di_match cannot tell those two
    situations apart; that is why it ranked the conserved motif top.
    """
    motif = "nvvvvvv"                      # the shared, conserved block
    pool_ids = [f"P{i}" for i in range(6)]
    three_di = {}
    for i, pid in enumerate(pool_ids):
        # distinct filler per protein, identical motif at residues 51..57
        three_di[pid] = (chr(ord("a") + i) * 50) + motif + (chr(ord("a") + i) * 50)
    anchor_of = {pid: 51 for pid in pool_ids}

    acceptor, donor = pool_ids[0], pool_ids[1]
    base, partners = shuffled_baseline(
        acceptor_id=acceptor, acceptor_3di=three_di[acceptor],
        acceptor_anchor=51, pool=pool_ids, three_di=three_di,
        anchor_of=anchor_of, exclude=(donor,), n=30, half_window=10, seed=0)
    assert donor not in partners, "the real partner must be excluded"
    assert len(partners) == 4, partners

    # inside the shared motif: everyone agrees, so the baseline saturates
    for offset in range(0, 7):
        assert base[offset] == 1.0, (offset, base[offset])
    # outside it: nobody agrees, because every filler differs
    for offset in (-10, -5, -1, 8, 10):
        assert base[offset] == 0.0, (offset, base[offset])

    df = score_crossover_points(acceptor, donor, three_di[acceptor],
                                three_di[donor], 51, 51, half_window=10)
    by_offset = dict(zip(df.offset_from_junction, df.three_di_match))
    # the raw score cannot separate these two positions ...
    assert by_offset[0] == 1.0
    assert by_offset[3] == 1.0
    # ... but the excess does: both are inside the motif, so both are worthless
    assert by_offset[0] - base[0] == 0.0
    assert by_offset[3] - base[3] == 0.0
    # and a position only this pair shares would score a full +1
    assert 1.0 - base[-5] == 1.0


def test_the_baseline_draw_is_reproducible_and_excludes_the_acceptor():
    pool_ids = [f"P{i}" for i in range(40)]
    three_di = {p: "dvqpkl" * 30 for p in pool_ids}
    anchor_of = {p: 60 for p in pool_ids}
    kw = dict(acceptor_id="P0", acceptor_3di=three_di["P0"], acceptor_anchor=60,
              pool=pool_ids, three_di=three_di, anchor_of=anchor_of,
              exclude=("P1",), n=10, half_window=5, seed=0)
    first = shuffled_baseline(**kw)[1]
    assert shuffled_baseline(**kw)[1] == first, "the draw must be reproducible"
    assert "P0" not in first and "P1" not in first
    assert len(first) == 10
    assert shuffled_baseline(**{**kw, "seed": 1})[1] != first, \
        "a different seed must give a different draw"


def test_ranking_is_on_excess_not_on_the_raw_binary_match():
    """Guard against the sort regressing to three_di_match + |offset|."""
    import ast
    tree = ast.parse(SCRIPT.read_text())
    sorts = [n for n in ast.walk(tree)
             if isinstance(n, ast.Call)
             and isinstance(n.func, ast.Attribute)
             and n.func.attr == "sort_values"]
    assert sorts, "no sort_values call found"
    for call in sorts:
        keys = call.args[0] if call.args else None
        if keys is None:
            for kw in call.keywords:
                if kw.arg == "by":
                    keys = kw.value
        assert isinstance(keys, ast.List), "sort keys must be a literal list"
        names = [e.value for e in keys.elts if isinstance(e, ast.Constant)]
        assert names[0] == "excess", \
            f"the primary sort key must be `excess`, got {names}"
        assert "three_di_match" not in names, \
            ("ranking on the binary match is the defect: the window ties at "
             "1.0 and |offset| then decides everything")


def test_generation_budget_counts_generated_tokens_only():
    """The length budget must not be expressed with max_length/min_length.

    For an encoder-decoder model those count the whole decoder sequence
    including the <pad> decoder-start token, so ``max_length=len(aa)+2``
    budgeted one start plus len(aa)+1 states. ProstT5 generally emits no EOS,
    so generation filled the budget and every string came out one state too
    long — 5 of 56 parents rejected on the first real run.

    This is an AST walk rather than a grep so that a commented-out or
    re-formatted ``max_length=`` cannot satisfy it, and so that it fails if
    the keywords come back under any spelling.
    """
    import ast
    tree = ast.parse(SCRIPT.read_text())
    calls = [n for n in ast.walk(tree)
             if isinstance(n, ast.Call)
             and isinstance(n.func, ast.Attribute)
             and n.func.attr == "generate"]
    assert calls, "no model.generate(...) call found — has the call been renamed?"
    for call in calls:
        kw = {k.arg for k in call.keywords}
        assert "max_new_tokens" in kw and "min_new_tokens" in kw, \
            f"generate() must budget with *_new_tokens; got {sorted(kw)}"
        assert not {"max_length", "min_length"} & kw, \
            ("max_length/min_length count the decoder-start token and "
             "over-generate by one state; use *_new_tokens")
        assert "repetition_penalty" not in kw, \
            ("repetition_penalty biases against the long uniform runs that "
             "helices and coils produce; see module docstring defect 4")
        assert "do_sample" in kw, "sampling must be set explicitly, and off"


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
