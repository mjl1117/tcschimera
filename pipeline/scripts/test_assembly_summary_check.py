#!/usr/bin/env python3
"""Checks for the assembly_summary completeness guard in the Snakefile.

The guard lives at parse time in the Snakefile, so it is extracted by source
range and exec'd here rather than imported. That is deliberate: the thing worth
testing is the code the workflow actually runs, not a copy of it.

Why this file exists. The guard used to check only the tail — last line
complete, last row wide enough — while the WorkflowError it raised recommended
`curl -C -`. Those two together produce the one corruption a tail check cannot
see: NCBI regenerates assembly_summary.txt as genomes are added, so a resume
asks for byte N onward of a file the local prefix no longer matches, and you
get an old prefix spliced to a new tail. The real file on 2026-12-04 had
556,171 data rows, 556,170 with 38 columns and exactly one with 28, at byte
246,895,010 — the same offset curl had logged as its resume point. Right size,
complete final line, full-width final row: it passed the old guard entirely.

Run with ``python scripts/test_assembly_summary_check.py`` or under pytest.
"""
import os
import sys
import tempfile
from pathlib import Path

SNAKEFILE = Path(__file__).resolve().parent.parent / "Snakefile"


def load_guard():
    """exec just the guard's source range out of the Snakefile."""
    src = SNAKEFILE.read_text()
    start = src.index("_ASSEMBLY_MIN_COLUMNS = 20")
    end = src.index("_problem = _assembly_summary_problem(")
    namespace = {"os": os}
    exec(src[start:end], namespace)          # noqa: S102 - the point of the test
    return namespace["_assembly_summary_problem"]


PROBE = load_guard()
COLS = 38


def row(accession="GCF_000001.1", n=COLS):
    fields = [accession] + [f"f{i}" for i in range(1, n)]
    return "\t".join(fields)


def write(tmp, body):
    p = Path(tmp) / "assembly_summary.txt"
    p.write_text(body)
    return str(p)


def test_missing_file():
    with tempfile.TemporaryDirectory() as tmp:
        assert PROBE(str(Path(tmp) / "nope.txt")) == "not found"


def test_empty_file():
    with tempfile.TemporaryDirectory() as tmp:
        assert PROBE(write(tmp, "")) == "is empty"


def test_complete_file_passes_and_writes_a_sidecar():
    with tempfile.TemporaryDirectory() as tmp:
        p = write(tmp, "# comment\n# header\n"
                  + "".join(row(f"GCF_{i:06d}.1") + "\n" for i in range(50)))
        assert PROBE(p) is None
        assert os.path.exists(p + ".verified"), "a clean scan must be memoised"
        # and the memoised verdict is still a pass
        assert PROBE(p) is None


def test_truncated_mid_line_is_still_caught():
    """The original failure mode must not regress."""
    with tempfile.TemporaryDirectory() as tmp:
        p = write(tmp, "# c\n# h\n" + row() + "\n" + row()[:40])
        problem = PROBE(p)
        assert "ends mid-line" in problem, problem
        assert not os.path.exists(p + ".verified")


def test_short_final_row_is_still_caught():
    with tempfile.TemporaryDirectory() as tmp:
        p = write(tmp, "# c\n# h\n" + row() + "\n" + row(n=8) + "\n")
        problem = PROBE(p)
        assert "columns" in problem and "cut short" in problem, problem


def test_spliced_file_is_caught_even_though_the_tail_is_perfect():
    """The defect the old guard could not see.

    Every property the old guard checked is satisfied: the file ends with a
    newline and its final row has the full column count. Only a row in the
    middle is torn.
    """
    with tempfile.TemporaryDirectory() as tmp:
        good = [row(f"GCF_{i:06d}.1") for i in range(40)]
        torn = "\t".join(f"f{i}" for i in range(28))      # lost its first cols
        body = "# c\n# h\n" + "\n".join(good[:20] + [torn] + good[20:]) + "\n"
        p = write(tmp, body)

        # the old guard's criteria all pass
        assert body.endswith("\n")
        assert len(body.rstrip("\n").split("\n")[-1].split("\t")) == COLS

        problem = PROBE(p)
        assert problem is not None, "a spliced file must not pass"
        assert "spliced" in problem, problem
        assert "1 with 28" in problem, problem
        assert "-C" in problem, "the message must say not to resume"
        assert not os.path.exists(p + ".verified"), \
            "a failed scan must not be memoised"


def test_the_reported_byte_offset_points_at_the_torn_row():
    """The offset is there to be compared against curl's resume position, so
    it has to be the real byte offset of the row, not an approximation."""
    with tempfile.TemporaryDirectory() as tmp:
        good = [row(f"GCF_{i:06d}.1") for i in range(10)]
        torn = "\t".join(f"f{i}" for i in range(28))
        prefix = "# c\n# h\n" + "\n".join(good[:5]) + "\n"
        body = prefix + torn + "\n" + "\n".join(good[5:]) + "\n"
        p = write(tmp, body)
        problem = PROBE(p)
        expected = len(prefix.encode())
        assert f"byte {expected}" in problem, (problem, expected)
        with open(p, "rb") as fh:
            fh.seek(expected)
            assert fh.readline().rstrip(b"\n").decode() == torn


def test_sidecar_is_invalidated_when_the_file_changes():
    """A stale sidecar must not vouch for a file that has since been spliced."""
    with tempfile.TemporaryDirectory() as tmp:
        p = write(tmp, "# c\n# h\n"
                  + "".join(row(f"GCF_{i:06d}.1") + "\n" for i in range(20)))
        assert PROBE(p) is None
        assert os.path.exists(p + ".verified")
        torn = "\t".join(f"f{i}" for i in range(28))
        with open(p, "a") as fh:                 # append, then splice in a tear
            fh.write(torn + "\n" + row() + "\n")
        os.utime(p, (0, 0))                      # force a different mtime
        problem = PROBE(p)
        assert problem is not None and "spliced" in problem, problem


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
