"""Ground-truth checks over a run's outputs.

A design pipeline that silently stops finding known systems has failed in the
way that matters, and no unit test catches it — the code still runs. These
checks ask whether the systems that are *known* to work still come out, and
whether known non-kinases have crept in.

Three statuses, and the distinction is the point:

``PASS``
    criterion met.
``WARN``
    criterion unmet for a reason that is not a defect — most often the organism
    is simply absent from the genome set.
``FAIL``
    criterion unmet in a way that indicates a bug. :func:`exit_code` returns 1
    if any check fails, so this is usable in CI.

Checks are written so that a missing input is a ``WARN``, not a crash: a
partially-complete pipeline should report what it can.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Iterable, Sequence

PASS, WARN, FAIL = "PASS", "WARN", "FAIL"

#: Proteins that pass a HATPase_c-only kinase classifier but are not histidine
#: kinases. Their appearance in kinase annotation means the classifier has
#: regressed to matching the ATPase fold alone.
KNOWN_CONTAMINANTS: tuple[str, ...] = (
    "ftsz", "htpg", "gyrb", "mutl", "hsph", "dnak", "grpe",
)


@dataclass
class Check:
    """One ground-truth criterion and its outcome."""

    check_id: str
    status: str
    message: str
    n_pass: int = 0
    n_fail: int = 0
    detail: list[str] = field(default_factory=list)

    @property
    def failed(self) -> bool:
        return self.status == FAIL

    def as_dict(self) -> dict:
        return {"check_id": self.check_id, "status": self.status,
                "message": self.message, "n_pass": self.n_pass,
                "n_fail": self.n_fail, "detail": ";".join(self.detail)}


def exit_code(checks: Iterable[Check]) -> int:
    """0 unless something actually failed. WARN is not a failure."""
    return 1 if any(c.failed for c in checks) else 0


def report(checks: Sequence[Check]) -> str:
    """Render a short text report, worst first."""
    order = {FAIL: 0, WARN: 1, PASS: 2}
    lines = [f"{len([c for c in checks if c.status == FAIL])} failed, "
             f"{len([c for c in checks if c.status == WARN])} warned, "
             f"{len([c for c in checks if c.status == PASS])} passed", ""]
    for c in sorted(checks, key=lambda c: order.get(c.status, 3)):
        lines.append(f"[{c.status}] {c.check_id}: {c.message}")
    return "\n".join(lines)


# ----------------------------------------------------------------- the checks

def check_annotation_coverage(systems, annotation: dict[str, dict],
                              role: str = "HK",
                              check_id: str = "GT-1") -> Check:
    """Every system known to work must still be detectable in the annotation.

    Absence is a ``WARN``: the organism may not be in the genome set, which is
    a curation choice rather than a bug.
    """
    if not annotation:
        return Check(check_id, WARN,
                     f"{role} annotation unavailable (pipeline incomplete)")
    titles = [(r.get("title") or "").lower() for r in annotation.values()]
    found, missing = [], []
    for s in systems:
        if not s.working:
            continue
        kws = s.hk_keywords if role.upper() == "HK" else s.rr_keywords
        if not kws:
            continue
        (found if any(any(k in t for k in kws) for t in titles)
         else missing).append(s.name)
    if missing:
        return Check(check_id, WARN,
                     f"not detected in {role} annotation: {', '.join(missing)}. "
                     "Add the organism to the genome set and re-run.",
                     n_pass=len(found), n_fail=len(missing), detail=missing)
    if not found:
        # A check that verified nothing must not report PASS. Reaching here
        # means no reference system was marked as working, so there was no
        # criterion to meet — which is a gap in the inputs, not a success.
        return Check(check_id, WARN,
                     f"no working {role} systems in the reference table, so "
                     "coverage was not checked; pass --reference-tcs with "
                     "working_in_user_system=yes rows")
    return Check(check_id, PASS,
                 f"all {len(found)} working {role} systems detected",
                 n_pass=len(found))


def check_no_contaminants(annotation: dict[str, dict],
                          contaminants: Sequence[str] = KNOWN_CONTAMINANTS,
                          check_id: str = "GT-2") -> Check:
    """Known non-kinases must not appear in kinase annotation.

    This one is a ``FAIL``, not a warning: a contaminant means the classifier
    is matching the ATPase fold rather than a histidine kinase, which silently
    inflates every downstream count.
    """
    if not annotation:
        return Check(check_id, WARN, "annotation unavailable")
    hits: list[str] = []
    for pid, row in annotation.items():
        gene = (row.get("gene") or "").lower()
        if gene in contaminants:
            hits.append(f"{pid}={gene}")
    if hits:
        return Check(check_id, FAIL,
                     f"{len(hits)} non-kinase protein(s) in kinase annotation: "
                     f"{', '.join(hits[:5])}"
                     + ("..." if len(hits) > 5 else ""),
                     n_fail=len(hits), detail=hits)
    return Check(check_id, PASS, "no known contaminants in kinase annotation",
                 n_pass=len(annotation))


def check_junction_flag_rate(junctions, max_flagged: float = 0.95,
                             check_id: str = "GT-3") -> Check:
    """The junction caller must still be placing some junctions cleanly.

    A flag rate that reaches 100% means the caller has stopped working rather
    than become cautious, and nothing downstream would say so — every design
    would simply carry a warning.

    The rate is computed over parents that *had* a HAMP annotation only.
    A parent with no annotated HAMP carries ``no-HAMP-annotation`` by
    construction, so a clean call was never available to it; counting those
    parents would make the check fail on a correct run over an unannotated
    set, where 100% flagged is the honest answer rather than a defect.
    Among annotated parents real mined sets run around 70-75% flagged.
    """
    if not junctions:
        return Check(check_id, WARN, "no junctions called (pipeline incomplete)")
    annotated = {p: j for p, j in junctions.items()
                 if "no-HAMP-annotation" not in getattr(j, "flag", "")}
    skipped = len(junctions) - len(annotated)
    note = f" ({skipped} unannotated parents excluded)" if skipped else ""
    if not annotated:
        return Check(check_id, WARN,
                     f"no parent had a HAMP annotation ({len(junctions)} "
                     "junctions, all placed heuristically) — the flag rate "
                     "says nothing about the caller here")
    total = len(annotated)
    flagged = sum(1 for j in annotated.values() if not j.clean)
    rate = flagged / total
    msg = f"{flagged}/{total} annotated junctions flagged ({rate:.0%}){note}"
    if rate >= max_flagged:
        return Check(check_id, FAIL,
                     msg + f" — at or above the {max_flagged:.0%} bound; the "
                     "caller is likely broken rather than cautious",
                     n_pass=total - flagged, n_fail=flagged)
    return Check(check_id, PASS, msg, n_pass=total - flagged, n_fail=flagged)


def check_published_junction(junctions, part_id: str = "NarX",
                             expected: int = 218,
                             check_id: str = "GT-4") -> Check:
    """The reference kinase must still map onto its own published junction.

    If NarX stops landing on Asn218 the junction definitions have drifted from
    the paper they claim to follow, and every other call is suspect.
    """
    j = junctions.get(part_id)
    if j is None:
        return Check(check_id, WARN,
                     f"{part_id} not present in this run, cannot check the "
                     "published junction")
    if j.junction != expected:
        return Check(check_id, FAIL,
                     f"{part_id} mapped to {j.junction}, expected the published "
                     f"{expected} — junction definitions have drifted",
                     n_fail=1)
    return Check(check_id, PASS,
                 f"{part_id} maps onto its published junction {expected}",
                 n_pass=1)


def check_products_contain_cds(plan: Iterable[dict],
                              check_id: str = "GT-5") -> Check:
    """Every simulated assembly product must contain its intended CDS.

    A ``False`` here means the designed oligos would build something other than
    the chimera, so this is always a ``FAIL``.
    """
    rows = list(plan)
    if not rows:
        return Check(check_id, WARN, "no assembly plan to check")
    bad = [r.get("chimera_id", "?") for r in rows
           if not r.get("product_contains_cds")]
    if bad:
        return Check(check_id, FAIL,
                     f"{len(bad)} product(s) do not contain the intended CDS: "
                     f"{', '.join(bad[:5])}" + ("..." if len(bad) > 5 else ""),
                     n_pass=len(rows) - len(bad), n_fail=len(bad), detail=bad)
    return Check(check_id, PASS,
                 f"all {len(rows)} simulated products contain their CDS",
                 n_pass=len(rows))


def run_all(annotation: dict[str, dict] | None = None,
            systems: Sequence = (),
            junctions: dict | None = None,
            plan: Iterable[dict] | None = None) -> list[Check]:
    """Run every applicable check over whatever outputs are available."""
    checks = [
        check_annotation_coverage(systems, annotation or {}, "HK", "GT-1"),
        check_no_contaminants(annotation or {}, check_id="GT-2"),
        check_junction_flag_rate(junctions or {}, check_id="GT-3"),
        check_published_junction(junctions or {}, check_id="GT-4"),
        check_products_contain_cds(plan or [], check_id="GT-5"),
    ]
    return checks
