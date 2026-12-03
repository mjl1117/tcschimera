"""Score this tool's junction calls against an existing project's own convention.

When a project has already built chimeras, "correct" does not mean matching the
published fusions — it means reproducing *that project's* calls. This module
takes a manifest of built chimeras plus their parent sequences, works out what
junction each one actually used, and compares it against what
:func:`tcschimera.crossovers.map_sk_crossover` would have predicted.

What the four counts mean
------------------------
The headline number is not accuracy. It is the split between two kinds of
wrongness:

``concordant``
    The call matched the project's junction.
``flagged_error``
    The call was wrong **and** carried a flag. This is a usable output: a human
    inspects flagged parents anyway, so the error costs review time, not a build.
``silent_error``
    The call was wrong and carried no flag. This is the only count that
    represents a defect, because nothing would have told you to look.
``unplaced``
    The mapper refused (``query_residue is None``). An honest refusal, not an error.

A tool with more flagged errors and fewer silent errors is strictly better than
one with a higher raw accuracy and silent failures, which is why these are never
collapsed into a single percentage.

Conventions
-----------
Junctions are compared in the **inclusive** convention that this package uses
throughout: the N-terminal parent contributes residues ``1..j_sensor`` and the
C-terminal parent contributes ``j_kinase+1..end``. A project that cuts *before*
the junction residue instead produces a constant offset of exactly ``-1``.
:func:`detect_offset` finds such an offset so it can be subtracted deliberately
rather than discovered as a mysterious one-residue disagreement.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field

from . import crossovers
from .pairs import flag_text, sk_part_factory


@dataclass(frozen=True)
class Inferred:
    """The junction a built chimera actually used, read back from its sequence."""

    chimera_id: str
    sensor: str
    kinase: str
    j_sensor: int | None        # sensor contributes 1..j_sensor (inclusive convention)
    j_kinase: int | None        # kinase contributes j_kinase+1..end
    ambiguity: int = 0          # total residues the seam could slide (back + forward)
    slide_back: int = 0         # residues it could slide EARLIER and still match
    slide_forward: int = 0      # residues it could slide LATER and still match
    note: str = ""

    @property
    def slide(self) -> tuple[int, int]:
        """The slide window as ``(back, forward)``.

        Kept separate from :attr:`ambiguity` because the two directions are not
        interchangeable: a seam that can slide 3 residues later and none earlier
        has ``ambiguity == 3``, and treating that as a symmetric +/-3 tolerance
        would credit a prediction 3 residues *early* that no sequence evidence
        supports.
        """
        return self.slide_back, self.slide_forward

    @property
    def resolved(self) -> bool:
        return self.j_sensor is not None and self.j_kinase is not None


def _common_prefix(a: str, b: str) -> int:
    n = 0
    for x, y in zip(a, b):
        if x != y:
            break
        n += 1
    return n


def infer_junction(chimera_id: str, chimera_seq: str, sensor_seq: str,
                   kinase_seq: str) -> Inferred:
    """Recover the junction a built chimera used, without assuming its numbering.

    The sensor contribution is the longest common prefix of the chimera and the
    sensor parent; the kinase contribution is located by finding the remaining
    suffix inside the kinase parent.

    ``ambiguity`` reports how far the seam could slide and still match — when the
    two parents happen to agree on residues either side of the junction, the
    boundary is genuinely underdetermined by sequence alone, and a nominal
    disagreement of 1-2 residues there is not evidence of a wrong call.
    """
    if not chimera_seq or not sensor_seq or not kinase_seq:
        return Inferred(chimera_id, "", "", None, None, note="empty sequence")

    j_sensor = _common_prefix(chimera_seq, sensor_seq)
    if j_sensor == 0:
        return Inferred(chimera_id, "", "", None, None,
                        note="chimera does not start with the sensor parent")

    suffix = chimera_seq[j_sensor:]
    if not suffix:
        return Inferred(chimera_id, "", "", None, None,
                        note="chimera is identical to the sensor parent")

    start = kinase_seq.find(suffix)
    if start < 0:
        return Inferred(chimera_id, "", "", None, None,
                        note="chimera suffix not found in the kinase parent")
    if kinase_seq.find(suffix, start + 1) >= 0:
        return Inferred(chimera_id, "", "", None, None,
                        note="chimera suffix occurs more than once in the kinase parent")

    # How far could the boundary slide and still explain the same chimera?
    #
    # The split (j, k) means chimera == sensor[:j] + kinase[k:]. Sliding it one
    # residue later is an equally valid explanation exactly when sensor[j] ==
    # kinase[k], because that position is currently credited to the kinase and
    # the sensor would supply the same residue. Sliding one earlier is valid
    # when sensor[j-1] == kinase[k-1], by the same argument in reverse. The two
    # directions are different comparisons and both have to be counted.
    forward = 0
    while (j_sensor + forward < len(sensor_seq)
           and start + forward < len(kinase_seq)
           and sensor_seq[j_sensor + forward] == kinase_seq[start + forward]):
        forward += 1
    backward = 0
    while (j_sensor - 1 - backward >= 0
           and start - 1 - backward >= 0
           and sensor_seq[j_sensor - 1 - backward] == kinase_seq[start - 1 - backward]):
        backward += 1
    return Inferred(chimera_id, "", "", j_sensor, start,
                    ambiguity=forward + backward,
                    slide_back=backward, slide_forward=forward)


def detect_offset(inferred: list[Inferred],
                  predicted: dict[str, int | None]) -> tuple[int, Counter]:
    """Find a constant offset between a project's numbering and this tool's.

    Returns ``(modal_offset, distribution)``. A tight distribution around one
    non-zero value is a convention difference and should be subtracted before
    scoring; a broad distribution means the conventions do not differ by a
    constant and the comparison needs rethinking rather than correcting.
    """
    deltas: Counter = Counter()
    for inf in inferred:
        p = predicted.get(inf.sensor)
        if inf.j_sensor is not None and p is not None:
            deltas[p - inf.j_sensor] += 1
    if not deltas:
        return 0, deltas
    return deltas.most_common(1)[0][0], deltas


# ---------------------------------------------------------------------------
# The policy decision. See the note in the module docs and the README.
# ---------------------------------------------------------------------------

#: Residues either side of the observed junction that an underdetermined seam
#: may be credited for. A coiled-coil heptad repeats every 7 residues, so a
#: placement more than 3 residues away sits at a different heptad position and
#: packs differently — it is not an interchangeable description of the same
#: junction even when sequence cannot distinguish the two. This caps the credit
#: that :attr:`Inferred.slide` can buy; it is not a tolerance in its own right.
MAX_SLIDE_CREDIT = 3


def is_concordant(predicted: int, observed: int, *, offset: int = 0,
                  ambiguity: int = 0, slide: tuple[int, int] | None = None,
                  hamp: tuple[int, int] | None = None,
                  max_slide: int = MAX_SLIDE_CREDIT) -> bool:
    """Decide whether one predicted junction counts as matching the project's.

    **The policy: exact agreement after offset correction, widened only by the
    slide a seam measurably permits, and never by a flat tolerance.**

    The three candidate policies and why this one:

    *Exact match only* is the strictest and easiest to defend, but it scores a
    genuinely underdetermined seam as an error. When two parents agree on the
    residues either side of a junction, the boundary is not a fact about the
    construct — several placements describe the same molecule, and calling one
    of them "wrong" measures the arbitrariness of the manifest, not the mapper.

    *A flat +/-1* is the common choice in the chimera literature and the easiest
    for a reader to interpret. It is rejected here because this module exists
    to surface one-residue convention differences (inclusive versus exclusive
    cutting, motif-position disagreements). A blanket +/-1 would absorb exactly
    the signal :func:`detect_offset` is built to expose, and a systematic
    off-by-one would read as 100% concordance.

    *Measured slide*, used here: credit a disagreement only when the built
    chimera's own sequence cannot distinguish the two placements, and only in
    the direction it actually permits. That makes the criterion vary per pair,
    which is the cost; the benefit is that every unit of tolerance is evidence
    from the construct rather than a constant someone chose.

    Three constraints keep that from becoming a loophole:

    1. **Direction.** ``slide`` is ``(back, forward)`` from
       :attr:`Inferred.slide`. A seam that can only slide later earns no credit
       for a prediction that is early. Passing only ``ambiguity`` falls back to
       a symmetric window, which over-credits; prefer ``slide``.
    2. **Magnitude.** Credit is capped at ``max_slide``
       (:data:`MAX_SLIDE_CREDIT`), because beyond that the placements differ in
       heptad position and are not interchangeable.
    3. **Plausibility.** With ``hamp`` supplied, a non-exact match is credited
       only if the corrected prediction lands inside the annotated HAMP domain.
       A junction outside the domain is not an alternative description of a
       mid-HAMP crossover, however well the seam happens to slide.

    An exact match is always concordant and is never subject to 2 or 3.

    Parameters
    ----------
    predicted:
        Junction residue from :func:`~tcschimera.crossovers.map_sk_crossover`.
    observed:
        Junction residue inferred from the built chimera.
    offset:
        Constant convention offset from :func:`detect_offset`, already known to
        apply across the whole set. Subtracted from ``predicted`` before
        comparing, so a convention difference is removed deliberately once
        rather than forgiven per pair.
    ambiguity:
        Total residues the seam could slide. Used only when ``slide`` is absent.
    slide:
        ``(back, forward)`` slide window; preferred over ``ambiguity``.
    hamp:
        The parent's annotated HAMP bounds, if known.
    max_slide:
        Cap on credited slide. Set to 0 for exact-match-only scoring, which is
        worth reporting alongside the default when the numbers differ.
    """
    corrected = predicted - offset
    delta = corrected - observed
    if delta == 0:
        return True

    back, forward = slide if slide is not None else (ambiguity, ambiguity)
    back = min(max(back, 0), max_slide)
    forward = min(max(forward, 0), max_slide)

    # delta < 0 means the prediction is EARLIER than observed, which the seam
    # permits only to the extent it can slide back.
    if not (-back <= delta <= forward):
        return False

    if hamp is not None:
        lo, hi = hamp
        if not (lo <= corrected <= hi):
            return False
    return True


@dataclass
class Report:
    """Concordance of one scoring arm (annotations supplied, or not)."""

    arm: str
    n_pairs: int = 0
    placed: int = 0
    concordant: int = 0
    flagged_error: int = 0
    silent_error: int = 0
    unplaced: int = 0
    chimeras_reconstructed: int = 0
    offset: int = 0
    offset_distribution: Counter = field(default_factory=Counter)
    rows: list[dict] = field(default_factory=list)

    @property
    def silent_error_rate(self) -> float:
        """Fraction of *placed* calls that were wrong with no flag. The defect rate."""
        return self.silent_error / self.placed if self.placed else 0.0

    def summary(self) -> str:
        return (f"[{self.arm}] {self.n_pairs} chimeras · placed {self.placed} · "
                f"concordant {self.concordant} · flagged errors {self.flagged_error} · "
                f"silent errors {self.silent_error} · unplaced {self.unplaced} · "
                f"whole chimeras reproduced {self.chimeras_reconstructed}/{self.n_pairs}")


def score(manifest: list[dict], seqs: dict[str, str],
          annot: dict[str, tuple[int, int]] | None = None,
          arm: str | None = None, offset: int | None = None) -> Report:
    """Score the mapper against a project's built chimeras.

    Parameters
    ----------
    manifest:
        One dict per built chimera with keys ``chimera_id``, ``sensor``,
        ``kinase`` and ``chimera_seq``.
    seqs:
        ``{part_id: protein_seq}`` for every parent named in the manifest.
    annot:
        HAMP coordinates to supply to the mapper, or ``None`` for the
        unannotated arm. Run both and compare — that difference is the entire
        argument for recovering coordinates.
    offset:
        Force a convention offset instead of detecting one.

    A whole chimera counts as reproduced only when **both** parents' junctions
    are concordant, since one wrong call is one wrong construct.
    """
    arm = arm or ("annotated" if annot else "unannotated")
    rep = Report(arm=arm)
    part_of = sk_part_factory(seqs, annot)

    inferred: list[Inferred] = []
    for row in manifest:
        cid = row["chimera_id"]
        s, k = row["sensor"], row["kinase"]
        if s not in seqs or k not in seqs:
            inferred.append(Inferred(cid, s, k, None, None, note="parent sequence missing"))
            continue
        inf = infer_junction(cid, row["chimera_seq"], seqs[s], seqs[k])
        inferred.append(Inferred(cid, s, k, inf.j_sensor, inf.j_kinase,
                                 inf.ambiguity, inf.slide_back,
                                 inf.slide_forward, inf.note))

    calls: dict[str, crossovers.Mapped] = {}
    for pid in {p for inf in inferred for p in (inf.sensor, inf.kinase) if p in seqs}:
        calls[pid] = crossovers.map_sk_crossover(part_of(pid))

    predicted = {pid: m.query_residue for pid, m in calls.items()}
    if offset is None:
        rep.offset, rep.offset_distribution = detect_offset(inferred, predicted)
    else:
        rep.offset = offset

    for inf in inferred:
        rep.n_pairs += 1
        both_ok = True
        row: dict = {"chimera_id": inf.chimera_id, "note": inf.note,
                     "ambiguity": inf.ambiguity}
        for side, pid, obs in (("sensor", inf.sensor, inf.j_sensor),
                               ("kinase", inf.kinase, inf.j_kinase)):
            m = calls.get(pid)
            pred = m.query_residue if m else None
            flag = flag_text(m.flag) if m else "no-call"
            row[f"{side}_predicted"] = pred
            row[f"{side}_observed"] = obs
            row[f"{side}_flag"] = flag
            if pred is None or obs is None:
                rep.unplaced += 1
                both_ok = False
                row[f"{side}_verdict"] = "unplaced"
                continue
            rep.placed += 1
            ok = is_concordant(pred, obs, offset=rep.offset,
                               slide=inf.slide,
                               hamp=(annot or {}).get(pid))
            if ok:
                rep.concordant += 1
                row[f"{side}_verdict"] = "concordant"
            else:
                both_ok = False
                if flag:
                    rep.flagged_error += 1
                    row[f"{side}_verdict"] = "flagged_error"
                else:
                    rep.silent_error += 1
                    row[f"{side}_verdict"] = "silent_error"
        if both_ok:
            rep.chimeras_reconstructed += 1
        rep.rows.append(row)
    return rep


def compare_arms(manifest: list[dict], seqs: dict[str, str],
                 annot: dict[str, tuple[int, int]]) -> tuple[Report, Report]:
    """Score with and without annotations. The pair is the result worth reporting."""
    return (score(manifest, seqs, annot=None, arm="unannotated"),
            score(manifest, seqs, annot=annot, arm="annotated"))
