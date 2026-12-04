"""Find sensor-swap candidate pairs among HAMP-containing histidine kinases.

The screening question is different from the design question. Given hundreds of
mined kinases, which *pairs* are worth the cost of structure prediction? That
is answered by cheap, junction-local comparisons, not by the alignment transfer
in :func:`tcschimera.crossovers.map_sk_crossover` — which is the right tool for
placing a junction precisely on a parent you have already chosen.

Why the junction-centred window, and how wide
---------------------------------------------
Identity over the full Pfam HAMP hit is a poor comparison. PF00672 begins at
TM2, placing its ``ali_from`` some 30-40 residues upstream of the AS-1
junction, so a full-hit identity mixes TM2 sequence diversity into what is
meant to measure AS-1 conservation. Restricting to a window around the
junction is the right fix — but the width matters more than the idea.

Measured on 509 mined kinases, labelling cross-gene pairs in
``{narX} x {cusS, rssA, vanS}`` as compatible after Peruzzi et al. (136 pairs,
2,500 background cross-gene pairs, labels from DIAMOND best-hit gene names):

=========================  =====  ==============  ==============================
metric                       AUC  95% CI          verdict
=========================  =====  ==============  ==============================
``motif_score``            0.668  [0.630, 0.705]  above chance
``seam_fraction``          0.596  [0.557, 0.634]  above chance
``junction_identity`` w=10 0.570  [0.528, 0.615]  above chance
``junction_identity`` w=25 0.490  [0.447, 0.531]  not distinguishable
=========================  =====  ==============  ==============================

A half-width of 25, which an earlier version of this screen used, discards the
signal entirely; it keeps falling with width (0.442 at w=35, below chance).
The mechanism is visible in the data: junction-window identity correlates with
sensor-domain identity at +0.42 at w=10, rising to +0.53 at w=35, so a wide
window is partly re-measuring overall homology — which works *against* the
screen, since a useful partner is by definition divergent in its sensor. Hence
:data:`WINDOW` defaults to 10.

Two things this is not. It is not a strong predictor: AUC 0.57 is weak, and
even the best metric here reaches only 0.67. And the figure the earlier screen
cited for the window — NarX/CusS at ~50%, against 27% for the full HAMP hit —
does not reproduce; it measures 26.1% at w=10 by two independent
implementations of the identity calculation, which agree.

Caveats on the validation, which matter for how much weight it carries: the
labels are proxies, since a *narX homologue* from another organism is not
E. coli NarX; the 136 positive pairs derive from only three published chimeras
and so are not independent observations, which means the confidence interval
understates the biological uncertainty; and 73% of junction calls over real
mined proteins carried a flag. Treat the threshold as a knob for how many
pairs reach structure prediction, informed by but not justified by this.

What is deliberately not here
-----------------------------
An earlier version of this screen carried a ``phase_match`` column computed as
``junction_position % 7``, intended as a coiled-coil heptad register. It is not
one: residue numbering mod 7 equals heptad position only if the coil starts at
residue 1. Measured over 129,286 candidate pairs it agreed at 14.23% against a
14.29% uniform expectation, and because it outranked motif score in the sort it
was choosing which candidates got screened at random. It is replaced by
:func:`tcschimera.register.seam_character_match`, which reads the AS-1 core
positions directly instead of inferring a phase.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Iterable, Iterator

from Bio.Align import PairwiseAligner, substitution_matrices

from . import register

#: The AS-1 crossover motif. ``x`` excludes acidic residues: Peruzzi et al.
#: show N,T,K,H,T at position 2 across five donors, and an acidic residue there
#: marks a spurious match (for example NEM inside the NarX TM2 region).
MOTIF = re.compile(r"N[^DE][MLIV]")

#: Extended consensus for scoring, positions 4 and 5 of the five-residue
#: Peruzzi signature N-x-(M/L)-(L/V/I)-(L/I/V/F).
_POS4 = frozenset("LVI")
_POS5 = frozenset("LIVF")

#: Defaults. ``WINDOW`` is residues either side of the junction compared;
#: ``PAD`` how far past the annotated HAMP start the motif is sought;
#: ``BACK`` how far before it, to absorb HMMER boundary jitter.
#:
#: ``WINDOW`` is 10, not the 25 an earlier screen used, because 25 puts
#: ``junction_identity`` at chance (AUC 0.490, CI [0.447, 0.531]) while 10 is
#: weakly informative (0.570, CI [0.528, 0.615]). See the module docstring.
WINDOW = 10
PAD = 60
BACK = 6
IDENTITY_THRESHOLD = 35.0


def _aligner() -> PairwiseAligner:
    al = PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -10.0
    al.extend_gap_score = -0.5
    al.mode = "global"
    return al


def pct_identity(a: str, b: str, aligner: PairwiseAligner | None = None) -> float:
    """Percent identity over the aligned length of a global BLOSUM62 alignment.

    Reads the aligned sequences from the alignment object directly. An earlier
    implementation parsed the *printed* form of a Biopython alignment, which
    depends on a display format that has changed between releases and fails
    silently when it does.
    """
    if not a or not b:
        return 0.0
    aln = (aligner or _aligner()).align(a, b)[0]
    s1, s2 = str(aln[0]), str(aln[1])
    matches = sum(1 for x, y in zip(s1, s2)
                  if x == y and x not in ("-", "X") and y not in ("-", "X"))
    length = sum(1 for x, y in zip(s1, s2) if not (x == "-" and y == "-"))
    return 100.0 * matches / length if length else 0.0


def motif_score(seq: str, junction: int) -> int:
    """Score the five-residue Peruzzi AS-1 signature, 0-5.

    ``junction`` is 1-based in this package's convention: position 2 of the
    N-x-(M/L/I/V) motif. Position 1 of the signature therefore sits one residue
    5' of it.
    """
    start = junction - 2          # 0-indexed position of the motif's N
    checks = (
        lambda c: c == "N",
        lambda c: c not in "DE",
        lambda c: c in "ML",
        lambda c: c in _POS4,
        lambda c: c in _POS5,
    )
    score = 0
    for k, check in enumerate(checks):
        i = start + k
        if 0 <= i < len(seq) and check(seq[i]):
            score += 1
    return score


def motif_junction(seq: str, hamp_start: int, pad: int = PAD,
                   back: int = BACK) -> int | None:
    """Cheap heuristic: the first N-x-(M/L/I/V) motif after an annotated HAMP start.

    Returns a 1-based junction in **this package's convention** — position 2 of
    the motif, the residue the published NarX Asn218|Met219 boundary falls on.

    .. warning::

       This is **not** the junction caller. It is kept because it is what an
       earlier screen used, and because it is useful for inspecting what the
       motif scan alone would say. It is unreliable: the AS-1 junction sits
       roughly 40 residues *into* HAMP, not at its start (NarX: HAMP 176-228,
       junction 218), so the first motif in a forward window is often a
       spurious early match. On *B. subtilis* LiaS it returns 75 where the
       alignment transfer returns 116 — a 41-residue error that would cut the
       construct at the TM2/AS1 boundary instead of mid-HAMP.

       Use :func:`call_junctions`, which goes through
       :func:`tcschimera.crossovers.map_sk_crossover`.

    Convention note for older output: a screen that reported the motif's
    *first* residue produced junctions exactly one lower than this function.
    Combined with a build that cut before rather than through the junction
    residue, such a chimera's sensor contributes two fewer residues than this
    package gives at the same nominal junction;
    :func:`tcschimera.concordance.detect_offset` finds that.
    """
    if not seq or hamp_start is None:
        return None
    lo = max(0, hamp_start - 1 - back)
    hi = min(len(seq), hamp_start + pad)
    if lo >= hi:
        return None
    m = MOTIF.search(seq, lo, hi)
    if m is None:
        return None
    return m.start() + 2


@dataclass(frozen=True)
class Junction:
    """One kinase's AS-1 junction call plus the windows derived from it."""

    part_id: str
    junction: int                 # 1-based, package convention
    hamp_start: int | None
    window: str                   # junction-centred, for identity comparison
    sensor: str                   # residues 1..junction-1
    score: int                    # Peruzzi 5-position motif score, 0-5
    motif: str                    # the three-residue anchor at the call
    flag: str = ""                # the mapper's flags; "" means a clean call

    @property
    def length(self) -> int:
        return len(self.sensor) + 1

    @property
    def clean(self) -> bool:
        return self.flag == ""


def call_junctions(seqs: dict[str, str],
                   annot: dict[str, tuple[int, int] | int] | None = None,
                   window: int = WINDOW,
                   require_clean: bool = False) -> dict[str, Junction]:
    """Call the AS-1 junction for every sequence, via the alignment transfer.

    This deliberately goes through :func:`tcschimera.crossovers.map_sk_crossover`
    rather than the motif scan in :func:`motif_junction`. There is one junction
    convention and one junction caller in this package, which is the only way
    the screen and the build cannot disagree. It is also the more accurate of
    the two: the mapper bounds its search by the annotated domain and snaps to
    the motif nearest the aligned position, where the forward motif scan takes
    the first match and can land tens of residues early (LiaS: 75 vs 116).

    ``annot`` maps a part id to ``(hamp_start, hamp_end)`` — or to a bare
    ``hamp_start``, which is accepted for convenience. Supply it wherever you
    have it; see :mod:`tcschimera.hamp`.

    Proteins the mapper refuses are omitted rather than given a guessed
    junction. With ``require_clean`` those carrying any flag are omitted too,
    which is the conservative setting for an unattended screen; the default
    keeps them and records the flag so a human can triage.
    """
    from . import crossovers
    from .parts import Part

    out: dict[str, Junction] = {}
    for pid, seq in seqs.items():
        if not seq:
            continue
        a = (annot or {}).get(pid)
        if isinstance(a, (tuple, list)):
            hs, he = (int(a[0]), int(a[1])) if a[0] and a[1] else (None, None)
        elif a:
            hs, he = int(a), None
        else:
            hs, he = None, None
        m = crossovers.map_sk_crossover(
            Part(part_id=pid, role="SK", protein_seq=seq,
                 hamp_start=hs, hamp_end=he, donor_role="both"))
        if m.query_residue is None:
            continue
        flag = m.flag or ""
        if require_clean and flag:
            continue
        j = m.query_residue
        i = j - 1
        left = seq[max(0, i - window):i]
        if len(left) < window:
            left = "X" * (window - len(left)) + left
        out[pid] = Junction(
            part_id=pid, junction=j, hamp_start=hs,
            window=left + seq[i:i + window + 5],
            sensor=seq[:i],
            score=motif_score(seq, j),
            motif=seq[max(0, i - 1):i + 2],
            flag=flag)
    return out


@dataclass
class Pair:
    """A candidate sensor-swap pairing, with the evidence for it."""

    acceptor: str
    donor: str
    junction_acceptor: int
    junction_donor: int
    junction_identity: float
    sensor_identity: float
    motif_score: int                      # combined, 0-10
    seam_fraction: float
    seam_compatible: bool
    seam_pattern_acceptor: str = ""
    seam_pattern_donor: str = ""
    flag_acceptor: str = ""
    flag_donor: str = ""

    @property
    def clean(self) -> bool:
        """Whether *both* parents' junctions were called without a flag.

        One flagged parent is one untrustworthy half of a construct, so this is
        an AND rather than a count.
        """
        return not self.flag_acceptor and not self.flag_donor

    def as_dict(self) -> dict:
        return {
            "acceptor": self.acceptor, "donor": self.donor,
            "junction_acceptor": self.junction_acceptor,
            "junction_donor": self.junction_donor,
            "junction_identity": round(self.junction_identity, 1),
            "sensor_identity": round(self.sensor_identity, 1),
            "motif_score": self.motif_score,
            "seam_fraction": (round(self.seam_fraction, 2)
                              if self.seam_fraction == self.seam_fraction else None),
            "seam_compatible": self.seam_compatible,
            "seam_pattern_acceptor": self.seam_pattern_acceptor,
            "seam_pattern_donor": self.seam_pattern_donor,
            # Carried on every row on purpose. The ranking metrics say nothing
            # about whether the junction they describe was placed from an
            # annotation or guessed, so a reader of this file could not tell a
            # well-founded candidate from a heuristic one without re-running
            # the junction caller.
            "flag_acceptor": self.flag_acceptor,
            "flag_donor": self.flag_donor,
            "clean": self.clean,
        }


def find_pairs(seqs: dict[str, str], junctions: dict[str, Junction],
               identity_threshold: float = IDENTITY_THRESHOLD,
               require_sensor_divergence: bool = True,
               sensor_tail: int = 100) -> list[Pair]:
    """All-vs-all pairing over called junctions.

    A pair is retained when junction identity clears ``identity_threshold`` and
    — with ``require_sensor_divergence`` — the sensor domains are *less* similar
    than the junctions. That asymmetry is the selection: the HAMP junction is
    the conserved element that makes a fusion splice cleanly, and the sensor is
    the variable element that makes the chimera interesting. A pair whose
    sensors are as similar as its junctions is two homologues, not a rewiring.

    Sensor identity is computed over the last ``sensor_tail`` residues, the
    region adjacent to HAMP, since that is what the junction has to accommodate.
    """
    al = _aligner()
    pids = list(junctions)
    pairs: list[Pair] = []
    for i, a in enumerate(pids):
        ja = junctions[a]
        for b in pids[i + 1:]:
            jb = junctions[b]
            jid = pct_identity(ja.window, jb.window, al)
            if jid < identity_threshold:
                continue
            sid = (pct_identity(ja.sensor[-sensor_tail:], jb.sensor[-sensor_tail:], al)
                   if ja.sensor and jb.sensor else float("nan"))
            if require_sensor_divergence and not (sid < jid):
                continue
            seam = register.seam_character_match(
                seqs[a], ja.junction, seqs[b], jb.junction)
            pairs.append(Pair(
                acceptor=a, donor=b,
                junction_acceptor=ja.junction, junction_donor=jb.junction,
                junction_identity=jid, sensor_identity=sid,
                motif_score=ja.score + jb.score,
                seam_fraction=seam.fraction, seam_compatible=seam.compatible,
                seam_pattern_acceptor=seam.pattern_a,
                seam_pattern_donor=seam.pattern_b,
                flag_acceptor=ja.flag, flag_donor=jb.flag))
    return pairs


def rank(pairs: Iterable[Pair]) -> list[Pair]:
    """Rank candidates best-first, strongest measured signal first.

    Order is ``motif_score``, then ``seam_fraction``, then
    ``junction_identity`` — which is the order of their measured AUC against
    published partners (0.668, 0.596, 0.570; see the module docstring), not an
    order chosen by intuition. ``motif_score`` leads because it directly reads
    the published AS-1 consensus, and it discriminates best.

    Nothing here ranks on a quantity not shown to beat chance. That is why the
    former ``phase_match`` tier is gone: it measured 14.23% against a 14.29%
    expectation and yet outranked motif score, so it was choosing which
    candidates reached structure prediction at random.

    ``seam_fraction`` is used rather than the boolean ``seam_compatible``
    because thresholding it at 0.6 throws away ordering information for no
    measured gain (AUC 0.591 boolean vs 0.596 continuous).
    """
    def key(p: Pair) -> tuple[float, float, float]:
        # seam_fraction is NaN when no core position was comparable. Every NaN
        # comparison is False, so leaving it in the key makes the sort order
        # depend on input order; map it below any real value instead.
        seam = p.seam_fraction if p.seam_fraction == p.seam_fraction else -1.0
        return (float(p.motif_score), seam, p.junction_identity)

    return sorted(pairs, key=key, reverse=True)
