"""Transfer published chimera crossover points onto arbitrary mined proteins.

Two junction definitions are supported, both pinned in ``data/crossover_definitions.json``:

response regulator
    Crossover point ``k`` is an alignment column in a reference-numbered MSA
    (E. coli NarL for the NarL/FixJ family, E. coli OmpR for OmpR/PhoB). The REC
    parent contributes residues 1..(residue aligned to column k); the DBD parent
    contributes (residue aligned to column k+1)..C-terminus. Verified against the
    two protein fusions given explicitly in Schmidl et al. Suppl. Table 31.

histidine kinase
    Crossover inside HAMP: the sensing parent contributes up to and including the
    residue aligned to NarX Asn218, the kinase parent from the residue aligned to
    NarX Met219 onward (Peruzzi et al. Fig. 4B).
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from Bio import Align
from Bio.Align import substitution_matrices

DATA = Path(__file__).parent / "data"


@lru_cache(maxsize=1)
def definitions() -> dict:
    return json.loads((DATA / "crossover_definitions.json").read_text())


@lru_cache(maxsize=1)
def references() -> dict:
    return json.loads((DATA / "reference_proteins.json").read_text())


@lru_cache(maxsize=1)
def _aligner():
    al = Align.PairwiseAligner(mode="global")
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -11
    al.extend_gap_score = -1
    al.end_gap_score = 0.0          # free terminal gaps: parts are often truncated
    return al


@dataclass
class Mapped:
    """One crossover point transferred onto one query protein."""
    part_id: str
    family: str
    column: int              # crossover point in reference numbering
    ref_residue: str         # reference residue at that column
    query_residue: int | None   # 1-based position in the query, None if the column hits a gap
    query_aa: str
    next_query_residue: int | None   # first residue the C-terminal parent contributes
    identity: float          # global % identity to the reference
    window_identity: float   # % identity in a +/-10 residue window around the junction
    flag: str = ""           # "" = clean

    def __post_init__(self) -> None:
        """Normalise numeric types leaking out of the aligner.

        ``Bio.Align`` returns its aligned blocks as numpy arrays, so positions
        derived from them arrive as ``numpy.int64``. Those compare and format
        like ints but are not instances of ``int``, and ``json.dumps`` raises
        ``TypeError`` on them — which turns a perfectly good junction call into
        a crash the first time a caller serialises a report. Coerced once here
        rather than at each of the several construction sites.
        """
        for field in ("query_residue", "next_query_residue"):
            value = getattr(self, field)
            if value is not None:
                object.__setattr__(self, field, int(value))
        for field in ("identity", "window_identity"):
            object.__setattr__(self, field, float(getattr(self, field)))

    @property
    def ok(self) -> bool:
        return self.flag == ""


def _pct_identity(aln) -> float:
    a, b = str(aln[0]), str(aln[1])
    m = sum(1 for x, y in zip(a, b) if x == y and x != "-")
    n = sum(1 for x, y in zip(a, b) if x != "-" and y != "-")
    return 100.0 * m / n if n else 0.0


def _transfer(ref: str, qry: str, col: int):
    """Reference position (1-based) -> query position (1-based), or None if gapped."""
    aln = _aligner().align(ref, qry)[0]
    tb, qb = aln.aligned
    pos = None
    for (ts, te), (qs, qe) in zip(tb, qb):
        if ts <= col - 1 < te:
            pos = qs + (col - 1 - ts) + 1
            break
    return pos, aln


def detect_rr_family(protein: str) -> tuple[str, float]:
    """Classify a response regulator as NarL/FixJ or OmpR/PhoB by best alignment score."""
    refs = references()
    best, best_score = "", float("-inf")
    for fam, key in (("NarL_FixJ", "NarL_Ecoli"), ("OmpR_PhoB", "OmpR_Ecoli")):
        s = _aligner().score(refs[key]["seq"], protein)
        if s > best_score:
            best, best_score = fam, s
    return best, best_score


def map_rr_crossover(part, column: int, family: str | None = None,
                     window: int = 10, min_identity: float = 18.0) -> Mapped:
    """Transfer response-regulator crossover ``column`` onto ``part``."""
    fam = family or part.family or detect_rr_family(part.protein_seq)[0]
    d = definitions()["response_regulator"]
    if fam not in d:
        raise KeyError(f"no crossover definition for RR family {fam!r}; have {sorted(d)}")
    ref_key = {"NarL_FixJ": "NarL_Ecoli", "OmpR_PhoB": "OmpR_Ecoli"}[fam]
    ref = references()[ref_key]["seq"]
    if not (1 <= column <= len(ref)):
        raise ValueError(f"crossover column {column} outside reference {ref_key} (1-{len(ref)})")
    pos, aln = _transfer(ref, part.protein_seq, column)
    nxt, _ = _transfer(ref, part.protein_seq, column + 1) if column < len(ref) else (None, None)
    ident = _pct_identity(aln)

    # local identity around the junction, computed on the aligned strings
    a, b = str(aln[0]), str(aln[1])
    ci, ri = 0, 0
    for ci, ch in enumerate(a):
        if ch != "-":
            ri += 1
            if ri == column:
                break
    lo, hi = max(0, ci - window), min(len(a), ci + window + 1)
    seg = [(x, y) for x, y in zip(a[lo:hi], b[lo:hi]) if x != "-" and y != "-"]
    win = 100.0 * sum(1 for x, y in seg if x == y) / len(seg) if seg else 0.0

    flags = []
    if pos is None:
        flags.append("column-in-gap")
    if ident < min_identity:
        flags.append(f"low-global-identity({ident:.0f}%)")
    if win < min_identity:
        flags.append(f"low-junction-identity({win:.0f}%)")
    if pos is not None and nxt is not None and nxt != pos + 1:
        flags.append(f"insertion-at-junction(+{nxt - pos - 1})")
    return Mapped(part.part_id, fam, column, ref[column - 1], pos,
                  part.protein_seq[pos - 1] if pos else "-", nxt, ident, win, ";".join(flags))


HAMP_MOTIF = re.compile(r"N[A-Z][MLIV]")


@lru_cache(maxsize=1)
def _local_aligner():
    al = Align.PairwiseAligner(mode="local")
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -11
    al.extend_gap_score = -1
    return al


def _local_pos(ref_window: str, query: str, col: int, aln=None):
    """Locally align a reference domain window to a query and transfer ``col``.

    Returns ``(position, exact)``. Local alignments trim their ends, so a column
    just outside the aligned block is extrapolated from the nearest block boundary
    and reported with ``exact=False``.
    """
    if aln is None:
        aln = _local_aligner().align(ref_window, query)[0]
    blocks = list(zip(*aln.aligned))
    if not blocks:
        return None, False
    for (ts, te), (qs, qe) in blocks:
        if ts <= col - 1 < te:
            return qs + (col - 1 - ts) + 1, True
    (ts0, te0), (qs0, qe0) = blocks[0]
    (ts1, te1), (qs1, qe1) = blocks[-1]
    if col - 1 < ts0:
        return max(1, qs0 - (ts0 - (col - 1))) + 0, False
    if col - 1 >= te1:
        return min(len(query), qe1 + (col - 1 - te1) + 1), False
    # falls in an internal gap: extrapolate from the nearer flanking block
    best, bd = None, None
    for (ts, te), (qs, qe) in blocks:
        for tref, qref in ((ts, qs + 1), (te - 1, qe)):
            d = abs((col - 1) - tref)
            if bd is None or d < bd:
                bd, best = d, qref + ((col - 1) - tref)
    return best, False


KD = {"A":1.8,"R":-4.5,"N":-3.5,"D":-3.5,"C":2.5,"Q":-3.5,"E":-3.5,"G":-0.4,"H":-3.2,
      "I":4.5,"L":3.8,"K":-3.9,"M":1.9,"F":2.8,"P":-1.6,"S":-0.8,"T":-0.7,"W":-0.9,
      "Y":-1.3,"V":4.2}

#: NarX: TM2 ends at 185, the crossover is at 218 -> AS1 + connector spans 33 residues
NARX_TM2_TO_JUNCTION = 33


def transmembrane_segments(seq: str, window: int = 19, threshold: float = 1.6):
    """Kyte-Doolittle hydropathy scan. Returns 1-based (start, end) of each segment."""
    if len(seq) < window:
        return []
    h = [sum(KD.get(a, 0.0) for a in seq[i:i + window]) / window
         for i in range(len(seq) - window + 1)]
    segs, i = [], 0
    while i < len(h):
        if h[i] >= threshold:
            j = i
            while j + 1 < len(h) and h[j + 1] >= threshold:
                j += 1
            segs.append((i + 1, j + window))
            i = j + 1
        else:
            i += 1
    return segs


def map_sk_crossover(part, min_identity: float = 12.0, motif_search: tuple = (16, 58)) -> Mapped:
    """Transfer the mid-HAMP crossover onto a sensor histidine kinase.

    HAMP is short and poorly conserved, so the junction is located structurally
    rather than by sequence alignment to NarX:

    1. the DHp H-box is found by local alignment to the NarX DHp domain, bounding
       the search to the region N-terminal of the phosphoacceptor histidine;
    2. the last transmembrane helix before that bound is found by Kyte-Doolittle
       hydropathy — HAMP begins within a few residues of it;
    3. inside a window ``motif_search`` residues downstream of that helix, the
       conserved HAMP ``N-x-(M/L/I/V)`` motif is located and the junction is placed
       immediately 3' of its second position, which is the NarX Asn218|Met219
       boundary used by Peruzzi et al.

    An explicit ``hamp_start``/``hamp_end`` annotation on the part overrides step 2.
    """
    hk = definitions()["histidine_kinase"]["HAMP_AS2"]
    full_ref = references()["NarX_Ecoli"]["seq"]
    col_full = hk["crossover_after_reference_residue"]      # NarX 218
    q = part.protein_seq
    flags = []

    ph = hk["domain_landmarks_narx"]["phospho_His"]
    hb_lo = max(1, ph - 15)
    h_pos, _ = _local_pos(full_ref[hb_lo - 1:ph + 45], q, ph - hb_lo + 1)
    if h_pos is not None and q[h_pos - 1] != "H":          # snap onto the phosphoacceptor
        near = [i for i in range(max(1, h_pos - 6), min(len(q), h_pos + 7)) if q[i - 1] == "H"]
        h_pos = min(near, key=lambda i: abs(i - h_pos)) if near else None
    if h_pos is None:
        flags.append("no-DHp-H-box-found")
    limit = max(80, h_pos - 60) if h_pos else len(q)

    if part.hamp_start:
        anchor_end = part.hamp_start - 1
    else:
        # No annotated HAMP boundary, so the anchor comes from predicted
        # membrane helices and the placement is heuristic. Say so on every such
        # call. Previously the flags only reported *how* a heuristic placement
        # went wrong — a missing motif, a missing H-box — so a protein with no
        # detectable HAMP at all could return a confident, unflagged junction
        # while being the least trustworthy call in the set. One mined kinase
        # whose only domains were HisKA and HATPase_c did exactly that and
        # ranked 4th among 47,731 candidate pairs.
        flags.append("no-HAMP-annotation")
        segs = [s for s in transmembrane_segments(q[:limit])]
        if not segs:
            return Mapped(part.part_id, "HAMP_AS2", col_full, full_ref[col_full - 1], None, "-",
                          None, 0.0, 0.0, ";".join(flags + ["no-transmembrane-helix-found"]))
        anchor_end = segs[-1][1]
        if len(segs) < 2:
            flags.append(f"only {len(segs)} TM helix predicted")

    # bounded alignment: NarX TM2-end..HAMP+15 against the equivalent stretch of the query
    hs, he = hk["domain_landmarks_narx"]["HAMP"]
    rlo, rhi = hs - 15, he + 15
    ref_win = full_ref[rlo - 1:rhi]
    qlo = max(0, anchor_end - 15)
    soft = (part.hamp_end + 25) if part.hamp_end else limit
    qhi = min(len(q), max(soft, qlo + 70))
    q_win = q[qlo:qhi]
    aln = _aligner().align(ref_win, q_win)[0]
    rel, exact = _local_pos(ref_win, q_win, col_full - rlo + 1, aln)
    pos = qlo + rel if rel else None
    if pos is None:
        return Mapped(part.part_id, "HAMP_AS2", col_full, full_ref[col_full - 1], None, "-",
                      None, 0.0, 0.0, ";".join(flags + ["junction-unmappable"]))
    if not exact:
        flags.append("junction-extrapolated")

    # snap onto the conserved N-x-(M/L/I/V): the junction sits on the motif's 2nd residue
    cands = [m.start() + 2 for m in re.finditer(r"(?=N[A-Z][MLIV])", q)]
    snap = 12 if not exact else 5
    near = [c for c in cands if abs(c - pos) <= snap]
    if near:
        best = min(near, key=lambda c: abs(c - pos))
        if best != pos:
            flags.append(f"snapped-to-HAMP-motif({best - pos:+d})")
        pos = best
    else:
        flags.append(f"no-HAMP-Nx(M/L/I/V)-motif-within-{snap}aa")
    nxt = pos + 1

    # identity is reported over the located HAMP window against the NarX HAMP
    win_q = q[max(0, pos - 45):min(len(q), pos + 15)]
    aln = _local_aligner().align(full_ref[hs - 1:he], win_q)
    ident = _pct_identity(aln[0]) if len(aln) else 0.0
    if ident < min_identity:
        flags.append(f"low-identity-to-NarX-HAMP({ident:.0f}%)")
    return Mapped(part.part_id, "HAMP_AS2", col_full, full_ref[col_full - 1], pos,
                  q[pos - 1], nxt, ident, ident, ";".join(flags))


def crossover_set(family: str, which: str = "recommended") -> list[int]:
    """``which`` is one of recommended / functional / nonfunctional / tested."""
    d = definitions()["response_regulator"][family]
    if which == "tested":
        return sorted(int(k) for k in d.get("tested", {}))
    return list(d[which])
