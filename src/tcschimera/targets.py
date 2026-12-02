"""Identify chimera targets from clustering and annotation, before any structure.

Two strategies, both from the literature:

**Sensor swap.** Histidine kinases whose kinase cores cluster together but whose
sensor domains differ are a natural chimera template: the phosphorelay is
already shared, so only the input changes. After Peruzzi et al. 2023.

**Response-regulator DBD swap.** Regulators are classified into DNA-binding
families so the modular receiver/DBD junction can be used to re-route output
promoter specificity. After Schmidl et al. 2019.

Family classification is by annotation keyword, which is cheap and
approximately right. The actual crossover is **not** taken from here: it is
transferred by alignment in :func:`tcschimera.crossovers.map_rr_crossover`
against the published functional columns. A fixed residue number per family
cannot survive an indel in the receiver domain.

Not ported: a ``linker_phase_compatible`` flag derived from
``HAMP_start % 7``. An absolute residue number mod 7 is not a heptad register —
it equals one only if the coil begins at residue 1 — and measured over the
mined set it agreed at chance. See :mod:`tcschimera.candidates`.
"""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Sequence

#: Keywords identifying the OmpR/PhoB DNA-binding family, matched
#: case-insensitively against an annotation title.
#:
#: Response regulators only. The corresponding list in the upstream script
#: included ``phoq`` and ``envz``, which are *histidine kinases*, so a kinase
#: whose annotation reached this function was assigned a regulator DBD family.
OMPR_PHOB_KEYWORDS: tuple[str, ...] = (
    "ompr", "phob", "phop", "pmra", "cpxr", "rsca", "bvga", "kppe",
    "baer", "kdpe", "rcsb", "rsta",
)

#: Keywords identifying the NarL/FixJ family.
#:
#: Three entries in the upstream list — ``narP``, ``gacA``, ``regA`` — carried
#: capital letters while being compared against a lower-cased string, so they
#: could never match. They are spelled in lower case here, which is the first
#: time they have actually been in effect. ``chea`` and ``narq`` were also
#: removed: CheA and NarQ are kinases, not regulators.
NARL_FIXJ_KEYWORDS: tuple[str, ...] = (
    "narl", "narp", "fixj", "uvry", "gaca", "rega", "agmr", "flgr", "nara",
)

#: CheY-type standalone receiver domains: no DNA-binding domain to swap.
CHEY_KEYWORDS: tuple[str, ...] = ("chey", "chemotaxis", "chev")

FAMILIES = ("NarL_FixJ", "OmpR_PhoB", "CheY_standalone", "Unknown")


def classify_rr_family(annotation: str) -> str:
    """Assign a response regulator to a DNA-binding family by annotation text.

    CheY-type regulators are tested first: they are receiver domains with no
    DBD, so they are not swap candidates at all and must not fall through into
    a family that implies one.

    Returns one of :data:`FAMILIES`. ``"Unknown"`` is a real answer and should
    be left alone rather than defaulted into a family — a wrong family means a
    crossover column transferred from the wrong reference protein.
    """
    text = (annotation or "").lower()
    if any(k in text for k in CHEY_KEYWORDS):
        return "CheY_standalone"
    if any(k in text for k in OMPR_PHOB_KEYWORDS):
        return "OmpR_PhoB"
    if any(k in text for k in NARL_FIXJ_KEYWORDS):
        return "NarL_FixJ"
    return "Unknown"


def gene_name(stitle: str) -> str:
    """Pull the ``GN=`` gene name out of a Swiss-Prot style title, lower-cased."""
    m = re.search(r"\bGN=(\S+)", stitle or "")
    return m.group(1).lower() if m else ""


# --------------------------------------------------------------------- loading

def load_annotation(path: str | Path) -> dict[str, dict]:
    """Read a DIAMOND tabular annotation into ``{query_id: row}``.

    Keeps the first (best) hit per query. Expected columns are the DIAMOND
    default plus ``stitle``: qseqid, sseqid, pident, length, qcovhsp, evalue,
    bitscore, stitle.
    """
    out: dict[str, dict] = {}
    with open(path, newline="") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) < 8 or row[0] in out:
                continue
            out[row[0]] = {
                "query": row[0], "subject": row[1],
                "identity": _float(row[2]), "length": _int(row[3]),
                "coverage": _float(row[4]), "evalue": _float(row[5]),
                "bitscore": _float(row[6]), "title": row[7],
                "gene": gene_name(row[7]),
            }
    return out


def load_clusters(path: str | Path) -> tuple[dict[str, list[str]], dict[str, str]]:
    """Read a two-column ``representative<TAB>member`` cluster table.

    Returns ``(representative -> members, member -> representative)``.
    """
    rep_to_members: dict[str, list[str]] = {}
    member_to_rep: dict[str, str] = {}
    with open(path, newline="") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) < 2:
                continue
            rep, member = row[0], row[1]
            rep_to_members.setdefault(rep, []).append(member)
            member_to_rep[member] = rep
    return rep_to_members, member_to_rep


def _float(v) -> float | None:
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _int(v) -> int | None:
    try:
        return int(float(v))
    except (TypeError, ValueError):
        return None


# ------------------------------------------------------- reference TCS matching

@dataclass(frozen=True)
class ReferenceSystem:
    """One well-characterised two-component system from a curated table."""

    name: str
    hk_keywords: tuple[str, ...]
    rr_keywords: tuple[str, ...]
    working: bool = False


def load_reference_systems(path: str | Path) -> list[ReferenceSystem]:
    """Read a curated reference-TCS table (TSV with a header).

    Recognised columns: ``system_name``, ``hk_swiss_prot_keywords``,
    ``rr_swiss_prot_keywords`` (both ``;``-separated) and
    ``working_in_user_system`` (``yes``/``no``).
    """
    out: list[ReferenceSystem] = []
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            def kws(col: str) -> tuple[str, ...]:
                raw = (row.get(col) or "").lower()
                return tuple(k.strip() for k in raw.split(";")
                             if k.strip() and k.strip() not in ("nan", "null", ""))
            out.append(ReferenceSystem(
                name=row.get("system_name", "").strip(),
                hk_keywords=kws("hk_swiss_prot_keywords"),
                rr_keywords=kws("rr_swiss_prot_keywords"),
                working=(row.get("working_in_user_system") or "").strip().lower() == "yes"))
    return out


def match_reference_system(title: str, systems: Sequence[ReferenceSystem],
                           role: str = "HK") -> tuple[str | None, bool]:
    """Match an annotation title to a reference system.

    Returns ``(system_name, is_working)``. Systems already working in the
    user's hands win ties, because those are the ones whose chimeras can be
    assayed immediately.
    """
    text = (title or "").lower()
    best: str | None = None
    best_working = False
    for s in systems:
        kws = s.hk_keywords if role.upper() == "HK" else s.rr_keywords
        if any(k in text for k in kws):
            if best is None or (s.working and not best_working):
                best, best_working = s.name, s.working
    return best, best_working


# ------------------------------------------------------------------- targets

@dataclass
class SensorSwapTarget:
    """Kinases sharing a kinase-core cluster but differing in sensor annotation."""

    cluster: str
    members: list[str]
    genes: dict[str, str] = field(default_factory=dict)

    @property
    def distinct_genes(self) -> set[str]:
        return {g for g in self.genes.values() if g}

    @property
    def cross_sensor(self) -> bool:
        """Whether this cluster actually offers a *different* input.

        A cluster whose members all carry one gene name is one system's
        homologues: swapping within it changes nothing about the input, which
        is the whole purpose.
        """
        return len(self.distinct_genes) > 1

    def as_dict(self) -> dict:
        return {"cluster": self.cluster, "n_members": len(self.members),
                "distinct_genes": ";".join(sorted(self.distinct_genes)),
                "cross_sensor": self.cross_sensor,
                "members": ";".join(self.members)}


def sensor_swap_targets(rep_to_members: dict[str, list[str]],
                        annotation: dict[str, dict],
                        min_members: int = 2,
                        cross_sensor_only: bool = True) -> list[SensorSwapTarget]:
    """Find kinase-core clusters that contain more than one sensing input.

    With ``cross_sensor_only`` (the default) clusters whose members all share
    one gene name are dropped. They are homologue sets, and a chimera built
    inside one rewires nothing.
    """
    out: list[SensorSwapTarget] = []
    for rep, members in rep_to_members.items():
        if len(members) < min_members:
            continue
        t = SensorSwapTarget(
            cluster=rep, members=list(members),
            genes={m: (annotation.get(m, {}).get("gene", "")) for m in members})
        if cross_sensor_only and not t.cross_sensor:
            continue
        out.append(t)
    return sorted(out, key=lambda t: (len(t.distinct_genes), len(t.members)),
                  reverse=True)


@dataclass
class RegulatorTarget:
    """A response regulator classified for a DBD swap."""

    part_id: str
    family: str
    gene: str = ""
    title: str = ""
    system: str | None = None
    working: bool = False

    @property
    def swappable(self) -> bool:
        """CheY-type regulators have no DNA-binding domain to exchange."""
        return self.family in ("NarL_FixJ", "OmpR_PhoB")

    def as_dict(self) -> dict:
        return {"part_id": self.part_id, "family": self.family, "gene": self.gene,
                "system": self.system, "working_in_user_system": self.working,
                "swappable": self.swappable}


def regulator_targets(annotation: dict[str, dict],
                      systems: Sequence[ReferenceSystem] | None = None,
                      ) -> list[RegulatorTarget]:
    """Classify every annotated regulator into a DBD family.

    Unknown-family and CheY-type regulators are returned rather than dropped,
    with ``swappable`` False, so a caller can see what was excluded and why.
    """
    out: list[RegulatorTarget] = []
    for pid, row in annotation.items():
        title = row.get("title", "")
        system, working = (match_reference_system(title, systems, "RR")
                           if systems else (None, False))
        out.append(RegulatorTarget(
            part_id=pid, family=classify_rr_family(title),
            gene=row.get("gene", ""), title=title,
            system=system, working=working))
    return out


def crossover_columns_for(family: str, which: str = "recommended") -> list[int]:
    """The published crossover columns for a family.

    Delegates to the pinned definitions rather than hard-coding a residue
    number. The upstream script used a single fixed boundary per family (125
    for OmpR/PhoB, 130 for NarL/FixJ); neither appears in the published
    functional sets, and applying a fixed number to each protein's own
    numbering ignores indels in the receiver domain.
    """
    from . import crossovers
    return crossovers.crossover_set(family, which)
