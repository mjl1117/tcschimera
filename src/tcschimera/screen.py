"""Structural screening of candidate pairs against AlphaFold confidence.

Candidate pairs from :mod:`tcschimera.candidates` are cheap to generate and
expensive to build. This module adds the structural filter in between: for each
parent, how confident is the predicted structure in the two regions a chimera
actually depends on?

Why the transmembrane region is excluded
----------------------------------------
AlphaFold assigns low pLDDT (~30-50) to membrane-embedded helices as a matter
of course, because the training data has little to say about them. That is not
a statement about the construct. A global mean pLDDT therefore penalises every
transmembrane histidine kinase equally and ranks them by how much membrane they
contain, which is the opposite of useful. Confidence is read only over:

``hamp``
    The junction region. Low confidence here means the linker geometry the
    chimera splices into is genuinely ambiguous.
``kinase``
    DHp plus CA. Low confidence here means the autophosphorylation machinery is
    unstable, whatever the junction does.

The TM mean is still reported, as information, and never enters a pass/fail.

Network use is confined to :func:`map_refseq_to_uniprot` and :func:`fetch_af2`.
Everything that decides anything is a pure function over data you already hold,
so the screen is testable offline.
"""
from __future__ import annotations

import json
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Sequence

from . import register
from .candidates import Pair

PLDDT_THRESHOLD = 70.0

#: Residues of AS-2 past the junction counted as part of the junction region
#: when no HAMP annotation is available.
JUNCTION_SPAN = 30

EBI_AF2_URL = "https://alphafold.ebi.ac.uk/files/AF-{uid}-F1-model_v{ver}.pdb"
EBI_AF2_VERSIONS = (6, 5, 4)
UNIPROT_IDMAP_RUN = "https://rest.uniprot.org/idmapping/run"
UNIPROT_IDMAP_STATUS = "https://rest.uniprot.org/idmapping/status/{job}"
UNIPROT_IDMAP_RESULTS = "https://rest.uniprot.org/idmapping/uniprotkb/results/stream/{job}"


# --------------------------------------------------------------- pure analysis

@dataclass(frozen=True)
class RegionStats:
    """pLDDT summary over one region."""

    mean: float | None
    frac_high: float | None
    n: int

    @property
    def known(self) -> bool:
        return self.n > 0

    def confident(self, threshold: float = PLDDT_THRESHOLD) -> bool:
        """Whether this region clears the threshold. Unknown is not confident."""
        return self.known and self.mean is not None and self.mean >= threshold


_UNKNOWN = RegionStats(None, None, 0)


def parse_plddt(pdb: str | Path) -> dict[int, float]:
    """Read per-residue pLDDT from an AlphaFold PDB file.

    AlphaFold stores pLDDT in the B-factor column. Only CA atoms are read, so
    there is exactly one value per residue.
    """
    out: dict[int, float] = {}
    text = Path(pdb).read_text() if not str(pdb).startswith("ATOM") else str(pdb)
    for line in text.splitlines():
        if not line.startswith("ATOM") or line[12:16].strip() != "CA":
            continue
        try:
            out[int(line[22:26])] = float(line[60:66])
        except ValueError:
            continue
    return out


def _stats(values: Sequence[float], threshold: float) -> RegionStats:
    if not values:
        return _UNKNOWN
    mean = sum(values) / len(values)
    frac = sum(1 for v in values if v >= threshold) / len(values)
    return RegionStats(round(mean, 1), round(frac, 2), len(values))


@dataclass(frozen=True)
class DomainConfidence:
    """Per-region confidence for one parent, plus how the regions were defined."""

    tm: RegionStats
    hamp: RegionStats
    kinase: RegionStats
    hamp_from_annotation: bool
    kinase_from_annotation: bool

    @property
    def inferred_regions(self) -> bool:
        """True when any region was estimated from the junction, not annotated.

        Worth surfacing: an estimated region can place the window over the
        wrong residues entirely, so a confident-looking mean may be describing
        something other than the domain it is labelled with.
        """
        return not (self.hamp_from_annotation and self.kinase_from_annotation)


def domain_plddt(plddt: dict[int, float], junction: int,
                 domains: dict[str, tuple[int, int]] | None = None,
                 threshold: float = PLDDT_THRESHOLD,
                 junction_span: int = JUNCTION_SPAN) -> DomainConfidence:
    """Summarise pLDDT over the TM, junction and kinase-core regions.

    ``domains`` is the per-protein mapping from :func:`tcschimera.hamp.domain_bounds`
    — ``{"hamp": (lo, hi), "dhp": ..., "ca": ...}``. Regions absent from it are
    estimated from ``junction``, and the result records that it had to, rather
    than reporting an estimate as though it were annotation.
    """
    domains = domains or {}

    hamp_annotated = "hamp" in domains
    if hamp_annotated:
        h_lo, h_hi = domains["hamp"]
    else:
        h_lo, h_hi = max(1, junction - junction_span), junction + junction_span

    k_annotated = "dhp" in domains or "ca" in domains
    k_lo = junction + junction_span
    if "dhp" in domains:
        k_lo = min(k_lo, domains["dhp"][0])
    k_hi = domains["ca"][1] if "ca" in domains else max(plddt or {1: 0.0})

    return DomainConfidence(
        tm=_stats([v for r, v in plddt.items() if r < h_lo], threshold),
        hamp=_stats([v for r, v in plddt.items() if h_lo <= r <= h_hi], threshold),
        kinase=_stats([v for r, v in plddt.items() if k_lo <= r <= k_hi], threshold),
        hamp_from_annotation=hamp_annotated,
        kinase_from_annotation=k_annotated)


@dataclass
class Screened:
    """One candidate pair with its structural verdict."""

    pair: Pair
    acceptor_confidence: DomainConfidence | None = None
    donor_confidence: DomainConfidence | None = None
    acceptor_uniprot: str = ""
    donor_uniprot: str = ""
    notes: list[str] = field(default_factory=list)

    @property
    def structures_available(self) -> bool:
        return (self.acceptor_confidence is not None
                and self.donor_confidence is not None)

    def structural_ok(self, threshold: float = PLDDT_THRESHOLD) -> bool:
        """Both parents confident in both the junction and the kinase core.

        False when a structure is missing — absence of evidence is not a pass.
        The TM mean is deliberately not consulted.
        """
        if not self.structures_available:
            return False
        return all(c.hamp.confident(threshold) and c.kinase.confident(threshold)
                   for c in (self.acceptor_confidence, self.donor_confidence))

    @property
    def regions_inferred(self) -> bool:
        return any(c.inferred_regions for c in
                   (self.acceptor_confidence, self.donor_confidence) if c)

    def as_dict(self, threshold: float = PLDDT_THRESHOLD) -> dict:
        row = self.pair.as_dict()
        row.update({
            "acceptor_uniprot": self.acceptor_uniprot or None,
            "donor_uniprot": self.donor_uniprot or None,
            "structures_available": self.structures_available,
            "structural_ok": self.structural_ok(threshold),
            "regions_inferred": self.regions_inferred,
            "notes": "; ".join(self.notes),
        })
        for role, c in (("acceptor", self.acceptor_confidence),
                        ("donor", self.donor_confidence)):
            row[f"{role}_plddt_tm"] = c.tm.mean if c else None
            row[f"{role}_plddt_hamp"] = c.hamp.mean if c else None
            row[f"{role}_plddt_kinase"] = c.kinase.mean if c else None
        return row


def select_candidates(pairs: Iterable[Pair], motif_min: int = 5,
                      top_n: int | None = 50,
                      require_seam: bool = False) -> list[Pair]:
    """Choose which candidates are worth a structure prediction.

    ``motif_min`` is a **filter**, not a preference: pairs below it are dropped
    and the shortfall is not refilled. An earlier screen topped the list back up
    to ``top_n`` from pairs that had failed the same threshold, which meant
    asking for ``motif>=5`` and silently receiving pairs scoring below it.

    Ranking is :func:`tcschimera.candidates.rank`, i.e. by measured AUC.
    """
    from .candidates import rank

    kept = [p for p in pairs if p.motif_score >= motif_min]
    if require_seam:
        kept = [p for p in kept if p.seam_compatible]
    ordered = rank(kept)
    return ordered[:top_n] if top_n else ordered


def screen_pairs(pairs: Iterable[Pair], plddt: dict[str, dict[int, float]],
                 domains: dict[str, dict[str, tuple[int, int]]] | None = None,
                 uniprot: dict[str, str] | None = None,
                 threshold: float = PLDDT_THRESHOLD) -> list[Screened]:
    """Attach structural confidence to candidate pairs. Pure; no network.

    ``plddt`` maps a part id to its per-residue pLDDT (see :func:`parse_plddt`).
    A part with no entry is screened as "structure unavailable", which is
    recorded in the notes and fails :meth:`Screened.structural_ok`.
    """
    domains = domains or {}
    uniprot = uniprot or {}
    out: list[Screened] = []
    for p in pairs:
        s = Screened(pair=p,
                     acceptor_uniprot=uniprot.get(p.acceptor, ""),
                     donor_uniprot=uniprot.get(p.donor, ""))
        for role, pid, junction in (("acceptor", p.acceptor, p.junction_acceptor),
                                    ("donor", p.donor, p.junction_donor)):
            pm = plddt.get(pid)
            if not pm:
                s.notes.append(f"no structure for {pid}")
                continue
            conf = domain_plddt(pm, junction, domains.get(pid), threshold)
            setattr(s, f"{role}_confidence", conf)
            if conf.inferred_regions:
                s.notes.append(f"{pid}: region bounds estimated from the junction")
        out.append(s)
    return out


def summarise(screened: Sequence[Screened],
              threshold: float = PLDDT_THRESHOLD) -> dict[str, int]:
    """Counts worth printing after a screen."""
    return {
        "pairs": len(screened),
        "structures_available": sum(1 for s in screened if s.structures_available),
        "structural_ok": sum(1 for s in screened if s.structural_ok(threshold)),
        "seam_compatible": sum(1 for s in screened if s.pair.seam_compatible),
        "structural_ok_and_seam": sum(
            1 for s in screened if s.structural_ok(threshold) and s.pair.seam_compatible),
        "regions_inferred": sum(1 for s in screened if s.regions_inferred),
    }


# ------------------------------------------------------------------- network

def _post(url: str, data: dict, timeout: float) -> dict:
    body = urllib.parse.urlencode(data).encode()
    req = urllib.request.Request(url, data=body, method="POST")
    with urllib.request.urlopen(req, timeout=timeout) as r:  # noqa: S310
        return json.load(r)


def map_refseq_to_uniprot(refseq_ids: Sequence[str], batch_size: int = 500,
                          timeout: float = 60.0,
                          poll_seconds: float = 3.0,
                          max_polls: int = 40) -> dict[str, str]:
    """Map RefSeq protein accessions to UniProt accessions, in batches.

    Returns ``{refseq_id: uniprot_id}``; ids with no match are simply absent. A
    failed batch is skipped rather than aborting the run, because one bad
    accession should not cost the whole screen.
    """
    mapping: dict[str, str] = {}
    for i in range(0, len(refseq_ids), batch_size):
        batch = list(refseq_ids[i:i + batch_size])
        try:
            job = _post(UNIPROT_IDMAP_RUN,
                        {"from": "RefSeq_Protein", "to": "UniProtKB",
                         "ids": ",".join(batch)}, timeout)["jobId"]
            for _ in range(max_polls):
                with urllib.request.urlopen(  # noqa: S310
                        UNIPROT_IDMAP_STATUS.format(job=job), timeout=timeout) as r:
                    st = json.load(r)
                if "results" in st or st.get("jobStatus") == "FINISHED":
                    break
                time.sleep(poll_seconds)
            url = UNIPROT_IDMAP_RESULTS.format(job=job) + "?format=tsv"
            with urllib.request.urlopen(url, timeout=timeout) as r:  # noqa: S310
                text = r.read().decode()
            for line in text.strip().split("\n")[1:]:
                f = line.split("\t")
                if len(f) >= 2:
                    mapping[f[0]] = f[1]
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError,
                ValueError, KeyError):
            continue
    return mapping


def fetch_af2(uniprot_id: str, outdir: str | Path,
              versions: Sequence[int] = EBI_AF2_VERSIONS,
              timeout: float = 30.0) -> Path | None:
    """Download an AlphaFold model from EBI, newest version first.

    Cached: an existing non-trivial file is returned without a request.
    Returns ``None`` when no version is available, which is common and not an
    error — many mined proteins simply have no AlphaFold entry.
    """
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    dest = out / f"{uniprot_id}.pdb"
    if dest.exists() and dest.stat().st_size > 100:
        return dest
    for ver in versions:
        try:
            with urllib.request.urlopen(  # noqa: S310
                    EBI_AF2_URL.format(uid=uniprot_id, ver=ver), timeout=timeout) as r:
                if r.status == 200:
                    dest.write_bytes(r.read())
                    return dest
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError):
            continue
    return None
