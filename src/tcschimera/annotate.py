"""Infer what signal a sensor histidine kinase responds to.

A chimera is only interesting if its two parents sense *different* things, so
the screen needs a label for each parent's input. There is no reliable
computational route to that, so this combines three weak sources in order of
decreasing trustworthiness:

1. a curated gene-name table (:data:`GENE_SENSOR_MAP`), keyed off the ``GN=``
   field of a Swiss-Prot best hit — the most reliable signal available;
2. word-boundary keyword matching over the annotation text;
3. Pfam sensor-domain presence, as a last resort.

Word boundaries matter: a substring match for ``kinA`` fires inside "histidine
kinase", and ``pho`` inside "phosphatase". Every pattern here is anchored.

Treat the output as a hint for ranking, not a determination. "uncharacterized"
is a common and honest answer.
"""
from __future__ import annotations

import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from typing import Iterable, Sequence

#: NCBI asks for no more than 3 requests/second without an API key.
ENTREZ_BATCH = 100
ENTREZ_DELAY = 0.35
ENTREZ_FETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"

#: Curated gene name -> sensed signal. Highest-confidence route.
#:
#: Three corrections against the upstream table, each stated rather than made
#: quietly:
#:
#: * ``vans`` added. The upstream key was ``vars``, which is VarS, a *Vibrio*
#:   carbon-storage regulator, not the vancomycin sensor VanS. Given the value
#:   was "vancomycin/cell-wall", ``vars`` was a typo for ``vans``; both are
#:   kept, with ``vars`` pointing at carbon where it belongs.
#: * ``uvrb`` removed. UvrB is an excinuclease subunit in DNA repair and senses
#:   nothing; the carbon/energy sensor with a similar name is UvrY, added here.
#: * ``phoq`` kept as Mg2+/antimicrobial peptides, which is correct, and the
#:   keyword pattern below no longer also routes ``phoQ`` to "phosphate".
GENE_SENSOR_MAP: dict[str, str] = {
    "narx": "nitrate/nitrite", "narq": "nitrate/nitrite", "nars": "nitrate/nitrite",
    "phoq": "Mg2+/antimicrobial_peptide", "phor": "phosphate", "phob": "phosphate",
    "envz": "osmolarity",
    "rstb": "acid/OM_stress", "cpxa": "envelope_stress", "basr": "envelope_stress",
    "liaS": "cell-envelope_stress", "lias": "cell-envelope_stress",
    "cuss": "metal_copper", "cusa": "metal_copper", "czcs": "metal_Zn/Co/Cd",
    "rssa": "metal_iron", "feur": "metal_iron",
    "nrss": "metal_nickel",
    "vans": "vancomycin/cell-wall",
    "arss": "arsenic",
    "gacs": "carbon_energy", "bara": "carbon_energy", "uvry": "carbon_energy",
    "vars": "carbon_energy",
    "arcb": "redox/oxygen", "aera": "redox/oxygen",
    "luxn": "quorum", "lqss": "quorum",
    "chea": "chemotaxis",
    "pars": "chromosome_partition",
    "dcus": "C4-dicarboxylate",
    "uhpb": "glucose-6-phosphate",
}

#: (label, anchored patterns). Order matters: the generic two-component
#: fallback is last so a specific signal always wins.
#:
#: ``pho[rp]`` rather than the upstream ``pho[rpq]``: PhoQ senses magnesium and
#: antimicrobial peptides, not phosphate, so the pattern was contradicting
#: :data:`GENE_SENSOR_MAP` for the same protein.
SENSOR_KEYWORDS: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("nitrate/nitrite", (r"\bnitrate\b", r"\bnitrite\b", r"\bnar[xsq]\b")),
    ("phosphate", (r"\bphosphate\b", r"\bpho[rp]\b", r"\bphob\b")),
    ("osmolarity", (r"\bosmolar", r"\bosmosens", r"\benvz\b", r"\bompr\b")),
    ("pH/acid", (r"\bacid\s+stress\b", r"\blow.?ph\b")),
    ("metal_copper", (r"\bcopper\b", r"\bcus[sr]\b", r"\bcop[aybr]\b")),
    ("metal_iron", (r"\biron\b", r"\bferri")),
    ("metal_nickel", (r"\bnickel\b", r"\bnrs[a-z]\b")),
    ("metal_zinc", (r"\bzinc\b",)),
    ("metal_heavy", (r"\bheavy\s+metal\b",)),
    ("vancomycin/cell-wall", (r"\bvancomycin\b", r"\bcell\s+wall\b",
                              r"\bvan[rs]\b", r"\bbce[ab]\b")),
    ("cell-envelope_stress", (r"\benvelope\s+stress\b", r"\blia[rs]\b")),
    ("redox/oxygen", (r"\bredox\b", r"\boxygen\b", r"\baerob", r"\banaerob",
                      r"\barcb\b")),
    ("quorum", (r"\bquorum\b", r"\bautoinducer\b", r"\bluxn\b")),
    ("carbon/energy", (r"\bcarbon\b", r"\bglycerol\b", r"\bglucose\b", r"\bgacs\b")),
    ("temperature", (r"\btemperature\b", r"\bheat\s+shock\b", r"\bcold\s+shock\b")),
    ("chemotaxis", (r"\bchemotax", r"\bmethyl-accepting\b", r"\bche[acy]\b")),
    ("cell-division", (r"\bcell\s+division\b", r"\bsporul", r"\bkin[ab]\b")),
    ("arsenic", (r"\barsenic\b", r"\bars[rbs]\b")),
    ("two-component", (r"\btwo-component\b",)),
)

#: Pfam accessions that indicate a *sensing* module. The shared machinery —
#: HAMP, DHp, HATPase_c — is excluded, since every kinase has it and it says
#: nothing about the input.
SENSOR_PFAM: dict[str, str] = {
    "PF01261": "PAS", "PF00989": "PAS", "PF13426": "PAC",
    "PF02362": "MHYT", "PF02743": "cache_sensor",
}

#: Never informative about the input signal.
SHARED_PFAM = frozenset({"PF00672", "PF00512", "PF02518", "PF08447"})

UNCHARACTERIZED = "uncharacterized"


def gene_from_title(title: str) -> str:
    m = re.search(r"\bGN=(\w+)\b", title or "")
    return m.group(1).lower() if m else ""


def infer_sensor_type(product: str = "", gene: str = "",
                      pfam_hits: Iterable[str] = (),
                      title: str = "") -> str:
    """Classify the signal a kinase senses, best evidence first.

    Returns a label from :data:`GENE_SENSOR_MAP`, :data:`SENSOR_KEYWORDS`, a
    ``Pfam:...`` string, or :data:`UNCHARACTERIZED`.
    """
    gn = gene_from_title(title)
    if gn in GENE_SENSOR_MAP:
        return GENE_SENSOR_MAP[gn]
    if (gene or "").lower() in GENE_SENSOR_MAP:
        return GENE_SENSOR_MAP[gene.lower()]

    text = " ".join((product or "", gene or "", title or "")).lower()
    for label, patterns in SENSOR_KEYWORDS:
        if any(re.search(p, text) for p in patterns):
            return label

    hits = {h.split(".")[0] for h in pfam_hits}
    for pfam, label in SENSOR_PFAM.items():
        if pfam in hits and pfam not in SHARED_PFAM:
            return f"Pfam:{pfam}({label})"
    return UNCHARACTERIZED


def cross_sensor(a: str, b: str) -> bool:
    """Whether two inferred sensor types represent genuinely different inputs.

    ``uncharacterized`` on either side is not evidence of difference, so it
    returns False — the alternative lets unlabelled proteins masquerade as
    interesting pairings and flood the top of a ranking.
    """
    if not a or not b or UNCHARACTERIZED in (a, b):
        return False
    return a != b


@dataclass(frozen=True)
class Summary:
    """What NCBI knows about one protein accession."""

    accession: str
    title: str = ""
    organism: str = ""


def fetch_ncbi_summaries(accessions: Sequence[str], email: str,
                         batch_size: int = ENTREZ_BATCH,
                         delay: float = ENTREZ_DELAY,
                         timeout: float = 30.0) -> dict[str, Summary]:
    """Fetch protein summaries from NCBI Entrez, in rate-limited batches.

    ``email`` is **required** by NCBI's usage policy so they can contact the
    owner of a misbehaving client; the upstream script defaulted it to a
    placeholder, which violates that policy and gets the caller's IP
    throttled. There is no default here on purpose.

    Failed batches are skipped rather than aborting the run.
    """
    if not email or "@" not in email or email.startswith("researcher@example"):
        raise ValueError(
            "a real contact email is required by NCBI's usage policy; "
            "pass your own address rather than a placeholder")
    out: dict[str, Summary] = {}
    for i in range(0, len(accessions), batch_size):
        batch = list(accessions[i:i + batch_size])
        params = urllib.parse.urlencode({
            "db": "protein", "id": ",".join(batch), "retmode": "json",
            "tool": "tcschimera", "email": email})
        try:
            with urllib.request.urlopen(  # noqa: S310
                    f"{ENTREZ_FETCH}?{params}", timeout=timeout) as r:
                payload = json.load(r)
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError,
                ValueError):
            time.sleep(delay)
            continue
        result = payload.get("result", {})
        for uid in result.get("uids", []):
            rec = result.get(uid, {})
            acc = rec.get("caption") or rec.get("accessionversion") or uid
            out[acc] = Summary(accession=acc,
                               title=rec.get("title", ""),
                               organism=rec.get("organism", ""))
        time.sleep(delay)
    return out
