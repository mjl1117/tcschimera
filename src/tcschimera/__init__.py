"""tcschimera — design chimeric two-component signalling constructs.

Junction definitions are pinned from published data (see
``data/crossover_definitions.json``): response-regulator crossover points from
Schmidl et al., Nat Chem Biol 15:690 (2019), and the mid-HAMP sensor-kinase
crossover from Peruzzi et al., PNAS 120:e2218610120 (2023).

Two entry points, and the choice between them matters:

``design`` (library modes)
    :func:`tcschimera.chimera.enumerate_designs` builds a combinatorial library
    from a fixed chassis. Use it when the chassis is fixed and you want the
    matrix.
``pairs`` (explicit pairings)
    :func:`tcschimera.pairs.design_pairs` takes the pairs as given. Use it when
    the pairing is already decided — a library mode expects cognate regulators
    and will invent designs you did not ask for.

The junction call is the part that can be wrong. Supply HAMP coordinates
wherever you have them (:mod:`tcschimera.hamp`), and read the flags before
ordering anything.
"""
__version__ = "0.2.0"

from . import (  # noqa: F401
    annotate,
    assembly,
    candidates,
    chimera,
    codon,
    concordance,
    crossovers,
    hamp,
    pairs,
    parts,
    register,
    report,
    screen,
    soe,
    targets,
    validate,
)

__all__ = [
    "annotate", "assembly", "candidates", "chimera", "codon", "concordance", "crossovers",
    "hamp", "pairs", "parts", "register", "report", "screen", "soe", "targets", "validate", "__version__",
]
