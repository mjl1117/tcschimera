# tcschimera

[![CI](https://github.com/mjl1117/tcschimera/actions/workflows/ci.yml/badge.svg)](https://github.com/mjl1117/tcschimera/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Bacteria sense their surroundings with two-component systems: one protein detects a signal, its partner switches genes on in response. Replace the detecting half and the pair becomes a sensor for a molecule of your choosing — provided you join the two halves at the right residue. Finding that residue is what this package is for.

Design chimeric two-component signalling constructs: transfer a published crossover point onto new parent proteins, then emit the SOEing/Gibson primers and assembly plan to build them.

## Why this exists

Rewiring a two-component system means fusing the sensing half of one histidine kinase to the phosphorelay half of another. The hard part is not the cloning — it is deciding **where to cut**.

For response regulators the answer is tractable: the receiver/DNA-binding-domain crossover is an alignment column in a family reference, and transferring it onto a new regulator is a pairwise alignment.

For sensor kinases it is not. The junction sits inside HAMP, a ~50-residue domain that is poorly conserved, and the DHp four-helix bundle downstream is a convincing decoy for an aligner. Place the junction wrong and you get a construct that expresses, folds, and does nothing — and you find out after the cloning, the expression and the assay.

This package does three things about that:

- **It transfers the junction rather than guessing it.** Both junction families are pinned to published, functionally validated crossover points, and both are regression-tested against sequences from the papers.
- **It tells you when it is unsure.** Every uncertain placement carries a flag. Flags are the product, not an afterthought: a wrong call you were warned about costs review time, a wrong call you were not warned about costs a build.
- **It checks its own output.** Every design's simulated overlap-extension product is verified to contain the intended coding sequence before any oligo reaches the order sheet.

## Install

```bash
git clone https://github.com/mjl1117/tcschimera.git
cd tcschimera
pip install -e .
```

Python ≥3.10. The only hard dependency is biopython; `pip install -e '.[dev]'` adds PyYAML (for YAML configs) and pytest. For a reproducible environment use `pip install -r requirements-lock.txt`.

```bash
pytest                      # offline suite
pytest -m network           # also hit the UniProt REST API
```

CI runs the offline suite (245 tests) on Python 3.10, 3.11, 3.12, 3.13 and 3.14. The network-marked tests are excluded there — they depend on UniProt being up. `requirements-lock.txt` pins the exact dependency versions the suite is verified against.

## Quickstart

From a fresh clone, one command to a complete build package. The demo config is YAML, so install that extra:

```bash
pip install -e '.[yaml]'
tcschimera design --parts examples/example_parts.csv \
                  --config examples/config_demo.yaml --out build/
```

```
WARNING: using the packaged SYNTHETIC chassis. Cassette, reporter and promoter sequences are placeholders and must not be ordered. Pass --chassis with your own definition (docs/chassis.md).
15 designs, 17 LETs, 50 oligos, 39 PCRs -> build
```

That runs offline in under a second and writes 11 files to `build/`: the order sheet is `build/primers.csv`, the design matrix is `build/designs.csv`, and `build/qc_report.md` lists the library composition and every flagged junction transfer (11 of 46 on this input). The warning is not boilerplate — these oligos are built against the placeholder chassis and must not be ordered.

The two oligos that span a junction, from `build/primers.csv`:

```
id,name,direction,sequence_5to3,length_nt,gc_pct,tm_anneal_C,tm_full_C,tail_nt,anneal_nt,fragment,n_lets,notes
...
DEMO011,CusS_1-250aa_R,R,TTCCACGCGTTTCGCCATgtggttaaagctcagcaccagc,40,55.0,61.1,73.6,18,22,CusS_1-250aa,1,
DEMO012,LiaS_117-360aa_F,F,GTGCTGAGCTTTAACCACatggcgaaacgcgtggaac,37,54.1,61.6,71.4,18,19,LiaS_117-360aa,1,
...
```

Uppercase is the non-template overlap tail, lowercase anneals to the template. CusS contributes residues 1–250 and LiaS 117–360 — the mid-HAMP junction transferred from the published NarX Asn218│Met219 boundary.

## Worked example

Two explicit pairings — copper sensing (CusS) routed into the LiaRS relay, and nitrate sensing (NarX) into the YdfHI relay — from a parts table of 20 public UniProt proteins to an order sheet. Runs offline in under a second.

```bash
python examples/worked_example.py
```

Abridged output (the full committed version is [`examples/expected/worked_example.txt`](examples/expected/worked_example.txt)):

```
2. Mid-HAMP junction calls
--------------------------
kinase     len  no annot  annotated  flag (annotated)
NarX       598       218        218  -
UhpB       500       259        288  junction-extrapolated;no-HAMP-Nx(M/L/I/V)-motif-within-12aa
LiaS       360       116        116  -
YdfH       407       199        161  no-HAMP-Nx(M/L/I/V)-motif-within-5aa
CusS       480       250        250  -
VanS       384       136        136  no-DHp-H-box-found
DcuS       543       346        249  no-DHp-H-box-found;no-HAMP-Nx(M/L/I/V)-motif-within-5aa
PhoQ       486       256        256  no-DHp-H-box-found

Annotations moved the junction on 3/8 kinases: UhpB, YdfH, DcuS
Unflagged (trust these) 3/8: NarX, LiaS, CusS

3. SOEing primers for two explicit pairs
----------------------------------------
CHI_CusS_LiaS: CusS + LiaS junction=250 protein=494 aa cds=1482 bp fragments=2 primers=4
  product_contains_cds=True  flags=-

oligo    dir fragment            len    Tm sequence
DEMO001  F   CusS_1-250aa         62  61.0 TCGCTGCGGGCGGCCAAAGTCTAGGAGGTGGCAGTGCACGATGGTGAGCAAACCGTTTCAGC
DEMO002  R   CusS_1-250aa         40  61.1 TTCCACGCGTTTCGCCATGTGGTTAAAGCTCAGCACCAGC
DEMO003  F   LiaS_117-360aa       37  61.6 GTGCTGAGCTTTAACCACATGGCGAAACGCGTGGAAC
DEMO004  R   LiaS_117-360aa       68  60.5 GACCCGCTGCTGTAGCGTTAACGAGCTCGAAGAACTTTATTTAATCAATAATGCTGCTATCGCGTTCG

Verdict
-------
OK — 8 oligos for 2 chimeras; every simulated product contains its intended CDS.
```

Read that table before reading anything else in this README, because it is the whole argument:

- **NarX maps onto 218**, which is the published Asn218│Met219 boundary. The tool reproduces the paper it claims to follow.
- **Supplying HAMP coordinates moved three of eight calls**, and on DcuS it moved by 97 residues (346 → 249). Without coordinates that construct would have been cut inside the DHp domain.
- **Three of eight calls are unflagged.** The other five are not failures — they are the ones to inspect by hand. A tool that returned eight confident answers here would be lying about two of them.

## Supply HAMP coordinates. It is the highest-value thing you can do.

With annotated HAMP bounds the junction is constrained to the annotated domain; without them it falls back to H-box localisation plus a hydropathy scan, and flags every affected design.

Coverage from a project's own Pfam scan is usually well under half the parents, so fill the gaps:

```python
from tcschimera import hamp

coords = hamp.coords_map(hamp.from_domtbl("results/hamp_domtbl.txt"))   # hmmsearch --domtblout
hits, unresolved = hamp.fill_gaps(seqs, accession_of=acc, refseq_of=refseq)
```

Coordinates are **never** transferred onto an unchecked sequence: the network lookups take a mandatory `expect_seq` and return nothing if the retrieved sequence differs. A HAMP annotation applied to the wrong isoform moves the junction by tens of residues and raises no flag at all.

One knob, deliberately: `from_domtbl(..., select=...)`. A kinase can carry several HAMP hits, and `"longest"` (the default) and `"best_score"` pick different ones. Mixing the two rules within a project is the single easiest way to get silently inconsistent junctions, so the choice is explicit and tested.

## Two entry points, and the difference matters

| | use when | call |
|---|---|---|
| **Explicit pairs** | the pairing is already decided — an existing build list, or candidates from a screen | `pairs.design_pairs(...)` |
| **Library modes** | the chassis is fixed and you want the combinatorial matrix | `tcschimera design --parts ... ` |

Do not push a decided pairing through a library mode. A mode expects cognate regulators and will enumerate designs you did not ask for.

```python
from tcschimera import pairs

result = pairs.design_pairs(
    [("CHI_01", "CusS", "LiaS")],          # (chimera_id, sensor parent, kinase parent)
    seqs,                                   # {part_id: protein_seq}
    annot=coords,                           # {part_id: (hamp_start, hamp_end)}
    prefix="MJLo", start_index=36)

assert result.ok, result.failures           # product_contains_cds on every row
```

**`product_contains_cds=False` is a hard failure, not a warning.** It means the oligos would build something other than the chimera you designed.

Library modes:

| mode | what varies | what is fixed |
|---|---|---|
| `dbd-swap` | the regulator's DNA-binding domain, and so the output promoter | chassis kinase, chassis receiver domain |
| `relay-swap` | the kinase half and its cognate regulator, downstream of sensing | chassis sensing domain, output promoter |
| `full` | both, combinatorially | — |

```bash
tcschimera validate --parts examples/example_parts.csv
tcschimera design --parts examples/example_parts.csv --config examples/config_demo.yaml --out build/
```

## Screening: which pairs are worth building

Designing a chimera is cheap; building one is not. If you have a mined set rather than a decided pairing, there is a screening path in front of the design path:

```bash
tcschimera junctions  --seqs hk_reps.faa --domtbl hamp.domtbl --out junctions.csv
tcschimera candidates --seqs hk_reps.faa --domtbl hamp.domtbl --out pairs.csv
tcschimera screen     --seqs hk_reps.faa --domtbl hamp.domtbl \
                      --pdb-dir af2/ --uniprot-map ids.tsv --out screened.csv
tcschimera check      --seqs hk_reps.faa --domtbl hamp.domtbl \
                      --annotation hk_annotation.tsv --reference-tcs known_tcs.tsv
```

`check` exits non-zero on a real regression and zero on a warning, so it belongs in CI.

### The ranking is ordered by measured discrimination

Candidates are ranked by `motif_score`, then `seam_fraction`, then `junction_identity` — in that order because that is the order of their measured AUC against published partners, not because it seemed sensible:

| metric | AUC | 95% CI |
|---|---|---|
| `motif_score` | 0.668 | [0.630, 0.705] |
| `seam_fraction` | 0.596 | [0.557, 0.634] |
| `junction_identity` (window 10) | 0.570 | [0.528, 0.615] |
| `junction_identity` (window 25) | 0.490 | [0.447, 0.531] |

Measured over 509 mined kinases, labelling cross-gene pairs in `{narX} × {cusS, rssA, vanS}` as compatible after Peruzzi et al.: 136 positive pairs against 2,500 background pairs, 2,000-resample bootstrap. Reproduce it with `scripts/validate_metrics.py`.

**Read that table as weak evidence, not strong.** The best metric here reaches 0.67. The labels are proxies — a *narX homologue* from another organism is not E. coli NarX — and the 136 positives derive from only three published chimeras, so they aren't independent and the interval understates the biological uncertainty. Use the screen to decide what to spend structure prediction on, not to decide that any individual pair will work.

Two things are deliberately absent. A `phase_match` tier computed as `junction_position % 7`: an absolute residue number mod 7 is not a heptad register, and it measured 14.23% against a 14.29% chance expectation while outranking everything mechanistic. And a default window of 25, which puts `junction_identity` at chance; the default is 10.

### Structural confidence excludes the membrane

`screen` reads AlphaFold pLDDT over the junction region and the kinase core only. AlphaFold assigns ~30–50 to membrane-embedded helices as a matter of course, so a global mean ranks transmembrane kinases by how much membrane they contain. The TM mean is reported and never consulted. A missing structure fails rather than passes, and a region whose bounds had to be estimated from the junction is flagged on the row — an estimated window can sit over the wrong residues while its mean still looks confident.

Expect a high flag rate on real data. Over 4,161 mined kinases, 2,872 junctions were callable and 92% of those carried at least one flag. That is the tool being honest about poorly-annotated parents, not a malfunction.

Most of that 92% is annotation coverage rather than junction quality. Only 916 of those parents had a HAMP domain in the Pfam scan; the other 1,956 carry `no-HAMP-annotation`, which says the placement came from predicted membrane helices alone and could never have been clean. Among the 916 annotated parents the rate is 75%, and that is the number that reflects the caller. `check_junction_flag_rate` scores the annotated parents only, for the same reason — over the whole set it would fail a correct run on an unannotated input, where 100% flagged is the right answer.

## Where the junctions come from

Nothing here is a guessed fusion point. Both families are pinned in `src/tcschimera/data/crossover_definitions.json` with their published evidence.

**Response regulator — receiver/DBD crossover.** Alignment-column numbers in the family alignment of Schmidl et al., *Nat. Chem. Biol.* 15:690 (2019), [`10.1038/s41589-019-0286-6`](https://doi.org/10.1038/s41589-019-0286-6), with *E. coli* NarL as the ungapped reference for the NarL/FixJ family and OmpR for OmpR/PhoB. The N-terminal parent contributes *through* the crossover column; the C-terminal parent starts at the next one. Transferring column 160 onto *B. subtilis* YdfI reproduces the published NarL(1–159)–YdfI(153–213) boundary exactly, and that is a test.

**Sensor kinase — mid-HAMP crossover.** The sensing module (periplasmic domain, both TM helices, HAMP AS1) comes from the input parent; AS2, the DHp and the CA domain come from the kinase parent. The junction is the NarX Asn218│Met219 boundary of Peruzzi et al., *PNAS* 120:e2218610120 (2023), [`10.1073/pnas.2218610120`](https://doi.org/10.1073/pnas.2218610120), Fig. 4B, anchored on the conserved HAMP `N-x-(M/L/I/V)` motif.

### The junction convention, stated once

Throughout this package, for a junction `J`:

> the N-terminal parent contributes residues **1..J inclusive**, and the C-terminal parent contributes **J+1..end**.

Pipelines that cut *before* the junction residue differ from this by exactly one residue. That is a convention difference, not a bug, but it must be subtracted deliberately — `concordance.detect_offset` finds it so it cannot be discovered later as a mysterious off-by-one.

### Reading the flags

| flag | what it means |
|---|---|
| `no-HAMP-Nx(M/L/I/V)-motif-within-Naa` | **the one that matters.** The motif anchor was not found near the aligned position. Inspect by hand. |
| `junction-unmappable` | the mapper refused. An honest refusal, not a crash — handle `query_residue is None`. |
| `implausible-H-box` / `no-DHp-H-box-found` | the DHp anchor was discarded; placement relied on the remaining evidence. |
| `junction-outside-annotated-HAMP` | the call fell outside the coordinates you supplied. |
| `junction-extrapolated` | the column fell outside the aligned block and was extrapolated. |
| `only N TM helix predicted` | the hydropathy scan found fewer helices than expected. |
| `snapped-to-HAMP-motif(+N)` | the call was moved onto the motif by N residues. |

## Scoring against an existing project

If you have already built chimeras, "correct" means reproducing *your* calls, not the published fusions. `concordance` infers the junction each built chimera actually used — from sequence, without assuming the numbering matches — and reports four counts separately:

| count | meaning |
|---|---|
| `concordant` | matched your junction |
| `flagged_error` | wrong, but flagged — usable output, costs review time |
| `silent_error` | wrong with no flag — **the only count that is a defect** |
| `unplaced` | the mapper refused |

These are never collapsed into one accuracy figure, because a tool with more flagged errors and fewer silent ones is strictly better than one with higher raw accuracy and silent failures.

```python
from tcschimera import concordance
bare, annotated = concordance.compare_arms(manifest, seqs, coords)
print(bare.summary()); print(annotated.summary())
```

**What counts as a match.** Exact agreement after offset correction, widened only by the slide a seam measurably permits — never by a flat tolerance. Where two parents agree on the residues either side of a junction, several placements describe the same molecule and the boundary is not a fact about the construct, so a disagreement within that measured window is credited. The window is *directional* (a seam that can only slide later earns nothing for an early prediction), capped at ±3 (beyond that the placements sit at different heptad positions and pack differently), and, where HAMP bounds are known, confined to the annotated domain.

A flat ±1 is the commoner choice in the chimera literature and is deliberately rejected: it would absorb exactly the one-residue convention differences `detect_offset` exists to expose, so a systematic off-by-one would read as 100% concordance. Pass `max_slide=0` for exact-match-only scoring, and report both arms when they disagree.

For response regulators this comparison is usually **not** available: a project that cuts every regulator at one fixed residue per family cannot be scored against a per-protein alignment transfer without an independent structural criterion. Two things are checkable without ground truth — how many candidates fall in the length range a fixed cut presumes (~200–260 aa for a single-domain regulator), and how many are long multi-domain or hybrid proteins where a fixed cut severs a domain.

## The default chassis is synthetic

`src/tcschimera/data/chassis.json` ships **placeholder sequences**. They exist so the tool, its tests and the worked example run out of the box, and they must not be ordered. Promoter *names* are real gene names so the example stays legible; the sequences behind them are generated, not real.

```bash
tcschimera design --parts parts.csv --chassis my_chassis.json --out build/
```

See [`docs/chassis.md`](docs/chassis.md) for the schema and what to substitute. A run on the default chassis prints a warning to stderr.

## Outputs

| file | contents |
|---|---|
| `primers.csv` | the order sheet: uppercase = non-template tail, lowercase = annealing region, with Tm, length, GC and hairpin/dimer notes |
| `designs.csv` | one row per chimera pair: parents, crossover, expected behaviour from the published outcome grids, ligand, output promoter, flags |
| `crossover_map.csv` | per-part junction transfer: column, reference residue, mapped residue, junction-window identity, flags |
| `lets.csv` | every linear expression template, its fragments and length |
| `pcr_worklist.csv` | one row per PCR: template, primer pair, product size, annealing temperature, plate/well |
| `assembly_worklist.csv` | SOE or Gibson reactions, source wells, volumes |
| `echo_picklist.csv` | acoustic-dispenser transfer list |
| `cfps_plate.csv` | assay plate: three templates per cell-free reaction, with concentrations and expected outcome |
| `lets.gb` | annotated GenBank maps |
| `chimeras.faa` | chimeric protein sequences |
| `qc_report.md` | design counts, warnings, flagged junctions, codon-optimisation residuals |

Identical segments are shared across designs, so oligo and PCR counts grow far more slowly than the design count.

## Parts table

One row per protein; only `part_id`, `role` and `protein_seq` are required. Column names are matched case-insensitively against an alias table (`locus_tag` → `part_id`, `translation` → `protein_seq`, and so on), and anything it misses can be mapped explicitly in the config. Full schema in [`docs/parts_schema.md`](docs/parts_schema.md).

## Repository layout

```
src/tcschimera/
  crossovers.py   junction transfer — the scientific core
  hamp.py         HAMP/DHp/CA coordinate recovery (domtbl / UniProt / RefSeq)
  candidates.py   sensor-swap candidate pairs, ranked by measured AUC
  screen.py       AlphaFold structural confidence, membrane excluded
  targets.py      clustering and annotation; RR DNA-binding families
  annotate.py     what signal a kinase senses
  pairs.py        explicit-pair design
  chimera.py      chimera construction and library modes
  codon.py        back-translation with site/homopolymer/repeat/GC constraints
  soe.py          primer engine: Tm growth, overlap sizing, hairpin/dimer QC
  assembly.py     templates, PCR/assembly/Echo/assay worklists
  register.py     HAMP heptad register and AS-1 seam comparison
  concordance.py  scoring against a project's own convention
  validate.py     ground-truth checks, PASS/WARN/FAIL, CI-usable
  report.py       CSV / GenBank / FASTA / QC writers
  cli.py          command line
```

## Caveats

- The HAMP junction is heuristic without annotations, and the package says so per call. Treat an unflagged call as a hypothesis, not a result.
- `pcr_worklist` refuses to exceed a single plate; raise `assembly.plate_format` for larger libraries.
- Fold-change values in `crossover_definitions.json` are transcribed from published supplementary tables and attributed there. Check them against the source before relying on a specific number.
- `register.py` scores coiled-coil character from sequence alone. It ranks candidates; it does not predict whether a seam will pack.

## Citing

If this is useful, please cite the two papers the junctions come from (Schmidl et al. 2019 and Peruzzi et al. 2023) alongside this repository — the crossover points are their result.

## License

MIT — see [LICENSE](LICENSE).
