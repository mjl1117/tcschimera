# Upstream mining pipeline

This directory holds the Snakemake workflow that **produces the inputs** the
`tcschimera` package consumes. It is published for reference and is **not part
of the installable package**: `pip install tcschimera` installs only
`src/tcschimera`, and nothing here is importable as `tcschimera.*`.

If you only want to design a chimera from a pairing you have already chosen,
you do not need any of this — see the repository README.

## What it produces

The package's screening path starts from two files:

| File | Produced by |
|---|---|
| `hk_reps.faa` — one kinase per cluster | `rules/representatives.smk` |
| `hamp.domtbl` — `hmmsearch --domtblout` against PF00672 | `rules/domains.smk` |

With those in hand:

```bash
tcschimera junctions  --seqs hk_reps.faa --domtbl hamp.domtbl --out junctions.csv
tcschimera candidates --seqs hk_reps.faa --domtbl hamp.domtbl --out pairs.csv
```

You can also produce the domtbl without this pipeline at all, from any protein
FASTA:

```bash
hmmsearch --domtblout hamp.domtbl PF00672.hmm your_kinases.faa
```

## The stages

Download RefSeq bacterial genomes → scan for Pfam domains → classify histidine
kinases and response regulators → detect adjacent gene pairs (operons) →
cluster each type with MMseqs2 → pick cluster representatives → build a
phylogeny → extract and scan promoters → all-vs-all homology → annotate and
score chimera targets → audit species diversity → pull AlphaFold2 structures →
extract HAMP linkers → validate against a reference table of characterised
systems.

`dag.png` is the rule graph. `PIPELINE_DOCS.md` is the detailed per-stage
reference.

## Running it

```bash
cd pipeline
snakemake --cores 8 -n          # dry run first
```

Paths resolve against this directory, so run it from here. There is
deliberately no `workdir:` and no `shell.prefix` in the `Snakefile` — put the
external tools on `PATH` yourself.

**External tools**, none of them Python dependencies of the package:
`hmmsearch` (HMMER), `mmseqs` (MMseqs2), `diamond`, `mafft`, `iqtree`,
`fasttree`, `meme`. ProstT5 and ESMFold additionally need `torch` and
`transformers`.

### Inputs you must fetch yourself

Neither of these is committed, and the workflow will tell you so rather than
failing obscurely:

```bash
mkdir -p data/metadata
curl -o data/metadata/assembly_summary.txt \
  https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt
```

Pfam-A HMMs go in `data/pfam/`. Genomes land in `data/genomes/` via the
download stage. Set `ncbi_email` in `config/config.yaml` before any rule that
touches Entrez — NCBI's usage policy requires a real address.

## What is not published here

- **`results/`, `logs/`, `.snakemake/`** — 2.1 GB of derived data. Everything
  here regenerates it.
- **`data/genomes/`, `data/pfam/`** — bulk upstream downloads.
- **`rules/rfdiffusion.smk`, `rules/af3_screening.smk`** and their scripts —
  exploratory, each needs a local install of a large model, and each reads
  intermediate files that are not committed. They were cut rather than shipped
  broken.
- **`04_build_phylogeny.py`, `06_discover_motifs.py`** — superseded; the
  phylogeny and motif rules call MAFFT/IQ-TREE and MEME directly, and these two
  scripts were no longer referenced by any rule.

## Overlap with the package

Five of the downstream stages here have been ported into `src/tcschimera`
(`candidates`, `screen`, `targets`, `annotate`, `validate`), with bugs fixed
and tests added in the process. **The package versions are the maintained
ones.** The scripts remain here because the Snakemake rules call them and
because they are the record of what the pipeline actually ran, but where the
two disagree, trust the package. The repository README lists the specific
corrections.

One of them matters for reading old outputs: the candidate ranking here uses a
heptad `phase_match` term that was later measured against its own null and
found to agree on 14.23% of 129,286 pairs where chance is 14.29%. Any
`results/` table produced before that was removed carries it.

## `find_prostt5_crossovers.py`

Rewritten rather than shipped as it was. Three defects, all of which changed
the output, are documented at the top of the script: the 3Di states were being
read from the wrong model head and were noise; the heptad phase penalty could
never fire; and generation was stochastic, so the ranking was not reproducible.
`scripts/test_find_prostt5_crossovers.py` covers everything in it that does not
need the model.

**The model call itself has not been executed here.** The AA→3Di path follows
the usage the model card documents (`AutoModelForSeq2SeqLM`, the `<AA2fold>`
prefix, `generate()`, space-stripped decode), and everything in the script that
does not need the model is covered by the tests above. What is *not* confirmed
against a real run: that generated 3Di strings come back the same length as
their inputs, and that beam search makes the output reproducible in practice.
The script rejects and names any sequence that fails the length check rather
than indexing past it, so the untested path fails loudly rather than silently —
but treat the first real run as a check, not a formality.

ProstT5 is a ProtT5-XL derivative: roughly 11 GB per weight format, not the
~2 GB the previous docstring claimed. Pass `use_safetensors=True` if you want
to avoid fetching a second copy in another format.

It remains the weakest stage in the workflow, by its own design: a binary
match over predicted 3Di states is a much blunter instrument than a contact map,
and SCHEMA/RASPP is the better method once structures are available.
