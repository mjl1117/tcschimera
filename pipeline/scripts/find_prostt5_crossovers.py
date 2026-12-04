#!/usr/bin/env python3
"""ProstT5 / 3Di structural crossover scoring for the HAMP-DHp junction.

For each HK sensor-swap candidate pair (acceptor HK + donor HK):
  1. Translate both full-length sequences to Foldseek 3Di with ProstT5
  2. Walk a window centred on each parent's called junction
  3. Score each position by whether the two 3Di states agree
  4. Output the top-N positions per pair

A 3Di state describes a residue's local tertiary environment, so positions where
donor and chassis agree are positions where the fusion changes the local fold
least. That is a weaker criterion than a contact map, and it is the reason this
exists: SCHEMA/RASPP needs structures, ProstT5 needs only sequence.

THE SCORE IS ``excess``, NOT ``three_di_match``
-----------------------------------------------
``excess = three_di_match - shuffled_baseline``, where the baseline is how
often *any* partner agrees with this acceptor at this offset, estimated over
``--baseline_n`` partners each scored at its own anchor. Rank on ``excess``.
``three_di_match`` is retained as the raw observation and must not be ranked
on; the stage used to do exactly that, and here is what it cost.

Because ``three_di_match`` is binary, a 41-position window ties heavily at 1.0,
and the old sort broke ties by ``|offset|`` — so the top N was "the N matching
positions nearest the called junction" by construction, whatever the structure
said. On the 50-pair screen all 250 reported positions scored 1.0 and 245 of
them sat at offsets -3..+3. Ranking on ``excess`` drops that to **14 of 250**,
and the reported score takes 24 distinct values instead of 1.

The reason the plateau existed: the junction is placed by snapping to the
conserved HAMP ``N-x-(M/L/I/V)`` motif, so near offset 0 both parents are
aligned on the same conserved sequence and agree whoever the partner is.
Measured over the screen, agreement within +/-3 was 0.9229 for real pairs and
0.9033 for shuffled ones, and at 13 of 41 offsets the two were identical to
three decimals. 14% of window positions have a baseline >= 0.98, and their mean
excess is -0.0035 — correctly worthless now, top-ranked before.

WHAT THE EXCESS DOES NOT FIX
----------------------------
It fixes *within-pair* ranking — which position to prefer for a given pair. It
does **not** improve *between-pair* discrimination. Measured by
``validate_prostt5_discrimination.py`` (2026-12-04, 50 pairs, 56 parents,
26,766 residues):

  * AUC separating screen-selected pairs from arbitrary ones, scoring on the
    window mean: raw match 0.643, 95% CI [0.554, 0.726]; excess 0.672, 95% CI
    [0.589, 0.751]. The CIs overlap across most of their range, on 50 real
    pairs. Read that as "no demonstrated improvement", not as an improvement:
    the excess is not a shown-better pair-level filter, and nothing here says
    a pair is worth building.
  * 62.8% of agreeing positions are v-v, i.e. both residues helical. Much of
    the raw agreement is "both are in a helix".
  * Not redundant with the screen's own criteria (Spearman rho 0.215 with
    ``junction_identity``), so what little it carries is its own.

READ THE RANKING WITH THIS IN MIND
----------------------------------
The excess is largest in the flanks: mean +0.0520 within +/-3, +0.0567 at
4..9, +0.0909 beyond +/-10, and the top-ranked positions sit 13-18 residues
from the called junction. That is the score working as defined — those are the
positions where this pair agrees and the crowd does not — but it points away
from the one boundary that has published functional validation (the NarX
Asn218|Met219 equivalent that the screen called as offset 0). A high excess
means "structurally distinctive for this pair", not "a good place to cut".
Treat it as a shortlist for inspection, not as a recommendation, and note that
the variance grows with |offset| (sd 0.177 within +/-3 against 0.427 beyond
+/-10): an excess of exactly 1.0 rests on a 0-of-``baseline_n`` baseline, which
with the default 30 is a wide interval. Raise ``--baseline_n`` to tighten it.

Five corrections against the earlier version of this script, stated here rather
than made quietly, because all five changed the output:

0. **It was reading a table that could not contain its input.** The old version
   read ``chimera_targets/chimera_candidates.tsv`` and kept rows where
   ``chimera_type == "HK_sensor_swap"``. That table holds response-regulator
   DBD swaps only — 198 rows, none of them HK sensor swaps — and no file under
   ``results/`` contained the string ``HK_sensor_swap`` at all. So this stage
   wrote a header and no rows on every run, while reporting that as the
   expected outcome for a small genome set. It now reads the HAMP-centric
   sensor-swap screen (``chimera_screen/hamp_chimera_screen.tsv``), which is
   where the acceptor/donor pairs actually live, and anchors on the junctions
   that screen already called rather than re-deriving them.

1. **The 3Di tokens were not 3Di tokens.** The previous code loaded
   ``T5EncoderModel``, took the first 20 of the encoder's 1024 hidden
   dimensions, and ``argmax``'d them into an alphabet string. Those dimensions
   are not a distribution over 3Di states and the encoder is not the head that
   emits them — ProstT5 is a seq2seq model and the AA->3Di direction runs
   through the *decoder*, via ``generate()`` with the ``<AA2fold>`` prefix. The
   old output column was therefore noise. This version follows the published
   usage (Heinzinger et al. 2023; huggingface.co/Rostlab/ProstT5).

2. **The heptad phase penalty could never fire.** It compared
   ``(chassis_pos - chassis_hamp_start) % 7`` with the donor equivalent, but
   both positions were derived as ``hamp_start - 10 + i``, so both deltas were
   ``i - 9`` identically and the test was always True. Verified by enumeration:
   0 firings over 188,160 position/boundary combinations with ``hamp_start >=
   10``. The only cases where it *did* fire were ``hamp_start < 10``, where
   ``max(0, ...)`` clamps the window and breaks the alignment, so the penalty
   fired spuriously. It is removed rather than repaired: absolute-position
   ``% 7`` is not a heptad register unless the coil starts at residue 1, and
   measured against its own null the phase-match criterion agreed on 14.23% of
   129,286 pairs where chance is 14.29%.

3. **Generation is deterministic here.** The model card's AA2fold settings use
   ``do_sample=True, temperature=1.2``, which gives a different 3Di string for
   the same protein on every call. That is fine for exploring plausible folds
   and wrong for a scoring pipeline, whose ranking must be reproducible, so
   this uses beam search with sampling off and records the setting in the
   output header.

4. **Every 3Di string was one state too long.** My own bug, found on the first
   real run and not by the unit checks, which never load the model. The length
   budget was given as ``max_length=len(aa)+2, min_length=len(aa)+1``, but for
   an encoder-decoder model those count the whole decoder sequence *including*
   the ``<pad>`` decoder-start token — so the budget was one start plus
   ``len(aa)+1`` states. ProstT5 generally emits no EOS, so nothing stopped
   generation at ``len(aa)`` and it filled the budget. The length guard below
   then rejected those proteins, which is why the first run over the 50-pair
   screen rejected 5 of 56 parents at exactly +1 each: 523->524, 574->575,
   515->516, 1239->1240, 569->570. The one protein that matched had emitted
   an EOS by chance. The first ``len(aa)`` states were correct in every case —
   the correct output is a strict prefix of the over-long one — so this cost
   coverage rather than correctness. Fixed with ``max_new_tokens`` /
   ``min_new_tokens``, which count generated tokens only.

   ``repetition_penalty=1.2`` was dropped at the same time, as a separate
   judgement rather than a bug fix: it is the model card's sampling setting,
   and penalising repeats in a structural alphabet biases against the long
   uniform runs that helices and coils genuinely produce. It moved 6 of 523
   states on ``WP_011720429.1``.

Output: results/crossover/prostt5_crossover_scores.tsv
Columns: acceptor_protein, donor_protein, acceptor_residue, donor_residue,
         acceptor_3di_state, donor_3di_state, three_di_match, offset_from_junction

Usage:
    python scripts/find_prostt5_crossovers.py \
        --pairs results/chimera_screen/hamp_chimera_screen.tsv \
        --hk_fasta results/representatives/hk_reps.faa \
        --outdir results/crossover

``--domtbl`` is optional and only used as a fallback anchor for a pair whose
junction columns are missing.
"""
import argparse
import collections
import json
import random
import re
import sys
from pathlib import Path

import pandas as pd


def pick_device(requested: str = "auto") -> str:
    """Resolve a torch device, preferring MPS, then CUDA, then CPU.

    ProstT5 is a T5-XL; CPU inference is roughly twenty times slower, so "cpu"
    is a last resort rather than a default.
    """
    import torch
    if requested and requested != "auto":
        return requested
    if torch.backends.mps.is_available():
        return "mps"
    if torch.cuda.is_available():
        return "cuda"
    sys.stderr.write("  no GPU backend available — falling back to CPU (slow)\n")
    return "cpu"


def three_di_match(state_a: str, state_b: str) -> float:
    """1.0 if the two 3Di states are identical, else 0.0.

    A substitution matrix over 3Di states (Foldseek ships ``mat3di.out``) would
    be better than a binary test, since some state pairs are far more
    interchangeable than others. That file is not vendored here and its values
    are not reproduced from memory, so this stays binary and the limitation is
    stated rather than hidden behind invented numbers.
    """
    return 1.0 if state_a == state_b else 0.0


def load_hamp_starts(domtbl_path: str) -> dict:
    """Parse HMMER domtblout for HAMP ali_from positions (corrected column indices)."""
    hamp_starts = {}
    with open(domtbl_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            if len(parts) < 23:
                continue
            protein  = parts[0]
            domain   = parts[3]    # query/domain name — corrected index (Bug #14 fix)
            score    = float(parts[13])
            ali_from = int(parts[17])
            if domain in ("HAMP", "HAMP_2", "CovS-like_HAMP"):
                if protein not in hamp_starts or score > hamp_starts[protein][1]:
                    hamp_starts[protein] = (ali_from, score)
    return {p: v[0] for p, v in hamp_starts.items()}


def load_sequences(fasta_paths) -> tuple[dict, dict]:
    """Return ``({seq_id: sequence}, {seq_id: file it came from})``.

    Takes one path or several. The screen's parents are not guaranteed to live
    in a single FASTA: ``hk_reps.faa`` is re-curated by genus as the mining
    stages are re-run, so a screen table written before a re-curation names
    parents that file no longer holds. On the 50-pair HAMP screen only 12 of
    56 parents were in ``hk_reps.faa``; under the precedence below the rest
    resolved as 6 more from ``tcs_sequences.faa`` (which covers 18 of the 56
    on its own, 12 of them overlapping ``hk_reps.faa``) and 38 from the
    screen's own ``reference_analogs/chimera_candidates.faa``. Passing every FASTA the
    pairs table could draw on, and recording which one each sequence came
    from, is what keeps the two inputs consistent.

    First file to define an id wins, so pass the most authoritative first.
    """
    from Bio import SeqIO
    if isinstance(fasta_paths, (str, Path)):
        fasta_paths = [fasta_paths]
    seqs: dict[str, str] = {}
    source: dict[str, str] = {}
    for path in fasta_paths:
        for record in SeqIO.parse(path, "fasta"):
            if record.id not in seqs:
                seqs[record.id] = str(record.seq)
                source[record.id] = str(path)
    return seqs, source


def run_prostt5(sequences: dict, device: str = "auto",
                num_beams: int = 3) -> tuple[dict, list[str]]:
    """Translate amino-acid sequences to Foldseek 3Di strings with ProstT5.

    Returns ``({seq_id: "3di string"}, [ids that were rejected])``.

    Downloads Rostlab/ProstT5 on first run; later runs use the HuggingFace
    cache. It is a ProtT5-XL derivative, 2.82 B parameters, so the checkpoint
    is ~11 GB per weight format and the cache holds ~14 GB once the tokenizer
    and config are in -- budget for that, not for the ~2.5 GB this docstring
    used to claim.

    The AA->3Di direction is a seq2seq translation: the input is prefixed with
    ``<AA2fold>``, residues are space-separated and upper-cased, and the decoder
    emits lower-case 3Di states which are then stripped of spaces.

    **A generated 3Di string is not guaranteed to be the same length as its
    input.** Decoding can stop early or run long, and every caller here indexes
    3Di states by residue number, so a length mismatch would silently shift
    every position in that protein. Such proteins are rejected and named rather
    than truncated or padded into alignment.
    """
    from transformers import AutoModelForSeq2SeqLM, T5Tokenizer
    import torch

    device = pick_device(device)
    print(f"  Loading ProstT5 (Rostlab/ProstT5) on {device} "
          "— first run downloads ~11 GB ...")
    tokenizer = T5Tokenizer.from_pretrained("Rostlab/ProstT5", do_lower_case=False)
    model = AutoModelForSeq2SeqLM.from_pretrained("Rostlab/ProstT5").to(device)
    # Half precision is a CUDA-only shortcut; fp16 T5 on MPS produces NaNs.
    if device == "cuda":
        model = model.half()
    model.eval()

    out: dict[str, str] = {}
    rejected: list[str] = []
    for sid, seq in sequences.items():
        aa = re.sub(r"[UZOB]", "X", seq.upper())
        prompt = "<AA2fold> " + " ".join(aa)
        enc = tokenizer(prompt, add_special_tokens=True, return_tensors="pt").to(device)
        with torch.no_grad():
            gen = model.generate(
                enc.input_ids,
                attention_mask=enc.attention_mask,
                # Exactly one decoded state per residue. These must be the
                # ``*_new_tokens`` forms, not ``max_length`` / ``min_length``:
                # for an encoder-decoder model those count the whole decoder
                # sequence *including* the ``<pad>`` decoder-start token, so
                # ``max_length=len(aa)+2`` budgets one start plus len(aa)+1
                # states. ProstT5 usually emits no EOS at all — it will
                # happily keep producing 3Di states — so nothing stopped it at
                # len(aa) and it filled the budget, giving a string exactly
                # one state too long. Measured on the 50-pair screen: 4 of 5
                # over-long proteins never emitted EOS, and the one that
                # matched its input length did so only because it happened to.
                max_new_tokens=len(aa),
                min_new_tokens=len(aa),
                num_beams=num_beams,
                do_sample=False,          # reproducible ranking — see module docstring
                early_stopping=True,
                num_return_sequences=1,
                # No repetition_penalty. The model card uses 1.2, which is
                # right for sampling diverse plausible folds and wrong here: a
                # 3Di string is legitimately repetitive (a long run of `v` is
                # a helix, a run of `d` a coil), so penalising repeats biases
                # the output away from exactly the runs that real secondary
                # structure produces. Measured on WP_011720429.1 it changed 6
                # of 523 states, and three_di_match reads those states
                # directly.
            )
        decoded = tokenizer.batch_decode(gen, skip_special_tokens=True)[0]
        three_di = "".join(decoded.split(" "))
        if len(three_di) != len(aa):
            # With min_new_tokens == max_new_tokens == len(aa) this cannot
            # fire on the token count, so it is no longer guarding early EOS.
            # It is kept because it still guards the other way a length can
            # drift: a vocabulary or tokenizer change in which some state
            # decodes to more than one character. Every index downstream is a
            # residue number, so a mismatch must reject rather than pad.
            sys.stderr.write(
                f"  [reject] {sid}: 3Di length {len(three_di)} != "
                f"sequence length {len(aa)}; residue numbering would be wrong\n")
            rejected.append(sid)
            continue
        out[sid] = three_di

    print(f"  translated {len(out)}/{len(sequences)} sequences "
          f"({len(rejected)} rejected on length)")
    return out, rejected


def shuffled_baseline(acceptor_id: str, acceptor_3di: str, acceptor_anchor: int,
                      pool, three_di: dict, anchor_of: dict,
                      exclude=(), n: int = 30, half_window: int = 20,
                      seed: int = 0) -> tuple[dict, list[str]]:
    """How often does *any* partner agree with this acceptor at each offset?

    Returns ``({offset: fraction in [0, 1]}, [partner ids used])``.

    This is the quantity the raw ``three_di_match`` column was missing, and
    without it the score is not interpretable. The junction is placed by
    snapping to the conserved HAMP ``N-x-(M/L/I/V)`` motif, so near offset 0
    both parents are aligned on the same conserved sequence and their 3Di
    states agree whoever the partner is. Measured over the 50-pair screen,
    agreement within +/-3 of the junction was 0.9229 for the real pairs and
    0.9033 for shuffled ones — a pair-specific excess of 0.020, against 0.069
    beyond +/-10. At 13 of 41 offsets the real and shuffled means were
    identical to three decimals. An unadjusted match at such a position
    carries no information about *this* pair.

    Each partner is scored at its own anchor, which is what holds the
    anchoring fixed and varies only the pairing. Sampling is seeded on the
    acceptor id so a given acceptor draws the same partners on every run.
    """
    candidates = [p for p in pool
                  if p != acceptor_id and p not in exclude and p in three_di
                  and p in anchor_of]
    if not candidates:
        return {}, []
    rng = random.Random(f"{seed}:{acceptor_id}")
    if len(candidates) > n:
        partners = rng.sample(candidates, n)
    else:
        partners = sorted(candidates)
    hits: dict[int, int] = {}
    used: dict[int, int] = {}
    for partner in partners:
        df = score_crossover_points(acceptor_id, partner, acceptor_3di,
                                    three_di[partner], acceptor_anchor,
                                    anchor_of[partner],
                                    half_window=half_window)
        if df.empty:
            continue
        for offset, match in zip(df["offset_from_junction"],
                                 df["three_di_match"]):
            offset = int(offset)
            used[offset] = used.get(offset, 0) + 1
            hits[offset] = hits.get(offset, 0) + (1 if match == 1.0 else 0)
    return ({o: hits[o] / used[o] for o in used if used[o]}, partners)


def score_crossover_points(acceptor_id: str, donor_id: str,
                            acceptor_3di: str, donor_3di: str,
                            acceptor_anchor: int, donor_anchor: int,
                            half_window: int = 20) -> pd.DataFrame:
    """Score positions around the called junction as crossover candidates.

    A crossover at offset 0 is the junction the upstream screen already called:
    [donor sensor, residues 1..J_donor] fused to [acceptor DHp+CA from
    J_acceptor+1 onward]. Positions where the two parents occupy the same 3Di
    state are where that fusion perturbs the local fold least.

    ``acceptor_anchor`` and ``donor_anchor`` are 1-based residue numbers, and
    the window is symmetric: ``offset_from_junction`` runs from
    ``-half_window`` to ``+half_window``. Anchoring on the called junction
    rather than re-deriving a HAMP boundary keeps one junction convention
    across the project — the same reason the package's candidate finder routes
    through its junction mapper instead of its own motif search.

    What the alignment still assumes: that the two anchors are equivalent
    positions in the two proteins. They come from an alignment transfer, so a
    pair whose junction call is flagged carries that uncertainty into every row
    here. This function cannot detect that; the flag on the junction can.

    A pair whose window would run off either terminus is skipped rather than
    clamped — clamping one parent and not the other silently misaligns the
    comparison, which is exactly how the old phase penalty came to fire only on
    the proteins where it was least meaningful.
    """
    rows: list[dict] = []
    for anchor, seq in ((acceptor_anchor, acceptor_3di), (donor_anchor, donor_3di)):
        if anchor - half_window < 1 or anchor + half_window > len(seq):
            return pd.DataFrame(rows)

    for offset in range(-half_window, half_window + 1):
        # anchors are 1-based residue numbers; these are 0-based indices
        a_pos = acceptor_anchor + offset - 1
        d_pos = donor_anchor + offset - 1
        a_state, d_state = acceptor_3di[a_pos], donor_3di[d_pos]
        rows.append({
            "acceptor_protein":     acceptor_id,
            "donor_protein":        donor_id,
            "acceptor_residue":     a_pos + 1,
            "donor_residue":        d_pos + 1,
            "acceptor_3di_state":   a_state,
            "donor_3di_state":      d_state,
            "three_di_match":       three_di_match(a_state, d_state),
            "offset_from_junction": offset,
        })
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pairs", required=True,
                        help="Sensor-swap screen TSV with acceptor / donor and "
                             "junction_pos_a / junction_pos_b columns, e.g. "
                             "results/chimera_screen/hamp_chimera_screen.tsv")
    parser.add_argument("--hk_fasta", required=True, nargs="+",
                        help="One or more protein FASTAs covering the pairs "
                             "table's parents. The first file to define an id "
                             "wins. The screen's parents are often split "
                             "across files — see load_sequences.")
    parser.add_argument("--allow-missing-parents", action="store_true",
                        dest="allow_missing_parents",
                        help="Score the pairs whose parents are present "
                             "instead of refusing. Off by default: a table "
                             "silently covering a fraction of the pairs looks "
                             "the same as a table covering all of them.")
    parser.add_argument("--domtbl",    default=None,
                        help="Optional. Only used as a fallback anchor for a "
                             "pair with no junction columns.")
    parser.add_argument("--outdir",    required=True)
    parser.add_argument("--top_n",     type=int, default=5,
                        help="Top N crossover positions to report per pair")
    parser.add_argument("--half_window", type=int, default=20,
                        help="Residues either side of the called junction to "
                             "score (default 20, so 41 positions per pair)")
    parser.add_argument("--device",    default="auto",
                        choices=["auto", "mps", "cuda", "cpu"],
                        help="PyTorch device. 'auto' prefers mps, then cuda, "
                             "then cpu.")
    parser.add_argument("--num_beams", type=int, default=3,
                        help="Beam width for the AA->3Di translation. Sampling "
                             "is off so the ranking is reproducible.")
    parser.add_argument("--baseline_n", type=int, default=30,
                        help="Shuffled partners per acceptor used to estimate "
                             "how easily ANY partner agrees at each offset "
                             "(default 30). `excess` is the real partner's "
                             "agreement minus that baseline, and it is the "
                             "column to rank on. 0 disables the baseline, "
                             "which leaves only the uninterpretable raw match.")
    parser.add_argument("--cache", type=Path, default=None,
                        help="JSON cache of the AA->3Di translation. Defaults "
                             "to <outdir>/three_di_cache.json. Reused only if "
                             "it covers every parent, the 3Di lengths match "
                             "their sequences, and num_beams agrees.")
    parser.add_argument("--no-cache", action="store_true", dest="no_cache",
                        help="Neither read nor write the 3Di cache.")
    parser.add_argument("--baseline_seed", type=int, default=0,
                        help="Seed for the shuffled-partner draw. Combined "
                             "with the acceptor id, so a given acceptor draws "
                             "the same partners on every run.")
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out_tsv = outdir / "prostt5_crossover_scores.tsv"
    out_window = outdir / "prostt5_crossover_window.tsv"

    empty_cols = [
        "acceptor_protein", "donor_protein", "acceptor_residue", "donor_residue",
        "acceptor_3di_state", "donor_3di_state", "three_di_match",
        "offset_from_junction", "shuffled_baseline", "excess", "baseline_n",
    ]

    pairs = pd.read_csv(args.pairs, sep="\t")
    required = {"acceptor", "donor"}
    missing = required - set(pairs.columns)
    if missing:
        # An input without these columns is the wrong table, not an empty one.
        # The previous version of this script filtered a table that could not
        # contain its input and reported the result as "no candidates found",
        # so this refuses loudly instead.
        sys.exit(f"{args.pairs} has no {sorted(missing)} column(s). This stage "
                 "needs the sensor-swap screen (acceptor/donor pairs), not the "
                 "regulator DBD-swap candidate table.")
    if pairs.empty:
        print(f"{args.pairs} has no rows — writing empty output.")
        pd.DataFrame(columns=empty_cols).to_csv(out_tsv, sep="\t", index=False)
        return

    hamp_starts = load_hamp_starts(args.domtbl) if args.domtbl else {}
    all_seqs, seq_source = load_sequences(args.hk_fasta)
    print(f"Loaded {len(pairs)} candidate pairs and {len(all_seqs)} HK "
          f"sequences from {len(args.hk_fasta)} FASTA(s)")

    def anchor_of(pid: str, row, column: str) -> int | None:
        """The called junction for this parent, else its HAMP start."""
        value = row.get(column)
        if value is not None and value == value:          # not NaN
            return int(value)
        return hamp_starts.get(pid)

    protein_ids = sorted(set(pairs["acceptor"]) | set(pairs["donor"]))
    seqs_to_embed = {p: all_seqs[p] for p in protein_ids if p in all_seqs}
    absent = [p for p in protein_ids if p not in all_seqs]
    if absent:
        affected = sum(1 for _, r in pairs.iterrows()
                       if r["acceptor"] in absent or r["donor"] in absent)
        message = (f"{len(absent)} of {len(protein_ids)} parent(s) named by "
                   f"{args.pairs} are absent from the FASTA(s) given, which "
                   f"costs {affected} of {len(pairs)} pairs: "
                   f"{', '.join(absent[:6])}"
                   + (" ..." if len(absent) > 6 else ""))
        if not args.allow_missing_parents:
            # Scoring a third of the pairs and writing the same filename as a
            # full run is how the earlier version of this stage went unnoticed.
            sys.exit(message + "\nPass every FASTA the pairs table draws on "
                     "(--hk_fasta takes several), or --allow-missing-parents "
                     "to score the rest anyway.")
        print("  " + message)
    if not seqs_to_embed:
        print("No candidate sequences found in FASTA — writing empty output.")
        pd.DataFrame(columns=empty_cols).to_csv(out_tsv, sep="\t", index=False)
        return
    by_file = collections.Counter(seq_source[p] for p in seqs_to_embed)
    for path, n in by_file.most_common():
        print(f"    {n:4d} parent sequence(s) from {path}")

    # The translation is the expensive half — ~22 min for 27,000 residues on an
    # M-series GPU — and it is a pure function of (sequence, num_beams) with
    # sampling off, so caching it is free correctness-wise and turns a
    # re-analysis from 22 minutes into seconds. The cache is keyed by id and
    # checked for completeness before it is trusted; it also records num_beams,
    # because a different beam width is a different translation.
    cache_path = args.cache if args.cache else outdir / "three_di_cache.json"
    three_di, rejected = None, []
    if not args.no_cache and cache_path.exists():
        try:
            blob = json.loads(cache_path.read_text())
        except (json.JSONDecodeError, OSError) as exc:
            print(f"  cache {cache_path} unreadable ({exc}); regenerating")
            blob = None
        if blob is not None:
            cached_beams = blob.get("num_beams") if "sequences" in blob else None
            entries = blob.get("sequences", blob)
            have = [p for p in seqs_to_embed if p in entries]
            lengths_ok = all(len(entries[p]) == len(seqs_to_embed[p])
                             for p in have)
            if len(have) < len(seqs_to_embed):
                print(f"  cache covers {len(have)}/{len(seqs_to_embed)} "
                      "parents — regenerating")
            elif not lengths_ok:
                print("  cache has a 3Di length that disagrees with its "
                      "sequence — regenerating")
            elif cached_beams is not None and cached_beams != args.num_beams:
                print(f"  cache was built with num_beams={cached_beams}, this "
                      f"run asks for {args.num_beams} — regenerating")
            else:
                three_di = {p: entries[p] for p in seqs_to_embed}
                print(f"  using cached 3Di for {len(three_di)} parents "
                      f"({cache_path})")
    if three_di is None:
        print(f"Running ProstT5 on {len(seqs_to_embed)} sequences ...")
        three_di, rejected = run_prostt5(seqs_to_embed, device=args.device,
                                         num_beams=args.num_beams)
        if three_di and not args.no_cache:
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            cache_path.write_text(json.dumps(
                {"num_beams": args.num_beams, "sequences": three_di}, indent=0))
            print(f"  cached 3Di -> {cache_path}")
    if rejected:
        (outdir / "prostt5_rejected.txt").write_text("\n".join(rejected) + "\n")
        print(f"  {len(rejected)} sequence(s) rejected on 3Di length; "
              f"ids in {outdir / 'prostt5_rejected.txt'}")

    # One anchor per protein, for the shuffled-baseline partners. A protein can
    # appear as acceptor in one row and donor in another; the called junction is
    # a property of the protein, not of the pairing, so first non-null wins and
    # a disagreement is reported rather than averaged away.
    pair_anchor: dict[str, int] = {}
    anchor_conflicts: dict[str, set] = collections.defaultdict(set)
    for _, row in pairs.iterrows():
        for pid, column in ((row["acceptor"], "junction_pos_a"),
                            (row["donor"], "junction_pos_b")):
            value = anchor_of(pid, row, column)
            if value is None:
                continue
            anchor_conflicts[pid].add(value)
            pair_anchor.setdefault(pid, value)
    conflicting = {p: sorted(v) for p, v in anchor_conflicts.items() if len(v) > 1}
    if conflicting:
        print(f"  note: {len(conflicting)} parent(s) carry more than one called "
              "junction across rows; using the first and listing the rest: "
              + ", ".join(f"{p}={v}" for p, v in list(conflicting.items())[:4]))

    all_rows, window_rows = [], []
    skipped = {"no_3di": 0, "no_anchor": 0, "window_off_end": 0,
               "no_baseline": 0}
    for _, row in pairs.iterrows():
        acceptor, donor = row["acceptor"], row["donor"]
        if acceptor not in three_di or donor not in three_di:
            skipped["no_3di"] += 1
            continue
        a_anchor = anchor_of(acceptor, row, "junction_pos_a")
        d_anchor = anchor_of(donor, row, "junction_pos_b")
        if a_anchor is None or d_anchor is None:
            skipped["no_anchor"] += 1
            continue

        pair_df = score_crossover_points(
            acceptor_id=acceptor,
            donor_id=donor,
            acceptor_3di=three_di[acceptor],
            donor_3di=three_di[donor],
            acceptor_anchor=a_anchor,
            donor_anchor=d_anchor,
            half_window=args.half_window,
        )
        if pair_df.empty:
            skipped["window_off_end"] += 1
            continue

        # ---- the score: agreement minus how easily anyone would agree ----
        baseline, partners = shuffled_baseline(
            acceptor_id=acceptor,
            acceptor_3di=three_di[acceptor],
            acceptor_anchor=a_anchor,
            pool=protein_ids,
            three_di=three_di,
            anchor_of=pair_anchor,
            exclude=(donor,),
            n=args.baseline_n,
            half_window=args.half_window,
            seed=args.baseline_seed,
        )
        if not baseline:
            skipped["no_baseline"] += 1
            continue
        offsets = pair_df["offset_from_junction"].astype(int)
        pair_df["shuffled_baseline"] = [baseline.get(o, float("nan"))
                                        for o in offsets]
        pair_df["excess"] = (pair_df["three_di_match"]
                             - pair_df["shuffled_baseline"])
        pair_df["baseline_n"] = len(partners)
        pair_df = pair_df.dropna(subset=["excess"])
        if pair_df.empty:
            skipped["no_baseline"] += 1
            continue
        window_rows.append(pair_df.copy())

        # Rank on `excess`, not on `three_di_match`. The old sort was
        # three_di_match then |offset|, and because three_di_match is binary
        # the window tied heavily at 1.0 and |offset| decided everything — so
        # the top N was "the N matching positions nearest the called junction"
        # by construction, whatever the structure said. `excess` is
        # continuous, so ties are rare; |offset| remains only as a last
        # deterministic resort.
        pair_df["abs_offset"] = offsets.abs()
        all_rows.append(
            pair_df.sort_values(["excess", "shuffled_baseline", "abs_offset",
                                 "acceptor_residue"],
                                ascending=[False, True, True, True])
                   .drop(columns="abs_offset")
                   .head(args.top_n))

    if any(skipped.values()):
        print("  skipped pairs: "
              + ", ".join(f"{k}={v}" for k, v in skipped.items() if v))
    if not all_rows:
        print("No crossover pairs computed — writing empty output.")
        pd.DataFrame(columns=empty_cols).to_csv(out_tsv, sep="\t", index=False)
        return

    result = pd.concat(all_rows, ignore_index=True)
    result.to_csv(out_tsv, sep="\t", index=False)
    print(f"Saved: {out_tsv} ({len(result)} rows from "
          f"{len(all_rows)} pair(s), top {args.top_n} each, ranked on `excess`)")

    # The full window, always, so a re-analysis never has to re-run the model
    # to see more than the top N.
    window = pd.concat(window_rows, ignore_index=True)
    window.to_csv(out_window, sep="\t", index=False)
    print(f"Saved: {out_window} ({len(window)} rows, the full "
          f"{2 * args.half_window + 1}-position window per pair)")

    meta = {
        "n_pairs": int(len(all_rows)),
        "half_window": args.half_window,
        "baseline_n_requested": args.baseline_n,
        "baseline_seed": args.baseline_seed,
        "num_beams": args.num_beams,
        "score": "excess = three_di_match - shuffled_baseline",
        "excess_mean": float(window["excess"].mean()),
        "excess_median": float(window["excess"].median()),
        "excess_at_offset_0_mean": float(
            window.loc[window.offset_from_junction == 0, "excess"].mean()),
        "excess_within_3_mean": float(
            window.loc[window.offset_from_junction.abs() <= 3, "excess"].mean()),
        "excess_beyond_10_mean": float(
            window.loc[window.offset_from_junction.abs() >= 10, "excess"].mean()),
        "baseline_mean": float(window["shuffled_baseline"].mean()),
        "raw_match_mean": float(window["three_di_match"].mean()),
    }
    (outdir / "prostt5_crossover_meta.json").write_text(json.dumps(meta, indent=1))
    print(f"  excess: mean {meta['excess_mean']:+.4f}, "
          f"at offset 0 {meta['excess_at_offset_0_mean']:+.4f}, "
          f"within +/-3 {meta['excess_within_3_mean']:+.4f}, "
          f"beyond +/-10 {meta['excess_beyond_10_mean']:+.4f}")
    print(f"  (raw three_di_match mean {meta['raw_match_mean']:.4f}, "
          f"shuffled baseline mean {meta['baseline_mean']:.4f})")


if __name__ == "__main__":
    main()
