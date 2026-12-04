#!/usr/bin/env python3
"""Does three_di_match discriminate? Measure it against its own nulls.

Run this before reading anything into ``prostt5_crossover_scores.tsv``. It was
written because the shipped output looks far better than it is.

**The shipped top-N output cannot rank crossover points.** ``three_di_match``
is binary, so a 41-position window produces many ties at 1.0, and the sort
breaks ties by ``|offset|`` (deliberately, so a tie prefers the junction
already called). The top 5 is therefore "the five matching positions nearest
the called junction" by construction, whatever the structure says. On the
50-pair HAMP screen all 250 reported positions scored 1.0 and 245 of them sat
at offsets -3..+3. A column that cannot vary is not evidence.

So this computes the full window and three nulls:

  null A  state-frequency chance: two independent 3Di strings drawn from the
          observed marginal frequencies agree at sum(p_i^2). Reported for
          completeness and then discarded — every parent here is a histidine
          kinase with a homologous HAMP-DHp region, so beating this null says
          nothing.
  null B  shuffled pairs: each acceptor scored against a donor it was NOT
          paired with, at each parent's own anchor. This is the null that
          matters, because it holds the anchoring fixed and varies only the
          pairing. Reported as an AUC with a bootstrap CI.
  null C  offset profile, real vs shuffled. The only one of the three that can
          show the called junction is special rather than merely that these
          are all homologues.

Measured on the 50-pair screen (56 parents, 26,766 residues), 2026-12-04:

  window mean agreement   0.7410  (median 0.7561, min 0.146, max 0.976)
  null A  sum(p_i^2)      0.1690  -> 4.4x, and meaningless, see above
  null B  shuffled mean   0.6888  AUC 0.643, 95% CI [0.554, 0.726]
  null C  pair-specific excess over shuffled, by band:
            offset 0        +0.031
            |offset| <= 3   +0.020
            4..9            +0.040
            |offset| >= 10  +0.069

The null C result inverts the score's intended reading. The sharp peak at the
junction (0.9229 within +/-3 against 0.6209 beyond +/-10) is almost entirely
reproduced by shuffled pairs, and at thirteen offsets the real and shuffled
means are identical to three decimals. The cause is the anchoring: the
junction is placed by snapping to the conserved HAMP ``N-x-(M/L/I/V)`` motif,
so both parents are aligned on the same conserved sequence and the local 3Di
is shared by *any* pair of these proteins. The peak reports the motif, not the
compatibility of the pair. The pair-specific signal is larger in the flanks
than at the junction — the opposite of "positions near the junction where the
parents agree are good crossover points".

Two further findings worth keeping:

  * 62.8% of agreeing positions are v-v, i.e. both residues helical (`v` alone
    is 35.1% of all states). With v-v excluded, real agreement falls to 0.5155
    against a shuffled 0.4271. Much of the score is "both are helical".
  * It is *not* redundant with the screen's own criteria: Spearman rho with
    junction_identity 0.215, sensor_identity -0.008, motif_score -0.124. The
    weak signal it has is at least its own.

Caveat on the AUC: the positive class is pairs that passed the screen's
filters, not functional chimeras. There are no functional labels here, so
nothing in this script measures whether a chimera works.

Usage:
    python scripts/validate_prostt5_discrimination.py \
        --pairs results/chimera_screen/hamp_chimera_screen.tsv \
        --hk_fasta results/representatives/hk_reps.faa \
                   results/tcs_sequences.faa \
                   results/chimera_screen/reference_analogs/chimera_candidates.faa \
        --cache results/crossover/three_di_cache.json

The cache matters: generating 3Di for 56 parents is ~22 min on an M-series
GPU and the scoring stage persists only the scores, so without it every
re-analysis pays the model cost again.
"""
import argparse
import collections
import json
import random
import statistics
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from find_prostt5_crossovers import (load_sequences,  # noqa: E402
                                     score_crossover_points, shuffled_baseline)


def three_di_for(ids, seqs, cache: Path | None, device: str):
    """Cached AA->3Di. The cache is keyed by id and checked for completeness."""
    if cache and cache.exists():
        have = json.loads(cache.read_text())
        if all(i in have for i in ids):
            print(f"using cached 3Di for {len(ids)} parents ({cache})")
            return {i: have[i] for i in ids}
        print(f"cache {cache} covers {sum(i in have for i in ids)}/{len(ids)} "
              "parents — regenerating")
    from find_prostt5_crossovers import run_prostt5
    print(f"generating 3Di for {len(ids)} parents (~22 min on MPS) ...")
    got, rejected = run_prostt5({i: seqs[i] for i in ids}, device=device)
    if rejected:
        print(f"  WARNING: {len(rejected)} rejected on length: {rejected}")
    if cache:
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_text(json.dumps(got, indent=0))
        print(f"  cached -> {cache}")
    return got


def windows(rows, tdi, half_window):
    """Score each (acceptor, donor, a_anchor, d_anchor); collect the profile."""
    per_offset = collections.defaultdict(list)
    means = []
    agree = total = vv = 0
    agree_no_v = total_no_v = 0
    for a, d, a_anchor, d_anchor in rows:
        if a not in tdi or d not in tdi:
            continue
        df = score_crossover_points(a, d, tdi[a], tdi[d], a_anchor, d_anchor,
                                    half_window=half_window)
        if df.empty:
            continue
        means.append(df.three_di_match.mean())
        for off, m, sa, sb in zip(df.offset_from_junction, df.three_di_match,
                                  df.acceptor_3di_state, df.donor_3di_state):
            per_offset[int(off)].append(m)
            total += 1
            if m == 1.0:
                agree += 1
                if sa == "v":
                    vv += 1
            if not (sa == "v" and sb == "v"):
                total_no_v += 1
                agree_no_v += m
    return {"per_offset": per_offset, "means": means, "agree": agree,
            "total": total, "vv": vv,
            "agree_no_v": agree_no_v, "total_no_v": total_no_v}


def auc(pos, neg):
    """P(a random positive outranks a random negative), ties at 0.5."""
    wins = ties = 0
    for p in pos:
        for n in neg:
            if p > n:
                wins += 1
            elif p == n:
                ties += 1
    return (wins + 0.5 * ties) / (len(pos) * len(neg))


def band(per_offset, lo, hi):
    vals = [m for o, v in per_offset.items() if lo <= abs(o) <= hi for m in v]
    return (statistics.mean(vals), len(vals)) if vals else (float("nan"), 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--hk_fasta", required=True, nargs="+")
    ap.add_argument("--cache", default=None, type=Path,
                    help="JSON cache of 3Di strings. Strongly recommended.")
    ap.add_argument("--half_window", type=int, default=20)
    ap.add_argument("--shuffles", type=int, default=20,
                    help="Shuffled replicates per real pair (default 20).")
    ap.add_argument("--bootstrap", type=int, default=2000)
    ap.add_argument("--baseline_n", type=int, default=30,
                    help="Partners per acceptor for the per-offset shuffled "
                         "baseline, matching the scoring stage's default.")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--device", default="auto",
                    choices=["auto", "mps", "cuda", "cpu"])
    ap.add_argument("--json_out", default=None, type=Path,
                    help="Write the measured numbers here as JSON.")
    args = ap.parse_args()

    pairs = pd.read_csv(args.pairs, sep="\t")
    for col in ("acceptor", "donor", "junction_pos_a", "junction_pos_b"):
        if col not in pairs.columns:
            sys.exit(f"{args.pairs} has no {col!r} column — this needs the "
                     "sensor-swap screen with called junctions.")
    seqs, _ = load_sequences(args.hk_fasta)
    ids = sorted(set(pairs.acceptor) | set(pairs.donor))
    absent = [i for i in ids if i not in seqs]
    if absent:
        sys.exit(f"{len(absent)} parent(s) absent from the FASTA(s): "
                 f"{', '.join(absent[:6])}")
    tdi = three_di_for(ids, seqs, args.cache, args.device)

    rng = random.Random(args.seed)
    real_rows = [(r.acceptor, r.donor, int(r.junction_pos_a), int(r.junction_pos_b))
                 for r in pairs.itertuples()]
    rows = list(pairs.itertuples())
    shuf_rows = []
    for _ in range(args.shuffles):
        for r in rows:
            other = rng.choice(rows)
            if other.donor == r.donor:
                continue
            shuf_rows.append((r.acceptor, other.donor,
                              int(r.junction_pos_a), int(other.junction_pos_b)))

    real = windows(real_rows, tdi, args.half_window)
    shuf = windows(shuf_rows, tdi, args.half_window)

    # ---- null A -------------------------------------------------------
    freq = collections.Counter()
    for i in ids:
        freq.update(tdi[i])
    n_res = sum(freq.values())
    p = {k: v / n_res for k, v in freq.items()}
    chance = sum(v * v for v in p.values())

    print(f"\n{len(p)} distinct 3Di states over {n_res} residues; "
          "most common " + ", ".join(f"{k}={p[k]:.3f}"
                                     for k, _ in freq.most_common(4)))
    print(f"\nnull A  state-frequency chance sum(p_i^2) = {chance:.4f}")
    print("        (reported then discarded — all parents are homologous HKs)")

    obs = statistics.mean(real["means"])
    print(f"\nobserved  {len(real['means'])} pairs over "
          f"{2 * args.half_window + 1} positions: mean {obs:.4f} "
          f"(median {statistics.median(real['means']):.4f}, "
          f"min {min(real['means']):.3f}, max {max(real['means']):.3f})")

    # ---- null B -------------------------------------------------------
    sh = statistics.mean(shuf["means"])
    point = auc(real["means"], shuf["means"])
    boots = []
    for _ in range(args.bootstrap):
        pos = [rng.choice(real["means"]) for _ in real["means"]]
        neg = [rng.choice(shuf["means"]) for _ in range(300)]
        boots.append(auc(pos, neg))
    boots.sort()
    lo = boots[int(0.025 * len(boots))]
    hi = boots[int(0.975 * len(boots)) - 1]
    print(f"\nnull B  {len(shuf['means'])} shuffled pairs: mean {sh:.4f}")
    print(f"        AUC real vs shuffled = {point:.3f}  "
          f"95% CI [{lo:.3f}, {hi:.3f}]")
    if lo <= 0.5:
        print("        CI includes 0.50 — the window mean does NOT separate "
              "a real pair from an arbitrary one")

    # ---- null C -------------------------------------------------------
    print("\nnull C  pair-specific excess over shuffled, by band:")
    print(f"        {'band':>14s} {'real':>8s} {'shuffled':>9s} {'excess':>9s}")
    bands = [(0, 0, "offset 0"), (0, 3, "|offset|<=3"),
             (4, 9, "4..9"), (10, args.half_window, f"|off|>={10}")]
    summary_bands = {}
    for blo, bhi, label in bands:
        r, _ = band(real["per_offset"], blo, bhi)
        s, _ = band(shuf["per_offset"], blo, bhi)
        summary_bands[label] = {"real": r, "shuffled": s, "excess": r - s}
        print(f"        {label:>14s} {r:8.4f} {s:9.4f} {r - s:+9.4f}")

    near = summary_bands["|offset|<=3"]["excess"]
    far = summary_bands[f"|off|>={10}"]["excess"]
    if far > near:
        print("\n        The pair-specific excess is LARGER in the flanks than "
              "at the junction.\n        The junction peak is the conserved "
              "HAMP motif the anchor was snapped\n        to, shared by any "
              "pair of these proteins — not pair compatibility.")

    identical = [o for o in sorted(real["per_offset"])
                 if abs(statistics.mean(real["per_offset"][o])
                        - statistics.mean(shuf["per_offset"][o])) < 5e-4]
    print(f"\n        {len(identical)} of {len(real['per_offset'])} offsets have "
          "real and shuffled means identical to 3 d.p.:")
    print(f"        {identical}")

    # ---- the dominant-state check -------------------------------------
    print(f"\nhelix check  {real['agree']}/{real['total']} positions agree "
          f"({real['agree'] / real['total']:.4f}); "
          f"{real['vv']}/{real['agree']} = {real['vv'] / real['agree']:.1%} are v-v")
    print(f"             with v-v excluded: real "
          f"{real['agree_no_v'] / real['total_no_v']:.4f} vs shuffled "
          f"{shuf['agree_no_v'] / shuf['total_no_v']:.4f}")

    # ---- redundancy with the screen's own criteria ---------------------
    have = [c for c in ("junction_identity", "sensor_identity", "motif_score")
            if c in pairs.columns]
    if have:
        frame = pd.DataFrame({"three_di": real["means"]})
        for c in have:
            frame[c] = pairs[c].iloc[:len(real["means"])].values
        print("\nredundancy  Spearman rho of the window mean with the screen's "
              "own criteria:")
        print("            " + frame.corr(method="spearman")["three_di"]
              .drop("three_di").round(3).to_string().replace("\n", "\n            "))

    # ---- does `excess` discriminate better than the raw match? -------
    # It fixes within-pair ranking; the question here is whether it also helps
    # between pairs. Measured 2026-12-04: 0.672 [0.589, 0.751] against the
    # raw match's 0.643 [0.554, 0.726] — overlapping CIs on 50 real pairs,
    # so no demonstrated improvement.
    anchor_of = {}
    for r in pairs.itertuples():
        anchor_of.setdefault(r.acceptor, int(r.junction_pos_a))
        anchor_of.setdefault(r.donor, int(r.junction_pos_b))
    pool = sorted(anchor_of)

    def pair_excess(acceptor, donor):
        base, _ = shuffled_baseline(
            acceptor_id=acceptor, acceptor_3di=tdi[acceptor],
            acceptor_anchor=anchor_of[acceptor], pool=pool, three_di=tdi,
            anchor_of=anchor_of, exclude=(donor,), n=args.baseline_n,
            half_window=args.half_window, seed=args.seed)
        df = score_crossover_points(acceptor, donor, tdi[acceptor], tdi[donor],
                                    anchor_of[acceptor], anchor_of[donor],
                                    half_window=args.half_window)
        if df.empty or not base:
            return None
        vals = [m - base[int(o)]
                for o, m in zip(df.offset_from_junction, df.three_di_match)
                if int(o) in base]
        return statistics.mean(vals) if vals else None

    real_ex = [v for a, d, _, _ in real_rows if (v := pair_excess(a, d)) is not None]
    seen, shuf_ex = set(), []
    for a, d, _, _ in shuf_rows:
        if (a, d) in seen or a == d:
            continue
        seen.add((a, d))
        v = pair_excess(a, d)
        if v is not None:
            shuf_ex.append(v)
    if real_ex and shuf_ex:
        ex_point = auc(real_ex, shuf_ex)
        ex_boots = []
        for _ in range(args.bootstrap):
            pos = [rng.choice(real_ex) for _ in real_ex]
            neg = [rng.choice(shuf_ex) for _ in range(300)]
            ex_boots.append(auc(pos, neg))
        ex_boots.sort()
        ex_lo = ex_boots[int(0.025 * len(ex_boots))]
        ex_hi = ex_boots[int(0.975 * len(ex_boots)) - 1]
        print(f"\nexcess vs raw match, as a PAIR-level score:")
        print(f"            mean per-pair excess: real {statistics.mean(real_ex):+.4f} "
              f"(n={len(real_ex)}), shuffled {statistics.mean(shuf_ex):+.4f} "
              f"(n={len(shuf_ex)})")
        print(f"            AUC on excess    = {ex_point:.3f} "
              f"95% CI [{ex_lo:.3f}, {ex_hi:.3f}]")
        print(f"            AUC on raw match = {point:.3f} "
              f"95% CI [{lo:.3f}, {hi:.3f}]")
        if min(ex_hi, hi) >= max(ex_lo, lo):
            print("            The CIs overlap: `excess` fixes WITHIN-pair "
                  "ranking, not\n            between-pair discrimination. Do "
                  "not read it as a pair filter.")
    else:
        ex_point = ex_lo = ex_hi = None

    print("\nCaveat: the positive class is pairs that passed the screen's "
          "filters, not\nfunctional chimeras. Nothing here measures whether a "
          "chimera works.")

    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps({
            "n_pairs": len(real["means"]),
            "n_parents": len(ids),
            "n_residues": n_res,
            "half_window": args.half_window,
            "observed_window_mean": obs,
            "null_a_state_frequency_chance": chance,
            "null_b_shuffled_mean": sh,
            "null_b_auc": point,
            "null_b_auc_ci95": [lo, hi],
            "null_c_bands": summary_bands,
            "offsets_indistinguishable_from_shuffled": identical,
            "fraction_of_agreements_that_are_vv":
                real["vv"] / real["agree"],
            "agreement_excluding_vv": real["agree_no_v"] / real["total_no_v"],
            "excess_auc": ex_point,
            "excess_auc_ci95": None if ex_point is None else [ex_lo, ex_hi],
        }, indent=1))
        print(f"\nwrote {args.json_out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
