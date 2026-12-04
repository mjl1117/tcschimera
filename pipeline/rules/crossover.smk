rule prostt5_crossover_scoring:
    """Score HAMP-DHp crossover points using ProstT5 3Di structural alphabet.

    For each sensor-swap candidate pair, ProstT5 translates the amino acid
    sequence into Foldseek 3Di states and scores a window around each parent's
    called junction by whether the two states agree.

    The score is `excess`, not `three_di_match`:

        excess = three_di_match - shuffled_baseline

    where the baseline is how often ANY partner agrees with this acceptor at
    this offset, over --baseline_n partners each at its own anchor. Ranking on
    the raw binary match was an artefact: it ties heavily at 1.0, the tiebreak
    was |offset|, and the top N was "the N matching positions nearest the
    called junction" by construction — 245 of 250 rows sat at offsets -3..+3.
    On `excess` that falls to 14 of 250, because the conserved HAMP motif the
    anchor was snapped to now scores ~0 (14% of positions have a baseline
    >= 0.98 and a mean excess of -0.0035).

    STILL NOT A RECOMMENDATION. The excess fixes which position to prefer
    within a pair; it does not say a pair is worth building. Pair-level AUC
    against shuffled pairs is 0.672 [0.589, 0.751] against the raw match's
    0.643 [0.554, 0.726] — overlapping CIs on 50 pairs, so no demonstrated
    improvement. And the excess is largest in the flanks
    (+0.091 beyond +/-10 against +0.052 within +/-3), so it points away from
    the published NarX Asn218|Met219-equivalent boundary that offset 0
    represents. Use it as a shortlist for inspection. Full reasoning and the
    measured nulls: scripts/find_prostt5_crossovers.py and
    scripts/validate_prostt5_discrimination.py.

    The heptad phase term this rule used to describe has been removed: it could
    never fire, and the criterion itself measures at chance. See the module
    docstring of scripts/find_prostt5_crossovers.py.

    Model: Rostlab/ProstT5 (~11 GB, downloaded once from HuggingFace; the
    cache holds ~14 GB). 2.82 B parameters, ~22 min for 27,000 residues with
    num_beams=3 on an M-series GPU.
    Device: auto (default; prefers mps, then cuda) | mps | cuda | cpu — set
    prostt5_device in config.yaml.

    Outputs an empty TSV only if the screen itself found no pairs. An input
    table without acceptor/donor columns is now an error, not an empty result:
    silently filtering every row is how this stage came to produce nothing for
    months while appearing to succeed. A parent the given FASTAs do not hold
    is likewise an error — see hk_fasta below.

    Note: SCHEMA/RASPP is the gold standard crossover scoring method when contact
    maps are available from AF2 or PDB structures. ProstT5 is used here as a
    no-structure alternative. Replace with SCHEMA when AF2 structures are available.
    """
    input:
        # The sensor-swap screen, NOT chimera_targets/chimera_candidates.tsv:
        # that table holds regulator DBD swaps only, so this rule produced an
        # empty file on every run until it was repointed here.
        pairs="results/chimera_screen/hamp_chimera_screen.tsv",
        # Every FASTA the screen's parents can come from, most authoritative
        # first. One file is not enough: hk_reps.faa is re-curated by genus as
        # the mining stages are re-run, so a screen written before a
        # re-curation names parents it no longer holds — on the 50-pair screen
        # it held 12 of 56. In this order the rest resolve as 6 more from
        # tcs_sequences.faa and 38 from the screen's own reference_analogs
        # FASTA. The script refuses rather than scoring the subset it can.
        hk_fasta=["results/representatives/hk_reps.faa",
                  "results/tcs_sequences.faa",
                  "results/chimera_screen/reference_analogs/chimera_candidates.faa"],
        domtbl="results/domains/hk_reps_domtbl.txt"
    output:
        scores="results/crossover/prostt5_crossover_scores.tsv",
        # The full window, always, so a re-analysis never has to re-run the
        # model to see more than the top N.
        window="results/crossover/prostt5_crossover_window.tsv",
        meta="results/crossover/prostt5_crossover_meta.json"
    params:
        device=config.get("prostt5_device", "auto"),
        top_n=config.get("crossover_top_n", 5),
        half_window=config.get("crossover_half_window", 20)
    shell:
        """
        python scripts/find_prostt5_crossovers.py \
            --pairs       {input.pairs} \
            --hk_fasta    {input.hk_fasta} \
            --domtbl      {input.domtbl} \
            --outdir      results/crossover \
            --top_n       {params.top_n} \
            --half_window {params.half_window} \
            --device      {params.device}
        """
