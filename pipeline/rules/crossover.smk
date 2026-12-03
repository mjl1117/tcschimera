rule prostt5_crossover_scoring:
    """Score HAMP-DHp crossover points using ProstT5 3Di structural alphabet.

    For each sensor-swap candidate pair, ProstT5 translates the amino acid
    sequence into Foldseek 3Di states. Positions where donor and chassis occupy
    the same state are where the fusion perturbs the local fold least, and are
    preferred crossover sites.

    The heptad phase term this rule used to describe has been removed: it could
    never fire, and the criterion itself measures at chance. See the module
    docstring of scripts/find_prostt5_crossovers.py.

    Model: Rostlab/ProstT5 (~2.5 GB, downloaded once from HuggingFace).
    Device: auto (default; prefers mps, then cuda) | mps | cuda | cpu — set
    prostt5_device in config.yaml.

    Outputs an empty TSV only if the screen itself found no pairs. An input
    table without acceptor/donor columns is now an error, not an empty result:
    silently filtering every row is how this stage came to produce nothing for
    months while appearing to succeed.

    Note: SCHEMA/RASPP is the gold standard crossover scoring method when contact
    maps are available from AF2 or PDB structures. ProstT5 is used here as a
    no-structure alternative. Replace with SCHEMA when AF2 structures are available.
    """
    input:
        # The sensor-swap screen, NOT chimera_targets/chimera_candidates.tsv:
        # that table holds regulator DBD swaps only, so this rule produced an
        # empty file on every run until it was repointed here.
        pairs="results/chimera_screen/hamp_chimera_screen.tsv",
        hk_fasta="results/representatives/hk_reps.faa",
        domtbl="results/domains/hk_reps_domtbl.txt"
    output:
        "results/crossover/prostt5_crossover_scores.tsv"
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
