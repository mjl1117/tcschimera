"""Command-line entry point: ``python -m tcschimera design ...``"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

from . import (assembly, candidates, chimera, codon, crossovers, hamp, parts,
               report, screen, targets, validate)

DEFAULT_CONFIG = {
    "run": {"name": "tcschimera run", "mode": "dbd-swap"},
    "parts": {"path": None, "column_map": {}, "strict": False},
    "chassis": {
        # path: None uses the packaged *synthetic* chassis (docs/chassis.md).
        # Point it at your own file, or pass --chassis, for real sequence.
        "path": None,
        "sk": "NarX", "rr": "NarL", "sensor_donor": "NarX",
        # cassette / reporter / default_promoter: None resolves automatically when
        # the chassis defines exactly one candidate, so your own key names work.
        "cassette": None, "reporter": None, "default_promoter": None},
    "crossovers": {"rr_columns": None, "which": "recommended"},
    "library": {"dbd_donors": None, "relay_pairs": []},
    "codon": {"forbidden_sites": list(codon.DEFAULT_FORBIDDEN), "max_homopolymer": 6},
    "primers": {"prefix": "P", "start_index": 1, "anneal_tm": 60.0, "anneal_min": 18,
                "anneal_max": 45, "overlap_tm": 48.0, "overlap_min": 18, "overlap_max": 40},
    "assembly": {"method": "soe", "plate_format": 96, "reaction_ul": 20.0,
                 "echo_nl_per_fragment": 250},
    "cfps": {"sk_nM": 5.0, "rr_nM": 5.0, "reporter_nM": 5.0},
}


def _deep_update(base: dict, new: dict) -> dict:
    for k, v in (new or {}).items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_update(base[k], v)
        else:
            base[k] = v
    return base


def load_config(path=None, overrides=None) -> dict:
    cfg = json.loads(json.dumps(DEFAULT_CONFIG))
    if path:
        text = Path(path).read_text()
        if str(path).lower().endswith((".yaml", ".yml")):
            try:
                import yaml
            except ImportError:
                raise SystemExit(f"{path} is YAML but PyYAML is not installed "
                                 "(pip install 'tcschimera[yaml]'), or pass a JSON config")
            user = yaml.safe_load(text)
        else:
            user = json.loads(text)
        _deep_update(cfg, user or {})
    _deep_update(cfg, overrides or {})
    cfg["_definitions"] = crossovers.definitions()
    return cfg


def run(cfg: dict, outdir) -> dict:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    plist, problems = parts.load_parts(cfg["parts"]["path"], cfg["parts"].get("column_map"),
                                       strict=cfg["parts"].get("strict", False))
    chassis = assembly.load_chassis(cfg["chassis"].get("path"))
    promoters = chassis["output_promoters"]
    if assembly.is_synthetic(chassis):
        print("WARNING: using the packaged SYNTHETIC chassis. Cassette, reporter and "
              "promoter sequences are placeholders and must not be ordered. "
              "Pass --chassis with your own definition (docs/chassis.md).",
              file=sys.stderr)
    if not cfg["chassis"].get("default_promoter"):
        cfg["chassis"]["default_promoter"] = next(iter(promoters))

    designs = chimera.enumerate_designs(cfg["run"]["mode"], plist, cfg, promoters)
    if not designs:
        raise SystemExit("no designs enumerated — check chassis parts and donor selection")

    cds_of_parent = {}
    for p in plist:
        try:
            cds_of_parent[p.part_id] = chimera._cds_for(p)[0]
        except Exception:
            pass

    lets, primers, warnings = assembly.build_lets(designs, chassis, cfg, cds_of_parent)
    pcr = assembly.pcr_worklist(lets, cfg["assembly"]["plate_format"])
    asm = assembly.assembly_worklist(lets, pcr, cfg["assembly"]["method"],
                                     cfg["assembly"]["plate_format"],
                                     cfg["assembly"]["reaction_ul"])
    echo = assembly.echo_picklist(asm, pcr, cfg["assembly"]["echo_nl_per_fragment"])
    cfps = assembly.cfps_worklist(designs, lets, cfg["assembly"]["plate_format"],
                                  cfg["cfps"]["sk_nM"], cfg["cfps"]["rr_nM"],
                                  cfg["cfps"]["reporter_nM"])

    # the crossover map documents the transfers the run actually depends on: the
    # requested columns for regulators of the chassis family, the family's own
    # recommended set for regulators of the other family
    chassis_rr = next((p for p in plist if p.part_id == cfg["chassis"]["rr"]), None)
    chassis_fam = (chassis_rr.family or crossovers.detect_rr_family(chassis_rr.protein_seq)[0]
                   ) if chassis_rr else "NarL_FixJ"
    requested = cfg["crossovers"].get("rr_columns")
    mapped, families = [], {}
    for p in plist:
        if p.role == "RR":
            fam = p.family or crossovers.detect_rr_family(p.protein_seq)[0]
            cols = (requested if (fam == chassis_fam and requested)
                    else crossovers.crossover_set(fam, cfg["crossovers"].get("which", "recommended")))
            families[fam] = cols
            for col in cols:
                mapped.append(crossovers.map_rr_crossover(p, col, fam))
        else:
            mapped.append(crossovers.map_sk_crossover(p))
    cfg["_families_used"] = families

    report.write_csv(report.primer_rows(primers, lets), outdir / "primers.csv")
    report.write_csv(report.design_rows(designs), outdir / "designs.csv")
    report.write_csv(report.let_rows(lets), outdir / "lets.csv")
    report.write_csv(report.crossover_rows(mapped), outdir / "crossover_map.csv")
    report.write_csv(pcr, outdir / "pcr_worklist.csv")
    report.write_csv(asm, outdir / "assembly_worklist.csv")
    report.write_csv(echo, outdir / "echo_picklist.csv")
    report.write_csv(cfps, outdir / "cfps_plate.csv")
    report.write_genbank(lets, designs, outdir / "lets.gb", chassis)
    report.write_fasta(designs, outdir / "chimeras.faa")
    sizes = {"n_pcr": len(pcr), "n_asm": len(asm),
             "let_min": min(len(l.sequence) for l in lets),
             "let_max": max(len(l.sequence) for l in lets)}
    report.qc_report(outdir / "qc_report.md", cfg, designs, lets, primers, mapped,
                     problems, warnings, sizes)
    return {"designs": len(designs), "lets": len(lets), "primers": len(primers),
            "pcrs": len(pcr), "outdir": str(outdir), "problems": problems,
            "warnings": warnings}


def _screen_inputs(p) -> None:
    """Inputs shared by the screening subcommands."""
    p.add_argument("--seqs", required=True,
                   help="FASTA of histidine kinase protein sequences")
    p.add_argument("--domtbl", default=None,
                   help="hmmsearch --domtblout over those sequences. Strongly "
                        "recommended: without HAMP coordinates every junction "
                        "is placed heuristically and flagged")
    p.add_argument("--select", choices=["longest", "best_score"], default="longest",
                   help="which HAMP hit to use when a protein has several "
                        "(default longest; the two disagree on multi-HAMP proteins)")
    p.add_argument("--coords", choices=["ali", "env"], default="ali",
                   help="alignment or envelope coordinates (default ali; "
                        "envelopes are systematically wider)")


def _write_rows(rows, out: str) -> int:
    """Write dict rows as CSV to a path, or to stdout for '-'."""
    rows = list(rows)
    if not rows:
        print("no rows", file=sys.stderr)
        return 0
    if out == "-":
        w = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]), extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    else:
        report.write_csv(rows, out)
        print(f"{len(rows)} rows -> {out}", file=sys.stderr)
    return 0


def _load_screen_inputs(a) -> tuple[dict[str, str], dict, dict]:
    """Sequences, HAMP annotations and per-domain bounds from the CLI inputs."""
    seqs = hamp.load_fasta(a.seqs)
    annot: dict = {}
    domains: dict = {}
    if a.domtbl:
        hits = hamp.from_domtbl(a.domtbl, select=a.select, coords=a.coords)
        annot = hamp.coords_map(hits)
        domains = hamp.domain_bounds(a.domtbl, select=a.select, coords=a.coords)
    else:
        print("WARNING: no --domtbl given; every junction will be placed by "
              "heuristic and flagged. See docs on HAMP recovery.", file=sys.stderr)
    return seqs, annot, domains


def _run_screening(a) -> int:
    seqs, annot, domains = _load_screen_inputs(a)
    J = candidates.call_junctions(seqs, annot)
    print(f"{len(J)}/{len(seqs)} junctions called, "
          f"{sum(1 for x in J.values() if not x.clean)} flagged", file=sys.stderr)

    if a.cmd == "junctions":
        return _write_rows(
            [{"part_id": j.part_id, "junction": j.junction,
              "hamp_start": j.hamp_start, "motif": j.motif,
              "motif_score": j.score, "clean": j.clean, "flag": j.flag}
             for j in J.values()], a.out)

    if a.cmd == "check":
        annotation = targets.load_annotation(a.annotation) if a.annotation else {}
        systems = (targets.load_reference_systems(a.reference_tcs)
                   if a.reference_tcs else ())
        checks = validate.run_all(annotation=annotation, systems=systems,
                                  junctions=J)
        print(validate.report(checks))
        return validate.exit_code(checks)

    pairs = candidates.find_pairs(
        seqs, J, identity_threshold=a.identity_threshold,
        require_sensor_divergence=not getattr(a, "allow_similar_sensors", False))
    print(f"{len(pairs)} pairs above {a.identity_threshold}% junction identity",
          file=sys.stderr)

    if a.cmd == "candidates":
        kept = screen.select_candidates(pairs, motif_min=a.motif_min, top_n=a.top)
        return _write_rows([p.as_dict() for p in kept], a.out)

    # screen
    kept = screen.select_candidates(pairs, motif_min=a.motif_min, top_n=a.top)
    uniprot: dict[str, str] = {}
    if a.uniprot_map:
        with open(a.uniprot_map, newline="") as fh:
            for row in csv.reader(fh, delimiter="\t"):
                if len(row) >= 2:
                    uniprot[row[0]] = row[1]
    plddt: dict[str, dict[int, float]] = {}
    pdb_dir = Path(a.pdb_dir)
    for pid in {p for pair in kept for p in (pair.acceptor, pair.donor)}:
        f = pdb_dir / f"{uniprot.get(pid, pid)}.pdb"
        if f.exists():
            plddt[pid] = screen.parse_plddt(f)
    print(f"{len(plddt)} structures found in {pdb_dir}", file=sys.stderr)
    screened = screen.screen_pairs(kept, plddt, domains, uniprot,
                                   threshold=a.plddt_min)
    for k, v in screen.summarise(screened, a.plddt_min).items():
        print(f"  {k}: {v}", file=sys.stderr)
    return _write_rows([s.as_dict(a.plddt_min) for s in screened], a.out)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="tcschimera",
                                 description="Design TCS chimera libraries as cell-free "
                                             "linear expression templates.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("design", help="enumerate designs and emit the full build package")
    d.add_argument("--parts", required=True, help="genome-mining parts table (CSV/TSV)")
    d.add_argument("--mode", choices=["dbd-swap", "relay-swap", "full"], default=None,
                   help="overrides run.mode in the config (default: dbd-swap)")
    d.add_argument("--config", default=None, help="YAML or JSON config overriding the defaults")
    d.add_argument("--chassis", default=None,
                   help="chassis JSON (cassettes, reporter, output promoters). Omitted, the "
                        "packaged SYNTHETIC placeholder is used — see docs/chassis.md")
    d.add_argument("--out", default="out", help="output directory")
    d.add_argument("--name", default=None)
    v = sub.add_parser("validate", help="check a parts table against the schema")
    v.add_argument("--parts", required=True)
    v.add_argument("--config", default=None)
    sub.add_parser("crossovers", help="print the pinned crossover definitions")

    # ---- screening pipeline -------------------------------------------------
    j = sub.add_parser("junctions",
                       help="call the mid-HAMP junction for every sequence")
    _screen_inputs(j)
    j.add_argument("--out", default="-", help="output CSV, or - for stdout")

    c = sub.add_parser("candidates",
                       help="find sensor-swap candidate pairs")
    _screen_inputs(c)
    c.add_argument("--out", default="-", help="output CSV, or - for stdout")
    c.add_argument("--identity-threshold", type=float,
                   default=candidates.IDENTITY_THRESHOLD,
                   help="minimum junction-window identity")
    c.add_argument("--window", type=int, default=candidates.WINDOW,
                   help="residues either side of the junction compared "
                        f"(default {candidates.WINDOW}; 25 puts this metric at chance)")
    c.add_argument("--motif-min", type=int, default=0,
                   help="minimum combined Peruzzi motif score, 0-10")
    c.add_argument("--top", type=int, default=None, help="keep only the best N")
    c.add_argument("--allow-similar-sensors", action="store_true",
                   help="keep pairs whose sensors are as similar as their "
                        "junctions (by default those are dropped as homologues)")

    sc = sub.add_parser("screen",
                        help="add AlphaFold structural confidence to candidates")
    _screen_inputs(sc)
    sc.add_argument("--pdb-dir", required=True,
                    help="directory of AlphaFold PDB files named <uniprot>.pdb")
    sc.add_argument("--uniprot-map", default=None,
                    help="TSV of part_id<TAB>uniprot_accession; without it, PDB "
                         "files are looked up by part id")
    sc.add_argument("--out", default="-", help="output CSV, or - for stdout")
    sc.add_argument("--identity-threshold", type=float,
                    default=candidates.IDENTITY_THRESHOLD)
    sc.add_argument("--motif-min", type=int, default=5)
    sc.add_argument("--top", type=int, default=50)
    sc.add_argument("--plddt-min", type=float, default=screen.PLDDT_THRESHOLD)

    ck = sub.add_parser("check", help="run ground-truth checks over a run")
    _screen_inputs(ck)
    ck.add_argument("--annotation", default=None,
                    help="DIAMOND Swiss-Prot TSV for the kinases")
    ck.add_argument("--reference-tcs", default=None,
                    help="curated well-characterised TCS table")

    a = ap.parse_args(argv)
    if a.cmd == "crossovers":
        json.dump(crossovers.definitions(), sys.stdout, indent=1)
        return 0
    if a.cmd in ("junctions", "candidates", "screen", "check"):
        return _run_screening(a)
    cfg = load_config(getattr(a, "config", None))
    cfg["parts"]["path"] = a.parts
    if a.cmd == "validate":
        _, problems = parts.load_parts(a.parts, cfg["parts"].get("column_map"))
        for p in problems:
            print(f"[{p['level']}] {p['part_id']}: {p['message']}")
        print(f"{len(problems)} problem(s)")
        return 1 if any(p["level"] == "error" for p in problems) else 0
    if a.mode:
        cfg["run"]["mode"] = a.mode
    if a.name:
        cfg["run"]["name"] = a.name
    if getattr(a, "chassis", None):
        cfg["chassis"]["path"] = a.chassis
    res = run(cfg, a.out)
    print(f"{res['designs']} designs, {res['lets']} LETs, {res['primers']} oligos, "
          f"{res['pcrs']} PCRs -> {res['outdir']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
