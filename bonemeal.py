#!/usr/bin/env python3
"""BoneMeal command-line entry point."""

import argparse
from dataclasses import asdict
import math
import os
from pathlib import Path
import platform
import shutil
import signal
import sys

from bonemeal_core import __version__
from bonemeal_core.bonndata import (BonndataProvider, DEFAULT_MAX_MIB, DEFAULT_VERSION, default_cache)
from bonemeal_core.execution import Run, executable, file_identity, lock, write_json
from bonemeal_core.inputs import (PROTEOME_COLUMNS, absolute_file, filter_bogaplant,
                                  select_proteomes, tsv_writer)
from bonemeal_core.workflow import execute, methods


def positive(text):
    number = int(text)
    if number < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return number


def nonnegative(text):
    number = int(text)
    if number < 0:
        raise argparse.ArgumentTypeError("must be a nonnegative integer")
    return number


def between(lower, upper):
    def validate(text):
        value = float(text)
        if not math.isfinite(value) or not lower <= value <= upper:
            raise argparse.ArgumentTypeError(f"must be in [{lower}, {upper}]")
        return value
    return validate


def parser():
    cli = argparse.ArgumentParser(
        description="BoneMeal searches plant proteomes for protein homologues and builds "
                    "comparative gene-family phylogenies. Requires BLAST+, MAFFT and a selected "
                    "tree executable for a full run; uses Python 3.11+ and Biopython.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        epilog="Use --list-proteomes to preview inputs without baits or external executables. "
               "Use %(prog)s inspect --help to annotate an existing BoneMeal tree. See README.md for TSV schemas.")
    cli.add_argument("--version", action="version", version=f"BoneMeal {__version__}")
    inputs = cli.add_argument_group("inputs")
    mode = inputs.add_mutually_exclusive_group(required=True)
    mode.add_argument("--subject", type=Path, help="single protein FASTA")
    mode.add_argument("--subjectdir", type=Path, help="directory of .fa/.faa/.fasta protein files")
    mode.add_argument("--bogaplant", type=Path, help="local BoGAPlant root or pep directory")
    mode.add_argument("--bogaplant-remote", action="store_true", help="retrieve selected BoGAPlant proteomes from bonndata")
    inputs.add_argument("--baits", type=Path, help="bait protein FASTA, required for analysis")
    inputs.add_argument("--out", type=Path, help="separate output directory, required for analysis")
    inputs.add_argument("--references", type=Path, help="reference TSV with a tree_id column")
    inputs.add_argument("--loci", type=Path, help="optional proteome/original_id/locus_id TSV")
    inputs.add_argument("--list-proteomes", action="store_true", help="print selected proteomes as TSV and exit")

    taxa = cli.add_argument_group("BoGAPlant selection")
    taxa.add_argument("--taxonomy", type=Path, help="assembly-keyed metadata TSV for family, order and BUSCO")
    for field in ("species", "genus", "family", "order", "assembly"):
        taxa.add_argument(f"--{field}", action="append", default=[], metavar="VALUE",
                          help=f"select {field}; repeat to match any value in this field")
    taxa.add_argument("--species-list", type=Path, help="one species per line")
    taxa.add_argument("--assembly-list", type=Path, help="one versioned accession per line")
    taxa.add_argument("--assembly-policy", choices=["all", "unique"], default="all",
                      help="retain all matches, or require at most one proteome per species")
    taxa.add_argument("--min-busco", type=between(0, 100), metavar="PERCENT",
                      help="minimum complete BUSCO percentage; excludes unknown scores")

    remote = cli.add_argument_group("bonndata downloads")
    remote.add_argument("--bogaplant-version", metavar="MAJOR.MINOR",
                        help=f"published BoGAPlant version (defaults to {DEFAULT_VERSION})")
    remote.add_argument("--proteome-cache", type=Path,
                        help="persistent download cache (defaults to $XDG_CACHE_HOME/bonemeal/bogaplant or ~/.cache)")
    remote.add_argument("--bogaplant-local", type=Path, help="optional local BoGAPlant root for checksum-verified reuse")
    remote.add_argument("--max-download-mib", type=nonnegative, metavar="MIB",
                        help=f"maximum selected archive size in MiB (defaults to {DEFAULT_MAX_MIB}; 0 allows reuse only)")

    search = cli.add_argument_group("BLASTp search and filtering")
    search.add_argument("--number", type=positive, default=10, help="maximum HSPs per bait per proteome")
    search.add_argument("--simcut", type=between(0, 100), default=30.0, metavar="PERCENT",
                        help="minimum amino-acid identity in an HSP")
    search.add_argument("--lencut", type=positive, default=30, metavar="AA", help="minimum HSP alignment length")
    search.add_argument("--evalue", type=between(0, sys.float_info.max), default=0.001,
                        help="BLASTp E-value threshold")
    search.add_argument("--query-coverage", type=between(0, 100), default=0.0, metavar="PERCENT",
                        help="minimum bait coverage by one HSP")
    search.add_argument("--subject-coverage", type=between(0, 100), default=0.0, metavar="PERCENT",
                        help="minimum subject coverage by one HSP")
    search.add_argument("--min-protein-length", type=nonnegative, default=0, metavar="AA",
                        help="minimum full subject protein length")
    search.add_argument("--db-cache", type=Path, help="separate directory for reusable BLAST databases")
    search.add_argument("--keep-raw-hits", action="store_true", help="retain raw format-6 BLAST output")

    tree = cli.add_argument_group("alignment and phylogeny")
    tree.add_argument("--alnmethod", choices=["mafft", "mafft-auto"], default="mafft", help="MAFFT strategy")
    tree.add_argument("--occupancy", type=between(0, 1), default=0.1, metavar="FRACTION",
                      help="minimum fraction of non-gap residues per retained column")
    tree.add_argument("--treemethod", choices=["fasttree", "iqtree", "both"], default="fasttree",
                      help="tree inference method")
    tree.add_argument("--fasttree-model", choices=["LG", "WAG", "JTT"], default="LG", help="FastTree protein model")
    tree.add_argument("--iqtree-model", default="LG+G", help="IQ-TREE protein model; MFP selects a model")
    tree.add_argument("--alrt", type=nonnegative, default=0, help="IQ-TREE SH-aLRT replicates (0 or at least 1000)")
    tree.add_argument("--ufboot", type=nonnegative, default=0, help="IQ-TREE ultrafast bootstrap replicates (0 or at least 1000)")
    tree.add_argument("--iqtree-fast", action="store_true", help="request IQ-TREE's fast search")
    tree.add_argument("--seed", type=positive, default=1, help="random seed for tree inference")
    tree.add_argument("--outgroup", action="append", default=[], metavar="TREE_ID",
                      help="root a display copy on this tip; repeat to specify an outgroup split")
    tree.add_argument("--candidate-groups", type=Path, help="TSV with manually selected anchor sets")

    execution = cli.add_argument_group("execution")
    execution.add_argument("--cpu", type=positive, default=4, help="total CPU allocation for sequential stages")
    execution.add_argument("--stop-after", choices=["search", "alignment", "tree"], default="tree",
                           help="stop after the dataset, trimmed alignment, or annotated tree")
    execution.add_argument("--resume", action="store_true", help="reuse verified completed stages in an existing run")
    execution.add_argument("--blastp-bin", default="blastp", help="BLASTp executable")
    execution.add_argument("--makeblastdb-bin", default="makeblastdb", help="makeblastdb executable")
    execution.add_argument("--mafft-bin", default="mafft", help="MAFFT executable")
    execution.add_argument("--fasttree-bin", help="FastTree executable (auto: FastTree or fasttree)")
    execution.add_argument("--iqtree-bin", default="iqtree2", help="IQ-TREE executable")
    return cli


def parse_args(argv):
    cli = parser()
    args = cli.parse_args(argv)
    if not args.list_proteomes and (not args.baits or not args.out):
        cli.error("--baits and --out are required for an analysis")
    if args.list_proteomes and args.resume:
        cli.error("--resume is an analysis option")
    taxa = (args.taxonomy, args.species, args.genus, args.family, args.order, args.assembly,
            args.species_list, args.assembly_list, args.assembly_policy != "all", args.min_busco is not None)
    if any(taxa) and not (args.bogaplant or args.bogaplant_remote):
        cli.error("taxonomic and assembly selectors require --bogaplant or --bogaplant-remote")
    remote_options = (args.bogaplant_version, args.proteome_cache, args.bogaplant_local, args.max_download_mib)
    if any(option is not None for option in remote_options) and not args.bogaplant_remote:
        cli.error("bonndata download options require --bogaplant-remote")
    if (args.family or args.order or args.min_busco is not None) and not (args.taxonomy or args.bogaplant_remote):
        cli.error("--family, --order, and --min-busco require --taxonomy")
    if any(0 < replicates < 1000 for replicates in (args.alrt, args.ufboot)):
        cli.error("--alrt and --ufboot must be 0 or at least 1000")
    if (args.alrt or args.ufboot or args.iqtree_fast) and args.treemethod == "fasttree":
        cli.error("IQ-TREE settings require --treemethod iqtree or both")
    if args.iqtree_fast and (args.alrt or args.ufboot):
        cli.error("use the full IQ-TREE search with --alrt or --ufboot")
    return args


def load_tools(args):
    binaries = {"blastp": (args.blastp_bin, "-version"),
                "makeblastdb": (args.makeblastdb_bin, "-version")}
    if args.stop_after != "search":
        binaries["mafft"] = (args.mafft_bin, "--version")
    if args.stop_after == "tree":
        if "fasttree" in methods(args):
            name = args.fasttree_bin or shutil.which("FastTree") or "fasttree"
            binaries["fasttree"] = (name, "-help")
        if "iqtree" in methods(args):
            binaries["iqtree"] = (args.iqtree_bin, "--version")
    return {name: executable(binary, flag) for name, (binary, flag) in binaries.items()}


def paths_and_provenance(args, proteomes):
    import Bio

    extra = {}
    for key in ("baits", "references", "taxonomy", "species_list", "assembly_list", "loci", "candidate_groups"):
        path = getattr(args, key)
        if path:
            path = absolute_file(path)
            setattr(args, key, path)
            extra[key] = {"path": str(path), **file_identity(path)}
    config = {name: str(value) if isinstance(value, Path) else value for name, value in vars(args).items()
              if name not in {"resume", "out", "list_proteomes", "stop_after", "max_download_mib"}}
    entries = [{**asdict(item), "path": str(item.path), **file_identity(item.path)} for item in proteomes]
    root = Path(__file__).resolve().parent
    code = [Path(__file__).resolve(), *sorted((root / "bonemeal_core").glob("*.py")),
            root / "scripts/algntrim.py", root / "scripts/make_itol_annotations.py",
            root / "scripts/collect_best_BLAST_hits.py"]
    return {"parameters": config, "software": {"BoneMeal": __version__, "Python": platform.python_version(),
            "Biopython": Bio.__version__}, "code": {str(path.relative_to(root)): file_identity(path) for path in code},
            "input_files": extra, "entries": entries}


def prepare_results(out, config, tools, resume):
    import json

    manifest = out / "run.json"
    if manifest.exists():
        if not resume:
            raise ValueError(f"{out}: run already exists; use --resume or a new output directory")
        previous = json.loads(manifest.read_text())
        if previous["configuration"] != config:
            raise ValueError("Current inputs, parameters or software differ from run.json; use a new --out")
        for name, binary in tools.items():
            if name in previous["executables"] and binary != previous["executables"][name]:
                raise ValueError(f"Executable changed since the previous run: {name}; use a new --out")
        tools = {**previous["executables"], **tools}
    elif any(path.name != ".bonemeal.lock" for path in out.iterdir()):
        raise ValueError(f"Output directory is not empty and has no BoneMeal run: {out}")
    write_json(manifest, {"configuration": config, "executables": tools})


def remote_selection(args):
    cache = (args.proteome_cache or default_cache()).expanduser().resolve()
    local = args.bogaplant_local.expanduser().resolve() if args.bogaplant_local else None
    if local and (local == cache or local in cache.parents):
        raise ValueError("Keep the cache outside the local BoGAPlant collection")
    if args.out:
        out = args.out.expanduser().resolve()
        if out == cache or out in cache.parents or cache in out.parents:
            raise ValueError("Use separate, non-nested --out and --proteome-cache directories")
    provider = BonndataProvider(cache, args.bogaplant_version or DEFAULT_VERSION)
    proteomes = filter_bogaplant([entry.proteome for entry in provider.inventory().values()], args)
    return provider, provider.plan(proteomes, local)


def preview_remote(provider, plan):
    fields = ["dataset_version", *PROTEOME_COLUMNS, *plan[0].listing().keys()]
    tsv_writer(sys.stdout, fields).writerows(
        {"dataset_version": provider.version, **asdict(item.entry.proteome),
         "path": item.path, **item.listing()} for item in plan)
    total = sum(item.download_bytes for item in plan)
    print(f"BoGAPlant {provider.version}: {len(plan)} proteomes, "
          f"{total:,} archive bytes to download before ZIP overhead", file=sys.stderr)


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["inspect"]:
        return inspect(argv[1:])
    args = parse_args(argv)
    try:
        if args.list_proteomes:
            if args.bogaplant_remote:
                preview_remote(*remote_selection(args))
            else:
                tsv_writer(sys.stdout, PROTEOME_COLUMNS).writerows(
                    asdict(item) for item in select_proteomes(args))
            return 0
        args.baits = absolute_file(args.baits)
        tools = load_tools(args)
        out = args.out.expanduser().resolve()
        if args.db_cache:
            args.db_cache = args.db_cache.expanduser().resolve()
            if out == args.db_cache or out in args.db_cache.parents or args.db_cache in out.parents:
                raise ValueError("Use separate, non-nested --out and --db-cache directories")
        if out.exists() and not (out / "run.json").is_file() and any(
                path.name != ".bonemeal.lock" for path in out.iterdir()):
            raise ValueError(f"Output directory is not empty and has no BoneMeal run: {out}")
        if args.resume and not (out / "run.json").is_file():
            raise ValueError(f"{out}: no BoneMeal run to resume")
        if (out / "run.json").is_file() and not args.resume:
            raise ValueError(f"{out}: run already exists; use --resume or a new output directory")
        if args.bogaplant_remote:
            provider, plan = remote_selection(args)
            metadata_bytes = provider.bytes_received
            total = sum(item.download_bytes for item in plan)
            print(f"BoGAPlant {provider.version}: {len(plan)} selected proteomes, "
                  f"{total:,} archive bytes to download before ZIP overhead", file=sys.stderr, flush=True)
            budget = DEFAULT_MAX_MIB if args.max_download_mib is None else args.max_download_mib
            proteomes = provider.materialize(plan, budget)
        else:
            proteomes = select_proteomes(args)
        config = paths_and_provenance(args, proteomes)
        if args.bogaplant_remote:
            config["bogaplant_release"] = provider.provenance(plan)
        out.mkdir(parents=True, exist_ok=True)
        with lock(out / ".bonemeal.lock"):
            prepare_results(out, config, tools, args.resume)
            if args.db_cache:
                args.db_cache.mkdir(parents=True, exist_ok=True)
            run = Run(out, args.cpu)
            run.event(event="run_started", argv=[sys.argv[0], *argv], cwd=os.getcwd(),
                      stop_after=args.stop_after, resume=args.resume)
            if args.bogaplant_remote:
                run.event(event="bogaplant_retrieval", dataset_version=provider.version,
                          metadata_bytes_received=metadata_bytes,
                          peptide_download_bytes_received=provider.bytes_received - metadata_bytes,
                          proteomes=[{"proteome": item.entry.proteome.proteome, **item.listing()} for item in plan])
            try:
                execute(run, args, config, tools)
            except (Exception, KeyboardInterrupt) as error:
                message = str(error) or "Interrupted"
                run.status("interrupted" if isinstance(error, KeyboardInterrupt) else "failed", error=message)
                run.event(event="run_failed", stage=run.current, error=message)
                raise
    except KeyboardInterrupt:
        print("BoneMeal: interrupted", file=sys.stderr)
        return 130
    except (ValueError, KeyError, OSError, ImportError) as error:
        print(f"BoneMeal: {error}", file=sys.stderr)
        return 2
    return 0


def inspect(argv):
    cli = argparse.ArgumentParser(
        prog=f"{Path(sys.argv[0]).name} inspect",
        description="Annotate a completed tree and inspect user-defined splits in a new directory.")
    cli.add_argument("--tree", required=True, type=Path, help="BoneMeal tree.nwk (Newick)")
    cli.add_argument("--mapping", required=True, type=Path, help="dataset/sequence_mapping.tsv")
    cli.add_argument("--out", required=True, type=Path, help="new directory for inspection output")
    cli.add_argument("--references", type=Path, help="reference TSV with a tree_id column")
    cli.add_argument("--candidate-groups", type=Path, help="TSV with manually selected anchor sets")
    cli.add_argument("--outgroup", action="append", default=[], metavar="TREE_ID",
                     help="root a display copy on this tip; repeat to define an outgroup split")
    args = cli.parse_args(argv)
    try:
        from bonemeal_core.annotations import annotate

        out = args.out.expanduser().resolve()
        sources = {}
        for field in ("tree", "mapping", "references", "candidate_groups"):
            path = getattr(args, field)
            if path:
                path = absolute_file(path)
                setattr(args, field, path)
                sources[field] = {"path": str(path), **file_identity(path)}
        out.mkdir(parents=True, exist_ok=True)
        if any(out.iterdir()):
            raise ValueError(f"Inspection output directory is not empty: {out}")
        with lock(out / ".bonemeal.lock"):
            if any(path.name != ".bonemeal.lock" for path in out.iterdir()):
                raise ValueError(f"Inspection output directory is not empty: {out}")
            run = Run(out, 1)
            write_json(out / "inspection.json", {"inputs": sources, "outgroup": args.outgroup,
                                                  "version": __version__})
            run.event(event="inspection_started", argv=[sys.argv[0], "inspect", *argv], cwd=os.getcwd())
            try:
                summary = run.stage("itol", lambda path: annotate(
                    run, path, args.tree, args.mapping, args))
            except (ValueError, KeyError, OSError) as error:
                run.status("failed", error=str(error))
                raise
            run.status("complete", counts=summary)
    except KeyboardInterrupt:
        print("BoneMeal: interrupted", file=sys.stderr)
        return 130
    except (ValueError, KeyError, OSError, ImportError) as error:
        print(f"BoneMeal: {error}", file=sys.stderr)
        return 2
    return 0


def interrupt(_number, _frame):
    raise KeyboardInterrupt


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, interrupt)
    raise SystemExit(main())

