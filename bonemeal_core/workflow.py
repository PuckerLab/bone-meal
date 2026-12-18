"""Shared analysis stages for CLI callers and future job workers."""

import shutil

from .execution import file_identity
from .inputs import PROTEOME_COLUMNS, protein_records, tsv_writer


def methods(args):
    return ["fasttree", "iqtree"] if args.treemethod == "both" else [args.treemethod]


def execute(run, args, config, tools):
    from .annotations import annotate
    from .phylogeny import align, assemble, infer, trim
    from .search import collect

    out = run.out
    entries = config["entries"]

    def snapshot(directory):
        bait = directory / "baits.fasta"
        shutil.copyfile(args.baits, bait)
        if file_identity(bait)["sha256"] != config["input_files"]["baits"]["sha256"]:
            raise ValueError("Bait FASTA changed during initialization")
        with (directory / "proteomes.tsv").open("w", encoding="utf-8", newline="") as handle:
            tsv_writer(handle, [*PROTEOME_COLUMNS, "size", "sha256"]).writerows(entries)
        return {"proteomes": len(entries)}

    run.stage("inputs", snapshot)
    bait_path = out / "inputs/baits.fasta"
    baits = {protein.id: protein for protein in protein_records(bait_path)}
    reports = [run.stage(f"search/{index:05d}",
                         lambda path: collect(run, path, entry, bait_path, baits, args, tools))
               for index, entry in enumerate(entries, 1)]
    counts = {"dataset": run.stage("dataset", lambda path: assemble(
        path, entries, reports, out / "search", args.baits, baits, args))}
    if args.stop_after != "search":
        counts["alignment"] = run.stage("alignment", lambda path: align(
            run, path, out / "dataset/all.fasta", args, tools["mafft"]))
        counts["trim"] = run.stage("trim", lambda path: trim(
            run, path, out / "alignment/aligned.fasta", out / "dataset/bait_ids.txt", args.occupancy))
    if args.stop_after == "tree":
        for method in methods(args):
            counts[method] = run.stage(f"trees/{method}", lambda path: infer(
                run, path, out / "trim/trimmed.fasta", method, args, tools[method]))
            counts[f"{method}_itol"] = run.stage(f"itol/{method}", lambda path: annotate(
                run, path, out / f"trees/{method}/tree.nwk", out / "dataset/sequence_mapping.tsv", args))
    run.event(event="run_completed", stop_after=args.stop_after)
    run.status("complete", through=args.stop_after, counts=counts)
    print(f"BoneMeal completed through {args.stop_after}: {out}", flush=True)
