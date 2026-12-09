"""Assemble the selected sequences and validate alignment and tree contents."""

from contextlib import ExitStack
from dataclasses import fields
import hashlib
from pathlib import Path
import re
import sys

from Bio import Phylo

from .inputs import Proteome, fasta_entry, protein_records, tsv_rows, tsv_writer
from .search import HIT_COLUMNS


SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
MAPPING_COLUMNS = ["normalized_id", "source", "original_id", "original_header", "locus_id",
                   *[field.name for field in fields(Proteome)], "length", "sha256",
                   "same_sequence_as_bait", "terminal_stops_removed", "symbols_replaced"]
REPLACEMENTS = str.maketrans("*UOJ", "XXXX")


def fasta_name(header):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", re.sub(r"\s+", "_", header))


def sequence(protein):
    return protein.sequence.rstrip("*").translate(REPLACEMENTS)


def assemble(directory, entries, reports, search_dir, bait_path, baits, args):
    locus_map = {}
    if args.loci:
        for row in tsv_rows(args.loci, ("proteome", "original_id", "locus_id")):
            key = row["proteome"], row["original_id"]
            if not all((*key, row["locus_id"])) or key in locus_map:
                raise ValueError(f"{args.loci}: missing or duplicate locus mapping for {key}")
            locus_map[key] = row["locus_id"]

    if not sum(report["selected_proteins"] for report in reports):
        raise ValueError("No homologues passed the search filters; see the per-proteome search/stage.json reports")
    used_ids = set()
    last_suffix = {}
    bait_sequences = {sequence(protein) for protein in baits.values()}
    warnings = {"sequences_with_replaced_symbols": 0, "mapped_homolog_loci": 0}
    summary_fields = ["bait", "blast_hsps", "passing_hsps", "selected_hsps", "selected_proteins"]
    source_fields = ["proteome", "species", "assembly"]
    with ExitStack() as stack:
        def opened(name):
            return stack.enter_context((directory / name).open("w", encoding="utf-8", newline=""))

        mapping = tsv_writer(opened("sequence_mapping.tsv"), MAPPING_COLUMNS)
        selected_hits = tsv_writer(opened("selected_hits.tsv"),
                                   source_fields + ["normalized_id"] + HIT_COLUMNS)
        search_summary = tsv_writer(opened("search_summary.tsv"),
                                    source_fields + ["source_proteins"] + summary_fields)
        combined = opened("all.fasta")
        homologues = opened("homologues.fasta")

        def emit(protein, entry, bait=False):
            header = protein.header if bait else protein.id
            base = fasta_name(header)
            ident = base
            if ident in used_ids:
                suffix = last_suffix.get(base, 1)
                while ident in used_ids:
                    suffix += 1
                    ident = f"{base}_dup{suffix}"
                last_suffix[base] = suffix
            used_ids.add(ident)
            seq = sequence(protein)
            trimmed = protein.sequence.rstrip("*")
            replaced = sum(trimmed.count(symbol) for symbol in "*UOJ")
            locus = locus_map.get((entry.get("proteome"), protein.id), "")
            warnings["sequences_with_replaced_symbols"] += bool(replaced)
            warnings["mapped_homolog_loci"] += bool(locus)
            fasta_entry(combined, ident, seq)
            if not bait:
                fasta_entry(homologues, ident, seq)
            mapping.writerow({
                **entry, "normalized_id": ident, "source": "bait" if bait else "homologue",
                "original_id": protein.id, "original_header": protein.header, "locus_id": locus,
                "length": len(seq), "sha256": hashlib.sha256(seq.encode()).hexdigest(),
                "same_sequence_as_bait": int(not bait and seq in bait_sequences),
                "terminal_stops_removed": len(protein.sequence) - len(trimmed), "symbols_replaced": replaced,
            })
            return ident

        bait_ids = opened("bait_ids.txt")
        for protein in baits.values():
            bait_ids.write(emit(protein, {"path": bait_path}, bait=True) + "\n")
        for index, (entry, report) in enumerate(zip(entries, reports), 1):
            proteome = search_dir / f"{index:05d}"
            source = {key: entry[key] for key in source_fields}
            ids = {}
            if report["selected_proteins"]:
                for protein in protein_records(proteome / "proteins.fasta"):
                    ids[protein.id] = emit(protein, {key: entry[key] for key in entry
                                                    if key in MAPPING_COLUMNS})
            if len(ids) != report["selected_proteins"]:
                raise ValueError(f"Selected protein count mismatch: {entry['proteome']}")
            selected_hits.writerows({**source, "normalized_id": ids[row["hit"]], **row}
                                     for row in tsv_rows(proteome / "hits.tsv", HIT_COLUMNS))
            search_summary.writerows({**source, "source_proteins": report["source_proteins"], **row}
                                      for row in report["by_bait"])

    return {"baits": len(baits), "homologues": len(used_ids) - len(baits),
            "total": len(used_ids), **warnings}


def alignment_contents(path):
    ids, widths = {}, set()
    for protein in protein_records(path, aligned=True):
        widths.add(len(protein.sequence))
        ids[protein.id] = protein.sequence
    if len(widths) != 1:
        raise ValueError(f"{path}: alignment sequences have different lengths")
    return ids, widths.pop()


def check_ids(expected, observed, name):
    missing = set(expected) - set(observed)
    extra = set(observed) - set(expected)
    if missing or extra:
        raise ValueError(f"{name}: {len(missing)} IDs missing ({', '.join(sorted(missing)[:5])}), "
                         f"{len(extra)} unexpected ({', '.join(sorted(extra)[:5])})")


def align(run, directory, source, args, tool):
    target = directory / "aligned.fasta"
    flags = ["--auto"] if args.alnmethod == "mafft-auto" else []
    run.command([tool["path"], "--amino", "--thread", args.cpu, *flags, source],
                cwd=directory, stdout=target)
    observed, width = alignment_contents(target)
    expected = {p.id: p.sequence for p in protein_records(source)}
    check_ids(expected, observed, "MAFFT")
    for ident, seq in observed.items():
        ambiguous = str.maketrans("BZ", "XX")
        if seq.replace("-", "").translate(ambiguous) != expected[ident].translate(ambiguous):
            raise ValueError(f"MAFFT changed the ungapped protein sequence: {ident}")
    return {"sequences": len(observed), "columns": width}


def trim(run, directory, source, bait_ids_path, occupancy):
    target = directory / "trimmed.fasta"
    run.command([sys.executable, SCRIPTS / "algntrim.py", "--in", source,
                 "--out", target, "--occ", occupancy], cwd=directory)
    observed, width = alignment_contents(target)
    before, initial_width = alignment_contents(source)
    if width > initial_width or set(observed) - set(before):
        raise ValueError("Trimming introduced columns or sequence IDs")
    bait_ids = bait_ids_path.read_text().splitlines()
    if missing := set(bait_ids) - observed.keys():
        raise ValueError(f"Trimming removed bait(s): {', '.join(sorted(missing))}")
    with (directory / "excluded.tsv").open("w", encoding="utf-8", newline="") as handle:
        tsv_writer(handle, ["normalized_id", "reason"]).writerows(
            {"normalized_id": ident, "reason": "all_gaps_after_trimming"}
            for ident in sorted(before.keys() - observed.keys()))
    if len(before) != len(observed):
        run.event(event="warning", stage=run.current,
                  message=f"Trimming excluded {len(before) - len(observed)} all-gap sequences")
    return {"sequences": len(observed), "columns": width, "excluded": len(before) - len(observed)}


def nodes(tree):
    pending = [tree.root]
    while pending:
        node = pending.pop()
        yield node
        pending.extend(reversed(node.clades))


def read_tree(path):
    tree = Phylo.read(path, "newick")
    tips = [node.name for node in nodes(tree) if not node.clades]
    if None in tips or len(tips) != len(set(tips)):
        raise ValueError(f"{path}: missing or duplicate tree tip identifiers")
    return tree, set(tips)


def infer(run, directory, source, method, args, tool):
    expected = {protein.id for protein in protein_records(source, aligned=True)}
    if len(expected) < 3:
        raise ValueError("At least three retained sequences are required for tree inference")
    target = directory / "tree.nwk"
    if method == "fasttree":
        model_flag = {"LG": ["-lg"], "WAG": ["-wag"], "JTT": []}[args.fasttree_model]
        run.command([tool["path"], *model_flag, "-gamma", "-seed", args.seed,
                     "-log", directory / "fasttree.log", source], cwd=directory, stdout=target)
    else:
        command = [tool["path"], "-s", source, "-m", args.iqtree_model,
                   "-T", args.cpu, "-seed", args.seed, "--prefix", directory / "iqtree"]
        if args.alrt:
            command.extend(["-alrt", args.alrt])
        if args.ufboot:
            command.extend(["-B", args.ufboot])
        if args.iqtree_fast:
            command.append("--fast")
        run.command(command, cwd=directory)
        report = directory / "iqtree.iqtree"
        if not report.is_file() or report.stat().st_size == 0:
            raise ValueError("IQ-TREE completed without its analysis report")
        (directory / "iqtree.treefile").rename(target)
        (directory / "iqtree.ckp.gz").unlink(missing_ok=True)
    _, observed = read_tree(target)
    check_ids(expected, observed, method)
    return {"tips": len(observed), "method": method}

