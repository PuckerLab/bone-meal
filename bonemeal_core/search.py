"""BLASTp search and the original per-bait, per-proteome HSP ranking."""

from contextlib import contextmanager
import hashlib
import json
from pathlib import Path
import tempfile

from scripts.collect_best_BLAST_hits import load_best_blast_hits, read_blast_rows

from .execution import file_identity, lock, output_hashes, write_json
from .inputs import fasta_entry, protein_records, tsv_writer


HIT_COLUMNS = ["bait", "hit", "rank", "pident", "alignment_length", "query_coverage",
               "subject_coverage", "evalue", "bitscore"]


@contextmanager
def database(run, path, source, digest, tool, cache):
    build = [tool["path"], "-in", "-", "-out", "db", "-dbtype", "prot", "-title", "BoneMeal proteome"]
    if cache is None:
        with tempfile.TemporaryDirectory(prefix="database-", dir=path) as temp:
            dbdir = Path(temp)
            run.command(build, cwd=dbdir, stdin=source)
            yield dbdir
        return
    signature = {key: value for key, value in tool.items() if key != "path"}
    signature["fasta_sha256"] = digest
    key = hashlib.sha256(json.dumps(signature, sort_keys=True).encode()).hexdigest()
    final = cache / key
    with lock(cache / f"{key}.lock", blocking=True):
        if not final.exists():
            with tempfile.TemporaryDirectory(prefix=f".{key}.partial-", dir=cache) as temp:
                dbdir = Path(temp)
                run.command(build, cwd=dbdir, stdin=source)
                outputs = output_hashes(dbdir)
                if not outputs:
                    raise ValueError(f"makeblastdb did not create an index for {source}")
                write_json(dbdir / "stage.json", {"signature": signature, "outputs": outputs})
                dbdir.rename(final)
        else:
            report = json.loads((final / "stage.json").read_text())
            if (report["signature"] != signature or report["outputs"] != output_hashes(final)):
                raise ValueError(f"Invalid cached BLAST database: {final}")
            run.event(event="database_reused", stage=run.current, database=str(final))
    yield final


def select_hits(raw_file, proteins, baits, args):
    bait_lengths = {ident: len(protein.sequence.rstrip("*")) for ident, protein in baits.items()}
    subject_lengths = {ident: len(protein.sequence.rstrip("*")) for ident, protein in proteins.items()}

    def coverage(row):
        bait, hit = row[:2]
        qstart, qend, sstart, send = map(int, row[6:10])
        return ((abs(qend - qstart) + 1) / bait_lengths[bait] * 100,
                (abs(send - sstart) + 1) / subject_lengths[hit] * 100)

    def keep_hsp(row):
        qcov, scov = coverage(row)
        return (qcov >= args.query_coverage and scov >= args.subject_coverage
                and subject_lengths[row[1]] >= args.min_protein_length)

    selected, reported, passing = load_best_blast_hits(
        raw_file, args.number, args.simcut, args.lencut, keep_hsp=keep_hsp, return_details=True)

    hits, summary = [], []
    for bait in baits:
        rows = selected.get(bait, ())
        for rank, row in enumerate(rows, 1):
            qcov, scov = coverage(row)
            hits.append(dict(zip(HIT_COLUMNS, (
                bait, row[1], rank, float(row[2]), int(row[3]), f"{qcov:.2f}", f"{scov:.2f}",
                float(row[10]), float(row[11])))))
        summary.append({"bait": bait, "blast_hsps": reported[bait], "passing_hsps": passing[bait],
                        "selected_hsps": len(rows), "selected_proteins": len({row[1] for row in rows})})
    return hits, summary


def collect(run, directory, entry, bait_path, baits, args, tools):
    source = Path(entry["path"])
    raw = directory / "blast.tsv"
    command = [tools["blastp"]["path"], "-query", "-", "-db", "db", "-outfmt", "6",
               "-evalue", str(args.evalue), "-num_threads", str(args.cpu)]
    with database(run, directory, source, entry["sha256"], tools["makeblastdb"], args.db_cache) as dbdir:
        if not list(dbdir.glob("db.*")):
            raise ValueError(f"No BLAST database files for {source}")
        run.command(command, cwd=dbdir, stdin=bait_path, stdout=raw)
    reported = set()
    for bait, hit, *_ in read_blast_rows(raw):
        if bait not in baits:
            raise ValueError(f"{raw}: BLAST bait ID absent from FASTA: {bait}")
        reported.add(hit)
    proteins = {}
    count = 0
    for protein in protein_records(source):
        count += 1
        if protein.id in reported:
            proteins[protein.id] = protein
    if missing := reported - proteins.keys():
        raise ValueError(f"{source}: BLAST IDs absent from FASTA: {', '.join(sorted(missing)[:10])}")
    hits, summary = select_hits(raw, proteins, baits, args)
    check = file_identity(source)
    if check["sha256"] != entry["sha256"]:
        raise ValueError(f"Proteome changed during search: {source}")
    with (directory / "hits.tsv").open("w", encoding="utf-8", newline="") as handle:
        tsv_writer(handle, HIT_COLUMNS).writerows(hits)
    selected = {row["hit"] for row in hits}
    with (directory / "proteins.fasta").open("w", encoding="utf-8") as handle:
        for ident in sorted(selected):
            protein = proteins[ident]
            fasta_entry(handle, protein.header, protein.sequence)
    if not args.keep_raw_hits:
        raw.unlink()
    return {"source_proteins": count, "selected_proteins": len(selected), "by_bait": summary}

