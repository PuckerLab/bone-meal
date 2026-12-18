"""Read local proteome catalogs, FASTA records, and explicit metadata joins."""

import csv
from dataclasses import dataclass, fields, replace
import hashlib
from pathlib import Path
import re


FASTA_SUFFIXES = {".fasta", ".fa", ".faa"}
BOGA_NAME = re.compile(
    r"(?P<species>.+)__(?P<assembly>(?:GCA|GCF|PBB)_\d+\.\d+)__"
    r"(?P<version>v\d+)\.pep\.fasta"
)
AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWYBXZJUO*")


@dataclass(frozen=True)
class Proteome:
    proteome: str
    path: Path
    species: str = ""
    genus: str = ""
    family: str = ""
    order: str = ""
    assembly: str = ""
    annotation_version: str = ""
    busco_complete: str = ""


PROTEOME_COLUMNS = [field.name for field in fields(Proteome)]


@dataclass(frozen=True)
class Protein:
    header: str
    sequence: str

    @property
    def id(self):
        return self.header.split()[0]


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def absolute_file(path):
    path = path.expanduser().resolve()
    if not path.is_file():
        raise ValueError(f"File not found: {path}")
    return path


def tsv_rows(path, required=()):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        missing = set(required) - set(columns)
        if not columns or len(columns) != len(set(columns)) or missing:
            raise ValueError(f"{path}: invalid TSV header; missing {', '.join(sorted(missing))}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{path}:{reader.line_num}: wrong number of TSV fields")
            yield {key: value.strip() for key, value in row.items()}


def tsv_writer(handle, columns):
    writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    return writer


def protein_records(path, aligned=False):
    """Stream FASTA records, requiring an unambiguous first token per source."""
    seen = set()
    allowed = AMINO_ACIDS | {"-"} if aligned else AMINO_ACIDS
    header = ""
    parts = []

    def record():
        protein = Protein(header, "".join(parts).upper())
        if not protein.sequence.rstrip("*"):
            raise ValueError(f"{path}: empty protein sequence: {protein.id}")
        invalid = set(protein.sequence) - allowed
        if invalid:
            raise ValueError(f"{path}: {protein.id}: invalid protein symbols {sorted(invalid)}")
        return protein

    with path.open(encoding="utf-8") as handle:
        for index, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    yield record()
                header = line[1:].strip()
                if not header:
                    raise ValueError(f"{path}:{index}: empty FASTA identifier")
                parts = []
                ident = header.split()[0]
                if ident in seen:
                    raise ValueError(f"{path}:{index}: duplicate FASTA identifier: {ident}")
                seen.add(ident)
            elif not header:
                raise ValueError(f"{path}:{index}: expected a FASTA header")
            else:
                parts.append(line)
    if not header:
        raise ValueError(f"{path}: no FASTA records")
    yield record()


def fasta_entry(handle, ident, seq):
    handle.write(f">{ident}\n{seq}\n")


def key(value):
    return " ".join(value.replace("_", " ").split()).casefold()


def selector_list(values, file):
    result = list(values)
    if file:
        path = absolute_file(file)
        with path.open(encoding="utf-8-sig") as handle:
            result.extend(line.strip() for line in handle if line.strip() and not line.lstrip().startswith("#"))
        if not result:
            raise ValueError(f"No selectors in {path}")
    return result


def boga_inventory(root):
    paths = sorted(set(root.glob("*.pep.fasta"))
                   | set(root.glob("*/*.pep.fasta"))
                   | set(root.glob("pep/*/*.pep.fasta")))
    result = []
    for path in paths:
        match = BOGA_NAME.fullmatch(path.name)
        if not match:
            continue
        species, assembly, version = match.groups()
        result.append(Proteome(path.name, path.resolve(), species, species.split("_")[0],
                               assembly=assembly, annotation_version=version))
    return result


def add_taxonomy(proteomes, metadata):
    rows = {}
    for row in tsv_rows(metadata, ("assembly",)):
        assembly = row["assembly"]
        if not assembly or assembly in rows:
            raise ValueError(f"{metadata}: empty or duplicate assembly: {assembly!r}")
        score = row.get("busco_complete", "")
        if score and not 0 <= float(score) <= 100:
            raise ValueError(f"{metadata}: BUSCO completeness outside 0–100 for {assembly}")
        rows[assembly] = row
    if not rows or not set(rows).intersection(item.assembly for item in proteomes):
        raise ValueError(f"{metadata}: no metadata rows match the BoGAPlant assemblies")
    output = []
    for item in proteomes:
        row = rows.get(item.assembly, {})
        for attribute in ("species", "genus"):
            if row.get(attribute) and key(row[attribute]) != key(getattr(item, attribute)):
                raise ValueError(f"{metadata}: {attribute} disagrees with FASTA name for {item.assembly}")
        output.append(replace(item, family=row.get("family") or item.family,
                              order=row.get("order") or item.order,
                              busco_complete=row.get("busco_complete") or item.busco_complete))
    return output


def select_proteomes(args):
    if args.subject:
        path = absolute_file(args.subject)
        return [Proteome(args.subject.name, path)]
    root = (args.bogaplant or args.subjectdir).expanduser().resolve()
    if not root.is_dir():
        raise ValueError(f"Directory not found: {root}")
    if not args.bogaplant:
        proteomes = [Proteome(p.name, p.resolve()) for p in sorted(root.iterdir())
                     if p.is_file() and p.suffix.lower() in FASTA_SUFFIXES]
        if not proteomes:
            raise ValueError(f"No .fasta, .fa or .faa files in {root}")
        return proteomes

    proteomes = boga_inventory(root)
    if not proteomes:
        raise ValueError(f"No BoGAPlant species__accession__vN.pep.fasta files in {root}")
    return filter_bogaplant(proteomes, args)


def filter_bogaplant(proteomes, args):
    """Apply the same selectors to local and remote BoGAPlant records."""
    names = {item.proteome for item in proteomes}
    if len(names) != len(proteomes):
        raise ValueError(f"Duplicate BoGAPlant proteome names in {root}; choose a single dataset")
    if args.taxonomy:
        proteomes = add_taxonomy(proteomes, absolute_file(args.taxonomy))
    selectors = {
        "species": selector_list(args.species, args.species_list),
        "genus": args.genus, "family": args.family, "order": args.order,
        "assembly": selector_list(args.assembly, args.assembly_list),
    }
    selected = proteomes
    for field, values in selectors.items():
        if not values:
            continue
        keys = set(map(key, values))
        available = {key(getattr(item, field)) for item in proteomes} - {""}
        unknown = [value for value in values if key(value) not in available]
        if unknown:
            raise ValueError(f"Unknown or unavailable {field}: {', '.join(unknown)}")
        selected = [item for item in selected if key(getattr(item, field)) in keys]
    if args.min_busco is not None:
        if not any(item.busco_complete for item in selected):
            raise ValueError("No matching assemblies have BUSCO completeness metadata")
        selected = [item for item in selected if item.busco_complete
                    and float(item.busco_complete) >= args.min_busco]
    if not selected:
        raise ValueError("No BoGAPlant proteomes match the combined selectors")
    if args.assembly_policy == "unique":
        species = [key(item.species) for item in selected]
        if len(species) != len(set(species)):
            raise ValueError("Multiple selected proteomes for a species; select accessions or use --assembly-policy all")
    return sorted(selected, key=lambda item: item.proteome)
