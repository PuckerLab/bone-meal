"""Versioned BoGAPlant catalog and verified proteome retrieval from bonndata."""

from contextlib import contextmanager
from dataclasses import dataclass, replace
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
import hashlib
from http.client import HTTPException, IncompleteRead
import json
from pathlib import Path
import re
import shutil
import stat
import tarfile
import tempfile
from time import sleep
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen
import zipfile

from .execution import lock
from .inputs import BOGA_NAME, Proteome, boga_inventory, sha256, tsv_rows


DOI = "doi:10.60507/FK2/RCVDCT"
ROOT = "https://bonndata.uni-bonn.de"
DEFAULT_VERSION = "1.0"
DEFAULT_MAX_MIB = 1024
MIB = 1024 ** 2
CHUNK = MIB
MAX_CATALOG = 32 * MIB
ZIP_OVERHEAD = 2 * MIB
MAX_PEPTIDES = 1024 * MIB
RETRY_CODES = {408, 429, 500, 502, 503, 504}
MD5_PATTERN = re.compile(r"[0-9a-f]{32}")


def default_cache():
    import os

    base = os.environ.get("XDG_CACHE_HOME")
    return (Path(base) if base else Path.home() / ".cache") / "bonemeal" / "bogaplant"


def release_version(value):
    if not re.fullmatch(r"[1-9]\d*\.\d+", value):
        raise ValueError(f"Invalid BoGAPlant release {value!r}; use a published MAJOR.MINOR version")
    return value


def md5(readable):
    return hashlib.file_digest(readable, lambda: hashlib.md5(usedforsecurity=False)).hexdigest()


def matches(path, checksum, size=None):
    if not path.is_file() or (size is not None and path.stat().st_size != size):
        return False
    with path.open("rb") as source:
        return md5(source) == checksum


def retry_delay(header, fallback):
    if header:
        try:
            return max(0, int(header))
        except ValueError:
            try:
                return max(0, (parsedate_to_datetime(header) - datetime.now(timezone.utc)).total_seconds())
            except (TypeError, ValueError):
                pass
    return fallback


@dataclass(frozen=True)
class DataverseFile:
    id: int
    name: str
    size: int
    checksum: str
    directory: str

    @classmethod
    def from_catalog(cls, record):
        data = record["dataFile"]
        checksum = data["checksum"]["value"].lower()
        if record["restricted"] or data["checksum"]["type"].upper() != "MD5" or not MD5_PATTERN.fullmatch(checksum):
            raise ValueError(f"File unavailable or missing its MD5 checksum: {record['label']}")
        ident, size = data["id"], data["filesize"]
        if not isinstance(ident, int) or ident < 1 or not isinstance(size, int) or size < 1:
            raise ValueError(f"Invalid Dataverse file ID or size: {record['label']}")
        return cls(ident, record["label"], size, checksum, record.get("directoryLabel", ""))

    @property
    def url(self):
        # bonndata redirects the Dataverse bulk endpoint to its generated ZIP.
        return f"{ROOT}/api/access/datafiles/{self.id}"

    @property
    def member(self):
        return f"{self.directory}/{self.name}" if self.directory else self.name

    def provenance(self):
        return {"file_id": self.id, "file_name": self.name, "file_bytes": self.size,
                "file_md5": self.checksum, "download_url": self.url, "zip_member": self.member}


@dataclass(frozen=True)
class CatalogEntry:
    proteome: Proteome
    archive: DataverseFile
    pep_md5: str


@dataclass(frozen=True)
class Retrieval:
    entry: CatalogEntry
    path: Path
    source: str
    local_mismatch: bool

    @property
    def download_bytes(self):
        return self.entry.archive.size if self.source == "download" else 0

    def listing(self):
        return {"source": self.source, "local_checksum_mismatch": int(self.local_mismatch),
                "archive_id": self.entry.archive.id, "archive_url": self.entry.archive.url,
                "archive_bytes": self.entry.archive.size, "estimated_download_bytes": self.download_bytes,
                "pep_md5": self.entry.pep_md5}


def write_download(url, target, limit):
    """Replace partial transfers on retry, with a byte cap and bounded backoff."""
    req = Request(url, headers={"User-Agent": "BoneMeal BoGAPlant provider",
                                "Accept-Encoding": "identity"})
    for attempt in range(3):
        try:
            with urlopen(req, timeout=40) as response, target.open("wb") as out:
                header = response.headers.get("Content-Length")
                expected = int(header) if header is not None else None
                if expected is not None and expected > limit:
                    raise ValueError(f"Download exceeds {limit:,} bytes: {url}")
                received = 0
                while chunk := response.read(min(CHUNK, limit - received + 1)):
                    received += len(chunk)
                    if received > limit:
                        raise ValueError(f"Download exceeds {limit:,} bytes: {url}")
                    out.write(chunk)
                if expected is not None and received != expected:
                    raise IncompleteRead(b"", expected - received)
                return received
        except HTTPError as error:
            code = error.code
            delay = retry_delay(error.headers.get("Retry-After"), 2 ** attempt)
            error.close()
            if code not in RETRY_CODES or attempt == 2 or delay > 45:
                raise ValueError(f"bonndata returned HTTP {code} for {url}; "
                                 f"check the file or retry later") from error
        except (URLError, HTTPException, TimeoutError, ConnectionError) as error:
            delay = 2 ** attempt
            if attempt == 2:
                raise ValueError(f"bonndata transfer failed after 3 attempts for {url}: {error}") from error
        target.unlink(missing_ok=True)
        sleep(delay)
    raise AssertionError("unreachable")


def restore_bytes(source, target, checksum):
    digest = hashlib.md5(usedforsecurity=False)
    with target.open("wb") as out:
        while chunk := source.read(CHUNK):
            digest.update(chunk)
            out.write(chunk)
    if digest.hexdigest() != checksum:
        raise ValueError(f"MD5 mismatch for {target.name}")


def extract_peptides(bundle, assembly, filename, checksum, target):
    """Copy the exact regular TAR member to a caller-controlled path."""
    member_name = f"{assembly}/{filename}"
    found = False
    # Dataverse ZIP is generated on demand; the embedded tar.gz is the
    # original, checksum-verified byte stream.
    with tarfile.open(fileobj=bundle, mode="r|gz") as archive:
        for member in archive:
            if member.name != member_name:
                continue
            if found:
                raise ValueError(f"Duplicate peptide member {member_name}")
            if not member.isfile() or not 0 < member.size <= MAX_PEPTIDES:
                raise ValueError(f"Unsafe peptide member {member_name}: expected a bounded regular file")
            with archive.extractfile(member) as source:
                restore_bytes(source, target, checksum)
            found = True
    if not found:
        raise ValueError(f"Archive does not contain peptide member {member_name}")


class BonndataProvider:
    """Resolve release metadata and materialize peptides without running a job."""

    def __init__(self, cache, version=DEFAULT_VERSION):
        self.version = release_version(version)
        self.directory = cache.expanduser().resolve() / self.version
        self.directory.mkdir(parents=True, exist_ok=True)
        self.bytes_received = 0
        self._catalog = None

    def _download(self, url, path, limit):
        self.bytes_received += write_download(url, path, limit)

    @contextmanager
    def _bundle(self, entry, temp):
        path = temp / "download.zip"
        self._download(entry.url, path, entry.size + ZIP_OVERHEAD)
        try:
            with zipfile.ZipFile(path) as archive:
                files = [info for info in archive.infolist() if info.filename == entry.member]
                if (len(files) != 1 or files[0].is_dir() or files[0].file_size != entry.size
                        or stat.S_ISLNK(files[0].external_attr >> 16)):
                    raise ValueError(f"Unexpected ZIP member {entry.member}")
                with archive.open(files[0]) as source:
                    if md5(source) != entry.checksum:
                        raise ValueError(f"Dataverse MD5 mismatch for {entry.member}")
                with archive.open(files[0]) as source:
                    yield source
        except (zipfile.BadZipFile, tarfile.TarError, EOFError) as error:
            raise ValueError(f"Invalid archive for {entry.member}: {error}") from error

    def _read_version(self, path):
        data = json.loads(path.read_text(encoding="utf-8"))["data"]
        version = f"{data['versionNumber']}.{data['versionMinorNumber']}"
        if (version != self.version or data["versionState"] != "RELEASED"
                or data["datasetPersistentId"] != DOI or not data["files"]):
            raise ValueError(f"bonndata did not return the released BoGAPlant version {self.version}")
        return data

    def _files(self):
        raw = self.directory / "catalog.json"
        marker = self.directory / "catalog.json.sha256"
        if raw.is_file() and marker.is_file():
            if sha256(raw) == marker.read_text().strip():
                return self._read_version(raw)["files"]
        url = f"{ROOT}/api/datasets/:persistentId/versions/{self.version}?{urlencode({'persistentId': DOI})}"
        with tempfile.TemporaryDirectory(prefix=".catalog-", dir=self.directory) as name:
            path = Path(name) / "catalog.json"
            self._download(url, path, MAX_CATALOG)
            files = self._read_version(path)["files"]
            digest = sha256(path)
            stamp = Path(name) / marker.name
            stamp.write_text(digest + "\n")
            path.replace(raw)
            stamp.replace(marker)
        return files

    def inventory(self):
        if self._catalog is not None:
            return self._catalog
        with lock(self.directory / ".catalog.lock", blocking=True):
            files = self._files()
            matches_meta = [DataverseFile.from_catalog(entry) for entry in files
                            if re.fullmatch(r"BoGAPlant_v\d+_metadata\.tsv", entry["label"])]
            if len(matches_meta) != 1:
                raise ValueError("BoGAPlant release must have one project metadata TSV")
            self.metadata = matches_meta[0]
            table = self.directory / self.metadata.name
            if not matches(table, self.metadata.checksum, self.metadata.size):
                with tempfile.TemporaryDirectory(prefix=".table-", dir=self.directory) as name:
                    temp = Path(name)
                    with self._bundle(self.metadata, temp) as source:
                        restore_bytes(source, temp / "metadata.tsv", self.metadata.checksum)
                    (temp / "metadata.tsv").replace(table)

        archives = {entry["label"]: DataverseFile.from_catalog(entry) for entry in files
                    if entry["label"].endswith(".tar.gz")}
        entries = {}
        columns = ("accession", "taxon_filename", "family", "order", "annotation_version",
                   "pep_file", "pep_md5", "protein_busco")
        missing = []
        for row in tsv_rows(table, columns):
            name = row["pep_file"]
            match = BOGA_NAME.fullmatch(name)
            if (not match or match.groups() != (row["taxon_filename"], row["accession"],
                                                  row["annotation_version"])
                    or "/" in name or "\\" in name or name in entries
                    or not MD5_PATTERN.fullmatch(row["pep_md5"])):
                raise ValueError(f"Invalid or duplicate BoGAPlant protein metadata for {name!r}")
            archive_name = name.removesuffix(".pep.fasta") + ".tar.gz"
            if archive_name not in archives:
                missing.append(archive_name)
                continue
            score = ""
            if row["protein_busco"]:
                busco = re.match(r"C:(\d+(?:\.\d+)?)%", row["protein_busco"])
                if not busco or not 0 <= float(busco[1]) <= 100:
                    raise ValueError(f"Invalid protein BUSCO completeness for {name}")
                score = busco[1]
            species = row["taxon_filename"]
            path = self.directory / "pep" / name
            proteome = Proteome(name, path, species, species.split("_", 1)[0], row["family"], row["order"],
                                row["accession"], row["annotation_version"], score)
            entries[name] = CatalogEntry(proteome, archives[archive_name], row["pep_md5"])
        if missing or not entries or len(entries) != len(archives):
            raise ValueError(f"BoGAPlant TSV and archive catalog do not match for release {self.version}: "
                             f"missing archives {', '.join(missing[:4]) or 'none'}")
        self._catalog = entries
        return entries

    def plan(self, proteomes, local=None):
        catalog = self.inventory()
        if local is not None:
            if not local.is_dir():
                raise ValueError(f"Local BoGAPlant directory not found: {local}")
            paths = {}
            for proteome in boga_inventory(local):
                if proteome.proteome in paths:
                    raise ValueError(f"Duplicate local proteome name: {proteome.proteome}")
                paths[proteome.proteome] = proteome.path
            if not paths:
                raise ValueError(f"No BoGAPlant peptide files found in {local}")
        else:
            paths = {}
        plan = []
        for proteome in proteomes:
            entry = replace(catalog[proteome.proteome], proteome=proteome)
            path = paths.get(proteome.proteome)
            if path is not None and matches(path, entry.pep_md5):
                plan.append(Retrieval(entry, path, "local", False))
            else:
                status = "cache" if matches(proteome.path, entry.pep_md5) else "download"
                plan.append(Retrieval(entry, proteome.path, status, path is not None))
        return plan

    def materialize(self, plan, max_mib=DEFAULT_MAX_MIB):
        total = sum(item.download_bytes for item in plan)
        if total > max_mib * MIB:
            raise ValueError(f"Selected archives require {total / MIB:,.1f} MiB, above "
                             f"--max-download-mib {max_mib}; preview or narrow the selection")
        results = []
        for item in plan:
            entry = item.entry
            if item.source == "local":
                if not matches(item.path, entry.pep_md5):
                    raise ValueError(f"Local proteome changed after checksum validation: {item.path}")
            else:
                item.path.parent.mkdir(parents=True, exist_ok=True)
                with lock(self.directory / f".file-{entry.archive.id}.lock", blocking=True):
                    if not matches(item.path, entry.pep_md5):
                        if item.source == "cache":
                            raise ValueError(f"Cached proteome changed after preview: {item.path}; retry the run")
                        self._fetch_proteome(item)
            results.append(replace(entry.proteome, path=item.path))
        return results

    def _fetch_proteome(self, item):
        entry = item.entry
        prefix = f".download-{entry.archive.id}-"
        for path in self.directory.glob(prefix + "*"):
            if path.is_dir() and not path.is_symlink():
                shutil.rmtree(path)
        # The temp directory and cached peptide are on the same filesystem.
        with tempfile.TemporaryDirectory(prefix=prefix, dir=self.directory) as name:
            temp = Path(name)
            peptide = temp / item.path.name
            with self._bundle(entry.archive, temp) as source:
                extract_peptides(source, entry.proteome.assembly, entry.proteome.proteome,
                                 entry.pep_md5, peptide)
            peptide.replace(item.path)

    def provenance(self, plan):
        return {"dataset_doi": DOI, "dataset_version": self.version, "metadata": self.metadata.provenance(),
                "proteomes": [{"proteome": item.entry.proteome.proteome, "pep_md5": item.entry.pep_md5,
                               **item.entry.archive.provenance()} for item in plan]}
