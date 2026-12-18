"""Offline checks for the bonndata provider and an opt-in live test."""

from argparse import Namespace
from contextlib import redirect_stderr, redirect_stdout
import csv
from io import BytesIO, StringIO
import json
import os
from pathlib import Path
import shutil
import tarfile
import tempfile
import unittest
from unittest.mock import patch
from urllib.error import HTTPError, URLError
import zipfile

from bonemeal import main
from bonemeal_core.bonndata import (BonndataProvider, DOI, MIB, extract_peptides, md5,
                                   write_download)
from bonemeal_core.inputs import filter_bogaplant


ASSEMBLY = "GCA_000441915.1"
TAXON = "Genlisea_aurea"
PEP = f"{TAXON}__{ASSEMBLY}__v1.pep.fasta"
ARCHIVE = f"{TAXON}__{ASSEMBLY}__v1.tar.gz"
ARCHIVE_MEMBER = f"{ASSEMBLY}/{PEP}"
FASTA = b">Genlisea_aurea__gene1 original header\nMACDEFGHIKLMNPQRSTVWY*\n"
METADATA = "BoGAPlant_v1_metadata.tsv"


def tar_bytes(member=ARCHIVE_MEMBER, kind=tarfile.REGTYPE):
    out = BytesIO()
    with tarfile.open(fileobj=out, mode="w:gz") as archive:
        # This unrelated member should be ignored. Nothing uses extractall().
        unused = tarfile.TarInfo("../../unrelated.fna")
        unused.size = 3
        archive.addfile(unused, BytesIO(b"XYZ"))
        info = tarfile.TarInfo(member)
        info.type = kind
        if kind == tarfile.REGTYPE:
            info.size = len(FASTA)
            archive.addfile(info, BytesIO(FASTA))
        else:
            info.linkname = "/tmp/unrelated"
            archive.addfile(info)
    return out.getvalue()


def bundle(path, member, payload):
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr(member, payload)
        archive.writestr("MANIFEST.TXT", "File exported from bonndata")


def catalog_record(ident, name, payload, directory=""):
    return {"label": name, "directoryLabel": directory, "restricted": False,
            "dataFile": {"id": ident, "filesize": len(payload),
                         "checksum": {"type": "MD5", "value": md5(BytesIO(payload))}}}


class Fixture:
    def __init__(self, path, archive_bytes=None):
        archive = tar_bytes() if archive_bytes is None else archive_bytes
        fields = ["accession", "taxon_filename", "family", "order", "annotation_version",
                  "pep_file", "pep_md5", "protein_busco"]
        metadata = ("\t".join(fields) + "\n" + "\t".join(
            [ASSEMBLY, TAXON, "Lentibulariaceae", "Lamiales", "v1", PEP,
             md5(BytesIO(FASTA)), "C:69.3%[S:68.4%,D:0.9%],F:19.2%,M:11.5%,n:1658"]) + "\n").encode()
        files = [catalog_record(21, ARCHIVE, archive, "data"), catalog_record(22, METADATA, metadata)]
        self.version = path / "response.json"
        self.version.write_text(json.dumps({"data": {"versionNumber": 1, "versionMinorNumber": 0,
            "versionState": "RELEASED", "datasetPersistentId": DOI, "files": files}}))
        self.archive = path / "21.zip"
        bundle(self.archive, f"data/{ARCHIVE}", archive)
        self.metadata = path / "22.zip"
        bundle(self.metadata, METADATA, metadata)
        self.calls = []

    def download(self, url, target, limit):
        self.calls.append(url)
        if "/versions/" in url:
            source = self.version
        elif url.endswith("/22"):
            source = self.metadata
        elif url.endswith("/21"):
            source = self.archive
        else:
            raise AssertionError(f"Unexpected URL {url}")
        assert source.stat().st_size <= limit
        shutil.copyfile(source, target)
        return source.stat().st_size


class ProviderTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.cache = self.root / "cache"

    def test_release_taxonomy_preview_and_verified_local_reuse(self):
        fixture = Fixture(self.root)
        local = self.root / "local"
        local.mkdir()
        (local / PEP).write_bytes(FASTA)
        with patch("bonemeal_core.bonndata.write_download", side_effect=fixture.download):
            stdout, stderr = StringIO(), StringIO()
            args = ["--bogaplant-remote", "--bogaplant-version", "1.0", "--proteome-cache", str(self.cache),
                    "--bogaplant-local", str(local), "--family", "Lentibulariaceae",
                    "--order", "Lamiales", "--min-busco", "69.3", "--list-proteomes"]
            with redirect_stdout(stdout), redirect_stderr(stderr):
                self.assertEqual(main(args), 0)
            rows = list(csv.DictReader(StringIO(stdout.getvalue()), delimiter="\t"))
            self.assertEqual(len(fixture.calls), 2)
            self.assertEqual(rows[0]["source"], "local")
            self.assertEqual(rows[0]["estimated_download_bytes"], "0")
            self.assertEqual(rows[0]["path"], str(local / PEP))
            self.assertEqual(rows[0]["busco_complete"], "69.3")
            self.assertEqual(rows[0]["dataset_version"], "1.0")
            provider = BonndataProvider(self.cache)
            entries = [item.proteome for item in provider.inventory().values()]
            plan = provider.plan(entries, local)
            self.assertEqual(provider.materialize(plan, 0)[0].path, local / PEP)
            self.assertEqual(len(fixture.calls), 2)

    def test_budget_cache_reuse_and_corrupted_local_or_cached_file(self):
        fixture = Fixture(self.root)
        local = self.root / "local"
        local.mkdir()
        (local / PEP).write_bytes(b"Changed")
        with patch("bonemeal_core.bonndata.write_download", side_effect=fixture.download):
            provider = BonndataProvider(self.cache)
            entries = [item.proteome for item in provider.inventory().values()]
            preview = provider.plan(entries, local)
            self.assertEqual(preview[0].source, "download")
            self.assertTrue(preview[0].local_mismatch)
            with self.assertRaisesRegex(ValueError, "above --max-download-mib"):
                provider.materialize(preview, 0)
            self.assertEqual(len(fixture.calls), 2)
            item = provider.materialize(preview, 1)[0]
            self.assertEqual(item.path.read_bytes(), FASTA)
            self.assertEqual((local / PEP).read_bytes(), b"Changed")
            self.assertEqual(len(fixture.calls), 3)
            warm = BonndataProvider(self.cache)
            entries = [row.proteome for row in warm.inventory().values()]
            self.assertEqual(warm.plan(entries)[0].source, "cache")
            warm.materialize(warm.plan(entries), 0)
            self.assertEqual(warm.bytes_received, 0)
            item.path.write_bytes(b"corrupted")
            warm.materialize(warm.plan(entries), 1)
            self.assertEqual(item.path.read_bytes(), FASTA)
            self.assertEqual(len(fixture.calls), 4)

    def test_corrupted_metadata_download_cache_is_refetched(self):
        fixture = Fixture(self.root)
        with patch("bonemeal_core.bonndata.write_download", side_effect=fixture.download):
            provider = BonndataProvider(self.cache)
            provider.inventory()
            (provider.directory / METADATA).write_bytes(b"corrupt")
            (provider.directory / "catalog.json").write_bytes(b"damaged")
            again = BonndataProvider(self.cache)
            self.assertEqual(len(again.inventory()), 1)
            self.assertEqual(len(fixture.calls), 4)

    def test_missing_peptide_is_reported_without_publishing(self):
        fixture = Fixture(self.root, tar_bytes(member=f"{ASSEMBLY}/different.pep.fasta"))
        with patch("bonemeal_core.bonndata.write_download", side_effect=fixture.download):
            provider = BonndataProvider(self.cache)
            entries = [item.proteome for item in provider.inventory().values()]
            plan = provider.plan(entries)
            with self.assertRaisesRegex(ValueError, "does not contain peptide"):
                provider.materialize(plan, 1)
            self.assertFalse(plan[0].path.exists())

    def test_missing_archive_member_and_wrong_checksum(self):
        fixture = Fixture(self.root)
        with patch("bonemeal_core.bonndata.write_download", side_effect=fixture.download):
            provider = BonndataProvider(self.cache)
            entries = [item.proteome for item in provider.inventory().values()]
            plan = provider.plan(entries)
            bundle(fixture.archive, "different.tar.gz", tar_bytes())
            with self.assertRaisesRegex(ValueError, "Unexpected ZIP member"):
                provider.materialize(plan, 1)
            archive = tar_bytes()
            bundle(fixture.archive, f"data/{ARCHIVE}", b"x" * len(archive))
            with self.assertRaisesRegex(ValueError, "MD5 mismatch"):
                provider.materialize(plan, 1)
            self.assertFalse(plan[0].path.exists())

    def test_unsafe_peptide_symlink_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "Unsafe peptide member"):
            extract_peptides(BytesIO(tar_bytes(kind=tarfile.SYMTYPE)), ASSEMBLY, PEP,
                             md5(BytesIO(FASTA)), self.root / PEP)
        self.assertFalse((self.root / PEP).exists())

    def test_unknown_species_and_empty_match(self):
        fixture = Fixture(self.root)
        with patch("bonemeal_core.bonndata.write_download", side_effect=fixture.download):
            entries = list(BonndataProvider(self.cache).inventory().values())
        selectors = Namespace(taxonomy=None, species=["Unknown"], genus=[], family=[], order=[],
                              assembly=[], species_list=None, assembly_list=None,
                              min_busco=None, assembly_policy="all")
        with self.assertRaisesRegex(ValueError, "Unknown or unavailable species"):
            filter_bogaplant([item.proteome for item in entries], selectors)
        selectors.species = []
        selectors.min_busco = 70
        with self.assertRaisesRegex(ValueError, "No BoGAPlant proteomes match"):
            filter_bogaplant([item.proteome for item in entries], selectors)
        self.assertEqual(len(fixture.calls), 2)


class TransferTests(unittest.TestCase):
    def test_short_transfer_retries_from_start(self):
        first, second = BytesIO(b"part"), BytesIO(b"complete")
        first.headers = second.headers = {"Content-Length": "8"}
        with tempfile.TemporaryDirectory() as name:
            path = Path(name) / "download"
            with patch("bonemeal_core.bonndata.urlopen", side_effect=[first, second]) as network, \
                    patch("bonemeal_core.bonndata.sleep") as wait:
                self.assertEqual(write_download("https://bonndata.example/file", path, MIB), 8)
            self.assertEqual(path.read_bytes(), b"complete")
            self.assertEqual(network.call_count, 2)
            wait.assert_called_once_with(1)

    def test_rate_limit_respects_retry_after_and_stops(self):
        url = "https://bonndata.example/file"
        errors = [HTTPError(url, 429, "Too Many Requests", {"Retry-After": "10"}, None) for _ in range(3)]
        with tempfile.TemporaryDirectory() as name:
            with patch("bonemeal_core.bonndata.urlopen", side_effect=errors) as network, \
                    patch("bonemeal_core.bonndata.sleep") as wait:
                with self.assertRaisesRegex(ValueError, "HTTP 429"):
                    write_download(url, Path(name) / "download", MIB)
            self.assertEqual(network.call_count, 3)
            self.assertEqual([call.args for call in wait.call_args_list], [(10,), (10,)])

    def test_network_failure_stops_and_missing_files_are_not_retried(self):
        url = "https://bonndata.example/file"
        with tempfile.TemporaryDirectory() as name:
            path = Path(name) / "download"
            with patch("bonemeal_core.bonndata.urlopen", side_effect=URLError("unavailable")) as network, \
                    patch("bonemeal_core.bonndata.sleep"):
                with self.assertRaisesRegex(ValueError, "after 3 attempts"):
                    write_download(url, path, MIB)
                self.assertEqual(network.call_count, 3)
            with patch("bonemeal_core.bonndata.urlopen",
                       side_effect=HTTPError(url, 404, "Not Found", {}, None)) as network:
                with self.assertRaisesRegex(ValueError, "HTTP 404"):
                    write_download(url, path, MIB)
                network.assert_called_once()

    def test_chunked_transfer_has_a_size_limit(self):
        response = BytesIO(b"12345")
        response.headers = {}
        with tempfile.TemporaryDirectory() as name, \
                patch("bonemeal_core.bonndata.urlopen", return_value=response):
            with self.assertRaisesRegex(ValueError, "exceeds 4 bytes"):
                write_download("https://bonndata.example/file", Path(name) / "download", 4)


@unittest.skipUnless(os.environ.get("BONEMEAL_LIVE_BONNDATA") == "1", "opt-in bonndata network test")
class LiveTests(unittest.TestCase):
    def test_genlisea_archive(self):
        with tempfile.TemporaryDirectory() as name:
            cache = Path(name)
            provider = BonndataProvider(cache)
            item = provider.inventory()[PEP]
            preview = provider.plan([item.proteome])
            self.assertEqual(preview[0].source, "download")
            self.assertLessEqual(preview[0].download_bytes, 29 * MIB)
            materialized = provider.materialize(preview, 29)[0]
            with materialized.path.open("rb") as source:
                self.assertEqual(md5(source), "a56d37d48fec9040edec09ab4876ad47")
            repeat = BonndataProvider(cache)
            self.assertEqual(repeat.plan([repeat.inventory()[PEP].proteome])[0].source, "cache")
            repeat.materialize(repeat.plan([repeat.inventory()[PEP].proteome]), 0)
            self.assertEqual(repeat.bytes_received, 0)
