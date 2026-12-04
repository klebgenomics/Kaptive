r"""Class-first decentralized `test.tsv` (`KaptiveRow`) & `[lolo_allowlist]` loader and NCBI FASTA cache."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
import re
import tomllib
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, fields, replace
from pathlib import Path
from typing import Any, ClassVar, final

from kaptive.core.genome import GenomeAssembly
from kaptive.db.manager import DatabaseManager
from kaptive.serotyping.io import KaptiveRow
from kaptive.serotyping.models import SerotypingResult


@dataclass(frozen=True, slots=True)
class SerotypeExpectation:
    r"""Immutable curated `test.tsv` expectation wrapping a 22-column `KaptiveRow`."""

    source: str
    base_dir: Path | None
    remote_base_url: str | None
    database: str
    expected: KaptiveRow
    sha256: str | None = None
    notes: str = ""

    @property
    def assembly(self) -> str:
        r"""Decoded `Assembly` identifier from `self.expected`."""
        return self.expected.Assembly.decode("utf-8")

    @property
    def test_id(self) -> str:
        r"""Concise pytest node ID for parameterized test reporting."""
        locus = self.expected.Best_match_locus.decode("utf-8") or "None"
        return f"{self.database}-{self.assembly}-{locus}"

    @classmethod
    def from_row(
        cls,
        row: Mapping[str, str | None],
        *,
        source: str,
        base_dir: Path | None = None,
        remote_base_url: str | None = None,
        db_name_map: Mapping[str, str] | None = None,
    ) -> SerotypeExpectation:
        r"""Construct an immutable `SerotypeExpectation` from a `KaptiveRow`-formatted `csv.DictReader` row."""
        expected = KaptiveRow.from_dict(row)
        raw_db_name = expected.Database_name.decode("utf-8").strip()
        resolved_db = db_name_map.get(raw_db_name, raw_db_name) if db_name_map is not None else raw_db_name

        sha_s = (row.get("sha256") or row.get("SHA256") or "").strip()
        notes_s = (row.get("Notes") or row.get("notes") or "").strip()

        return cls(
            source=source,
            base_dir=base_dir,
            remote_base_url=remote_base_url,
            database=resolved_db,
            expected=expected,
            sha256=sha_s.lower() if sha_s else None,
            notes=notes_s,
        )

    def _format_mismatch(self, actual: KaptiveRow) -> str:
        r"""Format a concise field-by-field diff message when `actual != self.expected`."""
        diffs: list[str] = []
        for f in fields(KaptiveRow):
            act_val: bytes = getattr(actual, f.name)
            exp_val: bytes = getattr(self.expected, f.name)
            if act_val != exp_val:
                label = f.name.replace("_details", ", details").replace("_", " ")
                diffs.append(f"  - {label}: expected {exp_val.decode('utf-8')!r}, got {act_val.decode('utf-8')!r}")
        note_suffix = f" (Notes: {self.notes})" if self.notes else ""
        return f"[{self.test_id}] KaptiveRow mismatch{note_suffix}:\n" + "\n".join(diffs)

    def verify(self, result: SerotypingResult | None) -> None:
        r"""Assert that `result` matches `self.expected` across all 20 biological/identifying `KaptiveRow` fields."""
        if self.expected.Best_match_locus.lower() in (b"", b"none") and self.expected.Match_confidence in (
            b"",
            b"Untypeable",
        ):
            assert result is None, (
                f"[{self.test_id}] Expected None result, got locus "
                f"{result.best_locus_name.decode('utf-8')!r}"
            )
            return

        assert result is not None, f"[{self.test_id}] Serotyper returned None"
        actual = replace(
            KaptiveRow.from_result(result),
            Kaptive_version=self.expected.Kaptive_version,
            Database_version=self.expected.Database_version,
        )
        assert actual == self.expected, self._format_mismatch(actual)


@dataclass(frozen=True, slots=True)
class NcbiGenomeCache:
    r"""Content-cached NCBI Datasets v2 and remote/local FASTA resolver for curated test genomes.

    Streams `GENOME_FASTA` ZIP archives from `https://api.ncbi.nlm.nih.gov/datasets/v2` via stdlib
    `urllib` + `zipfile`, caches compressed `{accession}.fna.gz` files locally under
    `~/.kaptive/genomes` (or `$KAPTIVE_CACHE_DIR/genomes`), and verifies optional SHA-256 digests.
    """

    _ACCESSION_RE: ClassVar[re.Pattern[str]] = re.compile(r"^GC[AF]_\d+\.\d+$")
    _FASTA_SUFFIXES: ClassVar[tuple[str, ...]] = (
        "",
        ".fna.gz",
        ".fasta.gz",
        ".fa.gz",
        ".fna",
        ".fasta",
        ".fa",
        ".fna.bz2",
        ".fasta.bz2",
        ".fna.xz",
        ".fasta.xz",
    )
    _REMOTE_SUFFIXES: ClassVar[tuple[str, ...]] = (".fna.gz", ".fasta.gz", ".fa.gz", ".fna", ".fasta")
    DEFAULT_BASE_URL: ClassVar[str] = "https://api.ncbi.nlm.nih.gov/datasets/v2"

    cache_dir: Path | None = None
    timeout: float = 90.0

    @property
    def resolved_cache_dir(self) -> Path:
        r"""Target cache directory for downloaded genome FASTAs."""
        if self.cache_dir is not None:
            return self.cache_dir
        return Path(os.environ.get("KAPTIVE_CACHE_DIR", Path.home() / ".kaptive")) / "genomes"

    @classmethod
    def is_ncbi_accession(cls, spec: str) -> bool:
        r"""Return `True` if `spec` is a versioned RefSeq/GenBank assembly accession."""
        return bool(cls._ACCESSION_RE.match(spec.strip()))

    def _download_ncbi_fasta(self, accession: str) -> bytes:
        quoted = urllib.parse.quote(accession.strip())
        url = f"{self.DEFAULT_BASE_URL}/genome/accession/{quoted}/download?include_annotation_type=GENOME_FASTA"
        headers = {
            "Accept": "application/zip",
            "User-Agent": "kaptive-test-suite/3.0",
        }
        if api_key := os.environ.get("NCBI_API_KEY", "").strip():
            headers["api-key"] = api_key

        req = urllib.request.Request(url, headers=headers)
        with urllib.request.urlopen(req, timeout=self.timeout) as resp:
            zip_bytes = resp.read()

        if not zip_bytes.startswith(b"PK"):
            snippet = zip_bytes[:200].decode("utf-8", errors="replace")
            raise RuntimeError(
                f"NCBI Datasets returned non-ZIP payload for {accession!r} "
                f"(verify accession version exists): {snippet}"
            )

        with zipfile.ZipFile(io.BytesIO(zip_bytes)) as zf:
            fna_chunks = [
                zf.read(info.filename)
                for info in zf.infolist()
                if not info.is_dir() and info.filename.lower().endswith((".fna", ".fa", ".fasta"))
            ]
        if not fna_chunks:
            raise RuntimeError(f"No FASTA payload found inside NCBI Datasets archive for {accession!r}")
        return b"\n".join(fna_chunks)

    @staticmethod
    def _verify_sha256(raw_bytes: bytes, expected_hex: str | None, label: str) -> None:
        if expected_hex:
            digest = hashlib.sha256(raw_bytes).hexdigest().lower()
            if digest != expected_hex.lower():
                raise ValueError(f"SHA-256 mismatch for {label}: expected {expected_hex}, got {digest}")

    def resolve(self, expectation: SerotypeExpectation) -> GenomeAssembly:
        r"""Resolve `expectation.assembly` from local repo, `~/.kaptive/genomes` cache, NCBI, or remote repo."""
        spec = expectation.assembly.strip()
        cache_root = self.resolved_cache_dir

        if expectation.base_dir is not None:
            search_dirs = (
                expectation.base_dir,
                expectation.base_dir / "genomes",
                expectation.base_dir / "tests",
                expectation.base_dir / "tests" / "genomes",
            )
            for search_dir in search_dirs:
                for sfx in self._FASTA_SUFFIXES:
                    candidate = search_dir / f"{spec}{sfx}"
                    if candidate.is_file() and GenomeAssembly._SEQUENCE_FILE_REGEX.search(candidate.name):
                        if expectation.sha256:
                            self._verify_sha256(candidate.read_bytes(), expectation.sha256, str(candidate))
                        return GenomeAssembly.from_file(candidate)

        if self.is_ncbi_accession(spec):
            cache_root.mkdir(parents=True, exist_ok=True)
            cached_gz = cache_root / f"{spec}.fna.gz"
            if cached_gz.is_file() and cached_gz.stat().st_size > 0:
                if expectation.sha256:
                    self._verify_sha256(gzip.decompress(cached_gz.read_bytes()), expectation.sha256, spec)
                return GenomeAssembly.from_file(cached_gz)

            raw_fna = self._download_ncbi_fasta(spec)
            self._verify_sha256(raw_fna, expectation.sha256, spec)
            tmp_gz = cache_root / f".{spec}.{os.getpid()}.tmp.fna.gz"
            tmp_gz.write_bytes(gzip.compress(raw_fna, compresslevel=6))
            tmp_gz.replace(cached_gz)
            return GenomeAssembly.from_file(cached_gz)

        if expectation.remote_base_url is not None:
            base_url = expectation.remote_base_url.rstrip("/")
            repo_slug = hashlib.sha1(base_url.encode("utf-8")).hexdigest()[:10]
            remote_cache_dir = cache_root / f"repo_{repo_slug}"
            remote_cache_dir.mkdir(parents=True, exist_ok=True)

            rel_candidates: list[str]
            if GenomeAssembly._SEQUENCE_FILE_REGEX.search(Path(spec).name):
                clean_spec = spec.lstrip("/")
                rel_candidates = [clean_spec, f"genomes/{clean_spec}"]
            else:
                rel_candidates = []
                for sfx in self._REMOTE_SUFFIXES:
                    rel_candidates.append(f"genomes/{spec}{sfx}")
                    rel_candidates.append(f"{spec}{sfx}")

            for rel_path in rel_candidates:
                safe_name = Path(rel_path).name
                cached_remote = remote_cache_dir / safe_name
                if cached_remote.is_file() and cached_remote.stat().st_size > 0:
                    if expectation.sha256:
                        self._verify_sha256(cached_remote.read_bytes(), expectation.sha256, str(cached_remote))
                    return GenomeAssembly.from_file(cached_remote)

            for rel_path in rel_candidates:
                url = f"{base_url}/{rel_path}"
                try:
                    with urllib.request.urlopen(url, timeout=self.timeout) as resp:
                        payload = resp.read()
                except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError):
                    continue
                self._verify_sha256(payload, expectation.sha256, url)
                safe_name = Path(rel_path).name
                cached_remote = remote_cache_dir / safe_name
                tmp_remote = remote_cache_dir / f".{safe_name}.{os.getpid()}.tmp"
                tmp_remote.write_bytes(payload)
                tmp_remote.replace(cached_remote)
                return GenomeAssembly.from_file(cached_remote)

        raise FileNotFoundError(f"Could not resolve assembly {spec!r} declared in {expectation.source}")


@final
class CuratedTestLoader:
    r"""Discovers `test.tsv` tables, local `--db-repo` sources, and `[lolo_allowlist]` rules."""

    REMOTE_CANDIDATES: ClassVar[tuple[str, ...]] = ("tests/test.tsv", "test.tsv")
    REMOTE_BRANCHES: ClassVar[tuple[str, ...]] = ("main", "master")

    def __new__(cls) -> CuratedTestLoader:
        raise TypeError("CuratedTestLoader is a static namespace and cannot be instantiated.")

    @classmethod
    def discover_local_databases(cls, db_repos: Iterable[Path]) -> dict[str, tuple[Path, Path]]:
        r"""Scan `--db-repo` directories for `<Database>.toml` + `.gbk` pairs keyed by database `keyword`."""
        discovered: dict[str, tuple[Path, Path]] = {}
        for repo_dir in db_repos:
            if not repo_dir.is_dir():
                continue
            for toml_path in sorted(repo_dir.glob("*.toml")):
                try:
                    doc = tomllib.loads(toml_path.read_text(encoding="utf-8"))
                except (OSError, tomllib.TOMLDecodeError):
                    continue
                kwd = doc.get("keyword")
                gbk_rel = doc.get("genbank")
                if isinstance(kwd, str) and isinstance(gbk_rel, str):
                    gbk_path = repo_dir / gbk_rel
                    if gbk_path.is_file():
                        discovered[kwd] = (gbk_path, toml_path)
        return discovered

    @classmethod
    def build_db_name_map(cls, local_dbs: Mapping[str, tuple[Path, Path]] | None = None) -> dict[str, str]:
        r"""Build a lookup mapping `Database name` (and `keyword`) strings to canonical database keywords."""
        mapping: dict[str, str] = {}
        for kwd, (_owner, _repo, base_name) in DatabaseManager._KNOWN.items():
            mapping[kwd] = kwd
            mapping[base_name] = kwd
            sidecar = DatabaseManager._DB_DIR / f"{kwd}.json"
            if sidecar.is_file():
                try:
                    meta = json.loads(sidecar.read_text(encoding="utf-8"))
                    if isinstance(meta_name := meta.get("name"), str):
                        mapping[meta_name] = kwd
                except (OSError, ValueError):
                    pass

        if local_dbs:
            for kwd, (gbk_path, toml_path) in local_dbs.items():
                mapping[kwd] = kwd
                mapping[gbk_path.stem] = kwd
                try:
                    doc = tomllib.loads(toml_path.read_text(encoding="utf-8"))
                    if isinstance(doc_name := doc.get("name"), str):
                        mapping[doc_name] = kwd
                except (OSError, tomllib.TOMLDecodeError):
                    pass
        return mapping

    @classmethod
    def parse_tsv_text(
        cls,
        text: str,
        *,
        source: str,
        base_dir: Path | None = None,
        remote_base_url: str | None = None,
        db_name_map: Mapping[str, str] | None = None,
    ) -> tuple[SerotypeExpectation, ...]:
        r"""Parse `KaptiveRow`-formatted TSV content into an immutable tuple of `SerotypeExpectation` records."""
        lines = [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
        if not lines:
            return ()
        resolved_map = db_name_map if db_name_map is not None else cls.build_db_name_map()
        reader = csv.DictReader(lines, delimiter="\t")
        return tuple(
            SerotypeExpectation.from_row(
                row,
                source=source,
                base_dir=base_dir,
                remote_base_url=remote_base_url,
                db_name_map=resolved_map,
            )
            for row in reader
        )

    @classmethod
    def load_file(
        cls,
        path: Path,
        *,
        db_name_map: Mapping[str, str] | None = None,
    ) -> tuple[SerotypeExpectation, ...]:
        r"""Load `SerotypeExpectation` rows from a local `test.tsv` file."""
        if not path.is_file():
            return ()
        return cls.parse_tsv_text(
            path.read_text(encoding="utf-8"),
            source=str(path),
            base_dir=path.parent,
            db_name_map=db_name_map,
        )

    @classmethod
    def load_remote_known_repos(
        cls,
        *,
        db_name_map: Mapping[str, str] | None = None,
        timeout: float = 15.0,
    ) -> tuple[SerotypeExpectation, ...]:
        r"""Probe unique `(owner, repo)` pairs in `DatabaseManager._KNOWN` for `tests/test.tsv` or `test.tsv`."""
        seen_repos: set[tuple[str, str]] = set()
        cases: list[SerotypeExpectation] = []
        resolved_map = db_name_map if db_name_map is not None else cls.build_db_name_map()
        for owner, repo, _ in DatabaseManager._KNOWN.values():
            if (owner, repo) in seen_repos:
                continue
            seen_repos.add((owner, repo))
            found_for_repo = False
            for branch in cls.REMOTE_BRANCHES:
                repo_root = f"https://raw.githubusercontent.com/{owner}/{repo}/{branch}"
                for rel_tsv in cls.REMOTE_CANDIDATES:
                    url = f"{repo_root}/{rel_tsv}"
                    try:
                        with urllib.request.urlopen(url, timeout=timeout) as resp:
                            text = resp.read().decode("utf-8")
                        parent_url = url.rsplit("/", 1)[0]
                        cases.extend(
                            cls.parse_tsv_text(
                                text,
                                source=url,
                                remote_base_url=parent_url,
                                db_name_map=resolved_map,
                            )
                        )
                        found_for_repo = True
                        break
                    except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError):
                        continue
                if found_for_repo:
                    break
        return tuple(cases)

    @classmethod
    def discover_all(
        cls,
        *,
        tsv_files: Iterable[Path] = (),
        db_repos: Iterable[Path] = (),
        include_remote: bool = False,
    ) -> tuple[SerotypeExpectation, ...]:
        r"""Aggregate deduplicated `SerotypeExpectation` cases across `--test-tsv`, `--db-repo`, and remote repos."""
        repo_list = tuple(db_repos)
        local_dbs = cls.discover_local_databases(repo_list)
        name_map = cls.build_db_name_map(local_dbs)
        merged: dict[tuple[str, str], SerotypeExpectation] = {}

        if include_remote:
            for c in cls.load_remote_known_repos(db_name_map=name_map):
                merged[(c.database, c.assembly)] = c

        for repo_dir in repo_list:
            for rel in cls.REMOTE_CANDIDATES:
                candidate = repo_dir / rel
                if candidate.is_file():
                    for c in cls.load_file(candidate, db_name_map=name_map):
                        merged[(c.database, c.assembly)] = c
                    break

        for tsv_path in tsv_files:
            for c in cls.load_file(tsv_path, db_name_map=name_map):
                merged[(c.database, c.assembly)] = c

        return tuple(merged.values())

    @staticmethod
    def parse_allowlist_section(raw: Any) -> tuple[tuple[str, tuple[str, ...]], ...]:
        r"""Normalize a parsed TOML `[lolo_allowlist]` table or list into immutable nested tuples."""
        if raw is None:
            return ()
        if isinstance(raw, list):
            return tuple((str(item), ("*",)) for item in raw)
        if isinstance(raw, Mapping):
            rules: list[tuple[str, tuple[str, ...]]] = []
            for k, v in raw.items():
                targets = tuple(str(x) for x in v) if isinstance(v, list) else (str(v),)
                rules.append((str(k), targets))
            return tuple(rules)
        raise ValueError(f"Unsupported [lolo_allowlist] structure: {type(raw).__name__}")

    @classmethod
    def load_lolo_allowlist(
        cls,
        db_keyword: str,
        *,
        db_toml: Path | None = None,
        include_remote: bool = False,
        timeout: float = 15.0,
    ) -> tuple[tuple[str, tuple[str, ...]], ...]:
        r"""Load immutable `(query_pattern, allowed_patterns)` LOLO rules from `<Database>.toml`."""
        if db_toml is not None and db_toml.is_file():
            doc = tomllib.loads(db_toml.read_text(encoding="utf-8"))
            return cls.parse_allowlist_section(doc.get("lolo_allowlist"))

        if include_remote and db_keyword in DatabaseManager._KNOWN:
            owner, repo, db_base = DatabaseManager._KNOWN[db_keyword]
            for branch in cls.REMOTE_BRANCHES:
                url = f"https://raw.githubusercontent.com/{owner}/{repo}/{branch}/{db_base}.toml"
                try:
                    with urllib.request.urlopen(url, timeout=timeout) as resp:
                        doc = tomllib.loads(resp.read().decode("utf-8"))
                    return cls.parse_allowlist_section(doc.get("lolo_allowlist"))
                except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError):
                    continue

        return ()
