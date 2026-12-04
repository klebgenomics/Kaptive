r"""Pytest configuration, Hypothesis profiles, xdist/Numba thread pinning, and CLI flags."""

from __future__ import annotations

import os
from collections.abc import Callable
from pathlib import Path

if "PYTEST_XDIST_WORKER" in os.environ:
    os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import pytest
from hypothesis import HealthCheck, settings

from kaptive.db.core import Database
from kaptive.db.manager import DatabaseManager
from tests.curated import CuratedTestLoader, NcbiGenomeCache

KNOWN_KEYWORDS: tuple[str, ...] = tuple(DatabaseManager._KNOWN.keys())

settings.register_profile(
    "dev",
    max_examples=25,
    deadline=None,
    suppress_health_check=[HealthCheck.too_slow],
)
settings.register_profile(
    "ci",
    max_examples=150,
    deadline=None,
    suppress_health_check=[HealthCheck.too_slow],
)
settings.load_profile(os.environ.get("HYPOTHESIS_PROFILE", "ci" if os.environ.get("CI") else "dev"))


def pytest_addoption(parser: pytest.Parser) -> None:
    r"""Register Kaptive database & integration testing CLI options."""
    group = parser.getgroup("kaptive", "Kaptive decentralized database and simulation options")
    group.addoption(
        "--integration",
        action="store_true",
        default=False,
        help="Run integration tests across installed/remote databases and curated test.tsv genomes.",
    )
    group.addoption(
        "--all-loci",
        action="store_true",
        default=False,
        help="Run LOLO cross-validation across 100%% of loci in every database.",
    )
    group.addoption(
        "--loci-per-db",
        type=int,
        default=3,
        help="Number of stratified loci to sample per database when --all-loci is not set (default: 3).",
    )
    group.addoption(
        "--db-repo",
        action="append",
        default=[],
        metavar="DIR",
        help="Local clone path of a database repository containing .gbk/.toml and optional tests/test.tsv.",
    )
    group.addoption(
        "--test-tsv",
        action="append",
        default=[],
        metavar="FILE",
        help="Explicit path to a curated test.tsv expectation table.",
    )
    group.addoption(
        "--strict-lolo",
        action="store_true",
        default=False,
        help="Fail LOLO validation on allelic/truncation-variant ('!') locus overlaps and truncated reference CDSs.",
    )


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    r"""Skip `@pytest.mark.integration` tests unless `--integration` is passed."""
    if config.getoption("--integration"):
        return
    skip_marker = pytest.mark.skip(reason="Pass --integration to run database & curated assembly tests.")
    for item in items:
        if "integration" in item.keywords:
            item.add_marker(skip_marker)


def pytest_sessionfinish(session: pytest.Session, exitstatus: int) -> None:
    r"""Treat `NO_TESTS_COLLECTED` (`exit code 5`, e.g. under `--testmon` on untouched files) as `OK`."""
    if exitstatus == pytest.ExitCode.NO_TESTS_COLLECTED:
        session.exitstatus = pytest.ExitCode.OK


def pytest_generate_tests(metafunc: pytest.Metafunc) -> None:
    r"""Dynamically parametrize `db_keyword` and `curated_case` from `--test-tsv`, `--db-repo`, and remote repos."""
    tsv_paths = tuple(Path(p).expanduser().resolve() for p in metafunc.config.getoption("--test-tsv"))
    repo_paths = tuple(Path(p).expanduser().resolve() for p in metafunc.config.getoption("--db-repo"))
    has_explicit_local = bool(tsv_paths or repo_paths)

    if "db_keyword" in metafunc.fixturenames:
        if repo_paths:
            local_dbs = CuratedTestLoader.discover_local_databases(repo_paths)
            target_keywords = tuple(local_dbs.keys())
        elif tsv_paths:
            target_keywords = ()
        else:
            target_keywords = KNOWN_KEYWORDS
        db_params = [pytest.param(k, id=k, marks=pytest.mark.xdist_group(k)) for k in target_keywords]
        metafunc.parametrize("db_keyword", db_params)

    if "curated_case" in metafunc.fixturenames:
        run_integration = bool(metafunc.config.getoption("--integration"))
        cases = CuratedTestLoader.discover_all(
            tsv_files=tsv_paths,
            db_repos=repo_paths,
            include_remote=(run_integration and not has_explicit_local),
        )
        case_params = [
            pytest.param(case, id=case.test_id, marks=pytest.mark.xdist_group(case.database)) for case in cases
        ]
        metafunc.parametrize("curated_case", case_params)


@pytest.fixture(scope="session")
def local_db_sources(pytestconfig: pytest.Config) -> dict[str, tuple[Path, Path]]:
    r"""Session-scoped mapping from database keyword to `(gbk_path, toml_path)` discovered in `--db-repo`."""
    repo_paths = tuple(Path(p).expanduser().resolve() for p in pytestconfig.getoption("--db-repo"))
    return CuratedTestLoader.discover_local_databases(repo_paths)


@pytest.fixture(scope="session")
def db_loader(local_db_sources: dict[str, tuple[Path, Path]]) -> Callable[[str], Database]:
    r"""Session-cached database loader compiling local `--db-repo` `.gbk` sources when present."""
    compiled_cache: dict[str, Database] = {}

    def _load(keyword: str) -> Database:
        if (cached := compiled_cache.get(keyword)) is not None:
            return cached
        if (paths := local_db_sources.get(keyword)) is not None:
            db = Database.load(paths[0])
        else:
            db = DatabaseManager.get(keyword)
        compiled_cache[keyword] = db
        return db

    return _load


@pytest.fixture(scope="session")
def genome_cache() -> NcbiGenomeCache:
    r"""Session-scoped `NcbiGenomeCache` instance for resolving NCBI accessions and local FASTAs."""
    return NcbiGenomeCache()
