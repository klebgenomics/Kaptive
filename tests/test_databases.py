r"""Generic database validation: single-pass self-consistency + LOLO and curated `test.tsv`."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import pytest

from kaptive.db.core import Database
from kaptive.serotyping.core import Serotyper
from tests.curated import CuratedTestLoader, NcbiGenomeCache, SerotypeExpectation
from tests.toolkit import (
    LocusCrossValidator,
    LocusInjector,
    MaskedSerotyper,
)


@pytest.mark.integration
class TestDatabases:
    r"""Validate registered Kaptive databases via LOLO cross-validation and curated `test.tsv` genomes."""

    def test_lolo_cross_validation(
        self,
        db_keyword: str,
        pytestconfig: pytest.Config,
        db_loader: Callable[[str], Database],
        local_db_sources: dict[str, tuple[Path, Path]],
    ) -> None:
        r"""Single-pass self-consistency and Leave-One-Locus-Out (LOLO) cross-validation."""
        db = db_loader(db_keyword)
        serotyper = MaskedSerotyper(db, threads=1)

        all_loci = bool(pytestconfig.getoption("--all-loci"))
        strict_lolo = bool(pytestconfig.getoption("--strict-lolo"))
        n_sample = None if all_loci else int(pytestconfig.getoption("--loci-per-db"))
        sampled_indices = LocusInjector.sample_loci(db, n=n_sample)
        assert len(sampled_indices) > 0

        local_toml = local_db_sources[db_keyword][1] if db_keyword in local_db_sources else None
        allowlist = CuratedTestLoader.load_lolo_allowlist(
            db_keyword,
            db_toml=local_toml,
            include_remote=(local_toml is None),
        )
        validator = LocusCrossValidator(allowlist=allowlist, strict=strict_lolo, seed=2000)
        validator.validate(db, serotyper, locus_indices=sampled_indices)

    def test_curated_tsv_expectation(
        self,
        curated_case: SerotypeExpectation,
        genome_cache: NcbiGenomeCache,
        db_loader: Callable[[str], Database],
    ) -> None:
        r"""Decentralized curator `test.tsv` regression expectations."""
        db = db_loader(curated_case.database)
        serotyper = Serotyper(db)
        assembly = genome_cache.resolve(curated_case)
        result = serotyper(assembly)
        curated_case.verify(result)
