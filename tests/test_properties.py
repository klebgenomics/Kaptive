r"""Property-based Hypothesis tests for Kaptive `core/` SoA containers and `tests/toolkit.py`."""

from __future__ import annotations

import copy
import io
import pickle
from pathlib import Path

import numpy as np
import pytest
import rammappy
from hypothesis import given
from hypothesis import strategies as st

from kaptive.core.alignment import Alignments, CigarOp, Cigars
from kaptive.core.genome import GenomeAssembly
from kaptive.core.interval import Intervals, Strand
from kaptive.core.pairwise import PairwiseAligner
from kaptive.core.seq import SeqRecord, Sequences
from kaptive.db import Database, DatabaseManager, StaleDatabaseError
from kaptive.serotyping.core import Serotyper
from kaptive.serotyping.io import KaptiveRow
from kaptive.serotyping.models import GeneHits, GeneState, LocusPieces, SerotypingProblem, SerotypingResult
from tests.curated import CuratedTestLoader, NcbiGenomeCache, SerotypeExpectation
from tests.toolkit import LocusCrossValidator, SequenceGenerator, SequenceShredder


class TestCoreSoAProperties:
    r"""Algebraic invariants across ragged `Sequences`, `Intervals`, `Cigars`, and `PairwiseAligner`."""

    @given(
        gc=st.floats(min_value=0.0, max_value=1.0, allow_nan=False),
        lengths=st.lists(st.integers(min_value=0, max_value=2_000), min_size=1, max_size=12),
        seed=st.integers(min_value=0, max_value=2**31 - 1),
    )
    def test_sequences_slicing_rc_involution_and_fasta_roundtrip(
        self,
        gc: float,
        lengths: list[int],
        seed: int,
    ) -> None:
        batch = SequenceGenerator(gc=gc, seed=seed).generate(lengths, prefix=b"s")
        assert len(batch) == len(lengths)
        assert not batch.ids.flags.writeable
        assert batch.ids.dtype.kind == "S"
        np.testing.assert_array_equal(batch.lengths, np.array(lengths, dtype=np.int32))

        for i in range(len(batch)):
            rec = batch[i]
            assert isinstance(rec.id, bytes)
            assert not rec.seq.flags.writeable
            if batch.lengths[i] > 0:
                assert np.shares_memory(rec.seq, batch.seqs)

        # Double reverse-complement extraction is an exact involution
        n = len(batch)
        indices = np.arange(n, dtype=np.int32)
        starts = np.zeros(n, dtype=np.int32)
        ends = batch.lengths.astype(np.int32)
        neg_strands = np.full(n, -1, dtype=np.int8)

        rc_once = batch.extract(indices, starts, ends, neg_strands, new_ids=batch.ids)
        rc_twice = rc_once.extract(indices, starts, ends, neg_strands, new_ids=batch.ids)
        np.testing.assert_array_equal(rc_twice.seqs, batch.seqs)
        np.testing.assert_array_equal(rc_twice.lengths, batch.lengths)

        # Boolean mask vs integer index slicing equivalence
        mask = (np.arange(n) % 2) == 0
        int_idx = np.flatnonzero(mask)
        by_mask = batch[mask]
        by_int = batch[int_idx]
        np.testing.assert_array_equal(by_mask.ids, by_int.ids)
        np.testing.assert_array_equal(by_mask.seqs, by_int.seqs)

        # FASTA stream round-trip for non-empty sequences
        non_empty = batch[batch.lengths > 0]
        if len(non_empty) > 0:
            asm = GenomeAssembly.from_stream(io.BytesIO(non_empty.to_fasta()))
            np.testing.assert_array_equal(asm.contigs.ids, non_empty.ids)
            np.testing.assert_array_equal(asm.contigs.seqs, non_empty.seqs)

    def test_seqrecord_from_buffer_and_vectorized_extract_ids(self) -> None:
        raw = np.frombuffer(b"ACGTACGTACGT", dtype=np.uint8).copy()
        rec = SeqRecord.from_buffer(b"rec_0", raw)
        assert rec.id == b"rec_0"
        assert not rec.seq.flags.writeable
        assert np.shares_memory(rec.seq, raw)

        fwd = rec.extract(0, 4, Strand.FORWARD)
        rev = rec.extract(0, 4, Strand.REVERSE)
        assert np.shares_memory(fwd, raw)
        assert bytes(fwd) == b"ACGT"
        assert bytes(rev) == b"ACGT"
        assert not rev.flags.writeable

        batch = Sequences.from_records([rec])
        extracted = batch.extract(
            np.array([0, 0], dtype=np.int32),
            np.array([0, 4], dtype=np.int32),
            np.array([4, 12], dtype=np.int32),
            np.array([1, -1], dtype=np.int8),
        )
        np.testing.assert_array_equal(
            extracted.ids,
            np.array([b"rec_0_0_4_1", b"rec_0_4_12_-1"], dtype=np.bytes_),
        )

    @given(
        lengths=st.lists(st.integers(min_value=3, max_value=900), min_size=1, max_size=8),
        frame=st.integers(min_value=0, max_value=2),
        to_stop=st.booleans(),
        seed=st.integers(min_value=0, max_value=2**31 - 1),
    )
    def test_sequences_translate_bounds(
        self,
        lengths: list[int],
        frame: int,
        to_stop: bool,
        seed: int,
    ) -> None:
        batch = SequenceGenerator(gc=0.5, seed=seed).generate(lengths)
        frames = np.full(len(batch), frame, dtype=np.int32)
        proteins = batch.translate(frames=frames, to_stop=to_stop)
        assert len(proteins) == len(batch)
        max_codons = np.maximum(0, (batch.lengths - frame) // 3)
        if to_stop:
            assert bool(np.all((proteins.lengths >= 0) & (proteins.lengths <= max_codons)))
        else:
            np.testing.assert_array_equal(proteins.lengths, max_codons)

    @given(
        raw_coords=st.lists(
            st.tuples(
                st.integers(min_value=0, max_value=5_000),
                st.integers(min_value=1, max_value=1_000),
                st.integers(min_value=0, max_value=2),
            ),
            min_size=1,
            max_size=25,
        ),
        max_ov=st.floats(min_value=0.0, max_value=1.0, allow_nan=False),
        tolerance=st.integers(min_value=0, max_value=500),
    )
    def test_intervals_cull_overlaps_and_spatial_clustering(
        self,
        raw_coords: list[tuple[int, int, int]],
        max_ov: float,
        tolerance: int,
    ) -> None:
        starts = np.array([s for s, _, _ in raw_coords], dtype=np.int32)
        ends = np.array([s + span for s, span, _ in raw_coords], dtype=np.int32)
        groups = np.array([g for _, _, g in raw_coords], dtype=np.int32)
        strands = np.ones(len(raw_coords), dtype=np.int8)

        iv = Intervals(starts=starts, ends=ends, strands=strands)
        order = np.arange(len(iv), dtype=np.int32)
        kept_mask = iv.cull_overlaps(order=order, max_overlap_fraction=max_ov, group_by=groups)
        assert kept_mask.shape == (len(iv),)
        assert bool(np.any(kept_mask))

        # Pairwise invariant: no two kept intervals in the same group exceed max_ov
        kept_idx = np.flatnonzero(kept_mask)
        for i_pos in range(len(kept_idx)):
            i = int(kept_idx[i_pos])
            for j_pos in range(i_pos + 1, len(kept_idx)):
                j = int(kept_idx[j_pos])
                if groups[i] != groups[j]:
                    continue
                ov = min(int(ends[i]), int(ends[j])) - max(int(starts[i]), int(starts[j]))
                if ov > 0:
                    shorter = min(int(ends[i] - starts[i]), int(ends[j] - starts[j]))
                    assert (ov / shorter) <= max_ov + 1e-9

        # Spatial clustering: distinct groups never share a cluster ID
        clusters = iv.cluster_spatial(tolerance=tolerance, group_by=groups)
        for i in range(len(iv)):
            for j in range(i + 1, len(iv)):
                if groups[i] != groups[j]:
                    assert int(clusters[i]) != int(clusters[j])

    @given(
        cigar_specs=st.lists(
            st.lists(
                st.tuples(
                    st.integers(min_value=1, max_value=200),
                    st.sampled_from([int(CigarOp.M), int(CigarOp.I), int(CigarOp.D), int(CigarOp.S)]),
                ),
                min_size=1,
                max_size=10,
            ),
            min_size=1,
            max_size=10,
        )
    )
    def test_cigars_swap_sides_involution(self, cigar_specs: list[list[tuple[int, int]]]) -> None:
        arrays = [
            np.array([(length << 4) | op for length, op in ops], dtype=np.uint32)
            for ops in cigar_specs
        ]
        cigars = Cigars.from_lists(arrays)
        swapped_twice = cigars.swap_sides().swap_sides()
        np.testing.assert_array_equal(swapped_twice.data, cigars.data)
        np.testing.assert_array_equal(swapped_twice.offsets, cigars.offsets)
        np.testing.assert_array_equal(swapped_twice.lengths, cigars.lengths)

    @given(
        lengths=st.lists(st.integers(min_value=30, max_value=300), min_size=1, max_size=6),
        seed=st.integers(min_value=0, max_value=2**31 - 1),
    )
    def test_pairwise_aligner_self_identity_and_bounds(
        self,
        lengths: list[int],
        seed: int,
    ) -> None:
        nt_a = SequenceGenerator(gc=0.5, seed=seed).generate(lengths)
        nt_b = SequenceGenerator(gc=0.5, seed=seed + 1).generate(lengths)
        prot_a = nt_a.translate(to_stop=False)
        prot_b = nt_b.translate(to_stop=False)

        aligner = PairwiseAligner()
        self_alns = aligner(prot_a, prot_a)
        np.testing.assert_allclose(self_alns.pidents, 100.0)

        cross_alns = aligner(prot_a, prot_b)
        assert bool(np.all((cross_alns.pidents >= 0.0) & (cross_alns.pidents <= 100.0)))

    @given(
        aligned_len=st.integers(min_value=50, max_value=500),
        unaligned_left=st.integers(min_value=0, max_value=250),
        unaligned_right=st.integers(min_value=0, max_value=250),
        t_start=st.integers(min_value=0, max_value=1_000),
        right_margin=st.integers(min_value=0, max_value=1_000),
        strand=st.sampled_from([1, -1]),
        edge_tolerance=st.integers(min_value=0, max_value=10),
    )
    def test_alignments_is_partial_projected_overhang(
        self,
        aligned_len: int,
        unaligned_left: int,
        unaligned_right: int,
        t_start: int,
        right_margin: int,
        strand: int,
        edge_tolerance: int,
    ) -> None:
        q_len = aligned_len + unaligned_left + unaligned_right
        if strand == 1:
            q_start = unaligned_left
            q_end = unaligned_left + aligned_len
        else:
            q_start = unaligned_right
            q_end = unaligned_right + aligned_len

        t_end = t_start + aligned_len
        t_len = t_end + right_margin
        cigars = Cigars.from_lists([np.array([(aligned_len << 4) | int(CigarOp.M)], dtype=np.uint32)])

        alns = Alignments(
            q_name_ids=np.array([0], dtype=np.int32),
            q_names_dict=np.array([b"q0"], dtype=np.bytes_),
            q_lengths=np.array([q_len], dtype=np.int32),
            q_starts=np.array([q_start], dtype=np.int32),
            q_ends=np.array([q_end], dtype=np.int32),
            t_name_ids=np.array([0], dtype=np.int32),
            t_names_dict=np.array([b"t0"], dtype=np.bytes_),
            t_lengths=np.array([t_len], dtype=np.int32),
            t_starts=np.array([t_start], dtype=np.int32),
            t_ends=np.array([t_end], dtype=np.int32),
            strands=np.array([strand], dtype=np.int8),
            lengths=np.array([aligned_len], dtype=np.int32),
            matches=np.array([aligned_len], dtype=np.int32),
            mismatches=np.array([0], dtype=np.int32),
            scores=np.array([aligned_len * 2], dtype=np.int32),
            qualities=np.array([60], dtype=np.uint8),
            cigars=cigars,
            is_primary=np.array([True], dtype=bool),
            is_supplementary=np.array([False], dtype=bool),
            is_spliced=np.array([False], dtype=bool),
            divergence=np.array([0.0], dtype=np.float64),
            cs=np.array([None], dtype=object),
            md=np.array([None], dtype=object),
        )

        exp_left = (unaligned_left > 0) and ((t_start - unaligned_left) <= edge_tolerance)
        exp_right = (unaligned_right > 0) and ((t_end + unaligned_right) >= (t_len - edge_tolerance))
        assert bool(alns.is_partial_left(edge_tolerance)[0]) is exp_left
        assert bool(alns.is_partial_right(edge_tolerance)[0]) is exp_right
        assert bool(alns.is_partial(edge_tolerance)[0]) is (exp_left or exp_right)

    @given(
        seed=st.integers(min_value=0, max_value=2**31 - 1),
        flip_second=st.booleans(),
    )
    def test_alignments_from_mapping_batch_matches_iterator_builder(
        self,
        seed: int,
        flip_second: bool,
    ) -> None:
        contigs = SequenceGenerator(gc=0.5, seed=seed).generate([2_500, 2_000], prefix=b"ctg")
        asm = GenomeAssembly(id=b"asm_0", contigs=contigs)
        q1 = contigs.extract(
            np.array([0], dtype=np.int32),
            np.array([200], dtype=np.int32),
            np.array([950], dtype=np.int32),
            np.array([1], dtype=np.int8),
            new_ids=np.array([b"0"], dtype=np.bytes_),
        )
        q2 = contigs.extract(
            np.array([1], dtype=np.int32),
            np.array([150], dtype=np.int32),
            np.array([850], dtype=np.int32),
            np.array([-1 if flip_second else 1], dtype=np.int8),
            new_ids=np.array([b"1"], dtype=np.bytes_),
        )
        queries = Sequences.concat([q1, q2])
        raw_queries = [(rec.id, rec.seq) for rec in queries]

        idx = asm.get_rammappy_index(threads=1)
        aligner = rammappy.Aligner(idx, preset=None, do_cigar=True, do_cs=False, do_md=False, threads=1)
        batch = aligner.map_batch(raw_queries)

        from_batch = Alignments.from_mapping_batch(
            q_names_dict=queries.ids,
            q_lengths_by_query=queries.lengths,
            t_names_dict=asm.contigs.ids,
            batch=batch,
        )
        from_iters = Alignments.from_mapping_iterators(
            [(bytes(qid), int(qlen)) for qid, qlen in zip(queries.ids, queries.lengths)],
            batch,
        )

        assert len(from_batch) == len(from_iters) >= 2
        np.testing.assert_array_equal(from_batch.q_names, from_iters.q_names)
        np.testing.assert_array_equal(from_batch.t_names, from_iters.t_names)
        np.testing.assert_array_equal(from_batch.q_starts, from_iters.q_starts)
        np.testing.assert_array_equal(from_batch.q_ends, from_iters.q_ends)
        np.testing.assert_array_equal(from_batch.t_starts, from_iters.t_starts)
        np.testing.assert_array_equal(from_batch.t_ends, from_iters.t_ends)
        np.testing.assert_array_equal(from_batch.strands, from_iters.strands)
        np.testing.assert_array_equal(from_batch.scores, from_iters.scores)
        np.testing.assert_array_equal(from_batch.cigars.data, from_iters.cigars.data)
        np.testing.assert_array_equal(from_batch.cigars.offsets, from_iters.cigars.offsets)
        np.testing.assert_array_equal(from_batch.cigars.lengths, from_iters.cigars.lengths)


class TestToolkitProperties:
    r"""Property-based invariants for `SequenceGenerator`, `SequenceShredder`, and `CuratedTestLoader`."""

    @given(
        gc=st.floats(min_value=0.0, max_value=1.0, allow_nan=False),
        length=st.integers(min_value=4_000, max_value=15_000),
        seed=st.integers(min_value=0, max_value=2**31 - 1),
    )
    def test_sequence_generator_gc_concentration_and_read_only(
        self,
        gc: float,
        length: int,
        seed: int,
    ) -> None:
        gen = SequenceGenerator(gc=gc, seed=seed)
        b1 = gen.generate(length)
        b2 = gen.generate(length)

        assert not b1.ids.flags.writeable
        assert not b1.seqs.flags.writeable
        assert not b1.offsets.flags.writeable
        assert not b1.lengths.flags.writeable
        np.testing.assert_array_equal(b1.seqs, b2.seqs)

        valid_ascii = np.isin(b1.seqs, np.array([65, 67, 71, 84], dtype=np.uint8))
        assert bool(np.all(valid_ascii))

        observed_gc = float(np.mean((b1.seqs == 67) | (b1.seqs == 71)))
        assert observed_gc == pytest.approx(gc, abs=0.04)

    @given(
        lengths=st.lists(st.integers(min_value=0, max_value=6_000), min_size=0, max_size=8),
        n_fragments=st.integers(min_value=1, max_value=10),
        gap_len=st.integers(min_value=0, max_value=250),
        flip_prob=st.floats(min_value=0.0, max_value=1.0, allow_nan=False),
        snp_rate=st.floats(min_value=0.0, max_value=0.5, allow_nan=False),
        indel_rate=st.floats(min_value=0.0, max_value=0.2, allow_nan=False),
        seed=st.integers(min_value=0, max_value=2**31 - 1),
    )
    def test_sequence_shredder_arbitrary_parameters_never_corrupt_soa(
        self,
        lengths: list[int],
        n_fragments: int,
        gap_len: int,
        flip_prob: float,
        snp_rate: float,
        indel_rate: float,
        seed: int,
    ) -> None:
        parent = SequenceGenerator(gc=0.5, seed=seed).generate(lengths)
        shredder = SequenceShredder(
            n_fragments=n_fragments,
            gap_len=gap_len,
            flip_strand_prob=flip_prob,
            snp_rate=snp_rate,
            indel_rate=indel_rate,
            seed=seed + 7,
        )
        out = shredder.shred(parent)
        if len(out) > 0:
            assert not out.seqs.flags.writeable
            assert int(np.sum(out.lengths)) == len(out.seqs)
            assert bool(np.all(out.lengths > 0))
            valid_ascii = np.isin(out.seqs, np.array([65, 67, 71, 84], dtype=np.uint8))
            assert bool(np.all(valid_ascii))
            if gap_len == 0 and indel_rate == 0.0:
                assert int(np.sum(out.lengths)) == int(np.sum(parent.lengths))

    @given(flag_bits=st.integers(min_value=0, max_value=31))
    def test_problem_symbol_bijection(self, flag_bits: int) -> None:
        flags = SerotypingProblem(flag_bits)
        symbols = flags.to_symbols().decode("ascii")
        parsed = SerotypeExpectation.parse_problems(symbols or "none")
        assert parsed == flags

    def test_curated_tsv_and_allowlist_parsing(self, tmp_path: Path) -> None:
        tsv = (
            "# Regression table\n"
            "genome\tdatabase\tlocus\tphenotype\ttypeable\tproblems\tmissing_genes\tmin_coverage\n"
            "GCF_000000001.1\tdb_0\tlocus_0\ttype_0\ttrue\tnone\tnone\t98.5\n"
            "sample.fna.gz\tdb_0\tlocus_1\ttype_1\tfalse\t?!\tgene_04\t85.0\n"
        )
        cases = CuratedTestLoader.parse_tsv_text(tsv, source="inline")
        assert len(cases) == 2
        assert NcbiGenomeCache.is_ncbi_accession(cases[0].genome) is True
        assert NcbiGenomeCache.is_ncbi_accession(cases[1].genome) is False
        assert cases[0].missing_genes == ()
        assert cases[1].problems == SerotypeExpectation.parse_problems("FRAGMENTED|TRUNCATED_GENES")
        assert cases[1].missing_genes == ("gene_04",)

        toml_file = tmp_path / "db.toml"
        toml_file.write_text('[lolo_allowlist]\n"sub_*" = ["sub_*"]\n', encoding="utf-8")
        rules = CuratedTestLoader.load_lolo_allowlist("db_0", db_toml=toml_file)
        validator = LocusCrossValidator(allowlist=rules)
        assert validator.is_allowed_cross_hit("sub_1", "sub_2") is True
        assert validator.is_allowed_cross_hit("sub_1", "other_1") is False


class TestDatabaseCompilationAndSchemaProperties:
    r"""Unit & schema invariants for `Database.from_genbank`, `StaleDatabaseError`, and `DatabaseManager`."""

    def test_genbank_unnamed_cds_omits_trailing_underscore_and_schema_rebuild(
        self,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        seq_180 = "atg" + ("gct" * 28) + "taa" + "atg" + ("ttc" * 28) + "tag"
        seq_90 = "atg" + ("cgt" * 28) + "tga"
        gbk_text = (
            "LOCUS       REC0                     180 bp    DNA     linear   BCT 01-JAN-2026\n"
            "FEATURES             Location/Qualifiers\n"
            "     source          1..180\n"
            '                     /note="locus: loc_0"\n'
            '                     /note="type: type_0"\n'
            "     CDS             1..90\n"
            '                     /gene="gA"\n'
            '                     /product="enzyme_a"\n'
            "     CDS             91..180\n"
            '                     /product="enzyme_b"\n'
            "ORIGIN\n"
            f"        1 {seq_180[:60]}\n"
            f"       61 {seq_180[60:120]}\n"
            f"      121 {seq_180[120:180]}\n"
            "//\n"
            "LOCUS       REC1                      90 bp    DNA     linear   BCT 01-JAN-2026\n"
            "FEATURES             Location/Qualifiers\n"
            "     source          1..90\n"
            '                     /note="Extra genes: extra_0"\n'
            "     CDS             1..90\n"
            '                     /gene="gX"\n'
            '                     /product="enzyme_x"\n'
            "ORIGIN\n"
            f"        1 {seq_90[:60]}\n"
            f"       61 {seq_90[60:90]}\n"
            "//\n"
        )
        toml_text = (
            'name = "Synthetic DB 0"\n'
            'keyword = "db_0"\n'
            'genbank = "db_0.gbk"\n'
            'organism = "org_0"\n'
            "taxon = 1\n"
            'antigen = "ag_0"\n'
            'pathway = "pw_0"\n'
            'version = "1.0.0"\n'
            "id_threshold = 80.0\n"
            'doi = ["10.0000/0"]\n'
            'owner = "owner_0"\n'
            'repo = "repo_0"\n'
            'branch = "main"\n'
            '[contact]\nCurator = "curator@example.org"\n'
        )
        gbk_path = tmp_path / "db_0.gbk"
        toml_path = tmp_path / "db_0.toml"
        gbk_path.write_text(gbk_text, encoding="utf-8")
        toml_path.write_text(toml_text, encoding="utf-8")

        db = Database.from_genbank(gbk_path)
        assert db.schema_version == Database.SCHEMA_VERSION == 2
        assert not db.loci.ids.flags.writeable
        assert not db.genes.ids.flags.writeable
        assert not db.serotypes.flags.writeable
        assert not db.cluster_keys.flags.writeable
        assert not db.description_keys.flags.writeable

        np.testing.assert_array_equal(db.loci.ids, np.array([b"loc_0", b"extra_0"], dtype=np.bytes_))
        np.testing.assert_array_equal(
            db.genes.ids,
            np.array([b"loc_0_01_gA", b"loc_0_02", b"gX"], dtype=np.bytes_),
        )

        locus_data = db.get_locus_data("loc_0")
        assert locus_data.name == b"loc_0"
        np.testing.assert_array_equal(locus_data.proteins.ids, np.array([b"loc_0_01_gA", b"loc_0_02"], dtype=np.bytes_))

        cache_dir = tmp_path / "cache"
        cache_dir.mkdir()
        monkeypatch.setattr(DatabaseManager, "_DB_DIR", cache_dir)
        DatabaseManager.save(db)

        loaded = DatabaseManager.get("db_0")
        assert loaded.schema_version == Database.SCHEMA_VERSION

        # Corrupt schema_version to v1 and verify StaleDatabaseError + DatabaseManager.get auto-rebuild
        stale_db = copy.copy(db)
        object.__setattr__(stale_db, "schema_version", 1)
        pkl_path = cache_dir / "db_0.pkl"
        pkl_path.write_bytes(pickle.dumps(stale_db, protocol=pickle.HIGHEST_PROTOCOL))

        with pytest.raises(StaleDatabaseError):
            Database.from_pickle(pkl_path)

        monkeypatch.setattr(
            DatabaseManager,
            "_fetch_files",
            classmethod(lambda cls, *a, **kw: ("db_0", gbk_path.read_bytes(), toml_path.read_bytes())),
        )
        with pytest.warns(UserWarning, match="outdated Kaptive binary schema"):
            rebuilt = DatabaseManager.get("db_0")
        assert rebuilt.schema_version == Database.SCHEMA_VERSION
        np.testing.assert_array_equal(
            rebuilt.genes.ids,
            np.array([b"loc_0_01_gA", b"loc_0_02", b"gX"], dtype=np.bytes_),
        )

    @staticmethod
    def _make_orf(seed: int, n_codons: int) -> bytes:
        r"""Generate a deterministic stop-free internal coding sequence with ATG...TAA."""
        rng = np.random.default_rng(seed)
        sense_codons = [
            b"GCT", b"GCC", b"GCA", b"GCG", b"CGT", b"CGC", b"AAC", b"GAC",
            b"TGC", b"CAG", b"GAA", b"GGT", b"CAC", b"ATC", b"CTG", b"AAA",
            b"TTC", b"CCG", b"TCC", b"ACC", b"TGG", b"TAC", b"GTT", b"GTG",
        ]
        picks = rng.integers(0, len(sense_codons), size=max(1, n_codons - 2))
        return b"ATG" + b"".join(sense_codons[int(i)] for i in picks) + b"TAA"

    @staticmethod
    def _format_gbk_origin(seq: bytes) -> str:
        text = seq.decode("ascii").lower()
        lines = []
        for pos in range(0, len(text), 60):
            chunk = text[pos : pos + 60]
            groups = " ".join(chunk[i : i + 10] for i in range(0, len(chunk), 10))
            lines.append(f"{pos + 1:9d} {groups}")
        return "\n".join(lines)

    def test_seeding_solver_dedup_operon_overlap_and_nested_superset_discrimination(
        self,
        tmp_path: Path,
    ) -> None:
        # g1 [1..900] and g2 [722..1471] overlap by 179 bp (23.9% > 10%) in +1 reading frame:
        # 720..900 in g1 is "CAT" + "GCT"*58 + "TAA" (stop-free until 897..900="TAA");
        # 721..901 in g2 is "ATG" + "CTG"*58 + "AAC" (stop-free in +1 frame!).
        g1_prefix = self._make_orf(101, 241)[:-3]  # 720 bp
        overlap_180 = b"CAT" + (b"GCT" * 58) + b"TAA"  # 180 bp
        g2_after_900 = b"C" + self._make_orf(107, 191)[3:]  # 571 bp -> g2 is [721..1471] (750 bp)
        g3 = self._make_orf(104, 300)  # 900 bp
        g_extra = self._make_orf(105, 400)  # 1,200 bp
        intergenic = b"AATTCCGG" * 4  # 32 bp

        loc_a_bytes = g1_prefix + overlap_180 + g2_after_900 + intergenic + g3  # 2,403 bp
        loc_b_bytes = g1_prefix + overlap_180 + g2_after_900 + intergenic + g_extra + intergenic + g3  # 3,635 bp

        gbk_text = (
            f"LOCUS       LOCA                    {len(loc_a_bytes)} bp    DNA     linear   BCT 01-JAN-2026\n"
            "FEATURES             Location/Qualifiers\n"
            f"     source          1..{len(loc_a_bytes)}\n"
            '                     /note="locus: loc_a"\n'
            '                     /note="type: type_a"\n'
            "     CDS             1..900\n"
            '                     /gene="g1"\n'
            '                     /product="p1"\n'
            "     CDS             722..1471\n"
            '                     /gene="g2"\n'
            '                     /product="p2"\n'
            "     CDS             1504..2403\n"
            '                     /gene="g3"\n'
            '                     /product="p3"\n'
            "ORIGIN\n"
            f"{self._format_gbk_origin(loc_a_bytes)}\n"
            "//\n"
            f"LOCUS       LOCB                    {len(loc_b_bytes)} bp    DNA     linear   BCT 01-JAN-2026\n"
            "FEATURES             Location/Qualifiers\n"
            f"     source          1..{len(loc_b_bytes)}\n"
            '                     /note="locus: loc_b"\n'
            '                     /note="type: type_b"\n'
            "     CDS             1..900\n"
            '                     /gene="g1"\n'
            '                     /product="p1"\n'
            "     CDS             722..1471\n"
            '                     /gene="g2"\n'
            '                     /product="p2"\n'
            "     CDS             1504..2703\n"
            '                     /gene="g_extra"\n'
            '                     /product="p_extra"\n'
            "     CDS             2736..3635\n"
            '                     /gene="g3"\n'
            '                     /product="p3"\n'
            "ORIGIN\n"
            f"{self._format_gbk_origin(loc_b_bytes)}\n"
            "//\n"
        )
        toml_text = (
            'name = "Nested DB"\n'
            'keyword = "db_nest"\n'
            'genbank = "db_nest.gbk"\n'
            'organism = "org_0"\n'
            "taxon = 1\n"
            'antigen = "ag_0"\n'
            'pathway = "pw_0"\n'
            'version = "1.0.0"\n'
            "id_threshold = 82.5\n"
            'doi = ["10.0000/0"]\n'
            'owner = "owner_0"\n'
            'repo = "repo_0"\n'
            'branch = "main"\n'
            '[contact]\nCurator = "curator@example.org"\n'
        )
        gbk_path = tmp_path / "db_nest.gbk"
        toml_path = tmp_path / "db_nest.toml"
        gbk_path.write_text(gbk_text, encoding="utf-8")
        toml_path.write_text(toml_text, encoding="utf-8")

        db = Database.from_genbank(gbk_path)
        k, w, mc, ms = db.optimal_seeding_params()
        assert 14 <= k <= 15
        assert 6 <= w <= 10
        assert mc == 3
        assert ms == 3 * k - 5

        serotyper = Serotyper(db, threads=1)
        # 7 total genes across loc_a (3) + loc_b (4), but only 4 unique sequences (g1, g2, g3, g_extra)!
        assert len(db.genes) == 7
        assert len(serotyper._uniq_gene_seqs) == 4

        flanks = SequenceGenerator(gc=0.5, seed=314).generate([4_000, 4_000], prefix=b"flk")
        ctg0 = np.concatenate((flanks[0].seq, np.frombuffer(loc_a_bytes, dtype=np.uint8), flanks[1].seq))
        ctg1 = np.frombuffer(g_extra[:360], dtype=np.uint8).copy()  # 30% unlinked paralog fragment!
        asm = GenomeAssembly(
            id=b"sim_nested",
            contigs=Sequences.from_records([SeqRecord(b"ctg_0", ctg0), SeqRecord(b"ctg_1", ctg1)]),
        )
        assert asm._id_map is None
        assert np.array_equal(asm[b"ctg_0"], ctg0)
        assert asm._id_map is not None

        # Verify (k, w)-keyed index cache isolation on GenomeAssembly
        idx_14_8 = asm.get_rammappy_index(k=14, w=8, threads=1)
        idx_13_6 = asm.get_rammappy_index(k=13, w=6, threads=1)
        assert idx_14_8.kmer_size == 14 and idx_14_8.window_size == 8
        assert idx_13_6.kmer_size == 13 and idx_13_6.window_size == 6

        raw_alns = serotyper.align_genes(asm)
        assert raw_alns.cs is None and raw_alns.md is None
        if len(raw_alns) >= 2:
            sub_alns = raw_alns[0:2]
            assert np.shares_memory(sub_alns.cigars.data, raw_alns.cigars.data)
            mask_idx = np.array([0, len(raw_alns) - 1], dtype=np.int32)
            gathered_cigars = raw_alns.cigars[mask_idx]
            assert np.array_equal(gathered_cigars[0], raw_alns.cigars[0])
            assert np.array_equal(gathered_cigars[1], raw_alns.cigars[len(raw_alns) - 1])

        assert np.shares_memory(db.translations[1:4].seqs, db.translations.seqs)

        res = serotyper(asm)
        assert res is not None
        assert res.best_locus_name == b"loc_a"
        assert res.phenotype == b"type_a"
        assert res.genome == b"sim_nested"
        assert res.best_locus_completeness == 1.0
        assert len(res.locus_pieces) == 1
        assert res.length_discrepancy == 0.0
        assert res.problems == SerotypingProblem.NONE

        from kaptive.compare import LocusComparator
        from kaptive.plotting import LocusComparisonPlotter, SerotypingResultPlotter

        comps = LocusComparator()([res.to_locus_data(), db.get_locus_data(b"loc_a")])
        assert comps.locus_names.dtype.kind == "S"
        assert comps.gene_names.dtype.kind == "S"
        assert comps.gene_descriptions.dtype.kind == "S"
        fig_single = SerotypingResultPlotter()(res)
        fig_comp = LocusComparisonPlotter()(comps)
        assert "loc_a" in str(fig_single.layout.title.text)
        assert len(fig_comp.data) > 0


class TestSerotypingReportingProperties:
    r"""Property-based invariants for `SerotypingResult.problems` and `KaptiveRow` TSV columns."""

    @given(
        specs=st.lists(
            st.tuples(
                st.booleans(),  # is_inside
                st.sampled_from(["exp", "extra", "unexp"]),
                st.sampled_from(
                    [
                        GeneState.NORMAL,
                        GeneState.PARTIAL,
                        GeneState.TRUNCATED,
                        GeneState.NOVEL,
                    ]
                ),
                st.floats(min_value=20.0, max_value=100.0, allow_nan=False),
            ),
            min_size=1,
            max_size=16,
        )
    )
    def test_truncated_column_excludes_partial_and_off_locus_unexpected(
        self,
        specs: list[tuple[bool, str, GeneState, float]],
    ) -> None:
        n = len(specs)
        is_inside = np.array([s[0] for s in specs], dtype=bool)
        is_expected = np.array([s[1] == "exp" for s in specs], dtype=bool)
        is_extra = np.array([s[1] == "extra" for s in specs], dtype=bool)
        states = np.array([s[2].value for s in specs], dtype=np.int8)
        covs = np.array([s[3] for s in specs], dtype=np.float32)

        gene_ids_arr = np.strings.mod(b"g_%d", np.arange(n, dtype=np.int32))
        starts = np.arange(n, dtype=np.int32) * 300
        ends = starts + 240
        hits = GeneHits(
            gene_indices=np.arange(n, dtype=np.int32),
            q_starts=np.zeros(n, dtype=np.int32),
            q_ends=np.full(n, 240, dtype=np.int32),
            t_indices=np.zeros(n, dtype=np.uint32),
            t_starts=starts,
            t_ends=ends,
            strands=np.ones(n, dtype=np.int8),
            is_expected=is_expected,
            is_inside=is_inside,
            is_extra=is_extra,
            expected_positions=np.arange(n, dtype=np.int32),
            expected_strands=np.ones(n, dtype=np.int8),
            gene_ids=gene_ids_arr,
            cluster_names=np.strings.mod(b"c_%d", np.arange(n, dtype=np.int32)),
            product_descriptions=np.full(n, b"desc", dtype="S8"),
            coverages=covs,
        )
        gene_seqs = SequenceGenerator(gc=0.5, seed=42).generate([240] * n, ids=gene_ids_arr)
        prot_seqs = gene_seqs.translate(to_stop=False)
        pieces = LocusPieces(
            ctg_indices=np.array([0], dtype=np.uint32),
            starts=np.array([0], dtype=np.int32),
            ends=np.array([n * 300], dtype=np.int32),
            strands=np.array([1], dtype=np.int8),
        )

        result = SerotypingResult(
            kaptive_version=b"3.0.0",
            database_name=b"db_0",
            database_version=b"1.0.0",
            database_organism=b"org_0",
            database_taxon=1,
            genome=b"asm_0",
            best_locus_idx=0,
            best_locus_name=b"loc_0",
            best_locus_score=10.0,
            best_locus_completeness=1.0,
            length_discrepancy=0.0,
            gene_hits=hits,
            gene_states=states,
            protein_identities=np.full(n, 99.0, dtype=np.float32),
            locus_pieces=pieces,
            locus_seqs=Sequences.empty(),
            gene_seqs=gene_seqs,
            translations=prot_seqs,
            percent_identity=99.0,
            percent_coverage=100.0,
            phenotype=b"type_0",
            typeable=True,
            missing_expected_genes=np.empty(0, dtype="S1"),
            expected_gene_count=max(1, int(np.sum(is_expected))),
        )
        row = KaptiveRow.from_result(result)

        expected_truncated_ids = [
            f"g_{i}"
            for i in range(n)
            if (bool(is_inside[i]) or bool(is_expected[i]) or bool(is_extra[i]))
            and int(states[i]) == GeneState.TRUNCATED.value
        ]
        if expected_truncated_ids:
            entries = row.Truncated_genes_details.decode("utf-8").split(";")
            observed_ids = [e.split(",", 1)[0] for e in entries]
            assert observed_ids == expected_truncated_ids
            assert all(e.endswith(",truncated") for e in entries)
            assert SerotypingProblem.TRUNCATED_GENES in result.problems
        else:
            assert row.Truncated_genes_details == b""
            assert SerotypingProblem.TRUNCATED_GENES not in result.problems

    @given(
        expected_total=st.integers(min_value=1, max_value=30),
        in_frac=st.floats(min_value=0.0, max_value=1.0, allow_nan=False),
        n_out=st.integers(min_value=0, max_value=6),
    )
    def test_expected_gene_denominators_and_missing_flag_invariants(
        self,
        expected_total: int,
        in_frac: float,
        n_out: int,
    ) -> None:
        n_in = int(round(expected_total * in_frac))
        n_hits = n_in + n_out
        is_inside = np.array([True] * n_in + [False] * n_out, dtype=bool)
        is_expected = np.ones(n_hits, dtype=bool)
        is_extra = np.zeros(n_hits, dtype=bool)
        states = np.zeros(n_hits, dtype=np.int8)

        in_gene_indices = np.arange(n_in, dtype=np.int32)
        out_gene_indices = np.arange(n_out, dtype=np.int32) % expected_total
        gene_indices = np.concatenate((in_gene_indices, out_gene_indices)).astype(np.int32)
        gene_ids_arr = np.strings.mod(b"loc0_%02d", gene_indices + 1)

        found_unique = set(int(x) for x in gene_indices)
        missing_list = [
            f"loc0_{idx + 1:02d}".encode("ascii") for idx in range(expected_total) if idx not in found_unique
        ]
        missing_genes = np.array(missing_list, dtype=np.bytes_) if missing_list else np.empty(0, dtype="S1")

        if n_hits > 0:
            starts = np.arange(n_hits, dtype=np.int32) * 300
            hits = GeneHits(
                gene_indices=gene_indices,
                q_starts=np.zeros(n_hits, dtype=np.int32),
                q_ends=np.full(n_hits, 240, dtype=np.int32),
                t_indices=np.zeros(n_hits, dtype=np.uint32),
                t_starts=starts,
                t_ends=starts + 240,
                strands=np.ones(n_hits, dtype=np.int8),
                is_expected=is_expected,
                is_inside=is_inside,
                is_extra=is_extra,
                expected_positions=gene_indices + 1,
                expected_strands=np.ones(n_hits, dtype=np.int8),
                gene_ids=gene_ids_arr,
                cluster_names=np.strings.mod(b"c_%d", gene_indices),
                product_descriptions=np.full(n_hits, b"desc", dtype="S8"),
                coverages=np.full(n_hits, 100.0, dtype=np.float32),
            )
            gene_seqs = SequenceGenerator(gc=0.5, seed=7).generate([240] * n_hits, ids=gene_ids_arr)
            prot_seqs = gene_seqs.translate(to_stop=False)
        else:
            hits = GeneHits.empty()
            gene_seqs = Sequences.empty()
            prot_seqs = Sequences.empty()

        pieces = LocusPieces(
            ctg_indices=np.array([0], dtype=np.uint32),
            starts=np.array([0], dtype=np.int32),
            ends=np.array([max(300, n_hits * 300)], dtype=np.int32),
            strands=np.array([1], dtype=np.int8),
        )
        completeness = n_in / expected_total
        result = SerotypingResult(
            kaptive_version=b"3.0.0",
            database_name=b"db_0",
            database_version=b"1.0.0",
            database_organism=b"org_0",
            database_taxon=1,
            genome=b"asm_0",
            best_locus_idx=0,
            best_locus_name=b"loc0",
            best_locus_score=10.0,
            best_locus_completeness=completeness,
            length_discrepancy=0.0,
            gene_hits=hits,
            gene_states=states,
            protein_identities=np.full(n_hits, 99.5, dtype=np.float32),
            locus_pieces=pieces,
            locus_seqs=Sequences.empty(),
            gene_seqs=gene_seqs,
            translations=prot_seqs,
            percent_identity=99.5,
            percent_coverage=100.0,
            phenotype=b"type_0",
            typeable=completeness >= 0.5,
            missing_expected_genes=missing_genes,
            expected_gene_count=expected_total,
        )

        row = KaptiveRow.from_result(result)
        n_out_unique = len(np.unique(out_gene_indices))
        assert row.Expected_genes_in_locus.startswith(f"{n_in} / {expected_total} (".encode("ascii"))
        assert row.Expected_genes_outside_locus.startswith(f"{n_out_unique} / {expected_total} (".encode("ascii"))
        assert (SerotypingProblem.MISSING_GENES in result.problems) is (n_in < expected_total)

        roundtrip = SerotypingResult.from_dict(result.to_dict())
        assert roundtrip.expected_gene_count == expected_total
