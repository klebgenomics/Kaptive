r"""Property-based Hypothesis tests for Kaptive `core/` SoA containers and `tests/toolkit.py`."""

from __future__ import annotations

import copy
import dataclasses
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
from kaptive.core.kmers import Seeds
from kaptive.core.pairwise import PairwiseAligner
from kaptive.core.seq import SeqRecord, Sequences, _group_unique_sequences_kernel
from kaptive.db import Database, DatabaseManager, StaleDatabaseError
from kaptive.serotyping.core import Serotyper
from kaptive.serotyping.io import KaptiveRow
from kaptive.serotyping.models import GeneHits, GeneState, LocusPieces, SerotypingProblem, SerotypingResult
from tests.curated import CuratedTestLoader, NcbiGenomeCache
from tests.toolkit import LocusCrossValidator, MaskedSerotyper, SequenceGenerator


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

        # Parallel FASTA formatting matches exact byte layout (including empty sequences and use_indices=True)
        expected_fasta = b"".join(b">" + rec.id + b"\n" + bytes(rec.seq) + b"\n" for rec in batch)
        expected_indexed_fasta = b"".join(
            f">{idx}\n".encode("ascii") + bytes(rec.seq) + b"\n" for idx, rec in enumerate(batch)
        )
        assert batch.to_fasta(use_indices=False) == expected_fasta
        assert batch.to_fasta(use_indices=True) == expected_indexed_fasta

        # FASTA stream round-trip for non-empty sequences
        non_empty = batch[batch.lengths > 0]
        if len(non_empty) > 0:
            asm = GenomeAssembly.from_stream(io.BytesIO(non_empty.to_fasta()))
            np.testing.assert_array_equal(asm.contigs.ids, non_empty.ids)
            np.testing.assert_array_equal(asm.contigs.seqs, non_empty.seqs)

    def test_unique_csr_collision_verification_and_translated_lengths(self) -> None:
        raw_seqs = [
            b"ATGAAAGCT" * 4 + b"TAA",
            b"ATGCCCGCT" * 4 + b"TAG",
            b"ATGAAAGCT" * 4 + b"TAA",  # duplicate of 0
            b"",
            b"ATGTTTGCT" * 4 + b"TGA",
            b"",  # duplicate of 3
        ]
        ids = [b"s0", b"s1_long_identifier", b"s2_dup0", b"s3_empty", b"s4", b"s5_dup3"]
        seqs = Sequences.from_bytes(raw_seqs, ids=ids)
        u_idx, u_off, u_flat = seqs.unique_csr()
        np.testing.assert_array_equal(u_idx, np.array([0, 1, 3, 4], dtype=np.int32))
        np.testing.assert_array_equal(u_off, np.array([0, 2, 3, 5, 6], dtype=np.int32))
        np.testing.assert_array_equal(u_flat, np.array([0, 2, 1, 3, 5, 4], dtype=np.int32))
        np.testing.assert_array_equal(seqs.unique().ids, np.array([b"s0", b"s1_long_identifier", b"s3_empty", b"s4"]))

        # Force an all-colliding 64-bit hash bucket across same-length distinct & duplicate sequences
        forced_hashes = np.full(len(seqs), np.uint64(0xCAFEBABECAFEBABE), dtype=np.uint64)
        order = np.lexsort((np.arange(len(seqs), dtype=np.int32), seqs.lengths, forced_hashes)).astype(np.int32)
        c_idx, c_off, c_flat = _group_unique_sequences_kernel(
            seqs.seqs, seqs.offsets, seqs.lengths, forced_hashes, order
        )
        np.testing.assert_array_equal(c_idx, u_idx)
        np.testing.assert_array_equal(c_off, u_off)
        np.testing.assert_array_equal(c_flat, u_flat)

        # translated_lengths_to_stop matches full stop-truncated translation lengths without buffer allocation
        np.testing.assert_array_equal(seqs.translated_lengths_to_stop(), seqs.translate(to_stop=True).lengths)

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

        # Zero-copy align_indexed & align_seeds match materialized sequence slicing identically
        q_idx = np.arange(len(prot_a) - 1, -1, -1, dtype=np.uint32)
        t_idx = np.arange(len(prot_b), dtype=np.uint32)
        indexed_alns = aligner.align_indexed(prot_a, prot_b, query_indices=q_idx, target_indices=t_idx)
        sliced_alns = aligner(prot_a[q_idx], prot_b[t_idx])
        np.testing.assert_array_equal(indexed_alns.scores, sliced_alns.scores)
        np.testing.assert_allclose(indexed_alns.pidents, sliced_alns.pidents)

        seeds = Seeds(
            query_indices=q_idx,
            target_indices=t_idx,
            scores=np.ones(len(q_idx), dtype=np.uint32),
            offsets=np.zeros(len(q_idx), dtype=np.int32),
        )
        if len(seeds) >= 2:
            sub_seeds = seeds[0:2]
            assert isinstance(sub_seeds, Seeds)
            assert np.shares_memory(sub_seeds.query_indices, seeds.query_indices)
            assert np.shares_memory(sub_seeds.offsets, seeds.offsets)
        seed_alns = aligner.align_seeds(prot_a, prot_b, seeds)
        sliced_seed_alns = aligner(prot_a[q_idx], prot_b[t_idx], seeds=seeds)
        np.testing.assert_array_equal(seed_alns.scores, sliced_seed_alns.scores)
        np.testing.assert_allclose(seed_alns.pidents, sliced_seed_alns.pidents)

    def test_pairwise_aligner_unseeded_off_diagonal_and_case_insensitive(self) -> None:
        ref = SequenceGenerator(gc=0.5, seed=99).generate([900]).translate(to_stop=False)[0].seq
        # 5' 60-aa clip + 50-aa unrelated 3' readthrough tail (net len diff = 10 << 60 diagonal offset!)
        tail = np.frombuffer(b"WWYYFFCCMMWWYYFFCCMMWWYYFFCCMMWWYYFFCCMMWWYYFFCCMM", dtype=np.uint8)
        shifted = np.concatenate((ref[60:], tail))
        aligner = PairwiseAligner()
        res = aligner(
            Sequences.from_records([SeqRecord(b"q", shifted)]),
            Sequences.from_records([SeqRecord(b"t", ref)]),
        )[0]
        assert res.pident == pytest.approx(100.0, abs=1.5)
        assert res.t_start == 60 and res.q_start == 0
        assert res.t_end >= len(ref) - 2

        lower_ref = np.char.lower(ref.view("S1")).view(np.uint8)
        res_case = aligner(
            Sequences.from_records([SeqRecord(b"ql", lower_ref)]),
            Sequences.from_records([SeqRecord(b"tu", ref)]),
        )[0]
        assert res_case.pident == pytest.approx(100.0)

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
            cs=None,
            md=None,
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
    def test_alignments_from_mapping_batch_coordinates_and_concat(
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
            read_tags=False,
        )

        assert from_batch.cs is None and from_batch.md is None
        merged = Alignments.concat([from_batch[:1], from_batch[1:]])
        assert merged.q_names_dict is from_batch.q_names_dict
        assert merged.t_names_dict is from_batch.t_names_dict
        np.testing.assert_array_equal(merged.scores, from_batch.scores)

        primary = from_batch[from_batch.is_primary]
        assert len(primary) == 2
        np.testing.assert_array_equal(primary.q_names, np.array([b"0", b"1"], dtype=np.bytes_))
        np.testing.assert_array_equal(primary.t_names, np.array([b"ctg_0", b"ctg_1"], dtype=np.bytes_))
        np.testing.assert_array_equal(primary.q_starts, np.array([0, 0], dtype=np.int32))
        np.testing.assert_array_equal(primary.q_ends, np.array([750, 700], dtype=np.int32))
        np.testing.assert_array_equal(primary.t_starts, np.array([200, 150], dtype=np.int32))
        np.testing.assert_array_equal(primary.t_ends, np.array([950, 850], dtype=np.int32))
        np.testing.assert_array_equal(primary.strands, np.array([1, -1 if flip_second else 1], dtype=np.int8))
        assert bool(np.all(primary.cigars.lengths >= 1))

    def test_genome_assembly_compressed_fasta_roundtrip(self, tmp_path: Path) -> None:
        import bz2
        import gzip
        import lzma

        fasta_bytes = b">ctg_0\nACGTACGTACGT\n>ctg_1\nTTGGAACC\n"
        plain_path = tmp_path / "sample_plain.fna"
        plain_path.write_bytes(fasta_bytes)
        asm_plain = GenomeAssembly.ensure(plain_path)
        assert asm_plain.id == b"sample_plain"
        assert len(asm_plain.contigs) == 2
        assert bytes(asm_plain.contigs[0].seq) == b"ACGTACGTACGT"

        gz_path = tmp_path / "sample_asm.fna.gz"
        with gzip.open(gz_path, "wb") as fh:
            fh.write(fasta_bytes)
        asm_gz = GenomeAssembly.ensure(gz_path)
        assert asm_gz.id == b"sample_asm"
        np.testing.assert_array_equal(asm_gz.contigs.ids, asm_plain.contigs.ids)
        np.testing.assert_array_equal(asm_gz.contigs.seqs, asm_plain.contigs.seqs)

        bz2_path = tmp_path / "sample_bz2.fasta.bz2"
        with bz2.open(bz2_path, "wb") as fh:
            fh.write(fasta_bytes)
        asm_bz2 = GenomeAssembly.ensure(bz2_path)
        assert asm_bz2.id == b"sample_bz2"
        np.testing.assert_array_equal(asm_bz2.contigs.seqs, asm_plain.contigs.seqs)

        xz_path = tmp_path / "sample_xz.fna.xz"
        with lzma.open(xz_path, "wb") as fh:
            fh.write(fasta_bytes)
        asm_xz = GenomeAssembly.ensure(xz_path)
        assert asm_xz.id == b"sample_xz"
        np.testing.assert_array_equal(asm_xz.contigs.seqs, asm_plain.contigs.seqs)


class TestToolkitProperties:
    r"""Property-based invariants for `SequenceGenerator` and `CuratedTestLoader`."""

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

    def test_problem_symbol_bijection(self) -> None:
        seen_symbols = {SerotypingProblem(bits).to_symbols() for bits in range(32)}
        assert len(seen_symbols) == 32
        all_flags = (
            SerotypingProblem.FRAGMENTED
            | SerotypingProblem.MISSING_GENES
            | SerotypingProblem.UNEXPECTED_GENES
            | SerotypingProblem.NOVEL_GENES
            | SerotypingProblem.TRUNCATED_GENES
        )
        assert all_flags.to_symbols() == b"?-+*!"
        assert all_flags.to_symbols(6) == b"?6-+*!"

    def test_curated_tsv_and_allowlist_parsing(self, tmp_path: Path) -> None:
        import gzip

        res_sample = TestSerotypingReportingProperties._make_synthetic_result(
            gene_indices=np.array([0], dtype=np.int32),
            is_inside=np.array([True], dtype=bool),
            is_expected=np.array([True], dtype=bool),
            is_extra=np.array([False], dtype=bool),
            states=np.array([GeneState.NORMAL.value], dtype=np.int8),
            coverages=np.array([100.0], dtype=np.float32),
            gene_ids=np.array([b"KL1_01_galF"], dtype=np.bytes_),
            expected_positions=np.array([1], dtype=np.int32),
            expected_total=1,
            completeness=1.0,
        )
        base_row = dataclasses.replace(
            KaptiveRow.from_result(res_sample),
            Kaptive_version=b"3.0.0",
            Database_name=b"Klebsiella_pneumoniae_Species_Complex_K",
            Database_version=b"3.0.0",
            Assembly=b"sample_isolate",
        )
        none_row = dataclasses.replace(
            base_row,
            Assembly=b"GCF_000000001.1",
            Best_match_locus=b"None",
            Best_match_type=b"None",
            Match_confidence=b"Untypeable",
        )
        header_str = KaptiveRow.header().decode("utf-8").rstrip("\n") + "\tNotes\n"
        row1_str = bytes(base_row).decode("utf-8").rstrip("\n") + "\tSentinel control\n"
        row2_str = bytes(none_row).decode("utf-8").rstrip("\n") + "\tZero-hit dropout\n"
        tsv_path = tmp_path / "tests" / "test.tsv"
        tsv_path.parent.mkdir(parents=True, exist_ok=True)
        tsv_path.write_text("# Regression table\n" + header_str + row1_str + row2_str, encoding="utf-8")

        genomes_dir = tsv_path.parent / "genomes"
        genomes_dir.mkdir(parents=True, exist_ok=True)
        with gzip.open(genomes_dir / "sample_isolate.fna.gz", "wb") as fh:
            fh.write(b">ctg1\nACGTACGTACGT\n")

        cases = CuratedTestLoader.load_file(tsv_path)
        assert len(cases) == 2
        assert cases[0].database == "kpsc_k"
        assert cases[0].assembly == "sample_isolate"
        assert cases[0].notes == "Sentinel control"
        assert NcbiGenomeCache.is_ncbi_accession(cases[0].assembly) is False
        assert NcbiGenomeCache.is_ncbi_accession(cases[1].assembly) is True

        # Bare Assembly stem resolves automatically to tests/genomes/sample_isolate.fna.gz
        resolved_asm = NcbiGenomeCache(cache_dir=tmp_path / "cache").resolve(cases[0])
        assert resolved_asm.id == b"sample_isolate"

        # Version differences (Kaptive_version / Database_version) pass verification
        matching_res = dataclasses.replace(
            res_sample,
            kaptive_version=b"9.9.9",
            database_name=b"Klebsiella_pneumoniae_Species_Complex_K",
            database_version=b"9.9.9",
            genome=b"sample_isolate",
        )
        cases[0].verify(matching_res)

        # Any biological column mismatch raises a readable diff including Notes
        mismatch_res = dataclasses.replace(matching_res, phenotype=b"Capsule null")
        with pytest.raises(AssertionError, match="Sentinel control"):
            cases[0].verify(mismatch_res)

        # None expectation verifies None result
        cases[1].verify(None)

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
        assert db.schema_version == Database.SCHEMA_VERSION == 4
        np.testing.assert_array_equal(db.serotypes, np.array([b"type_0", b""], dtype=np.bytes_))
        assert not db.loci.ids.flags.writeable
        assert not db.genes.ids.flags.writeable
        assert not db.serotypes.flags.writeable
        assert not db.cluster_keys.flags.writeable
        assert not db.description_keys.flags.writeable
        assert not db.ref_prot_lengths.flags.writeable
        assert not db.uniq_gene_indices.flags.writeable
        assert not db.uniq_gene_offsets.flags.writeable
        assert not db.uniq_flat_gene_ids.flags.writeable

        db_mem = Database.from_bytes(gbk_path.read_bytes(), toml_path.read_bytes())
        np.testing.assert_array_equal(db_mem.genes.seqs, db.genes.seqs)
        np.testing.assert_array_equal(db_mem.ref_prot_lengths, db.ref_prot_lengths)
        np.testing.assert_array_equal(db_mem.uniq_gene_indices, db.uniq_gene_indices)

        unk_gbk = (
            gbk_text.replace(
                '/note="locus: loc_0"\n                     /note="type: type_0"',
                '/note="locus: KL125"\n                     /note="type: unknown"',
            )
            + "LOCUS       REC2                      90 bp    DNA     linear   BCT 01-JAN-2026\n"
            "FEATURES             Location/Qualifiers\n"
            "     source          1..90\n"
            '                     /note="locus: KL126"\n'
            "     CDS             1..90\n"
            '                     /gene="gB"\n'
            '                     /product="enzyme_b"\n'
            "ORIGIN\n"
            f"        1 {seq_90[:60]}\n"
            f"       61 {seq_90[60:90]}\n"
            "//\n"
        )
        db_unk = Database.from_bytes(unk_gbk.encode("utf-8"), toml_path.read_bytes())
        np.testing.assert_array_equal(
            db_unk.serotypes,
            np.array([b"unknown (KL125)", b"", b"unknown (KL126)"], dtype=np.bytes_),
        )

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
            classmethod(lambda cls, *a, **kw: (gbk_path.read_bytes(), toml_path.read_bytes())),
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
            b"GCT",
            b"GCC",
            b"GCA",
            b"GCG",
            b"CGT",
            b"CGC",
            b"AAC",
            b"GAC",
            b"TGC",
            b"CAG",
            b"GAA",
            b"GGT",
            b"CAC",
            b"ATC",
            b"CTG",
            b"AAA",
            b"TTC",
            b"CCG",
            b"TCC",
            b"ACC",
            b"TGG",
            b"TAC",
            b"GTT",
            b"GTG",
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

        serotyper = Serotyper(db, threads=1)
        assert serotyper.min_gene_coverage == pytest.approx(0.50)
        assert serotyper.n_best == 3
        # 7 total genes across loc_a (3) + loc_b (4), but only 4 unique sequences (g1, g2, g3, g_extra)!
        assert len(db.genes) == 7
        assert len(db.uniq_gene_indices) == 4
        assert not hasattr(serotyper, "__dict__")
        with pytest.raises(dataclasses.FrozenInstanceError):
            serotyper.threads = 2  # type: ignore[misc]
        replaced_serotyper = dataclasses.replace(serotyper, threads=2)
        assert replaced_serotyper.threads == 2 and replaced_serotyper.db is db

        masked = MaskedSerotyper.ensure(serotyper)
        assert not hasattr(masked, "__dict__")
        assert masked.db is db

        flanks = SequenceGenerator(gc=0.5, seed=314).generate([4_000, 4_000], prefix=b"flk")
        unrelated_asm = GenomeAssembly(id=b"unrelated", contigs=flanks)
        assert serotyper(unrelated_asm) is None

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
        assert len(raw_alns.cigars.data) == 0  # Phase-1 anchor-chaining runs with do_cigar=False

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

        comparator = LocusComparator()
        single_plotter = SerotypingResultPlotter()
        comp_plotter = LocusComparisonPlotter()
        for engine_obj in (comparator, single_plotter, comp_plotter):
            assert not hasattr(engine_obj, "__dict__")
        with pytest.raises(dataclasses.FrozenInstanceError):
            comparator.k = 12  # type: ignore[misc]

        comps = comparator([res.to_locus_data(), db.get_locus_data(b"loc_a")])
        assert comps.locus_names.dtype.kind == "S"
        assert comps.gene_names.dtype.kind == "S"
        assert comps.gene_descriptions.dtype.kind == "S"
        masked_wrapped = MaskedSerotyper.ensure(serotyper)
        assert len(masked_wrapped._uniq_queries) == len(db.uniq_gene_indices)
        assert len(masked_wrapped._locus_queries) == len(db.loci)
        assert not masked_wrapped._expected_per_locus.flags.writeable

        fig_single = single_plotter(res)
        fig_comp = comp_plotter(comps)
        assert "loc_a" in str(fig_single.layout.title.text)
        assert isinstance(fig_single.data[-1].x, np.ndarray)
        assert len(fig_single.data[-1].x) == 5 * int(np.sum(res.gene_hits.is_inside))
        assert isinstance(fig_single.data[-1].text, tuple)
        assert len(fig_comp.data) > 0

        import orjson

        for fig_obj in (fig_single, fig_comp):
            raw_bytes = orjson.dumps(fig_obj.to_plotly_json(), option=orjson.OPT_SERIALIZE_NUMPY)
            assert len(raw_bytes) > 0
            assert len(fig_obj.to_json(engine="orjson")) > 0

    def test_phenotype_as_suffix_compilation_and_priority_resolution(self) -> None:
        g_wbap = self._make_orf(201, 280)  # 840 bp
        g_wzy = self._make_orf(202, 280)  # 840 bp
        g_rmpa = self._make_orf(203, 250)  # 750 bp (extra gene 1)
        g_iuca = self._make_orf(204, 250)  # 750 bp (extra gene 2)
        intergenic = b"AATTCCGG" * 4  # 32 bp

        loc_0_bytes = g_wbap + intergenic + g_wzy
        extra_bytes = g_rmpa + intergenic + g_iuca

        gbk_bytes = (
            f"LOCUS       LOC0                    {len(loc_0_bytes)} bp    DNA     linear   BCT 01-JAN-2026\n"
            "FEATURES             Location/Qualifiers\n"
            f"     source          1..{len(loc_0_bytes)}\n"
            '                     /note="locus: KL1"\n'
            '                     /note="type: K1"\n'
            "     CDS             1..840\n"
            '                     /gene="wbaP"\n'
            '                     /product="initial_transferase"\n'
            f"     CDS             873..{len(loc_0_bytes)}\n"
            '                     /gene="wzy"\n'
            '                     /product="polymerase"\n'
            "ORIGIN\n"
            f"{self._format_gbk_origin(loc_0_bytes)}\n"
            "//\n"
            f"LOCUS       EXTRA0                  {len(extra_bytes)} bp    DNA     linear   BCT 01-JAN-2026\n"
            "FEATURES             Location/Qualifiers\n"
            f"     source          1..{len(extra_bytes)}\n"
            '                     /note="Extra genes: extra_0"\n'
            "     CDS             1..750\n"
            '                     /gene="rmpA"\n'
            '                     /product="regulator_a"\n'
            f"     CDS             783..{len(extra_bytes)}\n"
            '                     /gene="iucA"\n'
            '                     /product="synthase_a"\n'
            "ORIGIN\n"
            f"{self._format_gbk_origin(extra_bytes)}\n"
            "//\n"
        ).encode()

        toml_bytes = (
            b'name = "Suffix DB"\n'
            b'keyword = "db_sfx"\n'
            b'genbank = "db_sfx.gbk"\n'
            b'organism = "org_0"\n'
            b"taxon = 1\n"
            b'antigen = "ag_0"\n'
            b'pathway = "pw_0"\n'
            b'version = "1.0.0"\n'
            b"id_threshold = 80.0\n"
            b'doi = ["10.0000/0"]\n'
            b'owner = "owner_0"\n'
            b'repo = "repo_0"\n'
            b'branch = "main"\n'
            b'[contact]\nCurator = "curator@example.org"\n'
            b'[phenotype_logic."K1-null"]\n'
            b'loci = ["KL1"]\n'
            b'inactive_genes = ["wbaP"]\n'
            b"priority = 80\n"
            b"as_suffix = false\n"
            b'[phenotype_logic."_hv"]\n'
            b'loci = ["KL*"]\n'
            b'extra_genes = ["rmpA"]\n'
            b"priority = 60\n"
            b"as_suffix = true\n"
            b'[phenotype_logic."_aero"]\n'
            b'loci = ["KL1"]\n'
            b'extra_genes = ["iucA"]\n'
            b"priority = 40\n"
            b"as_suffix = true\n"
        )

        db = Database.from_bytes(gbk_bytes, toml_bytes)
        np.testing.assert_array_equal(db.phenotypes.as_suffix, np.array([False, True, True], dtype=bool))
        serotyper = Serotyper(db, threads=1)
        flanks = SequenceGenerator(gc=0.5, seed=77).generate([2_500, 2_500], prefix=b"flk")
        ctg_intact = np.concatenate((flanks[0].seq, np.frombuffer(loc_0_bytes, dtype=np.uint8), flanks[1].seq))
        pls_both = np.concatenate(
            (flanks[0].seq[:1_000], np.frombuffer(extra_bytes, dtype=np.uint8), flanks[1].seq[:1_000])
        )

        # 1. Base locus only -> default serotype K1
        asm_base = GenomeAssembly(
            id=b"asm_base",
            contigs=Sequences.from_records([SeqRecord(b"ctg_0", ctg_intact)]),
        )
        res_base = serotyper(asm_base)
        assert res_base is not None and res_base.phenotype == b"K1"

        # 2. Base locus + both extra genes on plasmid -> K1 + priority-sorted suffixes (_hv then _aero)
        asm_sfx = GenomeAssembly(
            id=b"asm_sfx",
            contigs=Sequences.from_records([SeqRecord(b"ctg_0", ctg_intact), SeqRecord(b"plasmid_0", pls_both)]),
        )
        res_sfx = serotyper(asm_sfx)
        assert res_sfx is not None and res_sfx.phenotype == b"K1_hv_aero"

        # 3. Stop-truncated wbaP + rmpA -> replacement phenotype K1-null + suffix _hv
        trunc_wbap = g_wbap[:120] + b"TAA" + g_wbap[123:]
        loc_trunc_bytes = trunc_wbap + intergenic + g_wzy
        ctg_trunc = np.concatenate((flanks[0].seq, np.frombuffer(loc_trunc_bytes, dtype=np.uint8), flanks[1].seq))
        pls_rmpa = np.concatenate((flanks[0].seq[:1_000], np.frombuffer(g_rmpa, dtype=np.uint8), flanks[1].seq[:1_000]))
        asm_rep_sfx = GenomeAssembly(
            id=b"asm_rep_sfx",
            contigs=Sequences.from_records([SeqRecord(b"ctg_0", ctg_trunc), SeqRecord(b"plasmid_0", pls_rmpa)]),
        )
        res_rep_sfx = serotyper(asm_rep_sfx)
        assert res_rep_sfx is not None and res_rep_sfx.phenotype == b"K1-null_hv"

        # 4. 92.8% stop codon (< 95% truncation_threshold, >= 90%) triggers TRUNCATED and K1-null
        trunc_92_wbap = g_wbap[:780] + b"TAA" + g_wbap[783:]
        ctg_trunc_92 = np.concatenate(
            (flanks[0].seq, np.frombuffer(trunc_92_wbap + intergenic + g_wzy, dtype=np.uint8), flanks[1].seq)
        )
        res_92 = serotyper(
            GenomeAssembly(id=b"asm_92", contigs=Sequences.from_records([SeqRecord(b"ctg_0", ctg_trunc_92)]))
        )
        assert res_92 is not None and res_92.phenotype == b"K1-null"
        assert SerotypingProblem.TRUNCATED_GENES in res_92.problems

        # 5. Missing wbaP (dropout in fragmented assembly) must NOT trigger inactive_genes (K1-null)
        ctg_wzy_only = np.concatenate((flanks[0].seq, np.frombuffer(g_wzy, dtype=np.uint8), flanks[1].seq))
        res_missing = serotyper(
            GenomeAssembly(id=b"asm_missing", contigs=Sequences.from_records([SeqRecord(b"ctg_0", ctg_wzy_only)]))
        )
        assert res_missing is not None
        assert res_missing.phenotype == b"K1"
        assert list(res_missing.missing_expected_genes) == [b"KL1_01_wbaP"]

        # 6. Truncated wbaP alongside a second contig-edge PARTIAL wbaP fragment still triggers K1-null
        partial_wbap_tip = np.frombuffer(g_wbap[:450], dtype=np.uint8).copy()
        res_trunc_plus_partial = serotyper(
            GenomeAssembly(
                id=b"asm_trunc_partial",
                contigs=Sequences.from_records(
                    [SeqRecord(b"ctg_0", ctg_trunc), SeqRecord(b"ctg_1", partial_wbap_tip)]
                ),
            )
        )
        assert res_trunc_plus_partial is not None and res_trunc_plus_partial.phenotype == b"K1-null"

    def test_stage2_completeness_weighting_blocks_superlocus_and_short_locus_fp(self) -> None:
        def _mutate_wobble(seq: bytes, step: int) -> bytes:
            buf = bytearray(seq)
            for pos in range(5, len(buf) - 6, 3 * step):
                buf[pos] = ord("C") if buf[pos] != ord("C") else ord("T")
            return bytes(buf)

        g1 = self._make_orf(301, 1200)  # 3,600 bp
        g2 = self._make_orf(302, 1200)  # 3,600 bp
        g3 = self._make_orf(303, 1200)  # 3,600 bp
        g_ins = self._make_orf(304, 370)  # 1,110 bp absent internal cassette
        intergenic = b"AATTCCGG" * 4  # 32 bp

        # loc_base (~2.1% wobble SNPs, 3 genes): lower raw AS than loc_super on g1..g3, but 3/3 completeness
        g1_base, g2_base, g3_base = _mutate_wobble(g1, 16), _mutate_wobble(g2, 16), _mutate_wobble(g3, 16)
        loc_base_bytes = g1_base + intergenic + g2_base + intergenic + g3_base

        # loc_super (100% exact on g1..g3 + 1,110 bp absent internal g_ins, 4 genes -> 3/4 completeness)
        loc_super_bytes = g1 + intergenic + g2 + intergenic + g_ins + intergenic + g3

        # loc_short (~4.2% wobble SNPs, 2 genes -> higher fractional completeness 1/2 on g1-only dropout)
        g1_short, g3_short = _mutate_wobble(g1, 8), _mutate_wobble(g3, 8)
        loc_short_bytes = g1_short + intergenic + g3_short

        gbk_bytes = (
            f"LOCUS       LOCBASE                 {len(loc_base_bytes)} bp    DNA     linear   BCT 01-JAN-2026\n"
            "FEATURES             Location/Qualifiers\n"
            f"     source          1..{len(loc_base_bytes)}\n"
            '                     /note="locus: loc_base"\n'
            '                     /note="type: T_base"\n'
            "     CDS             1..3600\n"
            '                     /gene="g1"\n'
            "     CDS             3633..7232\n"
            '                     /gene="g2"\n'
            f"     CDS             7265..{len(loc_base_bytes)}\n"
            '                     /gene="g3"\n'
            "ORIGIN\n"
            f"{self._format_gbk_origin(loc_base_bytes)}\n"
            "//\n"
            f"LOCUS       LOCSUPER                {len(loc_super_bytes)} bp    DNA     linear   BCT 01-JAN-2026\n"
            "FEATURES             Location/Qualifiers\n"
            f"     source          1..{len(loc_super_bytes)}\n"
            '                     /note="locus: loc_super"\n'
            '                     /note="type: T_super"\n'
            "     CDS             1..3600\n"
            '                     /gene="g1"\n'
            "     CDS             3633..7232\n"
            '                     /gene="g2"\n'
            "     CDS             7265..8374\n"
            '                     /gene="g_ins"\n'
            f"     CDS             8407..{len(loc_super_bytes)}\n"
            '                     /gene="g3"\n'
            "ORIGIN\n"
            f"{self._format_gbk_origin(loc_super_bytes)}\n"
            "//\n"
            f"LOCUS       LOCSHORT                {len(loc_short_bytes)} bp    DNA     linear   BCT 01-JAN-2026\n"
            "FEATURES             Location/Qualifiers\n"
            f"     source          1..{len(loc_short_bytes)}\n"
            '                     /note="locus: loc_short"\n'
            '                     /note="type: T_short"\n'
            "     CDS             1..3600\n"
            '                     /gene="g1"\n'
            f"     CDS             3633..{len(loc_short_bytes)}\n"
            '                     /gene="g3"\n'
            "ORIGIN\n"
            f"{self._format_gbk_origin(loc_short_bytes)}\n"
            "//\n"
        ).encode()

        toml_bytes = (
            b'name = "Stage2 Gate DB"\n'
            b'keyword = "db_s2"\n'
            b'genbank = "db_s2.gbk"\n'
            b'organism = "org_0"\n'
            b"taxon = 1\n"
            b'antigen = "ag_0"\n'
            b'pathway = "pw_0"\n'
            b'version = "1.0.0"\n'
            b"id_threshold = 80.0\n"
            b'doi = ["10.0000/0"]\n'
            b'owner = "owner_0"\n'
            b'repo = "repo_0"\n'
            b'branch = "main"\n'
            b'[contact]\nCurator = "curator@example.org"\n'
        )

        db = Database.from_bytes(gbk_bytes, toml_bytes)
        serotyper = Serotyper(db, threads=1)
        flanks = SequenceGenerator(gc=0.5, seed=91).generate([2_500, 2_500], prefix=b"flk")

        # 1. Complete 3-gene query (max_cand_completeness == 1.0 >= 0.75): loc_base (3/3) beats loc_super (3/4)
        query_complete = g1 + intergenic + g2 + intergenic + g3
        ctg_complete = np.concatenate((flanks[0].seq, np.frombuffer(query_complete, dtype=np.uint8), flanks[1].seq))
        res_complete = serotyper(
            GenomeAssembly(id=b"asm_complete", contigs=Sequences.from_records([SeqRecord(b"ctg_0", ctg_complete)]))
        )
        assert res_complete is not None
        assert res_complete.best_locus_name == b"loc_base"
        assert res_complete.best_locus_completeness == 1.0
        assert res_complete.typeable is True

        # 2. Depleted g1-only query (max_cand_completeness == 0.5 < 0.75): unweighted AS blocks loc_short FP
        ctg_depleted = np.concatenate((flanks[0].seq, np.frombuffer(g1, dtype=np.uint8), flanks[1].seq))
        res_depleted = serotyper(
            GenomeAssembly(id=b"asm_depleted", contigs=Sequences.from_records([SeqRecord(b"ctg_0", ctg_depleted)]))
        )
        assert res_depleted is not None
        assert res_depleted.best_locus_name != b"loc_short"
        assert res_depleted.typeable is False


class TestSerotypingReportingProperties:
    r"""Property-based invariants for `SerotypingResult.problems`, `KaptiveRow`, and `kaptive convert` streams."""

    @staticmethod
    def _make_synthetic_result(
        *,
        gene_indices: np.ndarray,
        is_inside: np.ndarray,
        is_expected: np.ndarray,
        is_extra: np.ndarray,
        states: np.ndarray,
        coverages: np.ndarray,
        gene_ids: np.ndarray,
        expected_positions: np.ndarray,
        expected_total: int,
        completeness: float = 1.0,
        missing_genes: np.ndarray | None = None,
        seed: int = 42,
    ) -> SerotypingResult:
        n = len(gene_indices)
        if n > 0:
            starts = np.arange(n, dtype=np.int32) * 300
            hits = GeneHits(
                gene_indices=gene_indices,
                q_starts=np.zeros(n, dtype=np.int32),
                q_ends=np.full(n, 240, dtype=np.int32),
                t_indices=np.zeros(n, dtype=np.uint32),
                t_starts=starts,
                t_ends=starts + 240,
                strands=np.ones(n, dtype=np.int8),
                is_expected=is_expected,
                is_inside=is_inside,
                is_extra=is_extra,
                expected_positions=expected_positions,
                expected_strands=np.ones(n, dtype=np.int8),
                gene_ids=gene_ids,
                cluster_names=np.strings.mod(b"c_%d", gene_indices),
                product_descriptions=np.full(n, b"desc", dtype="S8"),
                coverages=coverages,
            )
            gene_seqs = SequenceGenerator(gc=0.5, seed=seed).generate([240] * n, ids=gene_ids)
            prot_seqs = gene_seqs.translate(to_stop=False)
        else:
            hits = GeneHits.empty()
            gene_seqs = Sequences.empty()
            prot_seqs = Sequences.empty()

        pieces = LocusPieces(
            ctg_indices=np.array([0], dtype=np.uint32),
            starts=np.array([0], dtype=np.int32),
            ends=np.array([max(300, n * 300)], dtype=np.int32),
            strands=np.array([1], dtype=np.int8),
        )
        return SerotypingResult(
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
            protein_identities=np.full(n, 99.5, dtype=np.float32),
            locus_pieces=pieces,
            locus_seqs=Sequences.empty(),
            gene_seqs=gene_seqs,
            translations=prot_seqs,
            percent_identity=99.5,
            percent_coverage=100.0,
            phenotype=b"type_0",
            typeable=completeness >= 0.5,
            missing_expected_genes=np.empty(0, dtype="S1") if missing_genes is None else missing_genes,
            expected_gene_count=expected_total,
        )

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
        idx = np.arange(n, dtype=np.int32)

        result = self._make_synthetic_result(
            gene_indices=idx,
            is_inside=is_inside,
            is_expected=is_expected,
            is_extra=is_extra,
            states=states,
            coverages=covs,
            gene_ids=np.strings.mod(b"g_%d", idx),
            expected_positions=idx,
            expected_total=max(1, int(np.sum(is_expected))),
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

        completeness = n_in / expected_total
        result = self._make_synthetic_result(
            gene_indices=gene_indices,
            is_inside=is_inside,
            is_expected=is_expected,
            is_extra=is_extra,
            states=states,
            coverages=np.full(n_hits, 100.0, dtype=np.float32),
            gene_ids=gene_ids_arr,
            expected_positions=gene_indices + 1,
            expected_total=expected_total,
            completeness=completeness,
            missing_genes=missing_genes,
            seed=7,
        )

        row = KaptiveRow.from_result(result)
        n_out_unique = len(np.unique(out_gene_indices))
        assert row.Expected_genes_in_locus.startswith(f"{n_in} / {expected_total} (".encode("ascii"))
        assert row.Expected_genes_outside_locus.startswith(f"{n_out_unique} / {expected_total} (".encode("ascii"))
        assert (SerotypingProblem.MISSING_GENES in result.problems) is (n_in < expected_total)

        roundtrip = SerotypingResult.from_dict(result.to_dict())
        assert roundtrip.expected_gene_count == expected_total

    def test_cli_open_file_streams_and_convert_stdin(
        self,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        import sys

        from orjson import OPT_APPEND_NEWLINE, OPT_SERIALIZE_NUMPY, dumps

        from kaptive.cli import Cli
        from kaptive.serotyping.cli import Convert

        idx = np.array([0], dtype=np.int32)
        result = self._make_synthetic_result(
            gene_indices=idx,
            is_inside=np.array([True], dtype=bool),
            is_expected=np.array([True], dtype=bool),
            is_extra=np.array([False], dtype=bool),
            states=np.array([GeneState.NORMAL.value], dtype=np.int8),
            coverages=np.array([100.0], dtype=np.float32),
            gene_ids=np.array([b"loc0_01_gA"], dtype=np.bytes_),
            expected_positions=np.array([1], dtype=np.int32),
            expected_total=1,
        )
        jsonl_payload = dumps(result.to_dict(), option=OPT_SERIALIZE_NUMPY | OPT_APPEND_NEWLINE)
        expected_tsv = KaptiveRow.header() + bytes(KaptiveRow.from_result(result))

        for cli_args in (["convert", "-t", "-"], ["convert", "-", "-t", "-"]):
            fake_stdin = io.TextIOWrapper(io.BytesIO(jsonl_payload), encoding="utf-8")
            out_buf = io.BytesIO()
            fake_stdout = io.TextIOWrapper(out_buf, encoding="utf-8", write_through=True)
            monkeypatch.setattr(sys, "stdin", fake_stdin)
            monkeypatch.setattr(sys, "stdout", fake_stdout)

            with Cli() as app:
                assert app.open_file("-", "rb") is fake_stdin.buffer
                assert app.open_file("stdin", "r") is fake_stdin
                assert app.open_file("-", "wb") is fake_stdout.buffer
                assert app.open_file("stdout", "w") is fake_stdout
                app.add_command(Convert())
                app.run(cli_args)

            assert out_buf.getvalue() == expected_tsv

    def test_gene_hits_from_dict_never_truncates_long_fields(self) -> None:
        long_id = b"loc_long_identifier_exceeding_32_bytes_" + (b"x" * 30)
        long_cluster = b"cluster_exceeding_10_bytes"
        long_desc = b"putative glycosyltransferase family 4 enzyme with extended annotation " + (b"z" * 64)
        hits = GeneHits(
            gene_indices=np.array([0], dtype=np.int32),
            q_starts=np.array([0], dtype=np.int32),
            q_ends=np.array([300], dtype=np.int32),
            t_indices=np.array([0], dtype=np.uint32),
            t_starts=np.array([10], dtype=np.int32),
            t_ends=np.array([310], dtype=np.int32),
            strands=np.array([1], dtype=np.int8),
            is_expected=np.array([True], dtype=bool),
            is_inside=np.array([True], dtype=bool),
            is_extra=np.array([False], dtype=bool),
            expected_positions=np.array([1], dtype=np.int32),
            expected_strands=np.array([1], dtype=np.int8),
            gene_ids=np.array([long_id], dtype=np.bytes_),
            cluster_names=np.array([long_cluster], dtype=np.bytes_),
            product_descriptions=np.array([long_desc], dtype=np.bytes_),
            coverages=np.array([100.0], dtype=np.float32),
        )
        rt = GeneHits.from_dict(hits.to_dict())
        assert bytes(rt.gene_ids[0]) == long_id
        assert bytes(rt.cluster_names[0]) == long_cluster
        assert bytes(rt.product_descriptions[0]) == long_desc

    def test_novel_genes_flag_scoped_strictly_to_expected_inside_genes(self) -> None:
        # Unexpected gene inside locus in GeneState.NOVEL sets '+', NOT '*'
        res_unexp_novel = self._make_synthetic_result(
            gene_indices=np.array([0, 99], dtype=np.int32),
            is_inside=np.array([True, True], dtype=bool),
            is_expected=np.array([True, False], dtype=bool),
            is_extra=np.array([False, False], dtype=bool),
            states=np.array([GeneState.NORMAL.value, GeneState.NOVEL.value], dtype=np.int8),
            coverages=np.array([100.0, 95.0], dtype=np.float32),
            gene_ids=np.array([b"loc0_01_gA", b"loc9_04_gZ"], dtype=np.bytes_),
            expected_positions=np.array([1, 4], dtype=np.int32),
            expected_total=1,
            completeness=1.0,
        )
        assert SerotypingProblem.UNEXPECTED_GENES in res_unexp_novel.problems
        assert SerotypingProblem.NOVEL_GENES not in res_unexp_novel.problems

        # Expected gene inside locus in GeneState.NOVEL sets '*'
        res_exp_novel = self._make_synthetic_result(
            gene_indices=np.array([0], dtype=np.int32),
            is_inside=np.array([True], dtype=bool),
            is_expected=np.array([True], dtype=bool),
            is_extra=np.array([False], dtype=bool),
            states=np.array([GeneState.NOVEL.value], dtype=np.int8),
            coverages=np.array([100.0], dtype=np.float32),
            gene_ids=np.array([b"loc0_01_gA"], dtype=np.bytes_),
            expected_positions=np.array([1], dtype=np.int32),
            expected_total=1,
            completeness=1.0,
        )
        assert SerotypingProblem.NOVEL_GENES in res_exp_novel.problems

    def test_lolo_flags_truncation_variants_and_permits_plus_self_typing(self) -> None:
        from tests.toolkit import LoloFoldResult

        # Self-typing result for 'loc_trunc' with an unannotated '+' intergenic hit (permitted without warning)
        self_res = dataclasses.replace(
            self._make_synthetic_result(
                gene_indices=np.array([0, 99], dtype=np.int32),
                is_inside=np.array([True, True], dtype=bool),
                is_expected=np.array([True, False], dtype=bool),
                is_extra=np.array([False, False], dtype=bool),
                states=np.array([GeneState.NORMAL.value, GeneState.TRUNCATED.value], dtype=np.int8),
                coverages=np.array([100.0, 25.0], dtype=np.float32),
                gene_ids=np.array([b"loc_trunc_01_gA", b"loc9_04_remnant"], dtype=np.bytes_),
                expected_positions=np.array([1, 4], dtype=np.int32),
                expected_total=1,
                completeness=1.0,
            ),
            best_locus_name=b"loc_trunc",
        )
        # Runner-up 'loc_full' called at 100% completeness with expected gene truncated ('!')
        lolo_trunc_res = dataclasses.replace(
            self._make_synthetic_result(
                gene_indices=np.array([10, 11], dtype=np.int32),
                is_inside=np.array([True, True], dtype=bool),
                is_expected=np.array([True, True], dtype=bool),
                is_extra=np.array([False, False], dtype=bool),
                states=np.array([GeneState.NORMAL.value, GeneState.TRUNCATED.value], dtype=np.int8),
                coverages=np.array([100.0, 62.0], dtype=np.float32),
                gene_ids=np.array([b"loc_full_01_gA", b"loc_full_02_atr12"], dtype=np.bytes_),
                expected_positions=np.array([1, 2], dtype=np.int32),
                expected_total=2,
                completeness=1.0,
            ),
            best_locus_name=b"loc_full",
        )
        assert SerotypingProblem.TRUNCATED_GENES in lolo_trunc_res.problems
        assert LocusCrossValidator.is_deemed_identical(lolo_trunc_res, 82.5) is True

        fold = LoloFoldResult(
            locus_idx=0,
            locus_name="loc_trunc",
            self_result=self_res,
            lolo_result=lolo_trunc_res,
        )

        # Default (strict=False): '+' self-typing passes silently; truncation-variant LOLO emits UserWarning
        with pytest.warns(UserWarning, match=r"LOLO truncation-variant \('!'\)"):
            LocusCrossValidator(strict=False).verify_fold(fold, id_threshold=82.5)

        # strict=True raises AssertionError unless covered by allowlist
        with pytest.raises(AssertionError, match=r"LOLO truncation-variant \('!'\)"):
            LocusCrossValidator(strict=True).verify_fold(fold, id_threshold=82.5)

        LocusCrossValidator(allowlist=(("loc_*", ("loc_*",)),), strict=True).verify_fold(fold, id_threshold=82.5)

    def test_orthogonal_below_id_threshold_and_discrepancy_formatting(self) -> None:
        base_res = self._make_synthetic_result(
            gene_indices=np.array([0, 1, 2, 3], dtype=np.int32),
            is_inside=np.array([True, True, True, True], dtype=bool),
            is_expected=np.array([True, True, True, True], dtype=bool),
            is_extra=np.array([False, False, False, False], dtype=bool),
            states=np.array(
                [
                    GeneState.NORMAL.value,
                    GeneState.TRUNCATED.value,
                    GeneState.PARTIAL.value,
                    GeneState.NOVEL.value,
                ],
                dtype=np.int8,
            ),
            coverages=np.array([100.0, 45.77, 60.0, 98.0], dtype=np.float32),
            gene_ids=np.array([b"g_0", b"g_1", b"g_2", b"g_3"], dtype=np.bytes_),
            expected_positions=np.array([1, 2, 3, 4], dtype=np.int32),
            expected_total=4,
            completeness=1.0,
        )
        res_1pc = dataclasses.replace(
            base_res,
            id_threshold=82.5,
            protein_identities=np.array([99.0, 72.0, 75.0, 78.0], dtype=np.float32),
            length_discrepancy=-11.0,
        )
        row_1pc = KaptiveRow.from_result(res_1pc)
        assert row_1pc.Length_discrepancy == b"-11 bp"
        assert row_1pc.Problems == b"*!"
        assert row_1pc.Expected_genes_in_locus_details == (
            b"g_0,99.00%,100.00%;"
            b"g_1,72.00%,45.77%,truncated,below_id_threshold;"
            b"g_2,75.00%,60.00%,partial,below_id_threshold;"
            b"g_3,78.00%,98.00%,below_id_threshold"
        )
        assert row_1pc.Truncated_genes_details == b"g_1,72.00%,45.77%,truncated,below_id_threshold"

        rt = SerotypingResult.from_dict(res_1pc.to_dict())
        assert rt.id_threshold == 82.5

        pieces_2 = LocusPieces(
            ctg_indices=np.array([0, 1], dtype=np.uint32),
            starts=np.array([0, 0], dtype=np.int32),
            ends=np.array([600, 600], dtype=np.int32),
            strands=np.array([1, 1], dtype=np.int8),
        )
        res_2pc = dataclasses.replace(
            res_1pc,
            locus_pieces=pieces_2,
            length_discrepancy=float("nan"),
            best_locus_completeness=0.8,
        )
        row_2pc = KaptiveRow.from_result(res_2pc)
        assert row_2pc.Problems == b"?2-*!"
        assert row_2pc.Length_discrepancy == b"n/a"
