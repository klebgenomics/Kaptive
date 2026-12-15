r"""Core engine for in silico serotyping of bacterial genome assemblies.

This module implements the primary serotyping workflow in the [`Serotyper`][kaptive.serotyping.core.Serotyper]
class. It performs sequence alignment of reference locus genes against target genome assemblies using `rammappy`,
scores candidate loci, reconstructs spatial locus pieces ([`LocusPieces`][kaptive.serotyping.models.LocusPieces]),
classifies gene hits ([`GeneHits`][kaptive.serotyping.models.GeneHits] and
[`GeneState`][kaptive.serotyping.models.GeneState]), translates nucleotide alignments to amino acid sequences,
evaluates phenotype modifications, and produces comprehensive
[`SerotypingResult`][kaptive.serotyping.models.SerotypingResult] objects.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import numpy.typing as npt
import rammappy
from rammappy.align import Aligner, Preset

from kaptive import __version__
from kaptive.core._numba import njit
from kaptive.core.alignment import Alignments
from kaptive.core.collections import offsets_from_lengths
from kaptive.core.genome import GenomeAssembly
from kaptive.core.interval import _cull_overlaps_kernel
from kaptive.core.pairwise import PairwiseAligner
from kaptive.core.seq import Sequences
from kaptive.db import Database
from kaptive.serotyping.models import (
    GeneHits,
    GeneState,
    LocusPieces,
    SerotypingResult,
)

_KAPTIVE_VERSION_BYTES: bytes = __version__.encode("utf-8")
_EMPTY_NAMES: npt.NDArray[np.bytes_] = np.empty(0, dtype="S1")
_EMPTY_NAMES.flags.writeable = False

_PRESET_KW: dict[Preset | None, tuple[int, int]] = {
    None: (15, 10),
    Preset.MapOnt: (15, 10),
    Preset.MapHifi: (19, 19),
    Preset.MapPb: (19, 10),
    Preset.LrHq: (15, 5),
    Preset.LrHqae: (15, 5),
    Preset.MapIclr: (19, 10),
    Preset.Sr: (21, 11),
    Preset.Splice: (15, 5),
    Preset.SpliceHq: (15, 5),
    Preset.SpliceSr: (21, 11),
    Preset.Cdna: (15, 5),
    Preset.Asm5: (19, 19),
    Preset.Asm10: (19, 19),
    Preset.Asm20: (19, 10),
    Preset.AvaOnt: (15, 5),
    Preset.AvaPb: (19, 5),
}


@dataclass(frozen=True, slots=True, eq=False)
class Serotyper:
    r"""High-performance *in silico* serotyping engine for bacterial genome assemblies.

    The [`Serotyper`][kaptive.serotyping.core.Serotyper] utilizes a reference database
    ([`Database`][kaptive.db.Database]) containing surface antigen locus definitions, reference gene sequences,
    and phenotypic rules to evaluate input assemblies ([`GenomeAssembly`][kaptive.core.genome.GenomeAssembly]).

    It executes a four-phase serotyping pipeline faithful to Kaptive 3.0.0:

    1. **Two-Phase Gene Mapping & Stage-1 Scoring**: Maps deduplicated reference genes against the assembly
       `(k=15, w=10)` index using fast anchor chaining (`do_cigar=False`) and ranks candidate loci by
       `sum(chain_score) * (genes_found / genes_expected)` over genes with `>= 50%` coverage.
    2. **Stage-2 Full-Locus Discrimination & Reconstruction**: Aligns the top `n_best` full-length candidate loci
       (`do_cigar=True`) to select the winning locus by `argmax(AS)`, runs targeted `do_cigar=True` alignment on
       surviving candidate genes, and expands [`LocusPieces`][kaptive.serotyping.models.LocusPieces] boundaries.
    3. **Gene State & Identity Evaluation**: Translates gene alignments (`to_stop=True`), performs protein-level
       pairwise alignment with [`PairwiseAligner`][kaptive.core.pairwise.PairwiseAligner], and assigns
       [`GeneState`][kaptive.serotyping.models.GeneState] (`NORMAL`, `PARTIAL`, `TRUNCATED`, `NOVEL`).
    4. **Phenotype & Confidence Scoring**: Applies phenotypic rules and determines overall serotype typeability.

    Attributes:
        db (Database): Reference surface antigen database containing loci, genes, and phenotype definitions.
        max_other_genes (int): Maximum allowed unexpected genes inside locus before classifying sample as untypeable.
        min_completeness (float): Minimum locus completeness fraction required for typeability call.
        allow_below_threshold (bool): Whether to permit expected genes in locus below identity threshold as typeable.
        preset (rammappy.Preset | None): Custom `rammappy` alignment preset, if specified.
        min_gene_coverage (float): Minimum gene alignment coverage fraction (`blen / q_len`) for Stage-1 locus scoring.
        n_best (int): Number of top Stage-1 candidate loci aligned at full length in Stage 2.
        partial_edge_tolerance (int): Base pair distance tolerance from contig boundaries for identifying partial genes.
        truncation_threshold (float): Minimum translated protein coverage fraction (`< 0.95` marks non-partial
            expected, extra, or in-locus genes as truncated).
        threads (int): Number of worker threads for `rammappy` indexing and alignment (`0` for all cores).
        protein_aligner (PairwiseAligner): Stateless banded Gotoh protein aligner instance.
    """

    db: Database
    max_other_genes: int = 1
    min_completeness: float = 0.5
    allow_below_threshold: bool = False
    preset: rammappy.Preset | None = None
    min_gene_coverage: float = 0.50
    n_best: int = 3
    partial_edge_tolerance: int = 5
    truncation_threshold: float = 0.95
    threads: int = 1
    protein_aligner: PairwiseAligner = PairwiseAligner()
    _gene_queries: tuple[tuple[bytes, memoryview], ...] = field(init=False, repr=False)
    _uniq_queries: tuple[tuple[bytes, memoryview], ...] = field(init=False, repr=False)
    _uniq_gene_lengths: npt.NDArray[np.int32] = field(init=False, repr=False)
    _locus_queries: tuple[tuple[bytes, memoryview], ...] = field(init=False, repr=False)
    _not_extra_genes: npt.NDArray[np.bool_] = field(init=False, repr=False)
    _expected_per_locus: npt.NDArray[np.float32] = field(init=False, repr=False)
    _disallowed_loci: npt.NDArray[np.bool_] = field(init=False, repr=False)
    _expected_denom: npt.NDArray[np.float32] = field(init=False, repr=False)
    _expected_gene_offsets: npt.NDArray[np.int32] = field(init=False, repr=False)
    _expected_genes_flat: npt.NDArray[np.int32] = field(init=False, repr=False)
    _expected_bp_per_locus: npt.NDArray[np.int64] = field(init=False, repr=False)
    _gene_positions_i32: npt.NDArray[np.int32] = field(init=False, repr=False)
    _has_inactive_rule: npt.NDArray[np.bool_] = field(init=False, repr=False)
    _max_locus_length: int = field(init=False, repr=False)
    _db_name_bytes: bytes = field(init=False, repr=False)
    _db_version_bytes: bytes = field(init=False, repr=False)
    _db_organism_bytes: bytes = field(init=False, repr=False)

    def __post_init__(self) -> None:
        r"""Pre-populate database-invariant query slices, masks, CSR lookup tables, and UTF-8 metadata bytes."""
        db = self.db
        gene_mv = memoryview(db.genes.seqs)
        gene_queries = tuple(
            (b"", gene_mv[o : o + ln]) for o, ln in zip(db.genes.offsets.tolist(), db.genes.lengths.tolist())
        )
        u_idx = db.uniq_gene_indices
        uniq_queries = tuple(gene_queries[i] for i in u_idx.tolist())
        uniq_lens = db.genes.lengths[u_idx]
        uniq_lens.flags.writeable = False

        loci_mv = memoryview(db.loci.seqs)
        locus_queries = tuple(
            (b"", loci_mv[o : o + ln]) for o, ln in zip(db.loci.offsets.tolist(), db.loci.lengths.tolist())
        )

        not_extra = ~db.extra_genes
        not_extra.flags.writeable = False

        n_loci = len(db.loci)
        exp_counts_i32 = db.expected_genes_per_locus()
        exp_per_locus = exp_counts_i32.astype(np.float32)
        exp_per_locus.flags.writeable = False

        disallowed = exp_counts_i32 == 0
        disallowed.flags.writeable = False

        exp_denom = np.maximum(exp_per_locus, 1.0)
        exp_denom.flags.writeable = False

        exp_gene_offsets = np.empty(n_loci + 1, dtype=np.int32)
        exp_gene_offsets[0] = 0
        if n_loci > 0:
            np.cumsum(exp_counts_i32, out=exp_gene_offsets[1:])
        exp_gene_offsets.flags.writeable = False

        exp_genes_flat = np.flatnonzero(not_extra).astype(np.int32)
        exp_genes_flat.flags.writeable = False

        exp_bp = (
            np.bincount(db.gene_locus_indices[not_extra], weights=db.genes.lengths[not_extra], minlength=n_loci).astype(
                np.int64
            )
            if n_loci > 0
            else np.zeros(0, dtype=np.int64)
        )
        exp_bp.flags.writeable = False

        gene_pos_i32 = db.gene_positions.astype(np.int32)
        gene_pos_i32.flags.writeable = False

        has_inactive = (
            (db.phenotypes.inactive_masks.sum(axis=1) > 0) if len(db.phenotypes) > 0 else np.zeros(0, dtype=bool)
        )
        has_inactive.flags.writeable = False

        object.__setattr__(self, "_gene_queries", gene_queries)
        object.__setattr__(self, "_uniq_queries", uniq_queries)
        object.__setattr__(self, "_uniq_gene_lengths", uniq_lens)
        object.__setattr__(self, "_locus_queries", locus_queries)
        object.__setattr__(self, "_not_extra_genes", not_extra)
        object.__setattr__(self, "_expected_per_locus", exp_per_locus)
        object.__setattr__(self, "_disallowed_loci", disallowed)
        object.__setattr__(self, "_expected_denom", exp_denom)
        object.__setattr__(self, "_expected_gene_offsets", exp_gene_offsets)
        object.__setattr__(self, "_expected_genes_flat", exp_genes_flat)
        object.__setattr__(self, "_expected_bp_per_locus", exp_bp)
        object.__setattr__(self, "_gene_positions_i32", gene_pos_i32)
        object.__setattr__(self, "_has_inactive_rule", has_inactive)
        object.__setattr__(self, "_max_locus_length", db.max_locus_length)
        object.__setattr__(self, "_db_name_bytes", db.metadata.name.encode("utf-8"))
        object.__setattr__(self, "_db_version_bytes", db.metadata.version.encode("utf-8"))
        object.__setattr__(self, "_db_organism_bytes", db.metadata.organism.encode("utf-8"))

    def _seeding_kw(self) -> tuple[int, int]:
        r"""Return `(k, w)` minimizer parameters matching `self.preset` (`(15, 10)` when `None`)."""
        return _PRESET_KW.get(self.preset, (15, 10))

    def _expand_unique_gene_alignments(self, uniq_alns: Alignments) -> Alignments:
        r"""Expand alignments over deduplicated unique gene sequences back to global `db.genes` indices."""
        if len(uniq_alns) == 0:
            return Alignments.empty()
        u_ids = uniq_alns.q_name_ids
        u_offsets = self.db.uniq_gene_offsets
        counts = u_offsets[u_ids + 1] - u_offsets[u_ids]
        rep_aln_idx = np.repeat(np.arange(len(uniq_alns), dtype=np.int32), counts)

        group_starts = offsets_from_lengths(counts)
        intra = np.arange(len(rep_aln_idx), dtype=np.int32) - np.repeat(group_starts, counts)
        global_gene_ids = self.db.uniq_flat_gene_ids[np.repeat(u_offsets[u_ids], counts) + intra]

        sliced = uniq_alns[rep_aln_idx]
        return Alignments(
            q_name_ids=global_gene_ids,
            q_names_dict=self.db.genes.ids,
            q_lengths=self.db.genes.lengths[global_gene_ids],
            q_starts=sliced.q_starts,
            q_ends=sliced.q_ends,
            t_name_ids=sliced.t_name_ids,
            t_names_dict=sliced.t_names_dict,
            t_lengths=sliced.t_lengths,
            t_starts=sliced.t_starts,
            t_ends=sliced.t_ends,
            strands=sliced.strands,
            lengths=sliced.lengths,
            matches=sliced.matches,
            mismatches=sliced.mismatches,
            scores=sliced.scores,
            qualities=sliced.qualities,
            cigars=sliced.cigars,
            is_primary=sliced.is_primary,
            is_supplementary=sliced.is_supplementary,
            is_spliced=sliced.is_spliced,
            divergence=sliced.divergence,
            cs=sliced.cs,
            md=sliced.md,
        )

    def _align_global_gene_subset_with_cigar(
        self,
        genome: GenomeAssembly,
        contig_index: rammappy.Index,
        global_gene_indices: npt.NDArray[np.int32],
    ) -> Alignments:
        r"""Run `do_cigar=True` alignment strictly on `global_gene_indices` against `contig_index`."""
        if len(global_gene_indices) == 0 or len(genome.contigs) == 0:
            return Alignments.empty()
        aligner = Aligner(
            index=contig_index,
            preset=self.preset,
            do_cigar=True,
            do_cs=False,
            do_md=False,
            threads=self.threads,
        )
        lens = self.db.genes.lengths[global_gene_indices]
        gene_queries = self._gene_queries
        queries = [gene_queries[i] for i in global_gene_indices.tolist()]
        batch = aligner.map_batch(queries)
        sub_alns = Alignments.from_mapping_batch(
            q_names_dict=_EMPTY_NAMES,
            q_lengths_by_query=lens,
            t_names_dict=genome.contigs.ids,
            batch=batch,
            read_tags=False,
        )
        if len(sub_alns) == 0:
            return Alignments.empty()
        mapped_global_ids = global_gene_indices[sub_alns.q_name_ids]
        return Alignments(
            q_name_ids=mapped_global_ids,
            q_names_dict=self.db.genes.ids,
            q_lengths=self.db.genes.lengths[mapped_global_ids],
            q_starts=sub_alns.q_starts,
            q_ends=sub_alns.q_ends,
            t_name_ids=sub_alns.t_name_ids,
            t_names_dict=sub_alns.t_names_dict,
            t_lengths=sub_alns.t_lengths,
            t_starts=sub_alns.t_starts,
            t_ends=sub_alns.t_ends,
            strands=sub_alns.strands,
            lengths=sub_alns.lengths,
            matches=sub_alns.matches,
            mismatches=sub_alns.mismatches,
            scores=sub_alns.scores,
            qualities=sub_alns.qualities,
            cigars=sub_alns.cigars,
            is_primary=sub_alns.is_primary,
            is_supplementary=sub_alns.is_supplementary,
            is_spliced=sub_alns.is_spliced,
            divergence=sub_alns.divergence,
            cs=None,
            md=None,
        )

    def align_genes(self, genome: GenomeAssembly | str | Path) -> Alignments:
        r"""Map all reference database genes against `genome` (`do_cigar=False`) and return chain `Alignments`.

        Args:
            genome (GenomeAssembly | str | Path): Target genome assembly or FASTA file path.

        Returns:
            Alignments: Unfiltered gene-to-contig [`Alignments`][kaptive.core.alignment.Alignments] batch.
        """
        genome_obj = GenomeAssembly.ensure(genome)
        if len(self._uniq_queries) == 0 or len(genome_obj.contigs) == 0:
            return Alignments.empty()
        k, w = self._seeding_kw()
        contig_index = genome_obj.get_rammappy_index(k=k, w=w, threads=self.threads)
        aligner = Aligner(
            index=contig_index,
            preset=self.preset,
            do_cigar=False,
            do_cs=False,
            do_md=False,
            threads=self.threads,
        )
        batch = aligner.map_batch(self._uniq_queries)
        uniq_alns = Alignments.from_mapping_batch(
            q_names_dict=_EMPTY_NAMES,
            q_lengths_by_query=self._uniq_gene_lengths,
            t_names_dict=genome_obj.contigs.ids,
            batch=batch,
            read_tags=False,
        )
        return self._expand_unique_gene_alignments(uniq_alns)

    def score_and_reconstruct(
        self,
        genome: GenomeAssembly,
        gene_alns: Alignments,
        *,
        exclude_locus_mask: npt.NDArray[np.bool_] | None = None,
    ) -> SerotypingResult | None:
        r"""Score candidate loci, reconstruct locus pieces, and evaluate phenotype from `gene_alns`.

        Args:
            genome (GenomeAssembly): Target genome assembly corresponding to `gene_alns`.
            gene_alns (Alignments): Precomputed alignments from
                [`align_genes`][kaptive.serotyping.core.Serotyper.align_genes].
            exclude_locus_mask (npt.NDArray[np.bool_] | None): Optional boolean mask over `db.loci` excluding
                loci from candidate selection (e.g. Leave-One-Locus-Out validation). Defaults to `None`.

        Returns:
            SerotypingResult | None: Complete serotyping call, or `None` if no valid candidate loci score `> 0`.
        """
        n_loci = len(self.db.loci)
        disallowed_loci = (
            self._disallowed_loci if exclude_locus_mask is None else (self._disallowed_loci | exclude_locus_mask)
        )
        if bool(np.all(disallowed_loci)) or len(gene_alns) == 0:
            return None
        not_extra_genes = self._not_extra_genes

        # Stage 1: Gene-level candidate scoring (v3.0.0b6 parity: blen/q_len >= min_gene_coverage, linear completeness)
        locus_scores = np.zeros(n_loci, dtype=np.float64)
        locus_counts = np.zeros(n_loci, dtype=np.float32)

        blen_covs = gene_alns.lengths / np.maximum(1, gene_alns.q_lengths)
        valid_cov_mask = blen_covs >= self.min_gene_coverage
        cov_filtered_alns = gene_alns[valid_cov_mask]
        if len(cov_filtered_alns) > 0:
            valid_matches = cov_filtered_alns.matches
            valid_scores = cov_filtered_alns.scores
            valid_gene_indices = cov_filtered_alns.q_name_ids

            # Best alignment per gene by mlen (tie-breaker: score), matching v3.0.0b6
            order = np.lexsort((-valid_scores, -valid_matches, valid_gene_indices))
            valid_gene_indices = valid_gene_indices[order]
            valid_scores = valid_scores[order]

            _, unique_indices = np.unique(valid_gene_indices, return_index=True)
            best_gene_indices = valid_gene_indices[unique_indices]
            best_scores = np.maximum(0.0, valid_scores[unique_indices].astype(np.float64))

            valid_locus_indices = self.db.gene_locus_indices[best_gene_indices]
            valid_not_extra = not_extra_genes[best_gene_indices]

            np.add.at(
                locus_scores,
                valid_locus_indices[valid_not_extra],
                best_scores[valid_not_extra],
            )
            matched_expected_genes = best_gene_indices[valid_not_extra]
            np.add.at(locus_counts, self.db.gene_locus_indices[matched_expected_genes], 1.0)

        locus_completeness = locus_counts / self._expected_denom
        final_locus_scores = locus_scores * locus_completeness
        final_locus_scores[disallowed_loci] = -1.0

        max_gene_score = float(np.max(final_locus_scores))
        if max_gene_score <= 0.0:
            return None

        positive_cands = np.flatnonzero((final_locus_scores > 0.0) & (~disallowed_loci))
        cand_indices = positive_cands[np.argsort(-final_locus_scores[positive_cands])][: max(1, self.n_best)]

        # Stage 2: Full-length locus discrimination (do_cigar=True, argmax(AS)) & LocusPieces reconstruction -----------
        best_locus_idx = int(cand_indices[0])
        best_dp_score: float = -1.0
        weight_stage2_completeness = bool(np.max(locus_completeness[cand_indices]) >= 0.75)
        best_piece_tuples: tuple[list[int], list[int], list[int], list[int]] = ([], [], [], [])
        max_locus_len = self._max_locus_length

        k, w = self._seeding_kw()
        contig_index: rammappy.Index | None = None
        if len(genome.contigs) > 0:
            contig_index = genome.get_rammappy_index(k=k, w=w, threads=self.threads)
            locus_aligner = Aligner(
                index=contig_index,
                preset=self.preset,
                do_cigar=True,
                do_cs=False,
                do_md=False,
                threads=self.threads,
            )
            cand_lens = self.db.loci.lengths[cand_indices]
            locus_queries = self._locus_queries
            cand_queries = [locus_queries[i] for i in cand_indices.tolist()]
            loc_batch = locus_aligner.map_batch(cand_queries)
            loc_alns = Alignments.from_mapping_batch(
                q_names_dict=self.db.loci.ids[cand_indices],
                q_lengths_by_query=cand_lens,
                t_names_dict=genome.contigs.ids,
                batch=loc_batch,
                read_tags=False,
            )
            if len(loc_alns) > 0:
                loc_alns = loc_alns.cull_overlaps(
                    by_query=False,
                    group_by=loc_alns.q_name_ids,
                    max_overlap_fraction=0.1,
                )
                loc_alns = loc_alns.cull_overlaps(by_query=True, max_overlap_fraction=0.1)

                all_q_ids = gene_alns.q_name_ids
                for local_i, global_l_idx_np in enumerate(cand_indices):
                    g_l_idx = int(global_l_idx_np)
                    sub = loc_alns[loc_alns.q_name_ids == local_i]
                    if len(sub) == 0:
                        continue

                    # Merge co-linear hits on the same contig and strand within db.max_locus_length
                    group_key = sub.t_name_ids * 2 + (sub.strands > 0).astype(np.int32)
                    cluster_ids = sub.to_intervals(by_query=False).cluster_spatial(
                        tolerance=max_locus_len,
                        group_by=group_key,
                    )

                    exp_g_mask = (self.db.gene_locus_indices[all_q_ids] == g_l_idx) & not_extra_genes[all_q_ids]
                    exp_va = gene_alns[exp_g_mask]
                    if len(exp_va) > 0:
                        eo = np.lexsort((-exp_va.scores, exp_va.q_name_ids))
                        _, eu = np.unique(exp_va.q_name_ids[eo], return_index=True)
                        prim_exp = exp_va[eo[eu]]
                    else:
                        prim_exp = Alignments.empty()

                    p_ctgs: list[int] = []
                    p_starts: list[int] = []
                    p_ends: list[int] = []
                    p_strands: list[int] = []
                    p_qorder: list[int] = []
                    cand_dp_score = 0

                    for cid in np.unique(cluster_ids):
                        cm = cluster_ids == cid
                        ctg_id = int(sub.t_name_ids[cm][0])
                        st = int(np.min(sub.t_starts[cm]))
                        en = int(np.max(sub.t_ends[cm]))
                        strand_val = int(sub.strands[cm][0])
                        piece_score = int(np.sum(sub.scores[cm]))

                        if len(prim_exp) > 0:
                            has_gene = bool(
                                np.any(
                                    (prim_exp.t_name_ids == ctg_id)
                                    & (prim_exp.t_starts <= en)
                                    & (prim_exp.t_ends >= st)
                                )
                            )
                            if not has_gene:
                                continue

                        cand_dp_score += piece_score
                        p_ctgs.append(ctg_id)
                        p_starts.append(st)
                        p_ends.append(en)
                        p_strands.append(strand_val)
                        p_qorder.append(int(np.min(sub.q_starts[cm])))

                    cand_rank_score = (
                        float(cand_dp_score) * float(locus_completeness[g_l_idx])
                        if weight_stage2_completeness
                        else float(cand_dp_score)
                    )
                    if p_ctgs and cand_rank_score > best_dp_score:
                        best_dp_score = cand_rank_score
                        best_locus_idx = g_l_idx
                        ord_p = np.argsort(p_qorder)
                        best_piece_tuples = (
                            [p_ctgs[i] for i in ord_p],
                            [p_starts[i] for i in ord_p],
                            [p_ends[i] for i in ord_p],
                            [p_strands[i] for i in ord_p],
                        )

        best_locus_name = bytes(self.db.loci.ids[best_locus_idx])
        best_locus_score_val = (
            float(best_dp_score) if best_dp_score >= 0.0 else float(final_locus_scores[best_locus_idx])
        )

        e_off = int(self._expected_gene_offsets[best_locus_idx])
        e_end = int(self._expected_gene_offsets[best_locus_idx + 1])
        expected_gene_indices = self._expected_genes_flat[e_off:e_end]
        expected_gene_count = e_end - e_off

        # Phase 2: Targeted do_cigar=True gene alignment strictly on surviving candidate genes -------------------------
        if contig_index is not None and len(gene_alns.cigars.data) == 0:
            raw_ids = gene_alns.q_name_ids
            is_best_exp_raw = (self.db.gene_locus_indices[raw_ids] == best_locus_idx) & not_extra_genes[raw_ids]
            is_extra_raw = self.db.extra_genes[raw_ids]

            exp_chain_idx = np.flatnonzero(is_best_exp_raw).astype(np.int32)
            extra_gene_cands = np.unique(raw_ids[is_extra_raw])

            other_chain_idx = np.flatnonzero(~is_best_exp_raw & ~is_extra_raw).astype(np.int32)
            if len(exp_chain_idx) > 0 and len(other_chain_idx) > 0:
                drop_vs_exp = _overlaps_any_kept_kernel(
                    other_chain_idx,
                    exp_chain_idx,
                    gene_alns.t_name_ids,
                    gene_alns.t_starts,
                    gene_alns.t_ends,
                    0.5,
                )
                other_chain_idx = other_chain_idx[~drop_vs_exp]
            if len(other_chain_idx) > 1:
                other_chain_idx = _cull_subset_indices(other_chain_idx, gene_alns, max_overlap_fraction=0.5)
            other_gene_cands = np.unique(raw_ids[other_chain_idx])

            subset_global_genes = np.unique(
                np.concatenate((expected_gene_indices, extra_gene_cands, other_gene_cands))
            ).astype(np.int32)
            cigar_gene_alns = self._align_global_gene_subset_with_cigar(genome, contig_index, subset_global_genes)
        else:
            cigar_gene_alns = gene_alns

        # Operon-safe priority culling matching v3.0.0b6 cull_filtered -------------------------------------------------
        all_cig_idx = np.arange(len(cigar_gene_alns), dtype=np.int32)
        cig_gene_ids = cigar_gene_alns.q_name_ids
        exp_cig_mask = (self.db.gene_locus_indices[cig_gene_ids] == best_locus_idx) & not_extra_genes[cig_gene_ids]
        extra_cig_mask = self.db.extra_genes[cig_gene_ids]

        exp_idx = all_cig_idx[exp_cig_mask]
        if len(exp_idx) > 1:
            exp_idx = _cull_subset_indices(
                exp_idx,
                cigar_gene_alns,
                max_overlap_fraction=0.1,
                secondary_group_by=cigar_gene_alns.q_name_ids[exp_idx],
            )
            exp_idx = _cull_subset_indices(exp_idx, cigar_gene_alns, max_overlap_fraction=0.5)

        extra_idx = all_cig_idx[extra_cig_mask]
        if len(extra_idx) > 1:
            # v3.0.0b6: best alignment per extra gene by mlen
            ex_ord = np.lexsort(
                (
                    -cigar_gene_alns.scores[extra_idx],
                    -cigar_gene_alns.matches[extra_idx],
                    cigar_gene_alns.q_name_ids[extra_idx],
                )
            )
            _, ex_uniq = np.unique(cigar_gene_alns.q_name_ids[extra_idx[ex_ord]], return_index=True)
            extra_idx = extra_idx[ex_ord[ex_uniq]]

        other_idx = np.concatenate((extra_idx, all_cig_idx[~exp_cig_mask & ~extra_cig_mask]))
        if len(other_idx) > 1:
            other_idx = _cull_subset_indices(other_idx, cigar_gene_alns, max_overlap_fraction=0.1)
        if len(exp_idx) > 0 and len(other_idx) > 0:
            drop_other = _overlaps_any_kept_kernel(
                other_idx,
                exp_idx,
                cigar_gene_alns.t_name_ids,
                cigar_gene_alns.t_starts,
                cigar_gene_alns.t_ends,
                0.1,
            )
            other_idx = other_idx[~drop_other]

        final_kept_idx = np.concatenate((exp_idx, other_idx))
        culled_alns = cigar_gene_alns[final_kept_idx] if len(final_kept_idx) > 0 else Alignments.empty()

        # Re-extract arrays for the culled batch
        culled_gene_indices = culled_alns.q_name_ids
        t_indices = culled_alns.t_name_ids.astype(np.uint32)
        culled_intervals = culled_alns.to_intervals(by_query=False)
        is_expected = (self.db.gene_locus_indices[culled_gene_indices] == best_locus_idx) & not_extra_genes[
            culled_gene_indices
        ]
        is_extra = self.db.extra_genes[culled_gene_indices]

        # Fallback to spatial clustering of expected genes if full-locus alignment produced 0 pieces
        if best_piece_tuples[0]:
            l_ctg_indices, l_starts, l_ends, l_strands = best_piece_tuples
            locus_pieces = LocusPieces(
                ctg_indices=np.array(l_ctg_indices, dtype=np.uint32),
                starts=np.array(l_starts, dtype=np.int32),
                ends=np.array(l_ends, dtype=np.int32),
                strands=np.array(l_strands, dtype=np.int8),
            )
        else:
            piece_ids = culled_intervals.cluster_spatial(tolerance=max_locus_len, group_by=t_indices)
            valid_cluster_ids = np.unique(piece_ids[is_expected])
            primary_expected = np.zeros(len(culled_alns), dtype=bool)
            is_expected_hits = np.where(is_expected)[0]
            if len(is_expected_hits) > 0:
                exp_gene_indices = culled_gene_indices[is_expected_hits]
                exp_scores = culled_alns.scores[is_expected_hits]
                order = np.lexsort((-exp_scores, exp_gene_indices))
                _, unique_indices = np.unique(exp_gene_indices[order], return_index=True)
                primary_expected[is_expected_hits[order[unique_indices]]] = True

            fb_ctgs: list[int] = []
            fb_starts: list[int] = []
            fb_ends: list[int] = []
            fb_strands: list[int] = []
            fb_expected_means: list[float] = []
            for c_id in valid_cluster_ids:
                piece_mask = piece_ids == c_id
                piece_primary = piece_mask & primary_expected
                if np.any(piece_primary):
                    fb_ctgs.append(int(t_indices[piece_mask][0]))
                    fb_starts.append(int(np.min(culled_intervals.starts[piece_primary])))
                    fb_ends.append(int(np.max(culled_intervals.ends[piece_primary])))
                    exp_genes = culled_gene_indices[piece_primary]
                    fb_expected_means.append(float(np.mean(self.db.gene_positions[exp_genes])))
                    exp_strands = self.db.gene_intervals.strands[exp_genes]
                    found_strands = culled_alns.strands[piece_primary]
                    fb_strands.append(-1 if np.sum(found_strands * exp_strands) < 0 else 1)

            piece_order = np.argsort(fb_expected_means)
            locus_pieces = LocusPieces(
                ctg_indices=np.array(fb_ctgs, dtype=np.uint32)[piece_order],
                starts=np.array(fb_starts, dtype=np.int32)[piece_order],
                ends=np.array(fb_ends, dtype=np.int32)[piece_order],
                strands=np.array(fb_strands, dtype=np.int8)[piece_order],
            )

        # Compute is_inside (strictly > 0 bp overlap, excluding extra genes) & expand LocusPieces outward (v3.0.0b6)
        is_inside = np.zeros(len(culled_alns), dtype=bool)
        if len(locus_pieces) > 0 and len(culled_alns) > 0:
            exp_p_starts = locus_pieces.starts.copy()
            exp_p_ends = locus_pieces.ends.copy()
            bounds_changed = False
            for p_i in range(len(locus_pieces)):
                on_ctg = t_indices == locus_pieces.ctg_indices[p_i]
                ov_mask = (
                    on_ctg
                    & (~is_extra)
                    & (
                        np.minimum(culled_intervals.ends, exp_p_ends[p_i])
                        > np.maximum(culled_intervals.starts, exp_p_starts[p_i])
                    )
                )
                if np.any(ov_mask):
                    new_s = min(int(exp_p_starts[p_i]), int(np.min(culled_intervals.starts[ov_mask])))
                    new_e = max(int(exp_p_ends[p_i]), int(np.max(culled_intervals.ends[ov_mask])))
                    if new_s != int(exp_p_starts[p_i]) or new_e != int(exp_p_ends[p_i]):
                        exp_p_starts[p_i] = new_s
                        exp_p_ends[p_i] = new_e
                        bounds_changed = True
                    is_inside |= ov_mask
            if bounds_changed:
                locus_pieces = LocusPieces(
                    ctg_indices=locus_pieces.ctg_indices,
                    starts=exp_p_starts,
                    ends=exp_p_ends,
                    strands=locus_pieces.strands,
                )

        # Calculate actual locus completeness from expected genes found inside the reconstructed locus
        found_inside_unique = np.unique(culled_gene_indices[is_expected & is_inside])
        actual_locus_completeness = len(found_inside_unique) / expected_gene_count if expected_gene_count > 0 else 1.0

        # Extract gene nucleotides & translate up front so coverages reflect stop-truncated protein coverage directly
        gene_ids_arr = self.db.genes.ids[culled_gene_indices]
        gene_seqs = genome.contigs.extract_intervals(
            t_indices,
            culled_intervals,
            new_ids=gene_ids_arr,
        )
        # Translate nucleotides to amino acids, compensating for the reading frames of the alignments
        # Truncate at the first stop codon to match Old Kaptive's behavior, which prevents frameshifts
        # from pulling down the identity score of the valid upstream alignment.
        prot_seqs = gene_seqs.translate(frames=(-culled_alns.q_starts) % 3, to_stop=True)
        ref_prot_lengths = self.db.ref_prot_lengths[culled_gene_indices]
        prot_covs = prot_seqs.lengths / ref_prot_lengths
        coverages = np.clip(prot_covs * 100.0, 0.0, 100.0).astype(np.float32)

        gene_hits = GeneHits(
            gene_indices=culled_gene_indices,
            q_starts=culled_alns.q_starts,
            q_ends=culled_alns.q_ends,
            t_indices=t_indices,
            t_starts=culled_alns.t_starts,
            t_ends=culled_alns.t_ends,
            strands=culled_alns.strands,
            is_expected=is_expected,
            is_inside=is_inside,
            is_extra=is_extra,
            expected_positions=self._gene_positions_i32[culled_gene_indices],
            expected_strands=self.db.gene_intervals.strands[culled_gene_indices],
            gene_ids=gene_ids_arr,
            cluster_names=self.db.cluster_keys[self.db.gene_cluster_ids[culled_gene_indices]],
            product_descriptions=self.db.description_keys[self.db.gene_description_ids[culled_gene_indices]],
            coverages=coverages,
        )

        # Locus extraction phase ---------------------------------------------------------------------------------------
        if len(locus_pieces) > 0:  # Extract locus sequences using the batched SoA locus pieces
            locus_seqs = genome.contigs.extract(
                locus_pieces.ctg_indices,
                locus_pieces.starts,
                locus_pieces.ends,
                locus_pieces.strands,
            )
        else:
            locus_seqs = Sequences.empty()

        # Expected-gene coding coverage (v3.0.0b6 parity: immune to intra-locus IS/foreign insertions) & length delta
        assem_len = np.sum(locus_pieces.ends - locus_pieces.starts)
        ref_len = self.db.loci.lengths[best_locus_idx]
        ref_expected_bp = int(self._expected_bp_per_locus[best_locus_idx])
        exp_in_mask = is_expected & is_inside
        found_expected_bp = int(np.sum(culled_alns.t_ends[exp_in_mask] - culled_alns.t_starts[exp_in_mask]))
        pcov = float(min(100.0, (found_expected_bp / ref_expected_bp) * 100.0)) if ref_expected_bp > 0 else 0.0
        if len(locus_pieces) == 1:
            length_discrepancy = float(assem_len - ref_len)
        else:
            length_discrepancy = float("nan")

        # Gene state phase ---------------------------------------------------------------------------------------------
        gene_states = np.full(len(gene_hits), GeneState.NORMAL.value, dtype=np.int8)
        is_partial = culled_alns.is_partial(self.partial_edge_tolerance)

        # Contig-edge partial hits and unexpected genes outside the locus are excluded from truncation (v3.0.0 parity)
        is_out_unexpected = (~gene_hits.is_inside) & (~gene_hits.is_expected) & (~gene_hits.is_extra)
        is_truncated = (~is_partial) & (~is_out_unexpected) & (prot_covs < self.truncation_threshold)
        gene_states[is_partial] = GeneState.PARTIAL.value
        gene_states[is_truncated] = GeneState.TRUNCATED.value
        prot_alns = self.protein_aligner.align_indexed(
            prot_seqs,
            self.db.translations,
            target_indices=gene_hits.gene_indices,
        )
        prot_idents = prot_alns.pidents.astype(np.float32)

        # Drop genes outside the locus that fall below the identity threshold,
        # mirroring Old Kaptive's behavior of ignoring spurious homologies
        is_spurious = (~gene_hits.is_inside) & (prot_idents < self.db.metadata.id_threshold)
        if np.any(is_spurious):
            keep_mask = ~is_spurious
            gene_hits = gene_hits[keep_mask]
            gene_seqs = gene_seqs[keep_mask]
            prot_seqs = prot_seqs[keep_mask]
            gene_states = gene_states[keep_mask]
            prot_idents = prot_idents[keep_mask]

        # Identify missing expected genes (absent from both inside and non-spurious outside hits, matching Kaptive 3.0)
        found_expected_indices = np.unique(gene_hits.gene_indices[gene_hits.is_expected])
        missing_indices = np.setdiff1d(expected_gene_indices, found_expected_indices, assume_unique=True)
        missing_expected_genes = self.db.genes.ids[missing_indices]

        # Normal genes that fall below the identity threshold are considered NOVEL
        below_threshold = (gene_states == GeneState.NORMAL.value) & (prot_idents < self.db.metadata.id_threshold)
        gene_states[below_threshold] = GeneState.NOVEL.value
        exp_in_pidents = prot_idents[gene_hits.is_expected & gene_hits.is_inside]
        pident = float(np.mean(exp_in_pidents)) if exp_in_pidents.size > 0 else 0.0

        # Phenotype Evaluation phase -----------------------------------------------------------------------------------
        base_phenotype = bytes(self.db.serotypes[best_locus_idx])
        phenotypes = self.db.phenotypes

        if len(phenotypes) > 0:
            # Extra-gene rules require all specified extra gene clusters to be present and non-truncated (v3.0.0 parity)
            q_extra_active = np.zeros(len(self.db.cluster_keys), dtype=np.int8)
            is_extra_active = gene_hits.is_extra & (gene_states != GeneState.TRUNCATED.value)
            if np.any(is_extra_active):
                q_extra_active[self.db.gene_cluster_ids[gene_hits.gene_indices[is_extra_active]]] = 1

            locus_match = phenotypes.locus_masks[:, best_locus_idx]
            extra_match = np.dot(phenotypes.extra_masks, q_extra_active) == phenotypes.extra_counts

            # Inactive-gene rules fire strictly on observed TRUNCATED expected genes (never on missing '-' or NOVEL '*')
            q_exp_truncated = np.zeros(len(self.db.cluster_keys), dtype=np.int8)
            is_exp_truncated = gene_hits.is_expected & (gene_states == GeneState.TRUNCATED.value)
            if np.any(is_exp_truncated):
                q_exp_truncated[self.db.gene_cluster_ids[gene_hits.gene_indices[is_exp_truncated]]] = 1

            expected_mask = np.zeros(len(self.db.cluster_keys), dtype=np.int8)
            expected_clusters = self.db.gene_cluster_ids[expected_gene_indices]
            expected_mask[expected_clusters] = 1

            applicable_inactive_masks = phenotypes.inactive_masks & expected_mask
            has_applicable_inactive = applicable_inactive_masks.sum(axis=1) > 0
            inactive_hits = np.dot(applicable_inactive_masks, q_exp_truncated)

            inactive_match = (~self._has_inactive_rule) | (has_applicable_inactive & (inactive_hits > 0))

            if np.any(valid_mask := locus_match & extra_match & inactive_match):
                valid_indices = np.where(valid_mask)[0]
                is_suffix = phenotypes.as_suffix[valid_indices]

                if len(replacements := valid_indices[~is_suffix]) > 0:
                    rep_scores = phenotypes.priorities[replacements].astype(np.int32) * 128 + phenotypes.extra_counts[
                        replacements
                    ].astype(np.int32)
                    best_rep_idx = replacements[np.argmax(rep_scores)]
                    base_phenotype = bytes(phenotypes.ids[best_rep_idx])

                if len(suffixes := valid_indices[is_suffix]) > 0:
                    sorted_suffixes = suffixes[np.argsort(-phenotypes.priorities[suffixes])]
                    suffix_bytes = b"".join(bytes(phenotypes.ids[i]) for i in sorted_suffixes)
                    base_phenotype = base_phenotype + suffix_bytes

        # Confidence evaluation phase ----------------------------------------------------------------------------------
        typeable = True
        if actual_locus_completeness < self.min_completeness:
            typeable = False

        # Truncated unexpected genes do not count towards the limit, mirroring Old Kaptive
        is_unexpected = gene_hits.is_inside & ~gene_hits.is_expected & ~gene_hits.is_extra
        is_not_truncated = gene_states != GeneState.TRUNCATED.value
        unexpected_count = np.count_nonzero(is_unexpected & is_not_truncated)
        if unexpected_count > self.max_other_genes:
            typeable = False

        # 3. Check for any expected genes in locus falling below the identity threshold (v3.0.0b6 parity)
        if not self.allow_below_threshold:
            if np.any(gene_hits.is_inside & gene_hits.is_expected & (gene_states == GeneState.NOVEL.value)):
                typeable = False

        # Return result object -----------------------------------------------------------------------------------------
        return SerotypingResult(
            kaptive_version=_KAPTIVE_VERSION_BYTES,
            database_name=self._db_name_bytes,
            database_version=self._db_version_bytes,
            database_organism=self._db_organism_bytes,
            database_taxon=self.db.metadata.taxon,
            genome=genome.id,
            best_locus_idx=best_locus_idx,
            best_locus_name=best_locus_name,
            best_locus_score=best_locus_score_val,
            best_locus_completeness=actual_locus_completeness,
            length_discrepancy=length_discrepancy,
            gene_hits=gene_hits,
            gene_states=gene_states,
            locus_pieces=locus_pieces,
            locus_seqs=locus_seqs,
            gene_seqs=gene_seqs,
            translations=prot_seqs,
            percent_identity=pident,
            percent_coverage=pcov,
            protein_identities=prot_idents,
            phenotype=base_phenotype,
            typeable=typeable,
            missing_expected_genes=missing_expected_genes,
            expected_gene_count=expected_gene_count,
            id_threshold=float(self.db.metadata.id_threshold),
        )

    def __call__(self, genome: GenomeAssembly | str | Path) -> SerotypingResult | None:
        r"""Perform *in silico* serotyping on a target bacterial genome assembly.

        Maps reference locus genes against the provided genome assembly, ranks candidate loci,
        reconstructs locus boundaries, evaluates gene integrity and amino acid identity, and resolves
        the predicted serotype phenotype.

        Args:
            genome (GenomeAssembly | str | Path): Target genome assembly as a
                [`GenomeAssembly`][kaptive.core.genome.GenomeAssembly] instance or filesystem path (`str` or `Path`)
                to a FASTA file.

        Returns:
            SerotypingResult | None: Complete serotyping analysis result containing best matching locus, predicted
                phenotype, gene hit classifications, spatial locus pieces, and confidence metrics.

        Raises:
            FileNotFoundError: If `genome` is passed as a file path that does not exist on disk.
            ValueError: If the genome assembly contains no valid contigs or sequence data cannot be parsed.
        """
        genome_obj = GenomeAssembly.ensure(genome)
        return self.score_and_reconstruct(genome_obj, self.align_genes(genome_obj))


# Kernels & Helpers ----------------------------------------------------------------------------------------------------
def _cull_subset_indices(
    subset_idx: npt.NDArray[np.int32],
    alns: Alignments,
    max_overlap_fraction: float,
    secondary_group_by: npt.NDArray[np.int32] | None = None,
) -> npt.NDArray[np.int32]:
    r"""Greedily cull overlapping alignments in index space without slicing `Alignments` containers."""
    n = len(subset_idx)
    if n < 2:
        return subset_idx
    order = np.lexsort(
        (
            -alns.qualities[subset_idx],
            -alns.matches[subset_idx],
            -alns.scores[subset_idx].astype(np.float64),
        )
    ).astype(np.int32)
    sec_group = np.zeros(n, dtype=np.int32) if secondary_group_by is None else secondary_group_by
    kept = _cull_overlaps_kernel(
        order,
        alns.t_name_ids[subset_idx],
        sec_group,
        alns.t_starts[subset_idx],
        alns.t_ends[subset_idx],
        max_overlap_fraction,
        n,
    )
    return subset_idx[kept]


@njit(cache=True, nogil=True)
def _overlaps_any_kept_kernel(
    cand_idx: npt.NDArray[np.int32],
    kept_idx: npt.NDArray[np.int32],
    t_name_ids: npt.NDArray[np.int32],
    starts: npt.NDArray[np.int32],
    ends: npt.NDArray[np.int32],
    max_overlap_fraction: float,
) -> npt.NDArray[np.bool_]:
    r"""Return boolean mask of `cand_idx` entries overlapping any `kept_idx` entry beyond `max_overlap_fraction`."""
    n_cand = len(cand_idx)
    n_kept = len(kept_idx)
    overlaps = np.zeros(n_cand, dtype=np.bool_)
    for i in range(n_cand):
        ci = cand_idx[i]
        ct = t_name_ids[ci]
        cs = starts[ci]
        ce = ends[ci]
        clen = ce - cs
        for j in range(n_kept):
            ki = kept_idx[j]
            if t_name_ids[ki] != ct:
                continue
            ks = starts[ki]
            ke = ends[ki]
            ov = min(ce, ke) - max(cs, ks)
            if ov > 0:
                shorter = min(clen, ke - ks)
                denom = shorter if shorter > 1 else 1
                if (ov / denom) > max_overlap_fraction:
                    overlaps[i] = True
                    break
    return overlaps
