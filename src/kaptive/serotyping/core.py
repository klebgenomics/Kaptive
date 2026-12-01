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

from pathlib import Path

import numpy as np
import numpy.typing as npt
import rammappy
from rammappy.align import Aligner
from rammappy.options import MapOptions

from kaptive import __version__
from kaptive.core.alignment import Alignments
from kaptive.core.genome import GenomeAssembly
from kaptive.core.pairwise import PairwiseAligner
from kaptive.core.seq import Sequences
from kaptive.db import Database
from kaptive.serotyping.models import (
    GeneHits,
    GeneState,
    LocusPieces,
    SerotypingResult,
)


class Serotyper:
    r"""High-performance *in silico* serotyping engine for bacterial genome assemblies.

    The [`Serotyper`][kaptive.serotyping.core.Serotyper] utilizes a reference database
    ([`Database`][kaptive.db.Database]) containing surface antigen locus definitions, reference gene sequences,
    and phenotypic rules to evaluate input assemblies ([`GenomeAssembly`][kaptive.core.genome.GenomeAssembly]).

    It executes a four-phase serotyping pipeline:

    1. **Mapping & Scoring**: Maps reference genes to assembly contigs using `rammappy`, culls overlapping hits,
       and ranks candidate loci based on gene coverage and locus completeness.
    2. **Locus Reconstruction**: Clusters gene hits spatially to bound locus regions into
       [`LocusPieces`][kaptive.serotyping.models.LocusPieces] and identifies missing or unexpected genes inside/outside
       locus boundaries.
    3. **Gene State & Identity Evaluation**: Translates gene alignments, performs protein-level pairwise alignment
       with [`PairwiseAligner`][kaptive.core.pairwise.PairwiseAligner], assesses frame shifts and truncations, and
       assigns [`GeneState`][kaptive.serotyping.models.GeneState] (NORMAL, PARTIAL, TRUNCATED, NOVEL).
    4. **Phenotype & Confidence Scoring**: Applies phenotypic rules (e.g. active/inactive gene clusters) and
       determines overall serotype typeability.

    Attributes:
        max_other_genes (int): Maximum allowed unexpected genes inside locus before classifying sample as untypeable.
        min_completeness (float): Minimum locus completeness fraction required for typeability call.
        allow_below_threshold (bool): Whether to permit genes falling below identity threshold while remaining typeable.
        preset (rammappy.Preset | None): Custom `rammappy` alignment preset, if specified.
        scoring_metric (str): Scoring metric used for locus scoring (default `"scores"`).
        min_gene_coverage (float): Minimum query coverage fraction required for gene alignments to be considered valid.
        partial_edge_tolerance (int): Base pair distance tolerance from contig boundaries for identifying partial genes.
        threads (int): Number of worker threads for `rammappy` indexing and alignment (`0` for all cores).
    """

    def __init__(
        self,
        db: Database,
        max_other_genes: int = 1,
        min_completeness: float = 0.5,
        allow_below_threshold: bool = False,
        preset: rammappy.Preset | None = None,
        scoring_metric: str = "scores",
        min_gene_coverage: float = 0.20,
        partial_edge_tolerance: int = 5,
        threads: int = 1,
    ) -> None:
        r"""Initialize the serotyping engine with a reference database and search parameters.

        Args:
            db (Database): The reference surface antigen database containing loci, genes, and phenotype definitions.
                See [`Database`][kaptive.db.Database].
            max_other_genes (int): Maximum allowed unexpected genes inside the locus boundary before flagging as
                untypeable. Defaults to `1`.
            min_completeness (float): Minimum proportion of expected locus genes required to consider the call
                typeable. Defaults to `0.5`.
            allow_below_threshold (bool): If `False`, any gene inside the locus falling below the identity threshold
                makes the result untypeable. Defaults to `False`.
            preset (rammappy.Preset | None): Optional `rammappy` mapping preset. Defaults to `None`.
            scoring_metric (str): Scoring metric used for candidate locus ranking. Defaults to `"scores"`.
            min_gene_coverage (float): Minimum gene alignment query coverage fraction (0.0 to 1.0) for valid scoring.
                Defaults to `0.20`.
            partial_edge_tolerance (int): Distance tolerance in base pairs from contig edges to classify a hit
                as partial. Defaults to `5`.
            threads (int): Number of worker threads for `rammappy` (`0` for all available cores). Defaults to `1`.
        """
        self._db: Database = db
        self.max_other_genes: int = max_other_genes
        self.min_completeness: float = min_completeness
        self.allow_below_threshold: bool = allow_below_threshold
        self.preset: rammappy.Preset | None = preset
        self.scoring_metric: str = scoring_metric
        self.min_gene_coverage: float = min_gene_coverage
        self.partial_edge_tolerance: int = partial_edge_tolerance
        self.threads: int = threads
        self._protein_aligner = PairwiseAligner()
        self._kaptive_version_bytes: bytes = __version__.encode("utf-8")
        self._db_name_bytes: bytes = self._db.metadata.name.encode("utf-8")
        self._db_version_bytes: bytes = self._db.metadata.version.encode("utf-8")
        self._db_organism_bytes: bytes = self._db.metadata.organism.encode("utf-8")

        # Count expected genes per locus for weighting and mark Extra-genes pseudo-loci
        n_loci = len(self._db.loci)
        expected_per_locus = np.zeros(n_loci, dtype=np.float32)
        np.add.at(
            expected_per_locus,
            self._db.gene_locus_indices[~self._db.extra_genes],
            1.0,
        )
        extra_locus_mask = expected_per_locus == 0.0
        extra_locus_mask.flags.writeable = False
        self._extra_locus_mask: npt.NDArray[np.bool_] = extra_locus_mask

        expected_per_locus = np.maximum(expected_per_locus, 1.0)
        expected_per_locus.flags.writeable = False
        self._expected_genes_per_locus: npt.NDArray[np.float32] = expected_per_locus

        ref_prot_lengths = np.maximum(self._db.genes.translate(to_stop=True).lengths, 1).astype(np.float32)
        ref_prot_lengths.flags.writeable = False
        self._ref_prot_lengths: npt.NDArray[np.float32] = ref_prot_lengths

        # Derive mathematically calibrated (k, w, min_cnt, min_chain_score) from database properties
        self._k: int
        self._w: int
        self._min_cnt: int
        self._min_chain_score: int
        self._k, self._w, self._min_cnt, self._min_chain_score = self._db.optimal_seeding_params()

        base_opts = MapOptions.from_preset(self.preset, k=self._k, w=self._w)
        self._map_options: MapOptions = (
            base_opts.replace(
                chaining=base_opts.chaining.replace(
                    min_cnt=self._min_cnt,
                    min_chain_score=self._min_chain_score,
                )
            )
            if self.preset is None
            else base_opts
        )

        # Deduplicate byte-identical gene sequences with CSR mapping back to global db.genes indices
        buckets: dict[bytes, list[int]] = {}
        uniq_queries: list[tuple[bytes, npt.NDArray[np.uint8]]] = []
        for g_idx, rec in enumerate(self._db.genes):
            key = bytes(rec.seq)
            if key not in buckets:
                buckets[key] = [g_idx]
                uniq_queries.append((rec.id, rec.seq))
            else:
                buckets[key].append(g_idx)

        uniq_offsets = np.zeros(len(uniq_queries) + 1, dtype=np.int32)
        flat_gene_ids: list[int] = []
        for u_i, g_list in enumerate(buckets.values()):
            uniq_offsets[u_i] = len(flat_gene_ids)
            flat_gene_ids.extend(g_list)
        uniq_offsets[len(uniq_queries)] = len(flat_gene_ids)
        uniq_offsets.flags.writeable = False

        uniq_flat_arr = np.array(flat_gene_ids, dtype=np.int32)
        uniq_flat_arr.flags.writeable = False
        uniq_lens_arr = np.array([len(seq) for _, seq in uniq_queries], dtype=np.int32)
        uniq_lens_arr.flags.writeable = False
        uniq_names_placeholder = np.empty(len(uniq_queries), dtype="S1")
        uniq_names_placeholder.flags.writeable = False

        self._uniq_gene_seqs: tuple[tuple[bytes, npt.NDArray[np.uint8]], ...] = tuple(uniq_queries)
        self._uniq_gene_lengths: npt.NDArray[np.int32] = uniq_lens_arr
        self._uniq_names_placeholder: npt.NDArray[np.bytes_] = uniq_names_placeholder
        self._uniq_offsets: npt.NDArray[np.int32] = uniq_offsets
        self._uniq_flat_gene_ids: npt.NDArray[np.int32] = uniq_flat_arr

    def _expand_unique_gene_alignments(self, uniq_alns: Alignments) -> Alignments:
        r"""Expand alignments over deduplicated unique gene sequences back to global `db.genes` indices."""
        if len(uniq_alns) == 0:
            return Alignments.empty()
        u_ids = uniq_alns.q_name_ids
        counts = self._uniq_offsets[u_ids + 1] - self._uniq_offsets[u_ids]
        rep_aln_idx = np.repeat(np.arange(len(uniq_alns), dtype=np.int32), counts)

        group_starts = np.zeros(len(counts), dtype=np.int32)
        if len(counts) > 1:
            np.cumsum(counts[:-1], out=group_starts[1:])
        intra = np.arange(len(rep_aln_idx), dtype=np.int32) - np.repeat(group_starts, counts)
        global_gene_ids = self._uniq_flat_gene_ids[np.repeat(self._uniq_offsets[u_ids], counts) + intra]

        sliced = uniq_alns[rep_aln_idx]
        return Alignments(
            q_name_ids=global_gene_ids,
            q_names_dict=self._db.genes.ids,
            q_lengths=self._db.genes.lengths[global_gene_ids],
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

    def align_genes(self, genome: GenomeAssembly | str | Path) -> Alignments:
        r"""Map all reference database genes against `genome` and return raw `Alignments`.

        Args:
            genome (GenomeAssembly | str | Path): Target genome assembly or FASTA file path.

        Returns:
            Alignments: Unfiltered gene-to-contig [`Alignments`][kaptive.core.alignment.Alignments] batch.
        """
        genome_obj = GenomeAssembly.ensure(genome)
        if len(self._uniq_gene_seqs) == 0 or len(genome_obj.contigs) == 0:
            return Alignments.empty()
        contig_index = genome_obj.get_rammappy_index(k=self._k, w=self._w, threads=self.threads)
        aligner = Aligner(
            index=contig_index,
            options=self._map_options,
            do_cigar=True,
            do_cs=False,
            do_md=False,
            threads=self.threads,
        )
        batch = aligner.map_batch(self._uniq_gene_seqs)
        uniq_alns = Alignments.from_mapping_batch(
            q_names_dict=self._uniq_names_placeholder,
            q_lengths_by_query=self._uniq_gene_lengths,
            t_names_dict=genome_obj.contigs.ids,
            batch=batch,
        )
        return self._expand_unique_gene_alignments(uniq_alns)

    def score_and_reconstruct(
        self,
        genome: GenomeAssembly,
        gene_alns: Alignments,
    ) -> SerotypingResult | None:
        r"""Score candidate loci, reconstruct locus pieces, and evaluate phenotype from `gene_alns`.

        Args:
            genome (GenomeAssembly): Target genome assembly corresponding to `gene_alns`.
            gene_alns (Alignments): Precomputed alignments from
                [`align_genes`][kaptive.serotyping.core.Serotyper.align_genes].

        Returns:
            SerotypingResult | None: Complete serotyping call, or `None` if no valid candidate loci exist.
        """
        if bool(np.all(self._extra_locus_mask)):
            return None

        # Calculate total coverage per gene across all alignments for reporting
        q_indices = gene_alns.q_name_ids
        q_lengths = gene_alns.q_aln_lens
        total_q_covs = np.zeros(len(self._db.genes), dtype=np.float32)
        if len(q_indices) > 0:
            np.add.at(total_q_covs, q_indices, q_lengths)
        total_q_covs /= self._db.genes.lengths

        # Stage 1: Gene-level candidate scoring ------------------------------------------------------------------------
        locus_scores = np.zeros(len(self._db.loci), dtype=np.float64)
        locus_counts = np.zeros(len(self._db.loci), dtype=np.float32)

        q_covs = gene_alns.q_covs
        valid_cov_mask = q_covs >= self.min_gene_coverage
        cov_filtered_alns = gene_alns[valid_cov_mask]
        if len(cov_filtered_alns) > 0:
            valid_q_covs = q_covs[valid_cov_mask]
            valid_scores = cov_filtered_alns.scores
            valid_q_lens = cov_filtered_alns.q_lengths
            valid_gene_indices = cov_filtered_alns.q_name_ids

            # Sort to find the best alignment per gene (highest DP score, tie-breaker: highest q_cov)
            order = np.lexsort((-valid_q_covs, -valid_scores, valid_gene_indices))
            valid_gene_indices = valid_gene_indices[order]
            valid_q_covs = valid_q_covs[order]
            valid_scores = valid_scores[order]
            valid_q_lens = valid_q_lens[order]

            # Take the first (best) alignment for each gene
            _, unique_indices = np.unique(valid_gene_indices, return_index=True)
            best_gene_indices = valid_gene_indices[unique_indices]
            if self.scoring_metric == "scores":
                best_weights = np.maximum(0.0, valid_scores[unique_indices].astype(np.float64)) / np.maximum(
                    1, valid_q_lens[unique_indices]
                )
            else:
                best_weights = valid_q_covs[unique_indices]

            valid_locus_indices = self._db.gene_locus_indices[best_gene_indices]
            valid_not_extra = ~self._db.extra_genes[best_gene_indices]

            np.add.at(
                locus_scores,
                valid_locus_indices[valid_not_extra],
                best_weights[valid_not_extra],
            )
            matched_expected_genes = best_gene_indices[valid_not_extra]
            np.add.at(locus_counts, self._db.gene_locus_indices[matched_expected_genes], 1.0)

        locus_completeness = locus_counts / self._expected_genes_per_locus
        final_locus_scores = locus_scores * (locus_completeness**3)
        final_locus_scores[self._extra_locus_mask] = -1.0

        # Adaptive shortlist: all non-extra loci within >= 80% of max gene-stage score (capped at 8)
        max_gene_score = float(np.max(final_locus_scores))
        if max_gene_score > 0.0:
            cand_mask = (final_locus_scores >= 0.80 * max_gene_score) & (~self._extra_locus_mask)
            cand_indices = np.flatnonzero(cand_mask)
            cand_indices = cand_indices[np.argsort(-final_locus_scores[cand_indices])][:8]
        else:
            cand_indices = np.array([int(np.argmax(final_locus_scores))], dtype=np.intp)

        # Stage 2: Full-length locus discrimination & LocusPieces reconstruction ---------------------------------------
        best_locus_idx = int(cand_indices[0])
        best_dp_score = -1
        best_piece_tuples: tuple[list[int], list[int], list[int], list[int]] = ([], [], [], [])

        if len(genome.contigs) > 0 and max_gene_score > 0.0:
            contig_index = genome.get_rammappy_index(k=self._k, w=self._w, threads=self.threads)
            locus_aligner = Aligner(
                index=contig_index,
                options=self._map_options,
                do_cigar=True,
                do_cs=False,
                do_md=False,
                threads=self.threads,
            )
            cand_queries = [(self._db.loci[int(c)].id, self._db.loci[int(c)].seq) for c in cand_indices]
            loc_batch = locus_aligner.map_batch(cand_queries)
            loc_alns = Alignments.from_mapping_batch(
                q_names_dict=self._db.loci.ids[cand_indices],
                q_lengths_by_query=self._db.loci.lengths[cand_indices],
                t_names_dict=genome.contigs.ids,
                batch=loc_batch,
            )
            if len(loc_alns) > 0:
                loc_alns = loc_alns.cull_overlaps(
                    by_query=False,
                    group_by=loc_alns.q_name_ids,
                    max_overlap_fraction=0.1,
                )
                loc_alns = loc_alns.cull_overlaps(by_query=True, max_overlap_fraction=0.1)

                for local_i, global_l_idx_np in enumerate(cand_indices):
                    g_l_idx = int(global_l_idx_np)
                    sub = loc_alns[loc_alns.q_name_ids == local_i]
                    if len(sub) == 0:
                        continue

                    # Guard 1: Merge co-linear hits on the same contig and strand within db.max_locus_length
                    group_key = sub.t_name_ids * 2 + (sub.strands > 0).astype(np.int32)
                    cluster_ids = sub.to_intervals(by_query=False).cluster_spatial(
                        tolerance=self._db.max_locus_length,
                        group_by=group_key,
                    )

                    exp_g_mask = (self._db.gene_locus_indices[cov_filtered_alns.q_name_ids] == g_l_idx) & (
                        ~self._db.extra_genes[cov_filtered_alns.q_name_ids]
                    )
                    exp_va = cov_filtered_alns[exp_g_mask]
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

                    if p_ctgs and cand_dp_score > best_dp_score:
                        best_dp_score = cand_dp_score
                        best_locus_idx = g_l_idx
                        ord_p = np.argsort(p_qorder)
                        best_piece_tuples = (
                            [p_ctgs[i] for i in ord_p],
                            [p_starts[i] for i in ord_p],
                            [p_ends[i] for i in ord_p],
                            [p_strands[i] for i in ord_p],
                        )

        best_locus_name = bytes(self._db.loci.ids[best_locus_idx])
        best_locus_score_val = float(best_dp_score) if best_dp_score >= 0 else float(final_locus_scores[best_locus_idx])

        # Operon-overlap-safe gene culling (excluding internal micro-hits below min_gene_coverage,
        # while preserving contig-edge partial gene fragments of any length):
        # 1) Cull duplicate hits of the same expected gene at 0.10, and distinct expected genes at 0.50
        # 2) Cull unexpected/extra hits at 0.10 internally and against all kept expected hits
        kept_alns = (
            gene_alns[valid_cov_mask | gene_alns.is_partial(self.partial_edge_tolerance)]
            if len(gene_alns) > 0
            else gene_alns
        )
        raw_gene_ids = kept_alns.q_name_ids
        exp_raw_mask = (self._db.gene_locus_indices[raw_gene_ids] == best_locus_idx) & (
            ~self._db.extra_genes[raw_gene_ids]
        )
        exp_culled = kept_alns[exp_raw_mask]
        if len(exp_culled) > 1:
            exp_culled = exp_culled.cull_overlaps(
                by_query=False,
                group_by=exp_culled.q_name_ids,
                max_overlap_fraction=0.1,
            )
            exp_culled = exp_culled.cull_overlaps(by_query=False, max_overlap_fraction=0.5)

        other_culled = kept_alns[~exp_raw_mask]
        if len(other_culled) > 1:
            other_culled = other_culled.cull_overlaps(by_query=False, max_overlap_fraction=0.1)
        if len(exp_culled) > 0 and len(other_culled) > 0:
            same_t = other_culled.t_name_ids[:, None] == exp_culled.t_name_ids[None, :]
            ov = np.minimum(other_culled.t_ends[:, None], exp_culled.t_ends[None, :]) - np.maximum(
                other_culled.t_starts[:, None], exp_culled.t_starts[None, :]
            )
            shorter = np.minimum(
                (other_culled.t_ends - other_culled.t_starts)[:, None],
                (exp_culled.t_ends - exp_culled.t_starts)[None, :],
            )
            drop_other = np.any(same_t & (ov > 0) & ((ov / np.maximum(1, shorter)) > 0.1), axis=1)
            other_culled = other_culled[~drop_other]

        culled_alns = (
            Alignments.concat([exp_culled, other_culled]) if (len(exp_culled) + len(other_culled)) > 0 else exp_culled
        )

        # Re-extract arrays for the culled batch
        culled_gene_indices = culled_alns.q_name_ids
        t_indices = culled_alns.t_name_ids.astype(np.uint32)
        culled_intervals = culled_alns.to_intervals(by_query=False)
        is_expected = (self._db.gene_locus_indices[culled_gene_indices] == best_locus_idx) & ~self._db.extra_genes[
            culled_gene_indices
        ]
        is_extra = self._db.extra_genes[culled_gene_indices]
        coverages = np.clip(total_q_covs[culled_gene_indices] * 100.0, 0.0, 100.0)

        # Guard 2: Extreme-divergence fallback if 0 full-locus pieces survived (e.g. 35% SNP divergence)
        if best_piece_tuples[0]:
            l_ctg_indices, l_starts, l_ends, l_strands = best_piece_tuples
            locus_pieces = LocusPieces(
                ctg_indices=np.array(l_ctg_indices, dtype=np.uint32),
                starts=np.array(l_starts, dtype=np.int32),
                ends=np.array(l_ends, dtype=np.int32),
                strands=np.array(l_strands, dtype=np.int8),
            )
        else:
            piece_ids = culled_intervals.cluster_spatial(tolerance=self._db.max_locus_length, group_by=t_indices)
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
                    fb_expected_means.append(float(np.mean(self._db.gene_positions[exp_genes])))
                    exp_strands = self._db.gene_intervals.strands[exp_genes]
                    found_strands = culled_alns.strands[piece_primary]
                    fb_strands.append(-1 if np.sum(found_strands * exp_strands) < 0 else 1)

            piece_order = np.argsort(fb_expected_means)
            locus_pieces = LocusPieces(
                ctg_indices=np.array(fb_ctgs, dtype=np.uint32)[piece_order],
                starts=np.array(fb_starts, dtype=np.int32)[piece_order],
                ends=np.array(fb_ends, dtype=np.int32)[piece_order],
                strands=np.array(fb_strands, dtype=np.int8)[piece_order],
            )

        # Compute is_inside against reconstructed locus_pieces
        is_inside = np.zeros(len(culled_alns), dtype=bool)
        for ctg_idx, start, end in zip(locus_pieces.ctg_indices, locus_pieces.starts, locus_pieces.ends):
            on_ctg = t_indices == ctg_idx
            is_inside |= on_ctg & (culled_intervals.starts <= end) & (culled_intervals.ends >= start)

        # Calculate actual locus completeness from expected genes found inside the reconstructed locus
        expected_genes_mask = (self._db.gene_locus_indices == best_locus_idx) & ~self._db.extra_genes
        expected_gene_indices = np.flatnonzero(expected_genes_mask)
        expected_gene_count = len(expected_gene_indices)
        found_inside_unique = np.unique(culled_gene_indices[is_expected & is_inside])
        actual_locus_completeness = len(found_inside_unique) / expected_gene_count if expected_gene_count > 0 else 1.0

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
            expected_positions=self._db.gene_positions[culled_gene_indices].astype(np.int32),
            expected_strands=self._db.gene_intervals.strands[culled_gene_indices],
            gene_ids=self._db.genes.ids[culled_gene_indices],
            cluster_names=self._db.cluster_keys[self._db.gene_cluster_ids[culled_gene_indices]],
            product_descriptions=self._db.description_keys[self._db.gene_description_ids[culled_gene_indices]],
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

        # Calculate coverage and length discrepancy
        assem_len = np.sum(locus_pieces.ends - locus_pieces.starts)
        ref_len = self._db.loci.lengths[best_locus_idx]
        pcov = float(min(100.0, (assem_len / ref_len) * 100.0)) if ref_len > 0 else 0.0
        if len(locus_pieces) == 1:
            length_discrepancy = float(assem_len - ref_len)
        else:
            length_discrepancy = float("nan")

        # Gene state phase ---------------------------------------------------------------------------------------------
        gene_seqs = genome.contigs.extract_intervals(  # Extract gene nucleotides from their contigs
            gene_hits.t_indices,
            gene_hits.t_intervals,
            new_ids=self._db.genes.ids[gene_hits.gene_indices],
        )
        # Translate nucleotides to amino acids, compensating for the reading frames of the alignments
        # Truncate at the first stop codon to match Old Kaptive's behavior, which prevents frameshifts
        # from pulling down the identity score of the valid upstream alignment.
        prot_seqs = gene_seqs.translate(frames=gene_hits.frames, to_stop=True)

        # Initialize states
        gene_states = np.full(len(gene_hits), GeneState.NORMAL.value, dtype=np.int8)
        is_partial = culled_alns.is_partial(self.partial_edge_tolerance)
        ref_prot_lengths = self._ref_prot_lengths[gene_hits.gene_indices]

        # In Old Kaptive, truncation was calculated based on the *translated protein* length
        # (up to the first stop codon) divided by the stop-stripped reference protein length.
        prot_covs = prot_seqs.lengths / ref_prot_lengths

        # We must also update the coverage to reflect the protein coverage, so it prints correctly in the output
        gene_hits.coverages[:] = np.clip(prot_covs * 100.0, 0.0, 100.0)

        # A partial gene colliding with a contig edge is excluded from being truncated
        is_truncated = (~is_partial) & (prot_covs < 0.90)
        gene_states[is_partial] = GeneState.PARTIAL.value
        gene_states[is_truncated] = GeneState.TRUNCATED.value
        prot_alns = self._protein_aligner(prot_seqs, self._db.translations[gene_hits.gene_indices])
        prot_idents = prot_alns.pidents.astype(np.float32)

        # Drop genes outside the locus that fall below the identity threshold,
        # mirroring Old Kaptive's behavior of ignoring spurious homologies
        is_spurious = (~gene_hits.is_inside) & (prot_idents < self._db.metadata.id_threshold)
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
        missing_expected_genes = self._db.genes.ids[missing_indices]

        # Normal genes that fall below the identity threshold are considered NOVEL
        below_threshold = (gene_states == GeneState.NORMAL.value) & (prot_idents < self._db.metadata.id_threshold)
        gene_states[below_threshold] = GeneState.NOVEL.value
        valid_pidents = prot_idents[gene_states == GeneState.NORMAL.value]
        pident = float(np.mean(valid_pidents)) if valid_pidents.size > 0 else 0.0

        # Phenotype Evaluation phase -----------------------------------------------------------------------------------
        base_phenotype = bytes(self._db.serotypes[best_locus_idx])
        phenotypes = self._db.phenotypes

        if len(phenotypes) > 0:
            # A cluster is considered 'active' if it's found NORMAL or PARTIAL
            q_active = np.zeros(len(self._db.cluster_keys), dtype=bool)
            is_active = (gene_states == GeneState.NORMAL.value) | (gene_states == GeneState.PARTIAL.value)
            if np.any(is_active):
                active_clusters = self._db.gene_cluster_ids[gene_hits.gene_indices[is_active]]
                q_active[active_clusters] = True

            # Vectorized rule evaluation using BLAS matrix multiplication
            locus_match = phenotypes.locus_masks[:, best_locus_idx]
            q_active_int = q_active.astype(np.int8)
            extra_match = np.dot(phenotypes.extra_masks, q_active_int) == phenotypes.extra_counts

            has_inactive_rule = phenotypes.inactive_masks.sum(axis=1) > 0

            expected_mask = np.zeros(len(self._db.cluster_keys), dtype=np.int8)
            offset = self._db.locus_gene_offsets[best_locus_idx]
            length = self._db.locus_gene_lengths[best_locus_idx]
            expected_clusters = self._db.gene_cluster_ids[offset : offset + length]
            expected_mask[expected_clusters] = 1

            applicable_inactive_masks = phenotypes.inactive_masks & expected_mask
            has_applicable_inactive = applicable_inactive_masks.sum(axis=1) > 0

            q_inactive_int = (~q_active).astype(np.int8)
            inactive_hits = np.dot(applicable_inactive_masks, q_inactive_int)

            inactive_match = (~has_inactive_rule) | (has_applicable_inactive & (inactive_hits > 0))

            if np.any(valid_mask := locus_match & extra_match & inactive_match):
                valid_indices = np.where(valid_mask)[0]
                is_suffix = phenotypes.as_suffix[valid_indices]

                if len(replacements := valid_indices[~is_suffix]) > 0:
                    best_rep_idx = replacements[np.argmax(phenotypes.priorities[replacements])]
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

        # 3. Check for any genes falling below the identity threshold
        if not self.allow_below_threshold:
            if np.any(gene_hits.is_inside & (gene_states == GeneState.NOVEL.value)):
                typeable = False

        # Return result object -----------------------------------------------------------------------------------------
        return SerotypingResult(
            kaptive_version=self._kaptive_version_bytes,
            database_name=self._db_name_bytes,
            database_version=self._db_version_bytes,
            database_organism=self._db_organism_bytes,
            database_taxon=self._db.metadata.taxon,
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
