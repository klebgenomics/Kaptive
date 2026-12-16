r"""Data models and container classes for serotyping analysis.

This module provides enumerations for gene classification states and serotyping quality problems,
along with high-performance Structure-of-Arrays (SoA) containers and data models for storing
gene alignment hits, locus fragments, and complete serotyping analysis results.

Classes:
    [`GeneState`][kaptive.serotyping.models.GeneState]: Enumeration of mutually exclusive gene classification states.
    [`SerotypingProblem`][kaptive.serotyping.models.SerotypingProblem]: Bitflag enumeration of quality problems.
    [`GeneHits`][kaptive.serotyping.models.GeneHits]: SoA container storing classified gene alignments.
    [`LocusPieces`][kaptive.serotyping.models.LocusPieces]: SoA container storing bounding coordinates.
    [`SerotypingResult`][kaptive.serotyping.models.SerotypingResult]: Complete immutable serotyping result record.
"""

from dataclasses import dataclass, field
from enum import IntEnum, IntFlag, auto
from typing import TYPE_CHECKING, Any, ClassVar, Self

import numpy as np
import numpy.typing as npt

from kaptive.core.collections import BatchedContainer, BatchIndex, freeze_bytes_array
from kaptive.core.interval import Intervals
from kaptive.core.seq import Sequences

if TYPE_CHECKING:
    from kaptive.compare import LocusData


class GeneState(IntEnum):
    r"""Mutually exclusive states for locus genes found in a genome assembly.

    Attributes:
        NORMAL (int): The gene was found intact as expected.
        PARTIAL (int): The gene was broken up over a contig edge.
        TRUNCATED (int): The gene does not form a complete amino acid sequence.
        NOVEL (int): The gene translation diverges significantly from the closest reference.
    """

    NORMAL = 0
    PARTIAL = 1
    TRUNCATED = 2
    NOVEL = 3


class SerotypingProblem(IntFlag):
    r"""Symbolic problems with the serotype call used for report formatting.

    Bitflag values represent distinct issues detected during locus assembly analysis and
    can be combined bitwise.

    Attributes:
        NONE (int): No problems detected in the serotype call.
        FRAGMENTED (int): Locus is broken up into multiple pieces across contigs (Symbol: `?`).
        UNEXPECTED_GENES (int): Unexpected genes from non-target loci present inside locus boundary (Symbol: `+`).
        MISSING_GENES (int): Expected genes from target locus missing inside locus boundary (Symbol: `-`).
        NOVEL_GENES (int): Genes inside locus boundary falling below identity threshold (Symbol: `*`).
        TRUNCATED_GENES (int): Expected, extra, or in-locus genes that are truncated (Symbol: `!`).
        SYMBOLS (ClassVar[tuple[bytes, ...]]): Precomputed lookup table mapping integer bitflag combinations
            to symbol byte strings.
    """

    NONE = 0
    FRAGMENTED = auto()
    UNEXPECTED_GENES = auto()
    MISSING_GENES = auto()
    NOVEL_GENES = auto()
    TRUNCATED_GENES = auto()

    SYMBOLS: ClassVar[tuple[bytes, ...]]

    def to_symbols(self, n_pieces: int | None = None) -> bytes:
        r"""Render the bitflag combination into formatted symbol bytes for TSV reporting.

        Args:
            n_pieces (int | None): Optional locus piece count formatted directly after `?` when
                [`FRAGMENTED`][kaptive.serotyping.models.SerotypingProblem.FRAGMENTED] is set.

        Returns:
            bytes: ASCII byte string containing concatenation of active problem symbols.
        """
        sym = self.SYMBOLS[self.value]
        if n_pieces is not None and (self & SerotypingProblem.FRAGMENTED):
            return b"?%d%b" % (n_pieces, sym[1:])
        return sym


_serotyping_flags = (
    (SerotypingProblem.FRAGMENTED.value, b"?"),
    (SerotypingProblem.MISSING_GENES.value, b"-"),
    (SerotypingProblem.UNEXPECTED_GENES.value, b"+"),
    (SerotypingProblem.NOVEL_GENES.value, b"*"),
    (SerotypingProblem.TRUNCATED_GENES.value, b"!"),
)
SerotypingProblem.SYMBOLS = tuple(
    b"".join(sym for flag, sym in _serotyping_flags if i & flag)
    for i in range(1 << max(SerotypingProblem).value.bit_length())
)


# Classes --------------------------------------------------------------------------------------------------------------
@dataclass(slots=True, frozen=True)
class GeneHits(BatchedContainer):
    r"""A high-performance SoA container for classified gene alignments.

    Encapsulates parallel NumPy arrays and metadata tuples for gene alignments, enabling
    synchronized vectorised filtering and dynamic interval calculations. Inherits from
    [`BatchedContainer`][kaptive.core.collections.BatchedContainer].

    Attributes:
        gene_indices (npt.NDArray[np.int32]): Global database gene indices.
        q_starts (npt.NDArray[np.int32]): Alignment start positions on database reference genes (0-indexed).
        q_ends (npt.NDArray[np.int32]): Alignment end positions on database reference genes (0-indexed).
        t_indices (npt.NDArray[np.uint32]): Target contig indices in genome assembly.
        t_starts (npt.NDArray[np.int32]): Alignment start positions on target assembly contigs (0-indexed).
        t_ends (npt.NDArray[np.int32]): Alignment end positions on target assembly contigs (0-indexed).
        strands (npt.NDArray[np.int8]): Alignment strand orientations (+1 or -1).
        is_expected (npt.NDArray[np.bool_]): Boolean mask indicating expected locus genes.
        is_inside (npt.NDArray[np.bool_]): Boolean mask indicating hits within locus boundaries.
        is_extra (npt.NDArray[np.bool_]): Boolean mask indicating extra allowed genes.
        expected_positions (npt.NDArray[np.int32]): Expected relative gene order positions.
        expected_strands (npt.NDArray[np.int8]): Expected strand orientations (+1 or -1).
        gene_ids (npt.NDArray[np.bytes_]): 1D byte string array (`S32`) of gene identifier strings.
        cluster_names (npt.NDArray[np.bytes_]): 1D byte string array (`S10`) of gene cluster or family names.
        product_descriptions (npt.NDArray[np.bytes_]): 1D byte string array (`S64`) of functional gene
            product annotations.
        coverages (npt.NDArray[np.float32]): Gene alignment coverage proportions.
    """

    gene_indices: npt.NDArray[np.int32]  # dtype=np.int32 (Global DB index)
    q_starts: npt.NDArray[np.int32]  # dtype=np.int32
    q_ends: npt.NDArray[np.int32]  # dtype=np.int32
    t_indices: npt.NDArray[np.uint32]  # dtype=np.uint32 (GenomeAssembly contig index)
    t_starts: npt.NDArray[np.int32]  # dtype=np.int32
    t_ends: npt.NDArray[np.int32]  # dtype=np.int32
    strands: npt.NDArray[np.int8]  # dtype=np.int8
    is_expected: npt.NDArray[np.bool_]  # dtype=bool
    is_inside: npt.NDArray[np.bool_]  # dtype=bool
    is_extra: npt.NDArray[np.bool_]  # dtype=bool
    expected_positions: npt.NDArray[np.int32]
    expected_strands: npt.NDArray[np.int8]
    gene_ids: npt.NDArray[np.bytes_]
    cluster_names: npt.NDArray[np.bytes_]
    product_descriptions: npt.NDArray[np.bytes_]
    coverages: npt.NDArray[np.float32]

    def __post_init__(self) -> None:
        r"""Normalize byte metadata fields into read-only `np.bytes_` arrays."""
        for field_name in ("gene_ids", "cluster_names", "product_descriptions"):
            object.__setattr__(self, field_name, freeze_bytes_array(getattr(self, field_name)))

    @classmethod
    def empty(cls) -> Self:
        r"""Create an empty `GeneHits` container with zero-length arrays.

        Returns:
            GeneHits: An empty [`GeneHits`][kaptive.serotyping.models.GeneHits] instance.
        """
        return cls(
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.uint32),
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.int8),
            np.empty(0, dtype=bool),
            np.empty(0, dtype=bool),
            np.empty(0, dtype=bool),
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.int8),
            np.empty(0, dtype="S1"),
            np.empty(0, dtype="S1"),
            np.empty(0, dtype="S1"),
            np.empty(0, dtype=np.float32),
        )

    def __len__(self) -> int:
        r"""Return total number of gene hit alignments in container.

        Returns:
            int: Number of elements in parallel arrays.
        """
        return len(self.gene_indices)

    def __getitem__(self, item: BatchIndex) -> "GeneHits":
        r"""Slice or boolean-mask all parallel array fields simultaneously.

        Args:
            item (Any): Slice, integer array, or boolean mask.

        Returns:
            GeneHits: A sliced [`GeneHits`][kaptive.serotyping.models.GeneHits] instance.
        """
        return GeneHits(
            gene_indices=self.gene_indices[item],
            q_starts=self.q_starts[item],
            q_ends=self.q_ends[item],
            t_indices=self.t_indices[item],
            t_starts=self.t_starts[item],
            t_ends=self.t_ends[item],
            strands=self.strands[item],
            is_expected=self.is_expected[item],
            is_inside=self.is_inside[item],
            is_extra=self.is_extra[item],
            expected_positions=self.expected_positions[item],
            expected_strands=self.expected_strands[item],
            gene_ids=self.gene_ids[item],
            cluster_names=self.cluster_names[item],
            product_descriptions=self.product_descriptions[item],
            coverages=self.coverages[item],
        )

    @property
    def frames(self) -> npt.NDArray[np.int32]:
        r"""Calculate reading frame offsets for query alignments.

        Returns:
            npt.NDArray[np.int32]: Reading frame offsets calculated as `(-q_starts) % 3`.
        """
        return (-self.q_starts) % 3

    @property
    def t_intervals(self) -> Intervals:
        r"""Construct target assembly contig intervals container.

        Returns:
            Intervals: An [`Intervals`][kaptive.core.interval.Intervals] object wrapper for `t_starts`, `t_ends`,
                and `strands`.
        """
        return Intervals(self.t_starts, self.t_ends, self.strands)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "GeneHits":
        r"""Reconstruct a `GeneHits` container from a deserialized dictionary.

        Args:
            data (dict[str, Any]): Dictionary containing array data lists and tuple metadata.

        Returns:
            GeneHits: Reconstructed [`GeneHits`][kaptive.serotyping.models.GeneHits] instance.
        """
        return cls(
            gene_indices=np.array(data["gene_indices"], dtype=np.int32),
            q_starts=np.array(data["q_starts"], dtype=np.int32),
            q_ends=np.array(data["q_ends"], dtype=np.int32),
            t_indices=np.array(data["t_indices"], dtype=np.uint32),
            t_starts=np.array(data["t_starts"], dtype=np.int32),
            t_ends=np.array(data["t_ends"], dtype=np.int32),
            strands=np.array(data["strands"], dtype=np.int8),
            is_expected=np.array(data["is_expected"], dtype=bool),
            is_inside=np.array(data["is_inside"], dtype=bool),
            is_extra=np.array(data["is_extra"], dtype=bool),
            expected_positions=np.array(data.get("expected_positions", []), dtype=np.int32),
            expected_strands=np.array(data.get("expected_strands", []), dtype=np.int8),
            gene_ids=data.get("gene_ids", []),
            cluster_names=data.get("cluster_names", []),
            product_descriptions=data.get("product_descriptions", []),
            coverages=np.array(data.get("coverages", []), dtype=np.float32),
        )

    def to_dict(self) -> dict[str, Any]:
        r"""Convert SoA array fields to a dictionary for JSON serialization.

        Returns:
            dict[str, Any]: Dictionary mapping field names to NumPy arrays and metadata tuples.
        """
        d = {
            k: getattr(self, k)
            for k in (
                "gene_indices",
                "q_starts",
                "q_ends",
                "t_indices",
                "t_starts",
                "t_ends",
                "strands",
                "is_expected",
                "is_inside",
                "is_extra",
                "expected_positions",
                "expected_strands",
                "coverages",
            )
        }
        d["gene_ids"] = np.strings.decode(self.gene_ids, "utf-8").tolist() if len(self.gene_ids) > 0 else []
        d["cluster_names"] = (
            np.strings.decode(self.cluster_names, "utf-8").tolist() if len(self.cluster_names) > 0 else []
        )
        d["product_descriptions"] = (
            np.strings.decode(self.product_descriptions, "utf-8").tolist() if len(self.product_descriptions) > 0 else []
        )
        return d


@dataclass(slots=True, frozen=True)
class LocusPieces(BatchedContainer):
    r"""A high-performance SoA container for bounding coordinates of locus fragments.

    Stores contig indices, coordinate spans, and strand directions for locus pieces when a locus
    is fragmented across multiple contigs.
    Inherits from [`BatchedContainer`][kaptive.core.collections.BatchedContainer].

    Attributes:
        ctg_indices (npt.NDArray[np.uint32]): Target contig indices in assembly.
        starts (npt.NDArray[np.int32]): Locus fragment start coordinates (0-indexed).
        ends (npt.NDArray[np.int32]): Locus fragment end coordinates (0-indexed).
        strands (npt.NDArray[np.int8]): Locus fragment strand orientations (+1 or -1).
    """

    ctg_indices: npt.NDArray[np.uint32]
    starts: npt.NDArray[np.int32]
    ends: npt.NDArray[np.int32]
    strands: npt.NDArray[np.int8]

    def __len__(self) -> int:
        r"""Return total number of locus pieces in container.

        Returns:
            int: Number of fragment elements.
        """
        return len(self.ctg_indices)

    def __getitem__(self, item: BatchIndex) -> "LocusPieces":
        r"""Slice or array-mask all parallel fields of locus pieces simultaneously.

        Args:
            item (int | slice | npt.NDArray | list): Slice range, boolean mask, or index list.

        Returns:
            LocusPieces: A sliced [`LocusPieces`][kaptive.serotyping.models.LocusPieces] instance.

        Raises:
            NotImplementedError: If single integer key access is attempted.
        """
        if isinstance(item, (int, np.integer)):
            raise NotImplementedError("Single item access not implemented for LocusPieces")
        return LocusPieces(
            ctg_indices=self.ctg_indices[item],
            starts=self.starts[item],
            ends=self.ends[item],
            strands=self.strands[item],
        )

    def arrange_intervals(
        self,
        intervals: Intervals,
        ctg_indices: npt.NDArray[np.uint32] | None = None,
        gap: int = 500,
    ) -> tuple[Intervals, npt.NDArray[np.int32], npt.NDArray[np.int32]]:
        r"""Assign `intervals` to locus pieces by maximum overlap and arrange into 1D layout coordinates.

        Args:
            intervals (Intervals): Genomic intervals on assembly contigs.
            ctg_indices (npt.NDArray[np.uint32] | None): Optional contig index per interval.
            gap (int): Base-pair gap inserted between adjacent pieces. Defaults to `500`.

        Returns:
            tuple[Intervals, npt.NDArray[np.int32], npt.NDArray[np.int32]]: `(arranged_intervals,
            piece_plot_starts, piece_plot_ends)` in 1D layout space.
        """
        n_pieces = len(self)
        if n_pieces == 0:
            empty_i32 = np.empty(0, dtype=np.int32)
            arranged = intervals.shift(-int(np.min(intervals.starts))) if len(intervals) > 0 else intervals
            return arranged, empty_i32, empty_i32

        lengths = self.ends - self.starts
        piece_plot_starts = np.zeros(n_pieces, dtype=np.int32)
        if n_pieces > 1:
            np.cumsum(lengths[:-1] + gap, dtype=np.int32, out=piece_plot_starts[1:])
        piece_plot_ends = piece_plot_starts + lengths

        n_iv = len(intervals)
        if n_iv == 0:
            return intervals, piece_plot_starts, piece_plot_ends

        piece_indices = np.zeros(n_iv, dtype=np.int32)
        max_overlaps = np.full(n_iv, -1, dtype=np.int32)
        for i in range(n_pieces):
            overlaps = np.maximum(
                0,
                np.minimum(intervals.ends, self.ends[i]) - np.maximum(intervals.starts, self.starts[i]),
            )
            valid = (ctg_indices == self.ctg_indices[i]) if ctg_indices is not None else np.ones(n_iv, dtype=bool)
            better = valid & (overlaps > max_overlaps)
            piece_indices[better] = i
            max_overlaps[better] = overlaps[better]

        order = np.arange(n_pieces, dtype=np.int32)
        arranged = intervals.arrange(
            piece_indices,
            order,
            self.starts,
            self.ends,
            self.strands,
            gap=gap,
        )
        return arranged, piece_plot_starts, piece_plot_ends

    @classmethod
    def empty(cls) -> Self:
        r"""Create an empty `LocusPieces` container with zero-length arrays.

        Returns:
            LocusPieces: An empty [`LocusPieces`][kaptive.serotyping.models.LocusPieces] instance.
        """
        return cls(
            np.empty(0, dtype=np.uint32),
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.int8),
        )

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "LocusPieces":
        r"""Reconstruct a `LocusPieces` container from a deserialized dictionary.

        Args:
            data (dict[str, Any]): Dictionary containing coordinate array lists.

        Returns:
            LocusPieces: Reconstructed [`LocusPieces`][kaptive.serotyping.models.LocusPieces] instance.
        """
        return cls(
            ctg_indices=np.array(data["ctg_indices"], dtype=np.uint32),
            starts=np.array(data["starts"], dtype=np.int32),
            ends=np.array(data["ends"], dtype=np.int32),
            strands=np.array(data["strands"], dtype=np.int8),
        )

    def to_dict(self) -> dict[str, Any]:
        r"""Convert array fields to a dictionary for JSON serialization.

        Returns:
            dict[str, Any]: Dictionary mapping field names to NumPy array data.
        """
        return {k: getattr(self, k) for k in ("ctg_indices", "starts", "ends", "strands")}


@dataclass(slots=True, frozen=True)
class SerotypingResult:
    r"""Efficient, immutable container representing an *in silico* serotyping call.

    Designed to be lightweight for JSON serialization and database storage while retaining full
    information needed to inspect and reconstruct alignment details. Houses nested SoA containers
    ([`LocusPieces`][kaptive.serotyping.models.LocusPieces] and [`GeneHits`][kaptive.serotyping.models.GeneHits])
    and sequence objects ([`Sequences`][kaptive.core.seq.Sequences]) for downstream processing.

    Attributes:
        kaptive_version (bytes): UTF-8 byte version of Kaptive software that produced result.
        database_name (bytes): UTF-8 byte name of target locus reference database.
        database_version (bytes): UTF-8 byte version tag of reference database.
        database_organism (bytes): UTF-8 byte target organism description in database.
        database_taxon (int): NCBI taxonomy ID of database.
        genome (bytes): UTF-8 byte sample genome assembly identifier or filename.
        best_locus_idx (int): Index of best-matching locus in database.
        best_locus_name (bytes): UTF-8 byte identifier name of best-matching locus.
        best_locus_score (float): Alignment score for best-matching locus.
        best_locus_completeness (float): Proportion of expected genes found in locus (0.0 to 1.0).
        locus_pieces (LocusPieces): Locus piece bounding coordinates container.
        length_discrepancy (float): Length discrepancy relative to reference locus.
        locus_seqs (Sequences): Sequences of identified locus region fragments.
        gene_hits (GeneHits): High-performance SoA container for gene alignment hits.
        gene_states (npt.NDArray[np.int8]): Gene classification state array matching
            [`GeneState`][kaptive.serotyping.models.GeneState] values.
        gene_seqs (Sequences): Extracted nucleotide sequences of locus genes.
        translations (Sequences): Translated amino acid sequences of locus genes.
        percent_identity (float): Overall nucleotide identity percentage across locus.
        percent_coverage (float): Overall reference coverage percentage.
        protein_identities (npt.NDArray[np.float32]): Per-gene protein identity percentages.
        phenotype (bytes): UTF-8 byte inferred serotype phenotype description.
        typeable (bool): Flag indicating if confidence criteria for serotype call were met.
        missing_expected_genes (npt.NDArray[np.bytes_]): 1D byte string array of missing expected locus gene IDs.
        expected_gene_count (int): Invariant total count of expected genes in the best-matching reference locus.
        id_threshold (float): Database amino acid percent identity threshold used to flag `,below_id_threshold` genes.
    """

    kaptive_version: bytes
    database_name: bytes
    database_version: bytes
    database_organism: bytes
    database_taxon: int
    genome: bytes
    best_locus_idx: int
    best_locus_name: bytes
    best_locus_score: float
    best_locus_completeness: float  # Proportion of genes found
    locus_pieces: LocusPieces
    length_discrepancy: float
    locus_seqs: Sequences
    gene_hits: GeneHits
    gene_states: npt.NDArray[np.int8]
    gene_seqs: Sequences
    translations: Sequences
    percent_identity: float
    percent_coverage: float
    protein_identities: npt.NDArray[np.float32]
    phenotype: bytes
    typeable: bool
    missing_expected_genes: npt.NDArray[np.bytes_]
    expected_gene_count: int = -1
    id_threshold: float = 0.0
    problems: SerotypingProblem = field(init=False)

    def __post_init__(self) -> None:
        r"""Normalize byte fields, compute `expected_gene_count` fallback, and assign quality bitflags (`problems`)."""
        for scalar_attr in (
            "kaptive_version",
            "database_name",
            "database_version",
            "database_organism",
            "genome",
            "best_locus_name",
            "phenotype",
        ):
            val = getattr(self, scalar_attr)
            if isinstance(val, str):
                object.__setattr__(self, scalar_attr, val.encode("utf-8"))
            elif not isinstance(val, bytes):
                object.__setattr__(self, scalar_attr, bytes(val))

        object.__setattr__(self, "missing_expected_genes", freeze_bytes_array(self.missing_expected_genes))

        if self.expected_gene_count < 0:
            found_exp = np.unique(self.gene_hits.gene_indices[self.gene_hits.is_expected])
            inferred_total = len(found_exp) + len(self.missing_expected_genes)
            object.__setattr__(self, "expected_gene_count", inferred_total)

        p = SerotypingProblem.NONE
        if len(self.locus_pieces) > 1:
            p |= SerotypingProblem.FRAGMENTED
        # Unexpected genes from other loci (not expected and not an allowed extra gene)
        if np.any(self.gene_hits.is_inside & ~self.gene_hits.is_expected & ~self.gene_hits.is_extra):
            p |= SerotypingProblem.UNEXPECTED_GENES
        # Missing genes: locus completeness inside the reconstructed boundary is below 100%
        if self.best_locus_completeness < 1.0:
            p |= SerotypingProblem.MISSING_GENES
        # Novel genes: expected genes inside boundary falling below identity threshold (v3.0.0b6 parity)
        if np.any(self.gene_hits.is_inside & self.gene_hits.is_expected & (self.gene_states == GeneState.NOVEL.value)):
            p |= SerotypingProblem.NOVEL_GENES
        # Truncated genes: expected, extra, or inside boundary and truncated (excluding contig-edge partials)
        if np.any(
            (self.gene_hits.is_inside | self.gene_hits.is_expected | self.gene_hits.is_extra)
            & (self.gene_states == GeneState.TRUNCATED.value)
        ):
            p |= SerotypingProblem.TRUNCATED_GENES

        object.__setattr__(self, "problems", p)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "SerotypingResult":
        r"""Reconstruct a `SerotypingResult` instance from a deserialized dictionary.

        Args:
            data (dict[str, Any]): Dictionary containing serialized fields and nested sub-dictionaries.

        Returns:
            SerotypingResult: Reconstructed [`SerotypingResult`][kaptive.serotyping.models.SerotypingResult] instance.
        """
        return cls(
            kaptive_version=data["kaptive_version"],
            database_name=data["database_name"],
            database_version=data["database_version"],
            database_organism=data["database_organism"],
            database_taxon=data["database_taxon"],
            genome=data["genome"],
            best_locus_idx=data["best_locus_idx"],
            best_locus_name=data["best_locus_name"],
            best_locus_score=data["best_locus_score"],
            best_locus_completeness=data["best_locus_completeness"],
            length_discrepancy=data["length_discrepancy"],
            locus_pieces=LocusPieces.from_dict(data["locus_pieces"]),
            gene_hits=GeneHits.from_dict(data["gene_hits"]),
            gene_states=np.array(data["gene_states"], dtype=np.int8),
            percent_identity=data["percent_identity"],
            percent_coverage=data["percent_coverage"],
            phenotype=data["phenotype"],
            typeable=data["typeable"],
            missing_expected_genes=data.get("missing_expected_genes", []),
            expected_gene_count=int(data.get("expected_gene_count", -1)),
            id_threshold=float(data.get("id_threshold", 0.0)),
            locus_seqs=Sequences.from_dict(data["locus_seqs"]),
            gene_seqs=Sequences.from_dict(data["gene_seqs"]),
            translations=Sequences.from_dict(data["translations"]),
            protein_identities=np.array(data["protein_identities"], dtype=np.float32),
        )

    def to_locus_data(self) -> "LocusData":
        r"""Convert result into a `LocusData` container for comparative multi-locus visualization.

        Extracts translations, locus backbone intervals, locus pieces, contig indices, gene states,
        and functional product descriptions for non-extra inside genes.

        Returns:
            LocusData: A [`LocusData`][kaptive.compare.LocusData] instance for multi-locus alignment plotting.
        """
        from kaptive.compare import LocusData

        mask = self.gene_hits.is_inside & ~self.gene_hits.is_extra
        return LocusData(
            proteins=self.translations[mask],
            name=self.genome,
            backbone=self.gene_hits.t_intervals[mask],
            pieces=self.locus_pieces,
            gene_ctg_indices=self.gene_hits.t_indices[mask],
            gene_states=self.gene_states[mask],
            gene_descriptions=self.gene_hits.product_descriptions[mask],
        )

    def to_dict(self) -> dict[str, Any]:
        r"""Convert serotyping result into a dictionary suitable for JSON serialization.

        Returns:
            dict[str, Any]: Lightweight dictionary containing primitive types, lists, and nested dictionaries.
        """
        return {
            "kaptive_version": self.kaptive_version.decode("utf-8"),
            "database_name": self.database_name.decode("utf-8"),
            "database_version": self.database_version.decode("utf-8"),
            "database_organism": self.database_organism.decode("utf-8"),
            "database_taxon": self.database_taxon,
            "genome": self.genome.decode("utf-8"),
            "best_locus_idx": self.best_locus_idx,
            "best_locus_name": self.best_locus_name.decode("utf-8"),
            "best_locus_score": self.best_locus_score,
            "best_locus_completeness": self.best_locus_completeness,
            "length_discrepancy": self.length_discrepancy,
            "percent_identity": self.percent_identity,
            "percent_coverage": self.percent_coverage,
            "phenotype": self.phenotype.decode("utf-8"),
            "typeable": self.typeable,
            "missing_expected_genes": (
                np.strings.decode(self.missing_expected_genes, "utf-8").tolist()
                if len(self.missing_expected_genes) > 0
                else []
            ),
            "expected_gene_count": self.expected_gene_count,
            "id_threshold": self.id_threshold,
            "problems": self.problems,
            "locus_pieces": self.locus_pieces.to_dict(),
            "gene_hits": self.gene_hits.to_dict(),
            "gene_states": self.gene_states,
            "protein_identities": self.protein_identities,
            "locus_seqs": self.locus_seqs.to_dict(),
            "gene_seqs": self.gene_seqs.to_dict(),
            "translations": self.translations.to_dict(),
        }
