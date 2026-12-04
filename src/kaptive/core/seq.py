r"""Biological sequence data structures, SoA containers, and translation utilities.

This module provides high-performance data structures for storing, manipulating, and
translating biological sequences (DNA, RNA, protein). Sequences are stored either as individual
immutable [`SeqRecord`][kaptive.core.seq.SeqRecord] instances or as contiguous, flat arrays in
[`Sequences`][kaptive.core.seq.Sequences] Structure-of-Arrays (SoA) containers.

Key Classes:
    - [`SeqRecord`][kaptive.core.seq.SeqRecord]: Immutable container for a single sequence record.
    - [`Sequences`][kaptive.core.seq.Sequences]: Memory-efficient, Numba-accelerated SoA container.
    - [`BacterialTranslationTable`][kaptive.core.seq.BacterialTranslationTable]: NCBI Translation Table 11 translator.
"""

from __future__ import annotations

from collections.abc import Buffer, Generator, Iterable, Sequence
from dataclasses import dataclass
from typing import Any, Self, overload

import numpy as np
import numpy.typing as npt

from kaptive.core._numba import njit, prange
from kaptive.core.collections import (
    BatchIndex,
    RaggedArrayContainer,
    ScalarIndex,
    freeze_bytes_array,
    offsets_from_lengths,
)
from kaptive.core.interval import Interval, IntervalLike, Intervals, Strand


# Classes --------------------------------------------------------------------------------------------------------------
@dataclass(frozen=True, slots=True)
class SeqRecord:
    r"""A lightweight, immutable zero-copy view of a single biological sequence.

    Pairs a byte-string identifier with a 1D `np.uint8` sequence array view.
    Provides length checking, FASTA formatting, and sub-sequence extraction.

    Attributes:
        id (bytes): Unique identifier or header name of the sequence as UTF-8/ASCII bytes.
        seq (npt.NDArray[np.uint8]): Raw sequence byte array (e.g. DNA, RNA, or protein).
    """

    id: bytes
    seq: npt.NDArray[np.uint8]

    @classmethod
    def from_buffer(cls, id: bytes, seq: Buffer) -> Self:
        r"""Construct a `SeqRecord` with a read-only `uint8` view over any contiguous byte buffer.

        Args:
            id (bytes): Sequence identifier bytes.
            seq (Buffer): Contiguous 1D byte buffer (`bytes`, `bytearray`, `memoryview`, or `np.uint8` array).

        Returns:
            SeqRecord: Immutable sequence record backed by `seq`.
        """
        arr = np.frombuffer(seq, dtype=np.uint8)
        arr.flags.writeable = False
        return cls(id=id, seq=arr)

    def __len__(self) -> int:
        r"""Return the length of the sequence in bytes.

        Returns:
            int: Sequence length in bytes.
        """
        return len(self.seq)

    def to_fasta(self) -> bytes:
        r"""Format the sequence as a FASTA record byte string.

        Returns:
            bytes: A byte string containing the FASTA header (`>id\n`) followed by
                the sequence and a trailing newline.
        """
        return b">%b\n%b\n" % (self.id, self.seq.tobytes())

    @overload
    def extract(
        self, start: IntervalLike, end: None = None, strand: Strand = Strand.UNSTRANDED
    ) -> npt.NDArray[np.uint8]: ...

    @overload
    def extract(self, start: int, end: int, strand: Strand = Strand.UNSTRANDED) -> npt.NDArray[np.uint8]: ...

    def extract(
        self, start: int | IntervalLike, end: int | None = None, strand: Strand = Strand.UNSTRANDED
    ) -> npt.NDArray[np.uint8]:
        r"""Extract a sub-sequence view or reverse-complemented `uint8` array.

        If `strand` is negative (e.g. [`Strand`][kaptive.core.interval.Strand]),
        the extracted sub-sequence is reverse-complemented via `_COMP_MAP`.

        Args:
            start (int | IntervalLike): 0-based start coordinate, or an
                `IntervalLike` object (providing start, end, and strand).
            end (int | None): 0-based end coordinate (exclusive). If `start` is an interval,
                this must be None. Defaults to None.
            strand (Strand): Orientation of the extraction. Defaults to
                [`Strand`][kaptive.core.interval.Strand].

        Returns:
            npt.NDArray[np.uint8]: Extracted read-only `uint8` sequence array.
        """
        if end is None:
            interval = Interval.from_item(start, strand=strand)
            start_val, end_val, strand_val = interval.start, interval.end, interval.strand
        elif isinstance(start, (int, np.integer)):
            start_val, end_val, strand_val = int(start), int(end), strand
        else:
            raise TypeError("start must be an integer when end is provided")

        new_seq = self.seq[start_val:end_val]
        if strand_val < 0:
            rc_seq = BacterialTranslationTable._COMP_MAP[new_seq[::-1]]
            rc_seq.flags.writeable = False
            return rc_seq
        return new_seq


@dataclass(frozen=True, slots=True)
class Sequences(RaggedArrayContainer["SeqRecord"]):
    r"""A high-performance SoA container for biological sequences.

    Stores multiple sequences in a flat, contiguous memory layout using a 1D NumPy array
    of unsigned 8-bit integers (`np.uint8`) alongside a 1D `np.bytes_` identifier array.
    Individual sequences are accessed zero-copy via parallel arrays of offsets and lengths.

    Attributes:
        ids (npt.NDArray[np.bytes_]): 1D byte-string array of identifiers for each sequence.
        seqs (npt.NDArray[np.uint8]): Single flat 1D array containing all sequence byte data concatenated.
        offsets (npt.NDArray[np.int32]): 1D array of start indices in `seqs`.
        lengths (npt.NDArray[np.int32]): 1D array of sequence lengths.
    """

    ids: npt.NDArray[np.bytes_]
    seqs: npt.NDArray[np.uint8]  # concatenated sequences
    offsets: npt.NDArray[np.int32]  # start index per sequence
    lengths: npt.NDArray[np.int32]  # length per sequence

    def __post_init__(self) -> None:
        r"""Freeze backing NumPy arrays to enforce strict SoA immutability."""
        object.__setattr__(self, "ids", freeze_bytes_array(self.ids))
        self.seqs.flags.writeable = False
        self.offsets.flags.writeable = False
        self.lengths.flags.writeable = False

    def __len__(self) -> int:
        r"""Return the total number of sequences in the batch.

        Returns:
            int: Number of sequence records in the container.
        """
        return len(self.ids)

    def to_dict(self) -> dict[str, Any]:
        r"""Convert sequence batch to a dictionary representation suitable for JSON serialization.

        Returns:
            dict[str, Any]: Dictionary containing decoded string 'ids', ASCII 'seqs', 'offsets', and 'lengths'.
        """
        return {
            "ids": np.strings.decode(self.ids, "utf-8").tolist() if len(self.ids) > 0 else [],
            "seqs": self.seqs.tobytes().decode("ascii"),
            "offsets": self.offsets,
            "lengths": self.lengths,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> Sequences:
        r"""Deserialize a Sequences object from a dictionary representation.

        Args:
            data (dict[str, Any]): Dictionary containing 'ids', ASCII string 'seqs', 'offsets', and 'lengths'.

        Returns:
            Sequences: Deserialized sequence collection.
        """
        return cls(
            ids=freeze_bytes_array(data["ids"]),
            seqs=np.frombuffer(data["seqs"].encode("ascii"), dtype=np.uint8),
            offsets=np.array(data["offsets"], dtype=np.int32),
            lengths=np.array(data["lengths"], dtype=np.int32),
        )

    def to_fasta(self, use_indices: bool = False) -> bytes:
        r"""Format the entire batch as a single FASTA byte string.

        Args:
            use_indices (bool): If True, uses 0-based integer index as FASTA header (`>0`, `>1`, ...)
                instead of `ids`. Defaults to False.

        Returns:
            bytes: Complete FASTA-formatted byte string containing all sequences.
        """
        if len(self.ids) == 0:
            return b""

        ids_u8 = np.ascontiguousarray(self.ids).view(np.uint8).reshape(len(self.ids), self.ids.dtype.itemsize)
        return _format_fasta_kernel(ids_u8, self.seqs, self.offsets, self.lengths, use_indices).tobytes()

    @classmethod
    def empty(cls) -> Self:
        r"""Create an empty Sequences object with zero-length arrays.

        Returns:
            Sequences: An empty sequences container.
        """
        return cls(
            np.empty(0, dtype="S1"),
            np.empty(0, dtype=np.uint8),
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.int32),
        )

    @classmethod
    def concat(cls, batches: Iterable[Self]) -> Sequences:
        r"""Concatenate multiple Sequences containers into a single larger collection.

        Args:
            batches (Iterable[Sequences]): An iterable of sequence batches to combine.

        Returns:
            Sequences: A combined sequences container.
        """
        batches_list = list(batches)
        if not batches_list:
            return cls.empty()

        all_ids = np.concatenate([b.ids for b in batches_list])
        all_seqs = np.concatenate([b.seqs for b in batches_list])
        all_lengths = np.concatenate([b.lengths for b in batches_list])
        return cls(all_ids, all_seqs, offsets_from_lengths(all_lengths), all_lengths)

    def unique_csr(self) -> tuple[npt.NDArray[np.int32], npt.NDArray[np.int32], npt.NDArray[np.int32]]:
        r"""Deduplicate byte-identical sequences into deterministic first-appearance CSR arrays.

        Uses parallel 64-bit FNV-1a hashing followed by exact byte-by-byte collision verification so
        hash collisions can never falsely merge distinct sequences.

        Returns:
            tuple[npt.NDArray[np.int32], npt.NDArray[np.int32], npt.NDArray[np.int32]]:
                `(uniq_indices, uniq_offsets, uniq_flat_ids)` where `uniq_indices` (`(U,)`) gives each
                unique sequence's first index in `self` (ascending), and
                `uniq_flat_ids[uniq_offsets[u] : uniq_offsets[u + 1]]` lists all original indices
                identical to unique sequence `u` (ascending).
        """
        n = len(self)
        if n == 0:
            u_idx = np.empty(0, dtype=np.int32)
            u_off = np.zeros(1, dtype=np.int32)
            u_flat = np.empty(0, dtype=np.int32)
        elif n == 1:
            u_idx = np.zeros(1, dtype=np.int32)
            u_off = np.array([0, 1], dtype=np.int32)
            u_flat = np.zeros(1, dtype=np.int32)
        else:
            hashes = _hash_sequences_kernel(self.seqs, self.offsets, self.lengths)
            order = np.lexsort((np.arange(n, dtype=np.int32), self.lengths, hashes)).astype(np.int32)
            u_idx, u_off, u_flat = _group_unique_sequences_kernel(self.seqs, self.offsets, self.lengths, hashes, order)
        u_idx.flags.writeable = False
        u_off.flags.writeable = False
        u_flat.flags.writeable = False
        return u_idx, u_off, u_flat

    def unique(self) -> Sequences:
        r"""Return a new Sequences container containing only unique sequences.

        Uses parallel 64-bit FNV-1a hashing with exact byte-equality verification while preserving
        first-occurrence order.

        Returns:
            Sequences: A new container with duplicate sequences removed.
        """
        if len(self) <= 1:
            return self
        uniq_indices, _, _ = self.unique_csr()
        return self[uniq_indices]

    @overload
    def __getitem__(self, item: ScalarIndex) -> SeqRecord: ...

    @overload
    def __getitem__(self, item: BatchIndex) -> Sequences: ...

    def __getitem__(self, item: ScalarIndex | BatchIndex) -> SeqRecord | Sequences:
        r"""Access sequences by index, slice, or boolean mask.

        Args:
            item (int | slice | np.ndarray | list): An integer index, slice, or NumPy array mask/indices.

        Returns:
            SeqRecord | Sequences: A single [`SeqRecord`][kaptive.core.seq.SeqRecord] if integer index,
                or a sliced [`Sequences`][kaptive.core.seq.Sequences] collection.

        Raises:
            IndexError: If an integer index is out of bounds.
        """
        if isinstance(item, (int, np.integer)):
            item_idx = int(item)
            if item_idx < 0:
                item_idx += len(self)
            if item_idx < 0 or item_idx >= len(self):
                raise IndexError("Batch index out of range")
            offset_val = self.offsets[item_idx]
            length_val = self.lengths[item_idx]
            return SeqRecord(self.ids[item_idx], self.seqs[offset_val : offset_val + length_val])

        if isinstance(item, slice):
            start, stop, step = item.indices(len(self))
            if step == 1:
                if stop <= start:
                    return self.empty()
                byte_start = int(self.offsets[start])
                byte_end = int(self.offsets[stop - 1] + self.lengths[stop - 1])
                return Sequences(
                    self.ids[start:stop],
                    self.seqs[byte_start:byte_end],
                    self.offsets[start:stop] - byte_start,
                    self.lengths[start:stop],
                )
            indices = np.arange(start, stop, step, dtype=np.int32)
        else:
            indices = np.asarray(item)
            if indices.dtype == bool:
                indices = np.nonzero(indices)[0]

        starts = np.zeros(len(indices), dtype=np.int32)
        ends = self.lengths[indices].astype(np.int32)
        strands = np.ones(len(indices), dtype=np.int8)
        return self.extract(indices.astype(np.int32), starts, ends, strands, new_ids=self.ids[indices])

    def __iter__(self) -> Generator[SeqRecord, None, None]:
        r"""Iterate over the batch, yielding a zero-copy SeqRecord view for each sequence.

        Yields:
            SeqRecord: Zero-copy scalar record view for each sequence in the batch.
        """
        for i in range(len(self)):
            offset_val = self.offsets[i]
            length_val = self.lengths[i]
            yield SeqRecord(self.ids[i], self.seqs[offset_val : offset_val + length_val])

    @classmethod
    def from_bytes(
        cls,
        seqs: Sequence[Buffer],
        ids: npt.NDArray[np.bytes_] | Sequence[bytes] | None = None,
    ) -> Sequences:
        r"""Construct Sequences from a sequence of byte buffers.

        Args:
            seqs (Sequence[Buffer]): Sequence of raw byte buffers.
            ids (npt.NDArray[np.bytes_] | Sequence[bytes] | None): Sequence identifiers as bytes.
                Defaults to ASCII integer indices (`b"0"`, `b"1"`, ...).

        Returns:
            Sequences: Newly constructed sequences container.
        """
        if not seqs:
            return cls.empty()
        if ids is None:
            ids_arr = np.strings.mod(b"%d", np.arange(len(seqs), dtype=np.int32))
        else:
            ids_arr = np.asarray(ids, dtype=np.bytes_)
        return cls.from_records(SeqRecord.from_buffer(bytes(i), s) for i, s in zip(ids_arr, seqs))

    @classmethod
    def from_records(cls, records: Iterable[SeqRecord]) -> Sequences:
        r"""Construct Sequences from an iterable of SeqRecord objects.

        Args:
            records (Iterable[SeqRecord]): Iterable of sequence records.

        Returns:
            Sequences: Newly constructed sequences container.
        """
        records_list = list(records)
        if not records_list:
            return cls.empty()
        ids = np.array([r.id for r in records_list], dtype=np.bytes_)
        out_seqs = np.concatenate([r.seq for r in records_list])
        lengths = np.array([len(r.seq) for r in records_list], dtype=np.int32)
        return cls(ids, out_seqs, offsets_from_lengths(lengths), lengths)

    def extract(
        self,
        indices: npt.NDArray[np.integer[Any]],
        starts: npt.NDArray[np.int32],
        ends: npt.NDArray[np.int32],
        strands: npt.NDArray[np.int8],
        new_ids: npt.NDArray[np.bytes_] | Sequence[bytes] | None = None,
    ) -> Sequences:
        r"""Vectorized sub-sequence extraction from the batch.

        Handles coordinates and reverse-complementation across multiple sequences in parallel using Numba.

        Args:
            indices (npt.NDArray[np.int32]): 1D array specifying parent sequence index for each extraction.
            starts (npt.NDArray[np.int32]): 0-based start coordinates relative to parent sequence.
            ends (npt.NDArray[np.int32]): 0-based end coordinates relative to parent sequence.
            strands (npt.NDArray[np.int8]): Strand orientations (1 for forward, -1 for reverse-complement).
            new_ids (npt.NDArray[np.bytes_] | Sequence[bytes] | None): Byte identifiers for extracted sequences.
                If None, auto-generates `{id}_{start}_{end}_{strand}` in vectorized byte space.

        Returns:
            Sequences: New collection of extracted sub-sequences.
        """
        if len(indices) == 0:
            return self.empty()
        if new_ids is None:
            ids_arr = np.strings.add(
                np.strings.add(
                    np.strings.add(self.ids[indices], np.strings.mod(b"_%d", starts)),
                    np.strings.mod(b"_%d", ends),
                ),
                np.strings.mod(b"_%d", strands),
            )
        else:
            ids_arr = np.asarray(new_ids, dtype=np.bytes_)
        out_seqs, offsets, lengths = _extract_ragged_kernel(
            self.seqs, self.offsets, indices, starts, ends, strands, BacterialTranslationTable._COMP_MAP
        )
        return Sequences(ids_arr, out_seqs, offsets, lengths)

    def extract_intervals(
        self,
        indices: npt.NDArray[np.integer[Any]],
        intervals: Intervals,
        new_ids: npt.NDArray[np.bytes_] | Sequence[bytes] | None = None,
    ) -> Sequences:
        r"""Wrapper around extract taking an Intervals collection.

        Args:
            indices (npt.NDArray[np.integer]): Target sequence indices for each interval.
            intervals (Intervals): Interval collection containing coordinates and strands.
            new_ids (npt.NDArray[np.bytes_] | Sequence[bytes] | None): New byte sequence identifiers. Defaults to None.

        Returns:
            Sequences: New collection of extracted sub-sequences.
        """
        return self.extract(
            indices.astype(np.int32),
            intervals.starts.astype(np.int32),
            intervals.ends.astype(np.int32),
            intervals.strands,
            new_ids=new_ids,
        )

    def translate(self, frames: npt.NDArray[np.integer[Any]] | None = None, to_stop: bool = False) -> Sequences:
        r"""Vectorized translation of nucleotide sequences into protein sequences.

        Translates sequences according to NCBI Translation Table 11 (Bacterial, Archaeal, and Plant Plastid Code)
        via [`BacterialTranslationTable`][kaptive.core.seq.BacterialTranslationTable].

        Args:
            frames (npt.NDArray[np.int8] | None): Reading frame offsets (0, 1, or 2) per sequence.
                Defaults to frame 0 for all.
            to_stop (bool): If True, truncates translation at the first stop codon (*). Defaults to False.

        Returns:
            Sequences: New collection containing translated protein sequences.
        """
        if len(self) == 0:
            return self.empty()
        if frames is None:
            frames = np.zeros(len(self), dtype=np.int8)
        out_seqs, offsets, lengths = _translate_ragged_kernel(
            self.seqs,
            self.offsets,
            self.lengths,
            frames,
            BacterialTranslationTable._CHAR_MAP,
            BacterialTranslationTable._CODON_MAP,
            to_stop,
        )
        return Sequences(self.ids, out_seqs, offsets, lengths)

    def translated_lengths_to_stop(self) -> npt.NDArray[np.int32]:
        r"""Compute stop-truncated translated amino-acid lengths per sequence without allocating protein buffers.

        Returns:
            npt.NDArray[np.int32]: 1D array of frame-0 amino-acid lengths truncated at the first stop codon (`*`).
        """
        if len(self) == 0:
            return np.empty(0, dtype=np.int32)
        return _translated_lengths_to_stop_kernel(
            self.seqs,
            self.offsets,
            self.lengths,
            BacterialTranslationTable._CHAR_MAP,
            BacterialTranslationTable._CODON_MAP,
        )


class BacterialTranslationTable:
    r"""NCBI Translation Table 11 utilities for bacterial codon translation and complementation.

    Provides pre-computed character map and codon lookup tables for fast 3-base codon to amino acid conversion,
    reverse-complementation mapping, and start/stop codon validation.
    """

    _MAPPING = {
        b"TTT": b"F",
        b"TTC": b"F",
        b"TTA": b"L",
        b"TTG": b"L",
        b"TCT": b"S",
        b"TCC": b"S",
        b"TCA": b"S",
        b"TCG": b"S",
        b"TAT": b"Y",
        b"TAC": b"Y",
        b"TAA": b"*",
        b"TAG": b"*",
        b"TGT": b"C",
        b"TGC": b"C",
        b"TGA": b"*",
        b"TGG": b"W",
        b"CTT": b"L",
        b"CTC": b"L",
        b"CTA": b"L",
        b"CTG": b"L",
        b"CCT": b"P",
        b"CCC": b"P",
        b"CCA": b"P",
        b"CCG": b"P",
        b"CAT": b"H",
        b"CAC": b"H",
        b"CAA": b"Q",
        b"CAG": b"Q",
        b"CGT": b"R",
        b"CGC": b"R",
        b"CGA": b"R",
        b"CGG": b"R",
        b"ATT": b"I",
        b"ATC": b"I",
        b"ATA": b"I",
        b"ATG": b"M",
        b"ACT": b"T",
        b"ACC": b"T",
        b"ACA": b"T",
        b"ACG": b"T",
        b"AAT": b"N",
        b"AAC": b"N",
        b"AAA": b"K",
        b"AAG": b"K",
        b"AGT": b"S",
        b"AGC": b"S",
        b"AGA": b"R",
        b"AGG": b"R",
        b"GTT": b"V",
        b"GTC": b"V",
        b"GTA": b"V",
        b"GTG": b"V",
        b"GCT": b"A",
        b"GCC": b"A",
        b"GCA": b"A",
        b"GCG": b"A",
        b"GAT": b"D",
        b"GAC": b"D",
        b"GAA": b"E",
        b"GAG": b"E",
        b"GGT": b"G",
        b"GGC": b"G",
        b"GGA": b"G",
        b"GGG": b"G",
    }
    _CHAR_MAP = np.full(256, 4, dtype=np.uint8)
    for _i, _c in enumerate(b"ACGT"):
        _CHAR_MAP[_c] = _i
        _CHAR_MAP[_c + 32] = _i  # Map lowercase automatically
    _CHAR_MAP[b"U"[0]] = 3
    _CHAR_MAP[b"u"[0]] = 3
    _CHAR_MAP.flags.writeable = False
    # 88 = ord('X')
    _CODON_MAP = np.full(125, 88, dtype=np.uint8)
    for _codon, _aa in _MAPPING.items():
        _idx = _CHAR_MAP[_codon[0]] * 25 + _CHAR_MAP[_codon[1]] * 5 + _CHAR_MAP[_codon[2]]
        _CODON_MAP[_idx] = _aa[0]
    _CODON_MAP.flags.writeable = False
    _COMP_MAP = np.arange(256, dtype=np.uint8)
    for _c, _comp in zip(b"ACGTUacgtu", b"TGCAAtgcaa"):
        _COMP_MAP[_c] = _comp
    _COMP_MAP.flags.writeable = False


# Kernels --------------------------------------------------------------------------------------------------------------
@njit(parallel=True, cache=True, nogil=True)
def _hash_sequences_kernel(
    seqs: npt.NDArray[np.uint8], offsets: npt.NDArray[np.int32], lengths: npt.NDArray[np.int32]
) -> npt.NDArray[np.uint64]:
    r"""Compute a 64-bit FNV-1a hash for each sequence in parallel.

    Args:
        seqs (npt.NDArray[np.uint8]): Concatenated sequence bytes.
        offsets (npt.NDArray[np.int32]): Sequence start offsets.
        lengths (npt.NDArray[np.int32]): Sequence lengths.

    Returns:
        npt.NDArray[np.uint64]: 1D array of 64-bit hash values.
    """
    n = len(offsets)
    hashes = np.zeros(n, dtype=np.uint64)
    for i in prange(n):
        s = offsets[i]
        length_val = lengths[i]
        h = np.uint64(14695981039346656037)  # FNV offset basis
        for j in range(length_val):
            h = (h ^ np.uint64(seqs[s + j])) * np.uint64(1099511628211)  # FNV prime
        # Mix the length to further reduce collision risk
        h = (h ^ np.uint64(length_val)) * np.uint64(1099511628211)
        hashes[i] = h
    return hashes


@njit(cache=True, nogil=True, parallel=True)
def _extract_ragged_kernel(
    seqs: npt.NDArray[np.uint8],
    offsets: npt.NDArray[np.int32],
    indices: npt.NDArray[np.integer[Any]],
    starts: npt.NDArray[np.int32],
    ends: npt.NDArray[np.int32],
    strands: npt.NDArray[np.int8],
    comp_map: npt.NDArray[np.uint8],
) -> tuple[npt.NDArray[np.uint8], npt.NDArray[np.int32], npt.NDArray[np.int32]]:
    r"""Parallel Numba kernel for multi-sequence sub-region extraction and reverse-complementation.

    Args:
        seqs (npt.NDArray[np.uint8]): Concatenated parent sequence array.
        offsets (npt.NDArray[np.int32]): Parent sequence start offsets.
        indices (npt.NDArray[np.int32]): Index of parent sequence for each extraction region.
        starts (npt.NDArray[np.int32]): 0-based extraction start coordinates.
        ends (npt.NDArray[np.int32]): 0-based extraction end coordinates.
        strands (npt.NDArray[np.int8]): Strand orientations (1 forward, -1 reverse).
        comp_map (npt.NDArray[np.uint8]): Complement character lookup map.

    Returns:
        tuple[npt.NDArray[np.uint8], npt.NDArray[np.int32], npt.NDArray[np.int32]]:
            Tuple of (extracted concatenated sequence bytes, new offsets, new lengths).
    """
    n = len(indices)
    out_lengths = np.empty(n, dtype=np.int32)
    total_len = 0
    for i in range(n):
        out_lengths[i] = ends[i] - starts[i]
        total_len += out_lengths[i]

    out_offsets = np.empty(n, dtype=offsets.dtype)
    if n > 0:
        out_offsets[0] = 0
        for i in range(1, n):
            out_offsets[i] = out_offsets[i - 1] + out_lengths[i - 1]

    out_seqs = np.empty(total_len, dtype=seqs.dtype)
    for i in prange(n):
        length_val = out_lengths[i]
        if length_val == 0:
            continue

        t_idx = indices[i]
        g_s = offsets[t_idx] + starts[i]
        g_e = offsets[t_idx] + ends[i]
        st = strands[i]
        out_s = out_offsets[i]

        if st >= 0:
            for c in range(length_val):
                out_seqs[out_s + c] = seqs[g_s + c]
        else:
            for c in range(length_val):
                out_seqs[out_s + c] = comp_map[seqs[g_e - 1 - c]]
    return out_seqs, out_offsets, out_lengths


@njit(cache=True, nogil=True, parallel=True)
def _translate_ragged_kernel(
    seqs: npt.NDArray[np.uint8],
    offsets: npt.NDArray[np.int32],
    lengths: npt.NDArray[np.int32],
    frames: npt.NDArray[np.integer[Any]],
    char_map: npt.NDArray[np.uint8],
    codon_map: npt.NDArray[np.uint8],
    to_stop: bool,
) -> tuple[npt.NDArray[np.uint8], npt.NDArray[np.int32], npt.NDArray[np.int32]]:
    r"""Parallel Numba kernel for translating a batch of ragged nucleotide sequences.

    Args:
        seqs (npt.NDArray[np.uint8]): Concatenated parent sequence array.
        offsets (npt.NDArray[np.int32]): Sequence start offsets.
        lengths (npt.NDArray[np.int32]): Sequence lengths.
        frames (npt.NDArray[np.int8]): Reading frame offsets per sequence (0, 1, 2).
        char_map (npt.NDArray[np.uint8]): Base-to-index mapping table.
        codon_map (npt.NDArray[np.uint8]): Codon-to-AA mapping table.
        to_stop (bool): Whether to truncate translation at first stop codon per sequence.

    Returns:
        tuple[npt.NDArray[np.uint8], npt.NDArray[np.int32], npt.NDArray[np.int32]]:
            Tuple of (translated concatenated amino acid bytes, new offsets, new lengths).
    """
    n = len(offsets)
    out_lengths = np.empty(n, dtype=np.int32)
    total_len = 0
    for i in range(n):
        length_val = lengths[i]
        f = frames[i]
        if length_val > f:
            adj_len = length_val - f
            max_codons = adj_len // 3 if adj_len >= 3 else 0
            if to_stop:
                n_codons = 0
                ptr = offsets[i] + f
                for c in range(max_codons):
                    c1, c2, c3 = char_map[seqs[ptr]], char_map[seqs[ptr + 1]], char_map[seqs[ptr + 2]]
                    if codon_map[c1 * 25 + c2 * 5 + c3] == 42:
                        break
                    n_codons += 1
                    ptr += 3
                out_lengths[i] = n_codons
            else:
                out_lengths[i] = max_codons
        else:
            out_lengths[i] = 0
        total_len += out_lengths[i]

    out_offsets = np.empty(n, dtype=np.int32)
    if n > 0:
        out_offsets[0] = 0
        for i in range(1, n):
            out_offsets[i] = out_offsets[i - 1] + out_lengths[i - 1]

    out_data = np.empty(total_len, dtype=np.uint8)
    for i in prange(n):
        n_codons = out_lengths[i]
        if n_codons == 0:
            continue

        s = offsets[i] + frames[i]
        out_s = out_offsets[i]

        ptr = s
        for c in range(n_codons):
            c1, c2, c3 = char_map[seqs[ptr]], char_map[seqs[ptr + 1]], char_map[seqs[ptr + 2]]
            out_data[out_s + c] = codon_map[c1 * 25 + c2 * 5 + c3]
            ptr += 3
    return out_data, out_offsets, out_lengths


@njit(cache=True, nogil=True, parallel=True)
def _translated_lengths_to_stop_kernel(
    seqs: npt.NDArray[np.uint8],
    offsets: npt.NDArray[np.int32],
    lengths: npt.NDArray[np.int32],
    char_map: npt.NDArray[np.uint8],
    codon_map: npt.NDArray[np.uint8],
) -> npt.NDArray[np.int32]:
    r"""Parallel Numba kernel computing stop-truncated frame-0 protein lengths without sequence allocation."""
    n = len(offsets)
    out_lengths = np.empty(n, dtype=np.int32)
    for i in prange(n):
        max_codons = lengths[i] // 3
        n_codons = 0
        ptr = offsets[i]
        for _ in range(max_codons):
            c1, c2, c3 = char_map[seqs[ptr]], char_map[seqs[ptr + 1]], char_map[seqs[ptr + 2]]
            if codon_map[c1 * 25 + c2 * 5 + c3] == 42:
                break
            n_codons += 1
            ptr += 3
        out_lengths[i] = n_codons
    return out_lengths


@njit(cache=True, nogil=True, parallel=True)
def _format_fasta_kernel(
    ids_u8: npt.NDArray[np.uint8],
    seqs: npt.NDArray[np.uint8],
    offsets: npt.NDArray[np.int32],
    lengths: npt.NDArray[np.int32],
    use_indices: bool,
) -> npt.NDArray[np.uint8]:
    r"""Parallel two-pass Numba kernel formatting an entire Sequences batch into a single FASTA byte buffer."""
    n = len(offsets)
    itemsize = ids_u8.shape[1]
    id_lens = np.empty(n, dtype=np.int32)
    rec_offsets = np.empty(n + 1, dtype=np.int64)
    rec_offsets[0] = 0

    for i in range(n):
        if use_indices:
            if i < 10:
                hlen = 1
            else:
                val = i
                hlen = 0
                while val > 0:
                    hlen += 1
                    val //= 10
        else:
            hlen = itemsize
            while hlen > 0 and ids_u8[i, hlen - 1] == 0:
                hlen -= 1
        id_lens[i] = hlen
        rec_offsets[i + 1] = rec_offsets[i] + np.int64(hlen) + np.int64(lengths[i]) + 3

    out = np.empty(rec_offsets[n], dtype=np.uint8)
    for i in prange(n):
        pos = rec_offsets[i]
        out[pos] = 62  # '>'
        pos += 1
        hlen = id_lens[i]
        if use_indices:
            val = i
            for k in range(hlen - 1, -1, -1):
                out[pos + k] = np.uint8(48 + (val % 10))
                val //= 10
        else:
            for k in range(hlen):
                out[pos + k] = ids_u8[i, k]
        pos += hlen
        out[pos] = 10  # '\n'
        pos += 1
        slen = lengths[i]
        src = offsets[i]
        for k in range(slen):
            out[pos + k] = seqs[src + k]
        pos += slen
        out[pos] = 10  # '\n'
    return out


@njit(cache=True, nogil=True)
def _group_unique_sequences_kernel(
    seqs: npt.NDArray[np.uint8],
    offsets: npt.NDArray[np.int32],
    lengths: npt.NDArray[np.int32],
    hashes: npt.NDArray[np.uint64],
    order: npt.NDArray[np.int32],
) -> tuple[npt.NDArray[np.int32], npt.NDArray[np.int32], npt.NDArray[np.int32]]:
    r"""Group exact-byte-identical sequences into deterministic first-appearance CSR arrays."""
    n = len(order)
    rep_idx = np.empty(n, dtype=np.int32)
    bucket_start = 0

    for t in range(n):
        idx = order[t]
        h = hashes[idx]
        ln = lengths[idx]
        if t > 0:
            prev = order[t - 1]
            if hashes[prev] != h or lengths[prev] != ln:
                bucket_start = t

        matched_rep = idx
        off_idx = offsets[idx]
        for b in range(bucket_start, t):
            cand = order[b]
            if rep_idx[cand] != cand:
                continue
            off_cand = offsets[cand]
            same = True
            for k in range(ln):
                if seqs[off_idx + k] != seqs[off_cand + k]:
                    same = False
                    break
            if same:
                matched_rep = cand
                break
        rep_idx[idx] = matched_rep

    n_uniq = 0
    for i in range(n):
        if rep_idx[i] == i:
            n_uniq += 1

    uniq_indices = np.empty(n_uniq, dtype=np.int32)
    orig_to_uid = np.empty(n, dtype=np.int32)
    u = 0
    for i in range(n):
        if rep_idx[i] == i:
            uniq_indices[u] = i
            orig_to_uid[i] = u
            u += 1

    counts = np.zeros(n_uniq, dtype=np.int32)
    for i in range(n):
        counts[orig_to_uid[rep_idx[i]]] += 1

    uniq_offsets = np.empty(n_uniq + 1, dtype=np.int32)
    uniq_offsets[0] = 0
    for u_i in range(n_uniq):
        uniq_offsets[u_i + 1] = uniq_offsets[u_i] + counts[u_i]

    write_ptr = uniq_offsets[:-1].copy()
    uniq_flat_ids = np.empty(n, dtype=np.int32)
    for i in range(n):
        uid = orig_to_uid[rep_idx[i]]
        uniq_flat_ids[write_ptr[uid]] = i
        write_ptr[uid] += 1

    return uniq_indices, uniq_offsets, uniq_flat_ids
