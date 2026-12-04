r"""Module for loading, parsing, and managing genomic sequence assemblies and FASTA I/O.

This module provides high-performance FASTA loading using `rammappy` Rust bindings
and encapsulates genome assemblies in the [`GenomeAssembly`][kaptive.core.genome.GenomeAssembly]
dataclass, supported by transparent decompression (`.gz`, `.bz2`, `.xz`).
"""

from __future__ import annotations

import threading
from bz2 import open as bzopen
from collections.abc import Callable, Iterator
from dataclasses import dataclass, field
from lzma import open as lzopen
from pathlib import Path
from re import compile as re_compile
from typing import IO, Any, ClassVar, Self

import numpy as np
import numpy.typing as npt
from rammappy import FastxReader, Index, Record, parse_fasta_bytes

from kaptive.core.collections import offsets_from_lengths
from kaptive.core.seq import SeqRecord, Sequences


# Classes --------------------------------------------------------------------------------------------------------------
@dataclass(slots=True, frozen=True)
class GenomeAssembly:
    r"""Container for a genome assembly with support for transparent decompression.

    Stores contig sequence data as a contiguous memory block using [`Sequences`][kaptive.core.seq.Sequences]
    and supports thread-safe, lazy-cached index creation for high-performance sequence alignment.

    Attributes:
        id (bytes): Unique genome assembly byte identifier.
        contigs (Sequences): Structure-of-Arrays container [`Sequences`][kaptive.core.seq.Sequences]
            holding all contig sequences.
    """

    _SEQUENCE_FILE_REGEX = re_compile(r"\.(?P<ext>f(asta|a|na|fn|as))(\.(?P<compression>gz|bz2|xz))?$")
    _OPENERS: ClassVar[dict[str, Callable[..., Any]]] = {
        "bz2": bzopen,
        "xz": lzopen,
    }
    id: bytes
    contigs: Sequences
    _id_map: dict[bytes, int] | None = field(default=None, init=False, repr=False, hash=False, compare=False)
    _rammappy_indices: dict[tuple[int, int], Index] = field(
        default_factory=dict, init=False, repr=False, hash=False, compare=False
    )
    _index_lock: threading.Lock = field(
        default_factory=threading.Lock, init=False, repr=False, hash=False, compare=False
    )

    def __post_init__(self) -> None:
        r"""Normalize `id` to immutable `bytes` after dataclass creation."""
        if isinstance(self.id, str):
            object.__setattr__(self, "id", self.id.encode("utf-8"))
        elif not isinstance(self.id, bytes):
            object.__setattr__(self, "id", bytes(self.id))

    @property
    def id_map(self) -> dict[bytes, int]:
        r"""Lazily constructed mapping from contig byte ID to sequence index within `contigs`."""
        if (mapping := self._id_map) is None:
            mapping = {bytes(name): i for i, name in enumerate(self.contigs.ids.tolist())}
            object.__setattr__(self, "_id_map", mapping)
        return mapping

    @classmethod
    def ensure(cls, genome: GenomeAssembly | str | Path | IO[bytes]) -> GenomeAssembly:
        r"""Ensure the input object is coerced into a [`GenomeAssembly`][kaptive.core.genome.GenomeAssembly].

        Args:
            genome (GenomeAssembly | str | Path | IO[bytes]): Existing assembly object, file path,
                or binary FASTA stream.

        Returns:
            GenomeAssembly: Validated or loaded [`GenomeAssembly`][kaptive.core.genome.GenomeAssembly] instance.
        """
        if isinstance(genome, GenomeAssembly):
            return genome
        if isinstance(genome, (str, Path)):
            return cls.from_file(genome)
        return cls.from_stream(genome)

    def __len__(self) -> int:
        r"""Calculate the total number of base pairs across all contigs in the assembly.

        Returns:
            int: Cumulative sequence length in base pairs.
        """
        return len(self.contigs.seqs)

    def __iter__(self) -> Iterator[SeqRecord]:
        r"""Iterate over contigs in the assembly.

        Returns:
            Iterator[SeqRecord]: An iterator over [`SeqRecord`][kaptive.core.seq.SeqRecord] contigs.
        """
        return iter(self.contigs)

    def __str__(self) -> str:
        r"""Return the UTF-8 string representation of the assembly identifier.

        Returns:
            str: Decoded assembly identifier string (`id`).
        """
        return self.id.decode("utf-8")

    def __getitem__(self, item: bytes) -> npt.NDArray[np.uint8]:
        r"""Retrieve a read-only `uint8` sequence view for a contig by its byte identifier.

        Args:
            item (bytes): Contig identifier byte string.

        Returns:
            npt.NDArray[np.uint8]: Zero-copy contig `uint8` sequence array view.

        Raises:
            KeyError: If `item` is not a recognized contig identifier in `id_map`.
        """
        idx = self.id_map[item]
        offset_val = self.contigs.offsets[idx]
        length_val = self.contigs.lengths[idx]
        return self.contigs.seqs[offset_val : offset_val + length_val]

    def get_rammappy_index(self, *, k: int = 15, w: int = 10, threads: int = 1) -> Index:
        r"""Lazily build and return a thread-safe `(k, w)`-keyed cached `rammappy.Index` for the assembly.

        Args:
            k (int): Minimizer k-mer length. Defaults to `15`.
            w (int): Minimizer window length. Defaults to `10`.
            threads (int): Number of worker threads used if building the index (`0` for all cores).
                Defaults to `1`.

        Returns:
            Index: The compiled `rammappy.Index` instance for `(k, w)`.
        """
        key = (int(k), int(w))
        if (idx := self._rammappy_indices.get(key)) is None:
            with self._index_lock:
                if (idx := self._rammappy_indices.get(key)) is None:
                    mv = memoryview(self.contigs.seqs)
                    entries = [
                        (cid, mv[o : o + ln])
                        for cid, o, ln in zip(
                            self.contigs.ids.tolist(),
                            self.contigs.offsets.tolist(),
                            self.contigs.lengths.tolist(),
                        )
                    ]
                    idx = Index.build(
                        entries,
                        k=key[0],
                        w=key[1],
                        threads=threads,
                    )
                    self._rammappy_indices[key] = idx
        return idx

    @classmethod
    def _from_records(cls, id_bytes: bytes, recs: list[Record]) -> Self:
        r"""Construct a `GenomeAssembly` from parsed `rammappy.Record` items."""
        if not recs:
            return cls(id_bytes, Sequences.empty())

        ids = np.array([r.name for r in recs], dtype=np.bytes_)
        lengths = np.array([len(r) for r in recs], dtype=np.int32)
        offsets = offsets_from_lengths(lengths)

        total_bp = int(offsets[-1]) + int(lengths[-1])
        seqs = np.empty(total_bp, dtype=np.uint8)
        mv = memoryview(seqs)
        for r, o, ln in zip(recs, offsets.tolist(), lengths.tolist()):
            mv[o : o + ln] = r
        return cls(id_bytes, Sequences(ids, seqs, offsets, lengths))

    @classmethod
    def from_file(cls, filepath: str | Path) -> Self:
        r"""Load a genome assembly from a FASTA file path.

        Delegates plain `.fasta` / `.fa` / `.fna` and `.gz` files directly to `rammappy.FastxReader`
        in Rust, and streams `.bz2` and `.xz` files via Python stdlib decompressors.

        Args:
            filepath (str | Path): Path to the target FASTA file.

        Returns:
            GenomeAssembly: Loaded [`GenomeAssembly`][kaptive.core.genome.GenomeAssembly] instance.

        Raises:
            NotImplementedError: If the file format or compression extension is unsupported.
            FileNotFoundError: If `filepath` does not exist on disk.
        """
        filepath = Path(filepath)
        if not (m := cls._SEQUENCE_FILE_REGEX.search(filepath.name)):
            raise NotImplementedError(f"Unsupported format: {filepath}")
        if not filepath.is_file():
            raise FileNotFoundError(filepath)

        id_bytes = filepath.name.removesuffix(m.group()).encode("utf-8")
        comp = m.group("compression")
        if comp is None or comp == "gz":
            with FastxReader(filepath) as reader:
                return cls._from_records(id_bytes, list(reader))

        with cls._OPENERS[comp](filepath, mode="rb") as handle:
            return cls.from_stream(handle, id_bytes)

    @classmethod
    def from_stream(cls, handle: IO[bytes], id_: bytes | str | None = None) -> Self:
        r"""Load a genome assembly directly from an open binary FASTA stream.

        Args:
            handle (IO[bytes]): Open binary FASTA stream handle (closed before returning).
            id_ (bytes | str | None): Custom assembly identifier. If None, derived from
                handle name or defaults to `b"unknown"`.

        Returns:
            GenomeAssembly: Loaded [`GenomeAssembly`][kaptive.core.genome.GenomeAssembly] instance.
        """
        raw_id: bytes | str = id_ if id_ is not None else getattr(handle, "name", b"unknown")
        id_bytes = raw_id.encode("utf-8") if isinstance(raw_id, str) else bytes(raw_id)
        try:
            raw_bytes = handle.read()
        finally:
            handle.close()

        return cls._from_records(id_bytes, parse_fasta_bytes(raw_bytes))
