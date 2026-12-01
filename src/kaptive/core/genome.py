r"""Module for loading, parsing, and managing genomic sequence assemblies and FASTA I/O.

This module provides high-performance FASTA file reading using `rammappy` Rust bindings
and encapsulates genome assemblies in the [`GenomeAssembly`][kaptive.core.genome.GenomeAssembly]
dataclass, supported by transparent decompression (`.gz`, `.bz2`, `.xz`).
"""

from __future__ import annotations

import threading
from bz2 import open as bzopen
from collections.abc import Callable, Iterable, Iterator
from dataclasses import dataclass, field
from gzip import open as gzopen
from lzma import open as lzopen
from pathlib import Path
from re import compile as re_compile
from types import TracebackType
from typing import IO, Any, ClassVar, Self

import numpy as np
import numpy.typing as npt
from rammappy import Index, parse_fasta_bytes

from kaptive.core.seq import SeqRecord, Sequences


# Classes --------------------------------------------------------------------------------------------------------------
class FastaReader(Iterator[SeqRecord]):
    r"""High-performance FASTA file iterator.

    Parses raw binary FASTA streams into [`SeqRecord`][kaptive.core.seq.SeqRecord] instances
    using optimized C/Rust bindings via `rammappy`. Assumes the input handle is opened in
    binary mode (`'rb'`).

    Args:
        handle (IO[bytes]): An open binary stream containing FASTA sequence data.
    """

    def __init__(self, handle: IO[bytes]) -> None:
        r"""Initialize the FASTA reader and parse the underlying stream.

        Args:
            handle (IO[bytes]): Open binary file-like object containing FASTA data.
        """
        self._handle = handle

        # Read the entire stream and parse using rammappy's high-performance Rust parser
        self._parsed = parse_fasta_bytes(self._handle.read())
        self._generator = (SeqRecord.from_buffer(rec.name, rec.sequence_view) for rec in self._parsed)

    def __enter__(self) -> Self:
        r"""Enter the runtime context for the FASTA reader.

        Returns:
            FastaReader: The current reader context manager instance.
        """
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_val: BaseException | None,
        exc_tb: TracebackType | None,
    ) -> None:
        r"""Exit the runtime context and close the underlying binary stream.

        Args:
            exc_type (type[BaseException] | None): Exception type if an exception was raised inside context.
            exc_val (BaseException | None): Exception instance if an exception was raised.
            exc_tb (TracebackType | None): Traceback object if an exception was raised.
        """
        self._handle.close()

    def __del__(self) -> None:
        r"""Clean up resources by closing the underlying binary handle if still open."""
        self._handle.close()

    def __iter__(self) -> Self:
        r"""Return the iterator object itself.

        Returns:
            Iterator[SeqRecord]: Iterator yielding parsed [`SeqRecord`][kaptive.core.seq.SeqRecord] objects.
        """
        return self

    def __next__(self) -> SeqRecord:
        r"""Fetch the next sequence record from the parsed FASTA stream.

        Returns:
            SeqRecord: The next FASTA record as a [`SeqRecord`][kaptive.core.seq.SeqRecord].

        Raises:
            StopIteration: When all FASTA records have been consumed.
        """
        return next(self._generator)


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
    _OPENERS: ClassVar[dict[str, Callable[..., Any]]] = {"gz": gzopen, "bz2": bzopen, "xz": lzopen}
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
    def ensure(cls, genome: GenomeAssembly | str | Path | IO[bytes]) -> Self:
        r"""Ensure the input object is coerced into a [`GenomeAssembly`][kaptive.core.genome.GenomeAssembly].

        Args:
            genome (GenomeAssembly | str | Path | IO[bytes]): Existing assembly object, file path,
                or binary FASTA stream.

        Returns:
            GenomeAssembly: Validated or loaded [`GenomeAssembly`][kaptive.core.genome.GenomeAssembly] instance.
        """
        if isinstance(genome, cls):
            return genome
        if isinstance(genome, GenomeAssembly):
            return cls.from_records(genome.id, genome.contigs)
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

    @property
    def rammappy_index(self) -> Index | None:
        r"""Most recently cached `rammappy.Index` if one has been built, else `None`."""
        return next(reversed(self._rammappy_indices.values()), None)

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
                    idx = Index.build(
                        [(rec.id, rec.seq) for rec in self.contigs],
                        k=key[0],
                        w=key[1],
                        threads=threads,
                    )
                    self._rammappy_indices[key] = idx
        return idx

    @classmethod
    def from_file(cls, filepath: str | Path) -> Self:
        r"""Load a genome assembly from a FASTA file path.

        Supports plain `.fasta` / `.fa` / `.fna` files as well as compressed
        `.gz`, `.bz2`, and `.xz` files.

        Args:
            filepath (str | Path): Path to the target FASTA file.

        Returns:
            GenomeAssembly: Loaded [`GenomeAssembly`][kaptive.core.genome.GenomeAssembly] instance.

        Raises:
            NotImplementedError: If the file format or compression extension is unsupported.
        """
        filepath = Path(filepath)
        if not (m := cls._SEQUENCE_FILE_REGEX.search(filepath.name)):
            raise NotImplementedError(f"Unsupported format: {filepath}")

        with cls._OPENERS.get(m.group("compression"), open)(filepath, mode="rb") as handle:
            return cls.from_stream(handle, filepath.name.removesuffix(m.group()).encode("utf-8"))

    @classmethod
    def from_stream(cls, handle: IO[bytes], id_: bytes | str | None = None) -> Self:
        r"""Load a genome assembly from an open binary stream.

        Args:
            handle (IO[bytes]): Open binary FASTA stream handle.
            id_ (bytes | str | None): Custom assembly identifier. If None, derived from
                handle name or defaults to `b"unknown"`.

        Returns:
            GenomeAssembly: Loaded [`GenomeAssembly`][kaptive.core.genome.GenomeAssembly] instance.
        """
        raw_id: bytes | str = id_ if id_ is not None else getattr(handle, "name", b"unknown")
        with FastaReader(handle) as records:
            return cls.from_records(raw_id, records)

    @classmethod
    def from_records(cls, id_: bytes | str, records: Iterable[SeqRecord]) -> Self:
        r"""Construct a [`GenomeAssembly`][kaptive.core.genome.GenomeAssembly] from sequence records.

        Args:
            id_ (bytes | str): Genome assembly byte or string identifier.
            records (Iterable[SeqRecord]): Iterable of [`SeqRecord`][kaptive.core.seq.SeqRecord] objects.

        Returns:
            GenomeAssembly: Constructed [`GenomeAssembly`][kaptive.core.genome.GenomeAssembly] instance.
        """
        id_bytes = id_.encode("utf-8") if isinstance(id_, str) else bytes(id_)
        return cls(id_bytes, Sequences.from_records(records))
