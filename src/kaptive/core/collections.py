r"""Protocol contracts for Structure-of-Arrays (SoA) and batched containers.

This module defines formal protocols ([`BatchedContainer`][kaptive.core.collections.BatchedContainer],
[`RecordContainer`][kaptive.core.collections.RecordContainer], and
[`RaggedArrayContainer`][kaptive.core.collections.RaggedArrayContainer]) that govern high-performance,
vectorized containers across Kaptive.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any, Protocol, Self, TypeAlias, TypeVar, overload

import numpy as np
import numpy.typing as npt

ScalarIndex: TypeAlias = int | np.integer[Any]
BatchIndex: TypeAlias = slice | npt.NDArray[np.integer[Any]] | npt.NDArray[np.bool_] | list[int]

T = TypeVar("T", covariant=True)


class BatchedContainer(Protocol):
    r"""A formal contract for sliceable Structure-of-Arrays (SoA) and batched containers in Kaptive.

    This protocol ensures that all high-performance vectorized collections provide a standard
    interface for instantiation, concatenation, and batch slicing/masking without relying on slow
    dynamic mixins or runtime type introspection.
    """

    def __len__(self) -> int:
        r"""Return the number of records in the batch.

        Returns:
            int: The total count of items in the container.
        """
        ...

    def __getitem__(self, item: BatchIndex) -> BatchedContainer:
        r"""Access a subset of records by slice or boolean/integer array mask.

        Args:
            item (BatchIndex): A slice, boolean mask array, or integer indices array/list.

        Returns:
            BatchedContainer: A new batched collection containing the selected records.
        """
        ...

    @classmethod
    def empty(cls) -> Self:
        r"""Create an empty, 0-length collection with correctly typed arrays.

        Returns:
            Self: An empty instance of the container.
        """
        ...


class RecordContainer(BatchedContainer, Protocol[T]):
    r"""A formal contract for batched containers that also yield scalar records on integer indexing.

    Type Parameters:
        T: The scalar record type returned when accessing a single integer index.
    """

    @overload
    def __getitem__(self, item: ScalarIndex) -> T: ...

    @overload
    def __getitem__(self, item: BatchIndex) -> RecordContainer[T]: ...

    def __getitem__(self, item: ScalarIndex | BatchIndex) -> T | RecordContainer[T]:
        r"""Access records by scalar integer index, slice, or boolean/integer array mask.

        Args:
            item (ScalarIndex | BatchIndex): An integer index, slice, or mask/indices array.

        Returns:
            T | RecordContainer[T]: A single scalar record (`T`) if an integer index is provided,
                or a new batched collection if a slice or mask is provided.

        Raises:
            IndexError: If an integer index is out of bounds.
        """
        ...


class RaggedArrayContainer(RecordContainer[T], Protocol[T]):
    r"""A formal contract for ragged Structure-of-Arrays (SoA) containers.

    Ragged containers store variable-length data (such as sequences or CIGAR operations) in a flat,
    contiguous memory layout, managing sequence boundaries using `offsets` and `lengths` arrays.

    Attributes:
        offsets (npt.NDArray[np.int32]): Starting indices into the flat data array for each record.
        lengths (npt.NDArray[np.int32]): Number of elements in the flat array for each record.
    """

    @property
    def offsets(self) -> npt.NDArray[np.int32]:
        r"""Starting indices into the flat data array for each record."""
        ...

    @property
    def lengths(self) -> npt.NDArray[np.int32]:
        r"""Number of elements in the flat array for each record."""
        ...


# Helpers --------------------------------------------------------------------------------------------------------------
def offsets_from_lengths(lengths: npt.NDArray[np.integer[Any]]) -> npt.NDArray[np.int32]:
    r"""Compute 0-based exclusive prefix-sum `int32` offsets from a 1D array of lengths.

    Args:
        lengths (npt.NDArray[np.integer]): 1D array of non-negative element counts per record.

    Returns:
        npt.NDArray[np.int32]: 1D `int32` start offsets of identical length (`offsets[0] == 0`).
    """
    n = len(lengths)
    offsets = np.zeros(n, dtype=np.int32)
    if n > 1:
        np.cumsum(lengths[:-1], dtype=np.int32, out=offsets[1:])
    return offsets


def freeze_bytes_array(
    val: npt.NDArray[Any] | Sequence[str | bytes | None] | None,
) -> npt.NDArray[np.bytes_]:
    r"""Coerce an array or sequence of strings/bytes into a read-only `np.bytes_` array (`S1` if empty).

    Args:
        val (npt.NDArray | Sequence[str | bytes | None] | None): Input array, sequence of `str | bytes`, or `None`.

    Returns:
        npt.NDArray[np.bytes_]: Read-only 1D `np.bytes_` array with `itemsize >= 1`.
    """
    if val is None:
        arr = np.empty(0, dtype="S1")
    elif isinstance(val, np.ndarray) and val.dtype.kind in ("S", "a"):
        arr = val if val.dtype.itemsize > 0 else val.astype("S1")
    elif isinstance(val, np.ndarray) and val.dtype.kind == "U":
        arr = np.strings.encode(val, "utf-8") if len(val) > 0 else np.empty(0, dtype="S1")
    elif isinstance(val, (list, tuple)):
        encoded = [x.encode("utf-8") if isinstance(x, str) else (bytes(x) if x is not None else b"") for x in val]
        arr = np.array(encoded, dtype=np.bytes_) if encoded else np.empty(0, dtype="S1")
    else:
        arr = np.asarray(val, dtype=np.bytes_)
    if arr.dtype.itemsize == 0:
        arr = arr.astype("S1")
    arr.flags.writeable = False
    return arr
