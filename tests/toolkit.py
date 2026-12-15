r"""Class-first NumPy/Numba simulation, locus injection, and LOLO validation toolkit.

Follows the SeroVerse zero-copy Structure-of-Arrays (SoA) and strict class-first paradigms:
random nucleotide sequence generation, chromosome locus injection, and single-pass
Leave-One-Locus-Out (LOLO) evaluation live on immutable classes backed by stateless
SplitMix64 Numba kernels with zero module-level functions.
"""

from __future__ import annotations

import warnings
from collections.abc import Sequence
from dataclasses import dataclass, fields
from fnmatch import fnmatchcase
from pathlib import Path
from typing import ClassVar, TypeAlias

import numpy as np
import numpy.typing as npt

from kaptive.core._numba import njit, prange
from kaptive.core.alignment import Alignments
from kaptive.core.collections import freeze_bytes_array, offsets_from_lengths
from kaptive.core.genome import GenomeAssembly
from kaptive.core.seq import BacterialTranslationTable, SeqRecord, Sequences
from kaptive.db.core import Database
from kaptive.serotyping.core import Serotyper
from kaptive.serotyping.models import GeneState, SerotypingProblem, SerotypingResult

LocusFilter: TypeAlias = int | str | Sequence[int | str] | npt.NDArray[np.bool_]


@njit(inline="always", nogil=True)
def _splitmix64_next(state: np.uint64) -> tuple[np.uint64, np.uint64]:
    r"""Advance 64-bit SplitMix64 `state` by one step and return `(next_state, mixed_u64)`."""
    next_state = state + np.uint64(0x9E3779B97F4A7C15)
    z = next_state
    z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    z = z ^ (z >> np.uint64(31))
    return next_state, z


@dataclass(frozen=True, slots=True)
class SequenceGenerator:
    r"""Numba-accelerated random nucleotide SoA batch generator.

    Uses per-sequence stateless SplitMix64 streams inside a parallel `@njit` kernel so output
    batches are deterministic regardless of thread count while writing directly into contiguous
    `Sequences` `uint8` buffers.

    Attributes:
        gc (float): Target GC fraction in `[0.0, 1.0]`. Defaults to `0.5`.
        seed (int): Deterministic 64-bit PRNG seed. Defaults to `42`.
    """

    gc: float = 0.5
    seed: int = 42

    def __post_init__(self) -> None:
        r"""Validate GC fraction bounds."""
        if not (0.0 <= self.gc <= 1.0):
            raise ValueError(f"gc must be between 0.0 and 1.0, got {self.gc}")

    @staticmethod
    @njit(parallel=True, cache=True, nogil=True)
    def _generate_dna_kernel(
        offsets: npt.NDArray[np.int32],
        lengths: npt.NDArray[np.int32],
        gc: float,
        seed: int,
    ) -> npt.NDArray[np.uint8]:
        n_seqs = len(lengths)
        total_len = int(offsets[n_seqs - 1]) + int(lengths[n_seqs - 1]) if n_seqs > 0 else 0
        out = np.empty(total_len, dtype=np.uint8)
        if total_len == 0:
            return out

        thresh_a = (1.0 - gc) * 0.5
        thresh_c = 0.5
        thresh_g = 0.5 + gc * 0.5
        inv_53 = 1.0 / 9007199254740992.0
        base_seed = np.uint64(seed)

        for idx in prange(n_seqs):
            seq_len = int(lengths[idx])
            start = int(offsets[idx])
            _, state = _splitmix64_next(base_seed ^ np.uint64(idx + 1))
            for j in range(seq_len):
                state, z = _splitmix64_next(state)
                u = float(z >> np.uint64(11)) * inv_53
                if u < thresh_a:
                    out[start + j] = 65  # 'A'
                elif u < thresh_c:
                    out[start + j] = 67  # 'C'
                elif u < thresh_g:
                    out[start + j] = 71  # 'G'
                else:
                    out[start + j] = 84  # 'T'
        return out

    @staticmethod
    def _normalize_lengths(lengths: int | Sequence[int] | npt.NDArray[np.integer]) -> npt.NDArray[np.int32]:
        arr = (
            np.array([int(lengths)], dtype=np.int32)
            if isinstance(lengths, (int, np.integer))
            else np.asarray(lengths, dtype=np.int32).copy()
        )
        if arr.ndim != 1 or np.any(arr < 0):
            raise ValueError("lengths must be a non-negative int or 1D sequence of non-negative ints")
        arr.flags.writeable = False
        return arr

    def generate(
        self,
        lengths: int | Sequence[int] | npt.NDArray[np.integer],
        *,
        ids: Sequence[str | bytes] | npt.NDArray[np.bytes_] | None = None,
        prefix: str | bytes = b"ctg",
    ) -> Sequences:
        r"""Generate a GC-weighted random nucleotide `Sequences` SoA batch."""
        len_arr = self._normalize_lengths(lengths)
        if len(len_arr) == 0:
            return Sequences.empty()
        if ids is None:
            pref_b = prefix.encode("utf-8") if isinstance(prefix, str) else prefix
            id_arr = freeze_bytes_array(
                np.strings.add(pref_b, np.strings.mod(b"_%d", np.arange(len(len_arr), dtype=np.int32)))
            )
        else:
            id_arr = freeze_bytes_array(ids)
        if len(id_arr) != len(len_arr):
            raise ValueError(f"ids length ({len(id_arr)}) must match lengths ({len(len_arr)})")
        offsets = offsets_from_lengths(len_arr)
        offsets.flags.writeable = False
        seqs = self._generate_dna_kernel(offsets, len_arr, float(self.gc), int(self.seed))
        seqs.flags.writeable = False
        return Sequences(ids=id_arr, seqs=seqs, offsets=offsets, lengths=len_arr)


@dataclass(frozen=True, slots=True)
class InjectedGenome:
    r"""Immutable record pairing a synthetic `GenomeAssembly` with exact locus ground-truth coordinates."""

    assembly: GenomeAssembly
    database_keyword: str
    locus_idx: int
    locus_name: str
    strand: int
    expected_phenotype: str
    contig_idx: int
    locus_start: int
    locus_end: int
    gc: float


@dataclass(frozen=True, slots=True)
class LocusInjector:
    r"""Selects reference loci from a `Database` and splices them into full-size bacterial genomes.

    Attributes:
        gc (float | None): Target background GC fraction, or `None` to sample uniformly from
            `[gc_min, gc_max]`. Defaults to `0.5`.
        gc_min (float): Lower bound when sampling random GC (`gc=None`). Defaults to `0.25`.
        gc_max (float): Upper bound when sampling random GC (`gc=None`). Defaults to `0.75`.
        genome_size (int): Target chromosome size in base pairs. Defaults to `5_000_000` (`5 Mbp`).
        min_flank (int): Minimum flanking sequence preserved on both sides of the spliced locus.
            Defaults to `2_000`.
        plasmid_lengths (tuple[int, ...]): Optional unlinked plasmid contig lengths. Defaults to `()`.
        seed (int): Deterministic PRNG seed. Defaults to `42`.
    """

    gc: float | None = 0.5
    gc_min: float = 0.25
    gc_max: float = 0.75
    genome_size: int = 5_000_000
    min_flank: int = 2_000
    plasmid_lengths: tuple[int, ...] = ()
    seed: int = 42

    def __post_init__(self) -> None:
        r"""Validate GC and genome size bounds."""
        if self.gc is not None and not (0.0 <= self.gc <= 1.0):
            raise ValueError(f"gc must be in [0.0, 1.0] or None, got {self.gc}")
        if not (0.0 <= self.gc_min <= self.gc_max <= 1.0):
            raise ValueError(f"Invalid GC sampling range [{self.gc_min}, {self.gc_max}]")
        if self.genome_size < 0 or self.min_flank < 0:
            raise ValueError("genome_size and min_flank must be non-negative")

    @staticmethod
    def valid_locus_indices(db: Database) -> npt.NDArray[np.int32]:
        r"""Return read-only 0-based indices of all non-`Extra genes` loci in `db`."""
        valid = np.flatnonzero(db.expected_genes_per_locus() > 0).astype(np.int32)
        valid.flags.writeable = False
        return valid

    @classmethod
    def sample_loci(
        cls,
        db: Database,
        n: int | None = None,
        *,
        seed: int | None = None,
    ) -> npt.NDArray[np.int32]:
        r"""Return all valid locus indices (`n=None`), a seeded random sample, or a stratified sample."""
        valid = cls.valid_locus_indices(db)
        if n is None or n >= len(valid):
            return valid
        k = max(1, n)
        if seed is not None:
            rng = np.random.default_rng(seed)
            sampled = np.sort(rng.choice(valid, size=k, replace=False)).astype(np.int32)
        else:
            picks = np.linspace(0, len(valid) - 1, num=k, dtype=np.int32)
            sampled = valid[np.unique(picks)].copy()
        sampled.flags.writeable = False
        return sampled

    def inject(
        self,
        db: Database,
        locus: int | str | bytes | None = None,
        *,
        strand: int | None = None,
        genome_id: str | None = None,
    ) -> InjectedGenome:
        r"""Select `locus` (randomly when `None`) and splice it at a random offset in a chromosome."""
        rng = np.random.default_rng(self.seed)
        if locus is None:
            valid = self.valid_locus_indices(db)
            locus_idx = int(rng.choice(valid))
        elif isinstance(locus, (str, bytes)):
            locus_idx = db.locus_index(locus)
        else:
            locus_idx = int(locus)

        chosen_strand = int(rng.choice([-1, 1])) if strand is None else (1 if strand >= 0 else -1)
        chosen_gc = float(rng.uniform(self.gc_min, self.gc_max)) if self.gc is None else float(self.gc)

        locus_rec = db.loci[locus_idx]
        locus_seq = BacterialTranslationTable._COMP_MAP[locus_rec.seq[::-1]] if chosen_strand < 0 else locus_rec.seq
        locus_len = len(locus_seq)
        bg_total = max(2 * self.min_flank, self.genome_size - locus_len)
        if bg_total == 2 * self.min_flank:
            left_len = self.min_flank
        else:
            left_len = int(rng.integers(self.min_flank, bg_total - self.min_flank + 1))
        right_len = bg_total - left_len

        contig_lengths = (left_len, right_len, *self.plasmid_lengths)
        bg_gen = SequenceGenerator(gc=chosen_gc, seed=int(rng.integers(1, 2**31 - 1)))
        bg_batch = bg_gen.generate(contig_lengths, prefix=b"bg")

        chr_seq = np.concatenate((bg_batch[0].seq, locus_seq, bg_batch[1].seq))
        chr_seq.flags.writeable = False
        records: list[SeqRecord] = [
            SeqRecord(id=b"chr_0", seq=chr_seq),
        ]
        for i, pl_len in enumerate(self.plasmid_lengths):
            if pl_len > 0:
                records.append(SeqRecord(id=f"plasmid_{i}".encode("ascii"), seq=bg_batch[2 + i].seq))

        locus_name = locus_rec.id.decode("utf-8")
        asm_id = (genome_id or f"sim_{db.metadata.keyword}_{locus_name}").encode("utf-8")
        assembly = GenomeAssembly(id=asm_id, contigs=Sequences.from_records(records))
        return InjectedGenome(
            assembly=assembly,
            database_keyword=db.metadata.keyword,
            locus_idx=locus_idx,
            locus_name=locus_name,
            strand=chosen_strand,
            expected_phenotype=db.serotypes[locus_idx].decode("utf-8"),
            contig_idx=0,
            locus_start=left_len,
            locus_end=left_len + locus_len,
            gc=chosen_gc,
        )


@dataclass(frozen=True, slots=True, eq=False)
class MaskedSerotyper(Serotyper):
    r"""`Serotyper` subclass that applies locus alignment masks for Leave-One-Locus-Out validation."""

    @classmethod
    def ensure(cls, serotyper: Serotyper) -> MaskedSerotyper:
        r"""Return `serotyper` if already a `MaskedSerotyper`, else wrap its fields in $O(1)$."""
        if isinstance(serotyper, cls):
            return serotyper
        return cls(**{f.name: getattr(serotyper, f.name) for f in fields(Serotyper) if f.init})

    def resolve_exclude_mask(self, exclude_loci: LocusFilter | None) -> npt.NDArray[np.bool_]:
        r"""Normalize an optional locus exclusion filter into a read-only 1D boolean mask over `db.loci`."""
        n_loci = len(self.db.loci)
        mask = np.zeros(n_loci, dtype=bool)
        if exclude_loci is not None:
            if isinstance(exclude_loci, np.ndarray):
                if exclude_loci.dtype != bool or exclude_loci.shape != (n_loci,):
                    raise ValueError(f"Boolean exclude_loci mask must have dtype=bool and shape ({n_loci},)")
                mask = exclude_loci.copy()
            else:
                items: Sequence[int | str]
                if isinstance(exclude_loci, str):
                    items = (exclude_loci,)
                elif isinstance(exclude_loci, (int, np.integer)):
                    items = (int(exclude_loci),)
                else:
                    items = exclude_loci

                for item in items:
                    if isinstance(item, str):
                        try:
                            mask[self.db.locus_index(item)] = True
                        except ValueError as exc:
                            raise KeyError(str(exc)) from exc
                    else:
                        idx = int(item)
                        if idx < 0 or idx >= n_loci:
                            raise IndexError(f"Locus index {idx} out of range for {n_loci} loci")
                        mask[idx] = True
        mask.flags.writeable = False
        return mask

    def score_masked(
        self,
        genome: GenomeAssembly,
        gene_alns: Alignments,
        *,
        exclude_loci: LocusFilter | None = None,
    ) -> SerotypingResult | None:
        r"""Filter `gene_alns` and score candidate loci with `exclude_loci` masked out."""
        exclude_mask = self.resolve_exclude_mask(exclude_loci)
        if not bool(np.any(exclude_mask)):
            return self.score_and_reconstruct(genome, gene_alns)

        if len(gene_alns) > 0:
            raw_q_indices = gene_alns.q_name_ids
            keep_alns = (~exclude_mask[self.db.gene_locus_indices[raw_q_indices]]) | self.db.extra_genes[raw_q_indices]
            gene_alns = gene_alns[keep_alns]

        return self.score_and_reconstruct(genome, gene_alns, exclude_locus_mask=exclude_mask)

    def __call__(
        self,
        genome: GenomeAssembly | str | Path,
        *,
        exclude_loci: LocusFilter | None = None,
    ) -> SerotypingResult | None:
        r"""Align `genome` once and score with optional `exclude_loci` mask."""
        genome_obj = GenomeAssembly.ensure(genome)
        return self.score_masked(genome_obj, self.align_genes(genome_obj), exclude_loci=exclude_loci)


@dataclass(frozen=True, slots=True)
class LoloFoldResult:
    r"""Immutable result of single-pass positive self-typing and Leave-One-Locus-Out evaluation."""

    locus_idx: int
    locus_name: str
    self_result: SerotypingResult
    lolo_result: SerotypingResult | None


@dataclass(frozen=True, slots=True)
class LocusCrossValidator:
    r"""Single-pass self-consistency and Leave-One-Locus-Out (LOLO) cross-validator.

    Reuses a single `Database` and `MaskedSerotyper` instance across all evaluated loci and executes
    `align_genes` once per locus to evaluate both:
        1. Unmasked positive self-typing (`exclude_loci=None`): always hard-asserts that each locus
           calls itself at `100%` completeness as `Typeable` with zero `-`, `?`, or `*` problems
           (`+` intergenic hits are permitted).
        2. Masked Leave-One-Locus-Out (`exclude_loci=locus_idx`): flags both allelic duplicates and
           truncation-variant (`!`) locus pairs where holding one locus out yields a `Typeable`
           runner-up at `100%` completeness with all expected inside genes `>= db.metadata.id_threshold`,
           unless declared in `[lolo_allowlist]`. Emits `UserWarning` by default or raises
           `AssertionError` when `strict=True`.
    """

    _DISQUALIFYING_PROBLEMS: ClassVar[SerotypingProblem] = (
        SerotypingProblem.MISSING_GENES | SerotypingProblem.FRAGMENTED | SerotypingProblem.NOVEL_GENES
    )

    allowlist: tuple[tuple[str, tuple[str, ...]], ...] = ()
    strict: bool = False
    genome_size: int = 25_000
    min_flank: int = 2_000
    gc: float = 0.5
    seed: int = 42

    def is_allowed_cross_hit(self, held_out_locus: str, runner_up_locus: str) -> bool:
        r"""Check whether `(held_out_locus, runner_up_locus)` matches any wildcard rule in `allowlist`."""
        for query_pat, target_pats in self.allowlist:
            if fnmatchcase(held_out_locus, query_pat):
                if any(fnmatchcase(runner_up_locus, t_pat) for t_pat in target_pats):
                    return True
        return False

    @classmethod
    def is_deemed_identical(cls, result: SerotypingResult, id_threshold: float) -> bool:
        r"""Return `True` if `result` is typeable at 100% completeness with all expected inside genes >= `id_threshold`.

        Permits `+` (`UNEXPECTED_GENES`) and `!` (`TRUNCATED_GENES`) so both exact allelic twins and
        truncation-variant (`!`) locus pairs are flagged during Leave-One-Locus-Out evaluation.
        """
        if not result.typeable or result.best_locus_completeness < 1.0:
            return False
        if (result.problems & cls._DISQUALIFYING_PROBLEMS) != SerotypingProblem.NONE:
            return False
        in_exp = result.gene_hits.is_inside & result.gene_hits.is_expected
        if not bool(np.any(in_exp)):
            return False
        return bool(np.all(result.protein_identities[in_exp] >= id_threshold))

    def _report_curation_issue(self, msg: str) -> None:
        r"""Raise `AssertionError` when `self.strict` is set, otherwise emit a `UserWarning`."""
        if self.strict:
            raise AssertionError(msg)
        warnings.warn(msg, UserWarning, stacklevel=3)

    def evaluate_locus(
        self,
        db: Database,
        serotyper: Serotyper,
        locus_idx: int,
    ) -> LoloFoldResult:
        r"""Run one `align_genes` pass on `locus_idx` and compute both self-typing and LOLO calls."""
        masked = MaskedSerotyper.ensure(serotyper)
        injected = LocusInjector(
            gc=self.gc,
            genome_size=self.genome_size,
            min_flank=self.min_flank,
            seed=self.seed + locus_idx,
        ).inject(db, locus=locus_idx, strand=1)

        gene_alns = masked.align_genes(injected.assembly)
        self_res = masked.score_and_reconstruct(injected.assembly, gene_alns)
        assert self_res is not None, f"Self-typing returned None for {injected.locus_name}"
        lolo_res = masked.score_masked(injected.assembly, gene_alns, exclude_loci=locus_idx)
        return LoloFoldResult(
            locus_idx=locus_idx,
            locus_name=injected.locus_name,
            self_result=self_res,
            lolo_result=lolo_res,
        )

    def verify_fold(self, fold: LoloFoldResult, *, id_threshold: float) -> None:
        r"""Assert positive self-typing and check held-out locus for allelic or truncation-variant (`!`) overlap."""
        sr = fold.self_result
        fold_b = fold.locus_name.encode("utf-8")
        assert sr.best_locus_name == fold_b, (
            f"Self-typing locus mismatch for {fold.locus_name}: got {sr.best_locus_name.decode('utf-8')}"
        )
        assert sr.best_locus_completeness == 1.0, (
            f"Self-typing completeness < 100% for {fold.locus_name}: {sr.best_locus_completeness:.2%}"
        )
        assert sr.typeable is True, (
            f"Self-typing failed typeability for {fold.locus_name} "
            f"(problems={sr.problems.to_symbols(len(sr.locus_pieces)).decode()!r})"
        )
        disq = sr.problems & self._DISQUALIFYING_PROBLEMS
        assert disq == SerotypingProblem.NONE, (
            f"Unexpected structural self-typing problems on {fold.locus_name}: {disq!r}"
        )

        sr_in_exp = sr.gene_hits.is_inside & sr.gene_hits.is_expected
        sr_trunc_mask = sr_in_exp & (sr.gene_states == GeneState.TRUNCATED)
        if bool(np.any(sr_trunc_mask)):
            sr_trunc_genes = [g.decode("utf-8") for g in sr.gene_hits.gene_ids[sr_trunc_mask].tolist()]
            self._report_curation_issue(
                f"Reference locus {fold.locus_name!r} has truncated ('!') expected CDS(s) on self-typing: "
                f"{sr_trunc_genes}"
            )

        lr = fold.lolo_result
        if lr is None:
            return
        runner_up_str = lr.best_locus_name.decode("utf-8")
        assert lr.best_locus_name != fold_b, (
            f"LOLO exclusion failed: held-out locus {fold.locus_name} was still selected!"
        )
        if self.is_deemed_identical(lr, id_threshold) and not self.is_allowed_cross_hit(fold.locus_name, runner_up_str):
            lr_in_exp = lr.gene_hits.is_inside & lr.gene_hits.is_expected
            min_aa_id = float(np.min(lr.protein_identities[lr_in_exp]))
            lr_trunc_mask = lr_in_exp & (lr.gene_states == GeneState.TRUNCATED)
            if bool(np.any(lr_trunc_mask)):
                trunc_genes = [g.decode("utf-8") for g in lr.gene_hits.gene_ids[lr_trunc_mask].tolist()]
                self._report_curation_issue(
                    f"LOLO truncation-variant ('!') locus pair when holding out {fold.locus_name!r}: "
                    f"runner-up {runner_up_str!r} called at 100% completeness with truncated expected gene(s) "
                    f"{trunc_genes} and all expected genes >= id_threshold ({id_threshold:.2f}%, "
                    f"min_gene_aa_id={min_aa_id:.2f}%, mean_aa_id={lr.percent_identity:.2f}%, "
                    f"phenotype={lr.phenotype.decode('utf-8')!r}). Model truncation variants via "
                    f"[phenotype_logic] inactive_genes or add to [lolo_allowlist]."
                )
            else:
                prob_sym = lr.problems.to_symbols(len(lr.locus_pieces)).decode("utf-8")
                prob_desc = f"problems={prob_sym!r}" if prob_sym else "zero problems"
                self._report_curation_issue(
                    f"LOLO indistinguishable locus pair when holding out {fold.locus_name!r}: "
                    f"runner-up {runner_up_str!r} called with {prob_desc} and all expected genes >= "
                    f"id_threshold ({id_threshold:.2f}%, min_gene_aa_id={min_aa_id:.2f}%, "
                    f"mean_aa_id={lr.percent_identity:.2f}%, phenotype={lr.phenotype.decode('utf-8')!r}). "
                    f"If {fold.locus_name!r} and {runner_up_str!r} are intentional allelic sub-loci, "
                    f"add them to [lolo_allowlist]."
                )

    def validate(
        self,
        db: Database,
        serotyper: Serotyper | None = None,
        *,
        locus_indices: Sequence[int] | npt.NDArray[np.integer] | None = None,
    ) -> tuple[LoloFoldResult, ...]:
        r"""Run and verify single-pass self-typing + LOLO across `locus_indices` (all valid loci if `None`)."""
        engine = serotyper if serotyper is not None else Serotyper(db)
        indices = LocusInjector.valid_locus_indices(db) if locus_indices is None else locus_indices
        threshold = float(db.metadata.id_threshold)
        results: list[LoloFoldResult] = []
        errors: list[str] = []
        for idx in indices:
            fold = self.evaluate_locus(db, engine, int(idx))
            results.append(fold)
            try:
                self.verify_fold(fold, id_threshold=threshold)
            except AssertionError as exc:
                errors.append(str(exc))
        if errors:
            raise AssertionError(
                f"{len(errors)} validation failure(s) in database {db.metadata.keyword!r}:\n  - "
                + "\n  - ".join(errors)
            )
        return tuple(results)
