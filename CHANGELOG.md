# Changelog

All notable changes to **Kaptive** from `v3.2.0` onwards are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

---

## [3.4.0] - 2026-12-02

### Added
- **Adaptive Two-Stage Full-Length Locus Alignment & Reconstruction:** Restored Stage-2 full-length reference locus alignment in `Serotyper`, shortlisting all non-extra loci within `>= 80%` of the top Stage-1 gene score (capped at `8` candidates) and reconstructing `LocusPieces` directly from overlap-culled, same-contig/same-strand merged (`<= db.max_locus_length`), expected-gene-anchored locus alignments (with a gene-interval fallback at extreme sequence divergence).
- **Per-Database Mathematical Seeding Calibration:** Added `Database.optimal_seeding_params()` to derive `(k, w, min_cnt=3, min_chain_score=3*k-5)` over `k in {15, 14}` and `w in {10..6}` from each database's 1st-percentile expected gene length and `id_threshold`, paired with thread-safe `(k, w)`-keyed `rammappy.Index` caching on `GenomeAssembly`.
- **Lossless Unique-Gene CSR Deduplication:** Precomputed collision-verified CSR unique-gene indices (`uniq_gene_indices`, `uniq_gene_offsets`, `uniq_flat_gene_ids`) and stop-truncated reference protein lengths (`ref_prot_lengths`) at GenBank compilation time, exposing zero-copy PEP 3118 `memoryview` query slices in `Serotyper` and expanding `rammappy` `MappingBatch` hits back to global `Database.genes` indices via vectorized array indexing.
- **Database Binary Schema Versioning (`SCHEMA_VERSION = 3`) & In-Memory Compilation:** Added `StaleDatabaseError`, `Database.schema_version` checks, and `Database.from_bytes` in-memory `.gbk`/`.toml` compilation, with streamed `pickle` file-handle I/O and automatic stale-cache recompilation in `DatabaseManager.get` and `DatabaseManager.update`.
- **Phenotype Suffix Rules (`as_suffix`):** Wired `as_suffix = true` in TOML `[phenotype_logic]` definitions through `Database._parse_phenotype`, enabling priority-sorted phenotype suffixes alongside base or replacement serotype calls.
- **Invariant Expected-Gene Denominators:** Added `SerotypingResult.expected_gene_count` so `Expected genes in locus` and `Expected genes outside locus` in `KaptiveRow` always report a consistent reference denominator regardless of gene duplications or missing genes.
- **3-Stage Database Validation & Property Testing Suite:** Added `Stage1DegradationValidator` (5 Mbp chromosome GC, fragmentation, dropout, and divergence ladders), `LocusCrossValidator` (single-pass positive self-typing and Leave-One-Locus-Out cross-validation with `[lolo_allowlist]`), `CuratedTestLoader` / `NcbiGenomeCache` for decentralized `test.tsv` regression suites, and Hypothesis property tests.

### Changed
- **Zero-Copy Binary SoA Models & Frozen-Slotted Engine Structs:** Refactored `SeqRecord`, `Sequences` (with zero-copy contiguous slicing and single-buffer parallel Numba `to_fasta()` formatting), `Cigars` (zero-copy slicing and C-level array gathering), `Alignments` (optional `cs`/`md` `np.bytes_ | None`, `read_tags=False` batch construction, and O(1) dictionary-identity `concat`), `PairwiseAligner.align_indexed` (zero-copy indexed protein alignment), `GenomeAssembly` (`id: bytes`, direct PEP 3118 `Record` buffer loading, and lazy `id_map`), `Database`, `GeneHits` (upfront stop-truncated protein coverage and dynamic non-truncating `np.bytes_` serialization), `LocusPieces.arrange_intervals` (shared 1D layout across single-locus and comparative plotting), `SerotypingResult`, `LocusData`, `LocusComparisons`, `KaptiveRow`/`Pha4geRow`, `Plotly` binary `bdata` typed-array traces, and stateless engine/plotter structs (`Serotyper`, `LocusComparator`, `BasePlotter`, `SerotypingResultPlotter`, `LocusComparisonPlotter`) to pure `bytes`, `np.bytes_`, `np.ndarray` views, and `@dataclass(frozen=True, slots=True)` declarations.
- **Length-Normalized DP Stage-1 Gene Scoring:** Updated Stage-1 candidate locus scoring to sum length-normalized dynamic programming scores (`max(0, score) / q_length`) weighted by `completeness^3`, preventing divergent cross-locus homologs or single long core genes from skewing candidate shortlisting.
- **Published `rammappy>=0.3.0` Dependency:** Upgraded minimum `rammappy` requirement to `>=0.3.0` from PyPI.

### Removed
- Removed unused `kaptive.core`, `kaptive.db`, and `kaptive.serotyping` primitives and dead `@njit` kernels (`FastaReader`, `FracMinHashIndex`, `BaseKmerIndex`, `Sequences.internal_stops`, `BacterialTranslationTable.translate`, `Cigars.swap_sides`, `Alignments.swap_sides`, `Alignments.from_mapping_iterators`, `parse_cigar_string`, `Intervals.original_indices`, `Intervals.cluster_sequential`, `Database.loci_sketches`, `DatabaseManager.uninstall`, `ReportRow.read_tsv`, `Serotyper.scoring_metric`, and duplicate raw dictionary fields on `DatabaseMetadata`).

### Fixed
- **`kaptive convert` Standard Input Streaming:** Fixed `Cli.open_file` read-mode `stdin` / `"-"` routing and made `kaptive convert`'s positional `jsonl` argument optional (`nargs="?"`, defaulting to `stdin`).
- **Operon-Overlap-Safe Expected Gene Culling:** Updated Stage-2 gene overlap culling to deduplicate same-gene expected hits at `10%` while permitting up to `50%` overlap between distinct expected genes of the winning locus, preserving natural `10%–48%` adjacent CDS overlaps in reference operons (while keeping strict `10%` culling on unexpected and extra hits).
- **Unnamed GenBank CDS Identifiers:** Omitted trailing underscores when compiling GenBank `CDS` features without `/gene` qualifiers in `Database.from_genbank` (formatting as `{locus}_{pos:02d}` instead of `{locus}_{pos:02d}_`).
- **Truncation & Missing-Gene Problem Flags:** Restricted `SerotypingProblem.TRUNCATED_GENES` (`!`) and `Truncated genes, details` to exclude contig-edge `PARTIAL` hits and off-locus unexpected homologs, aligned `missing_expected_genes` with Kaptive 3.0 (`expected \ (inside | valid_outside)`), and restricted `MISSING_GENES` (`-`) strictly to `best_locus_completeness < 1.0`.
- **Sub-Coverage Micro-Alignment Filtering:** Filtered non-partial gene alignments below `min_gene_coverage` (`20%`) prior to locus gene reconstruction while retaining contig-edge partial gene fragments of any length.

---

## [3.3.1] - 2026-08-03

### Added
- Official Docker and Apptainer container build and publishing workflows.

### Fixed
- Fixed UTF-8 handling of Greek characters in serotype/phenotype identifiers (`OL2α`, `OL3γ`, etc.) and container `hatch-vcs` version resolution.

---

## [3.3.0] - 2026-07-31

### Added
- **Decentralized Versioned Databases (`kaptive db`):** Decoupled reference antigen databases from the core package into standalone versioned GitHub repositories managed via `DatabaseManager`, `.toml` metadata/phenotype configuration files, and precompiled `.pkl` caches.
- **Data-Oriented SoA Core & API:** Rebuilt Kaptive around immutable, slotted Structure-of-Arrays (SoA) NumPy containers (`Sequences`, `Intervals`, `Alignments`, `Database`, `Phenotypes`, `GeneHits`, `LocusPieces`, `SerotypingResult`) with Numba-accelerated spatial, k-mer/FracMinHash, translation, and alignment kernels.
- **In-Process Alignment Engine (`rammappy`):** Replaced external `minimap2` CLI subprocess calls and Biopython alignment wrappers with direct in-process `rammappy` and SIMD protein pairwise alignment, making Kaptive 100% `pip`-installable and thread-safe for web APIs (`Kaptive-Web`).
- **Comparative Visualization & Conversion (`kaptive convert`):** Added interactive multi-locus synteny plotting (`Plotly`) and streaming conversion across `TSV`, `JSONL`, `FASTA`, `FFN`, `FAA`, and `PHA4GE` formats.

### Changed
- Migrated documentation to Zensical / Material with full `mkdocstrings` Python API reference coverage and `ty` + `ruff` static verification.

---

## [3.2.2] - 2026-07-16

### Changed
- Migrated documentation build pipeline from Sphinx/RST to Markdown and updated build/CI dependencies (`urllib3`, `idna`, `tj-actions/changed-files`).

---

## [3.2.1] - 2026-03-04

### Removed
- Removed legacy `dna_features_viewer` plotting dependency.

---

## [3.2.0] - 2026-02-23

### Changed
- Updated `kpsc_k` gene annotations and phenotype logic allele names.

### Fixed
- Restored missing documentation cross-reference links in `Outputs.rst`.

[3.4.0]: https://github.com/klebgenomics/Kaptive/compare/v3.3.1...v3.4.0
[3.3.1]: https://github.com/klebgenomics/Kaptive/compare/v3.3.0...v3.3.1
[3.3.0]: https://github.com/klebgenomics/Kaptive/compare/v3.2.2...v3.3.0
[3.2.2]: https://github.com/klebgenomics/Kaptive/compare/v3.2.1...v3.2.2
[3.2.1]: https://github.com/klebgenomics/Kaptive/compare/v3.2.0...v3.2.1
[3.2.0]: https://github.com/klebgenomics/Kaptive/compare/v3.1.0...v3.2.0
