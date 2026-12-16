# Changelog

All notable changes to **Kaptive** from `v3.2.0` onwards are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

---

## [3.4.0] - 2026-12-15

### Added
- **Two-Stage Locus Scoring & Full-Length Alignment:** Restored Kaptive 3.0's two-stage serotyping workflow—scanning unique reference genes first to shortlist the top `3` candidate loci, then aligning full-length reference locus sequences to pick the best match and reconstruct locus pieces across contigs.
- **Completeness-Gated Stage-2 Locus Ranking:** When at least one shortlisted candidate locus is `>= 75%` complete, Stage-2 full-locus alignment scores are weighted by expected-gene completeness so closely related "super-loci" carrying extra genes cannot outscore a complete locus; below `75%` completeness, raw full-locus alignment scores are compared directly so shorter loci do not win by accident in heavily fragmented assemblies.
- **Phenotype Suffix Rules (`as_suffix`):** Added support for `as_suffix = true` in database `.toml` `[phenotype_logic]` rules, allowing additive labels to be appended onto the predicted phenotype in priority order.
- **Automatic Database Cache Rebuilds (`SCHEMA_VERSION = 4`):** Local compiled database caches now track their format version and automatically rebuild when Kaptive's internal database structure changes, alongside in-memory `.gbk`/`.toml` compilation (`Database.from_bytes`).
- **Automated Database Validation & Curator `tests/test.tsv` Suites:** Added single-pass self-typing and Leave-One-Locus-Out (LOLO) cross-validation (with `[lolo_allowlist]` support for intentional sister sub-loci), plus full 22-column `KaptiveRow` regression testing via `tests/test.tsv` (with an optional `Notes` column and automatic NCBI assembly caching).

### Changed
- **Faster Internals & Two-Phase Alignment:** Streamlined sequence, alignment, database, and plotting internals around compact NumPy byte arrays and cached per-assembly `rammappy` indexes—running full base-level alignment only on shortlisted Stage-2 loci and candidate genes, and speeding up FASTA export, protein alignment, and interactive Plotly locus plots.
- **Kaptive 3.0 Output & Phenotype Parity:**
  - Unknown locus phenotypes once again include the best-matching locus in parentheses (e.g. `unknown (KL125)`).
  - Raised the default protein truncation cutoff from `90%` to `95%` (`Serotyper.truncation_threshold = 0.95`).
  - `[phenotype_logic]` `inactive_genes` rules now trigger strictly on observed `Truncated` expected genes (never on missing `-` or low-identity `*` genes), `extra_genes` remain active whenever non-truncated, and equal-priority replacement rules prefer the more specific rule matching more `extra_genes`.
  - `Problems` once again reports the piece count directly after `?` for fragmented loci (e.g. `?3`) with `-` ordered before `+`, `Length discrepancy` includes the ` bp` suffix, and `,below_id_threshold` is reported alongside `,partial` or `,truncated` in gene-detail columns whenever a hit falls below `id_threshold`.
  - Overall locus `Coverage` is computed across expected-gene coding spans inside the locus (so inserted IS elements do not distort coverage), and `Expected genes in/outside locus` always use the reference locus's total expected gene count as the denominator.
- **Upgraded `rammappy>=0.3.0`:** Updated minimum `rammappy` requirement to `>=0.3.0`, handling compressed FASTA assemblies directly without extra compression dependencies.

### Removed
- Removed unused legacy helpers, sketch indexes, and synthetic assembly-shredding test code to keep the codebase lean and easy to maintain.

### Fixed
- **`kaptive convert` Standard Input Streaming:** Fixed reading JSONL results from `stdin` (or `"-"`) so piping `kaptive type ... -j - | kaptive convert ...` works without requiring a file path.
- **Operon-Safe Gene Overlap Handling:** Allowed distinct expected genes of the winning locus to overlap by up to `50%` (preserving natural adjacent gene overlaps in polysaccharide operons) while keeping a strict `10%` cutoff on duplicate, extra, and unexpected gene hits.
- **Unnamed GenBank `CDS` Identifiers:** Removed the trailing underscore (`KL1_05_` -> `KL1_05`) when compiling GenBank `CDS` features without a `/gene` qualifier.
- **Cleaner Truncation & Missing-Gene Reporting:** Excluded contig-edge `partial` hits and off-locus unexpected homologs from `Truncated genes, details` and the `!` problem flag, and aligned `Missing expected genes` with Kaptive 3.0.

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
