---
title: Method
author: Tom Stanton
comments: true
tags: [serotyping]
icon: lucide/syringe
categories:
  - Serotyping
---

## :lucide-microscope: Serotyping Overview

The [`Serotyper`](../reference/serotyping/core.md#kaptive.serotyping.core.Serotyper) executes a four-phase, two-stage alignment pipeline faithful to **Kaptive 3.0.0** to analyse a genome assembly and produce an immutable [`SerotypingResult`](../reference/serotyping/models.md#kaptive.serotyping.models.SerotypingResult):

1. **Fast Anchor-Chain Gene Mapping & Stage-1 Shortlisting**: Maps deduplicated reference gene sequences against the `(k=15, w=10)` assembly `rammappy` index (`do_cigar=False`) and ranks candidate loci by linear expected-gene completeness and co-linear chaining score.
2. **Stage-2 Full-Length Locus Alignment & Targeted Gene DP**: Aligns the top `n_best` (`3`) full-length candidate loci with `do_cigar=True` (`ksw2` affine-gap DP) to select the winning locus by `argmax(AS)`, runs targeted `do_cigar=True` alignment on surviving candidate genes, and expands [`LocusPieces`](../reference/serotyping/models.md#kaptive.serotyping.models.LocusPieces) boundaries.
3. **Operon-Safe Gene Culling & Protein Evaluation**: Priority-culls overlapping gene alignments while preserving natural operon overlaps, translates coding intervals (`to_stop=True`), and classifies each hit into a [`GeneState`](../reference/serotyping/models.md#kaptive.serotyping.models.GeneState).
4. **Phenotype & Confidence Evaluation**: Evaluates vectorized Boolean phenotype rules and determines overall locus typeability and [`SerotypingProblem`](../reference/serotyping/models.md#kaptive.serotyping.models.SerotypingProblem) flags.

---

## :lucide-calculator: Locus Scoring & Reconstruction Algorithm

### 1. Phase-1 Anchor-Chain Gene Mapping (`do_cigar=False`)

Byte-identical gene alleles shared across multiple reference loci are deduplicated in [`Database`](../reference/db/core.md#kaptive.db.core.Database), mapped in a single fast anchor-chaining pass (`do_cigar=False`, `minimap2` defaults `k=15, w=10, min_cnt=3, min_chain_score=40` unless a custom `preset` is supplied) against the cached `rammappy.Index` on [`GenomeAssembly`](../reference/core/genome.md#kaptive.core.genome.GenomeAssembly), and expanded zero-copy back to global database gene indices.

For each candidate gene chain, Kaptive records:

* **Chaining Score ($S_{\text{chain}}$):** Co-linear 15-mer minimizer anchor chaining score (`s1`).
* **Gene Alignment Block Coverage ($Cov_{\text{gene}}$):** Alignment block length (`blen`) divided by the reference gene length $L_g$:

$$Cov_{\text{gene}} = \frac{\text{blen}}{L_g}$$

### 2. Stage-1 Locus Scoring & Shortlisting

Matching Kaptive 3.0.0 (`score_metric=AS/s1`, `weight_metric=Prop genes`, `min_cov=50%`), Kaptive evaluates all non-extra loci in Stage 1:

1. **Coverage Filter:** Gene chains with $Cov_{\text{gene}} < 0.50$ (`min_gene_coverage`) are excluded from Stage-1 locus scoring.
2. **Primary Hit Selection:** Remaining hits for each reference gene are ranked by `mlen` / $S_{\text{chain}}$, and the single best hit per gene is selected.
3. **Linear Completeness Weighting:** For each non-extra locus, Kaptive sums $S_{\text{chain}}$ across matched *expected* genes and weights linearly by the proportion of expected genes found:

$$S_{\text{locus}} = \sum_{g \in \text{expected}} \max(0,\; S_{\text{chain}}(g)), \qquad C_1 = \frac{\text{Count}_{\text{matched}}}{\text{Count}_{\text{expected}}}, \qquad \text{Score}_{\text{stage1}} = S_{\text{locus}} \times C_1$$

If $\max(\text{Score}_{\text{stage1}}) \le 0$, Kaptive reports that no gene alignments were sufficient for typing and returns `None`. Otherwise, the top `n_best` (`3` by default) non-extra loci are shortlisted for Stage-2 full-length alignment.

### 3. Stage-2 Full-Length Locus Alignment & `LocusPieces` Reconstruction

Shortlisted full-length reference locus sequences are aligned with full base-level affine-gap dynamic programming (`do_cigar=True`) against the **same cached `rammappy.Index`**. For each candidate locus:

1. **Overlap Culling:** Full-locus alignments are greedily culled at `10%` maximum overlap in both target contig coordinates and query locus coordinates, preventing multi-copy insertion sequences (IS) from double-counting DP score.
2. **Co-Linear Contig Merging:** Alignments on the same contig and strand within `db.max_locus_length` are merged into contiguous candidate pieces.
3. **Expected-Gene Anchoring:** Merged pieces must physically overlap at least one expected gene hit of that candidate locus.

The candidate maximizing the sum of Smith–Waterman/Gotoh alignment scores (`AS`) across its retained pieces is selected as the **Best match locus** (`best_locus_score`), and its pieces (ordered $5' \to 3'$ along the reference locus) define the initial [`LocusPieces`](../reference/serotyping/models.md#kaptive.serotyping.models.LocusPieces).

### 4. Phase-2 Targeted Gene Alignment, Outward Piece Expansion & Coverage

Once the winning locus is selected, Kaptive runs `do_cigar=True` base-level alignment strictly on the surviving candidate gene subset (all expected genes of the winning locus, matched extra genes, and non-overlapping other-locus genes):

1. Duplicate alignments of the *same* expected gene are culled at `10%` target overlap, whereas distinct expected genes of the winning locus are culled at `50%` overlap—preserving natural adjacent coding overlaps in bacterial polysaccharide operons.
2. Each matched extra gene retains its single best alignment (`mlen`), and unexpected/extra gene alignments are culled at `10%` overlap internally and against all retained expected gene hits.
3. **Outward Boundary Expansion:** Each [`LocusPieces`](../reference/serotyping/models.md#kaptive.serotyping.models.LocusPieces) interval `[start, end]` expands outward to encompass the full coordinates of any overlapping expected or unexpected in-locus gene hit (`range_overlap > 0`).
4. **Expected-Gene Coding Coverage & Completeness:** Overall locus `Coverage` (`percent_coverage`) is computed as the aligned base-pair sum of expected genes inside the locus divided by the reference expected-gene base-pair sum (preventing intra-locus IS insertions from inflating coverage), and completeness is the fraction of expected genes found inside the locus:

$$\text{Coverage} = \min\!\left(100\%,\; \frac{\sum_{g \in \text{expected\_in}} (t_{\text{end}}(g) - t_{\text{start}}(g))}{\sum_{g \in \text{ref\_expected}} L_g} \times 100\%\right), \qquad C = \frac{\text{Count}_{\text{found\_inside}}}{\text{Count}_{\text{expected}}}$$

---

## :lucide-flask-conical: Phenotype & Confidence Evaluation

### 1. Determining Gene States

Each retained gene hit is extracted from its assembly contig, translated in the alignment reading frame (`(-q_start) % 3`) up to the first stop codon (`to_stop=True`), and aligned against its reference amino acid translation via [`PairwiseAligner`](../reference/core/pairwise.md#kaptive.core.pairwise.PairwiseAligner). Each hit is assigned a mutually exclusive [`GeneState`](../reference/serotyping/models.md#kaptive.serotyping.models.GeneState):

* **NORMAL**: Intact protein coverage ($\ge 90\%$) with amino acid identity at or above the database `id_threshold`.
* **PARTIAL**: Alignment projects across a contig boundary (within `partial_edge_tolerance`); treated as potentially functional rather than truncated.
* **TRUNCATED**: Non-partial hit whose translated length before the first stop codon covers $< 90\%$ of the reference protein length (`!`).
* **NOVEL**: Non-truncated hit whose amino acid identity falls below `id_threshold`. Outside-locus hits below `id_threshold` are discarded as spurious homologies; expected genes inside the locus in `NOVEL` state set the `*` (`NOVEL_GENES`) problem flag (and mark the call `Untypeable` unless `--below-threshold` is enabled).

### 2. Defining "Active" Gene Clusters

A gene cluster (orthologous/functional group) is considered **Active** if at least one corresponding hit is found in a `NORMAL` or `PARTIAL` state:

$$\text{Active}(g) = \begin{cases} \text{True} & \text{if state}(g) \in \{\text{NORMAL}, \text{PARTIAL}\} \\ \text{False} & \text{if state}(g) \in \{\text{TRUNCATED}, \text{NOVEL}, \text{MISSING}\} \end{cases}$$

### 3. The Boolean Rule Engine

Each database phenotype rule $R$ specifies three simultaneous conditions:

1. **Locus Match**: $R$ applies to the selected best-match locus.
2. **Presence Conditions (`extra_genes`)**: Required gene clusters that must be *Active*.
3. **Absence Conditions (`inactive_genes`)**: Applicable expected gene clusters in the locus where at least one must be *Inactive*.

$$\text{Valid}(R) = (\text{Locus} \in R_{\text{loci}}) \wedge \left( \forall g \in R_{\text{extra}},\; \text{Active}(g) \right) \wedge \left( R_{\text{inactive}} = \varnothing \;\vee\; \exists g \in (R_{\text{inactive}} \cap G_{\text{expected}}),\; \neg\text{Active}(g) \right)$$

### 4. Applying the Rules

Every locus defines a default base phenotype (e.g., `KL104` $\rightarrow$ `K104`). Triggered rules modify the base phenotype according to their mode and `priority`:

#### A. Replacement Rules
Overwrite the base phenotype completely (for example, replacing `K30` with `Capsule null` when an essential biosynthesis gene is `TRUNCATED`). When multiple replacement rules match, the highest-priority rule wins.

#### B. Suffix Rules
Append additive modifications to the resolved base phenotype in descending priority order.
