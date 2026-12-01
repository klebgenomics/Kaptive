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

The [`Serotyper`](../reference/serotyping/core.md#kaptive.serotyping.core.Serotyper) executes a four-phase, two-stage alignment pipeline to analyse a genome assembly and produce an immutable [`SerotypingResult`](../reference/serotyping/models.md#kaptive.serotyping.models.SerotypingResult):

1. **Database-Calibrated Gene Mapping & Stage-1 Shortlisting**: Maps deduplicated reference gene sequences against assembly contigs using `rammappy` (`minimap2` C engine) and ranks candidate loci by length-normalized dynamic programming (DP) score and cubic completeness.
2. **Adaptive Stage-2 Full-Length Locus Alignment & Reconstruction**: Aligns shortlisted full-length reference loci against the cached assembly index to resolve closely related or nested locus variants and reconstruct exact [`LocusPieces`](../reference/serotyping/models.md#kaptive.serotyping.models.LocusPieces) coordinates.
3. **Operon-Safe Gene Culling & Protein Evaluation**: Priority-culls overlapping gene alignments while preserving natural operon overlaps, translates coding intervals (`to_stop=True`), and classifies each hit into a [`GeneState`](../reference/serotyping/models.md#kaptive.serotyping.models.GeneState).
4. **Phenotype & Confidence Evaluation**: Evaluates vectorized Boolean phenotype rules and determines overall locus typeability and [`SerotypingProblem`](../reference/serotyping/models.md#kaptive.serotyping.models.SerotypingProblem) flags.

---

## :lucide-calculator: Locus Scoring & Reconstruction Algorithm

### 1. Database-Calibrated Seeding & Gene Mapping

Before mapping, [`Database.optimal_seeding_params`](../reference/db/core.md#kaptive.db.core.Database.optimal_seeding_params) derives minimizer seeding and 3-anchor chaining parameters $(k, w, \text{min\_cnt}=3, \text{min\_chain\_score}=3k - 5)$ over $(k, w) \in \{15, 14\} \times \{10, \dots, 6\}$ directly from the database's 1st-percentile expected gene length ($L_{p01}$) and amino acid identity threshold ($\theta_{\text{aa}}$). Accounting for synonymous 3rd-codon divergence ($\theta_{\text{nt}} = \max(0.75,\; 1 - 1.25(1 - \theta_{\text{aa}}))$), Kaptive selects the lowest-cost $(k, w)$ pair satisfying expected conserved minimizer count:

$$\mu(k, w) = \max(0,\; L_{p01} - k + 1) \cdot \frac{2}{w + 1} \cdot \theta_{\text{nt}}^k \ge 4.5$$

Byte-identical gene alleles shared across multiple reference loci are deduplicated once when constructing the [`Serotyper`](../reference/serotyping/core.md#kaptive.serotyping.core.Serotyper), mapped in a single batch against the `(k, w)`-cached `rammappy.Index` on [`GenomeAssembly`](../reference/core/genome.md#kaptive.core.genome.GenomeAssembly), and expanded zero-copy back to global database gene indices.

For each alignment, Kaptive records:

* **Alignment Score ($S_{\text{DP}}$):** The affine-gap Smith–Waterman/Gotoh dynamic programming score (`AS`).
* **Gene Coverage ($Cov_{\text{gene}}$):** The aligned query span divided by the reference gene length $L_g$.

$$Cov_{\text{gene}} = \frac{q_{\text{end}} - q_{\text{start}}}{L_g}$$

### 2. Stage-1 Gene Selection & Adaptive Shortlisting

To evaluate all loci rapidly in Stage 1, Kaptive identifies the primary hit for each reference gene:

1. **Coverage Filter:** Alignments with $Cov_{\text{gene}} < 0.20$ (`min_gene_coverage`) are excluded from candidate scoring.
2. **Primary Hit Selection:** Remaining alignments for each gene are ranked by **$S_{\text{DP}}$** (tie-broken by **$Cov_{\text{gene}}$**), and the top hit is selected.
3. **Length-Normalized Core Score & Completeness Penalty:** For each non-extra locus, Kaptive sums the length-normalized DP score across matched *expected* genes and weights by the cube of expected-gene completeness $C_1$:

$$S_{\text{core}} = \sum_{g \in \text{expected}} \frac{\max(0,\; S_{\text{DP}}(g))}{L_g}, \qquad C_1 = \frac{\text{Count}_{\text{matched}}}{\text{Count}_{\text{expected}}}, \qquad \text{Score}_{\text{stage1}} = S_{\text{core}} \times C_1^3$$

!!! tip
    Normalizing $S_{\text{DP}}(g)$ by $L_g$ places long conserved genes (e.g. `wzc`) and short serotype-defining genes (e.g. `wzb`, `gtr`) on an equal per-gene scale while still penalizing divergent homologs, and multiplying by $C_1^3$ strongly penalizes incomplete matches.

All non-extra loci within **$\ge 80\%$ of the maximum $\text{Score}_{\text{stage1}}$** (sorted descending and capped at `8` candidates) are shortlisted for Stage-2 full-length locus alignment.

### 3. Stage-2 Full-Length Locus Alignment & `LocusPieces` Reconstruction

Shortlisted full-length reference locus sequences are aligned (`do_cigar=True`) against the **same cached `rammappy.Index`** on the target assembly. For each candidate locus:

1. **Overlap Culling:** Full-locus alignments are greedily culled at `10%` maximum overlap in both target contig coordinates and query locus coordinates, preventing multi-copy insertion sequences (IS) or duplicated flanks from double-counting DP score.
2. **Co-Linear Contig Merging:** Alignments on the same contig and strand within `db.max_locus_length` are merged into contiguous candidate pieces (bridging intra-locus IS insertions or novel central gene blocks on intact contigs).
3. **Expected-Gene Anchoring:** Merged pieces must physically overlap at least one primary expected gene hit of that candidate locus, preventing unlinked off-locus paralog fragments on separate contigs from inflating the score or creating spurious `?` fragmentation flags.

The candidate maximizing the sum of $S_{\text{DP}}$ across its retained pieces is selected as the **Best match locus** (`best_locus_score`), and its pieces (ordered $5' \to 3'$ along the reference locus) define the reconstructed [`LocusPieces`](../reference/serotyping/models.md#kaptive.serotyping.models.LocusPieces). If extreme sequence divergence yields zero full-locus alignments, Kaptive falls back to clustering primary expected gene intervals within `db.max_locus_length`.

### 4. Operon-Safe Gene Overlap Culling

Once the winning locus and [`LocusPieces`](../reference/serotyping/models.md#kaptive.serotyping.models.LocusPieces) boundaries are established, Kaptive resolves the final set of [`GeneHits`](../reference/serotyping/models.md#kaptive.serotyping.models.GeneHits):

1. Internal micro-alignments with $Cov_{\text{gene}} < 0.20$ that do not collide with a contig edge (`~is_partial`) are discarded, while contig-edge partial fragments of any length are retained.
2. Duplicate alignments of the *same* expected gene are culled at `10%` target overlap, whereas distinct expected genes of the winning locus are culled at `50%` overlap—preserving natural `10%–48%` adjacent coding overlaps common in bacterial polysaccharide operons.
3. Unexpected (other-locus) and extra gene alignments are culled at `10%` overlap internally and against all retained expected gene hits.

Final locus completeness is then computed strictly from expected genes overlapping the reconstructed [`LocusPieces`](../reference/serotyping/models.md#kaptive.serotyping.models.LocusPieces):

$$C = \frac{\text{Count}_{\text{found\_inside}}}{\text{Count}_{\text{expected}}}$$

---

## :lucide-flask-conical: Phenotype Evaluation Logic

While predicting the "best match locus" relies on quantitative alignment and completeness metrics, predicting the expressed surface antigen phenotype uses qualitative biological rules in the **Phenotype Evaluation Phase**.

Two isolates may share the same locus backbone (e.g., `KL1`), while specific gene truncations, frameshifts, or mobile-element-encoded transferases modify or abolish expression. Kaptive evaluates these rules using a vectorized Boolean rule engine.

### 1. Determining Gene States

Each retained gene hit is extracted from its assembly contig, translated in the alignment reading frame (`(-q_start) % 3`) up to the first stop codon (`to_stop=True`), and aligned against its reference amino acid translation via [`PairwiseAligner`](../reference/core/pairwise.md#kaptive.core.pairwise.PairwiseAligner). Each hit is assigned a mutually exclusive [`GeneState`](../reference/serotyping/models.md#kaptive.serotyping.models.GeneState):

* **NORMAL**: Intact protein coverage ($\ge 90\%$) with amino acid identity at or above the database `id_threshold`.
* **PARTIAL**: Alignment projects across a contig boundary (within `partial_edge_tolerance`); treated as potentially functional rather than truncated.
* **TRUNCATED**: Non-partial hit whose translated length before the first stop codon covers $< 90\%$ of the reference protein length, indicating a premature stop codon, frameshift, or internal deletion.
* **NOVEL**: Non-truncated hit whose amino acid identity falls below `id_threshold`. Outside-locus hits below `id_threshold` are discarded as spurious homologies.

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
