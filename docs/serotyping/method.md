---
title: Method
author: Tom Stanton
comments: true
tags: [serotyping]
icon: lucide/syringe
categories:
  - Serotyping
---

## :lucide-microscope: How Kaptive Finds Your Locus

When you run `kaptive type` (or call [`Serotyper`](../reference/serotyping/core.md#kaptive.serotyping.core.Serotyper) in Python), Kaptive works through four steps—faithful to **Kaptive 3.0**—to turn a genome assembly into a [`SerotypingResult`](../reference/serotyping/models.md#kaptive.serotyping.models.SerotypingResult):

1. **Quick gene scan (Stage 1)**: Quickly scans all unique reference genes from the database against your assembly to see which loci share the most genes with your genome, shortlisting the top `3` candidates.
2. **Full-length locus check (Stage 2)**: Aligns the full nucleotide sequences of those top `3` candidate loci against your assembly to pick the single **Best match locus** and locate the locus pieces on your contigs.
3. **Detailed gene & protein check**: Aligns the relevant genes base-by-base, translates each gene into a protein sequence (stopping at the first stop codon), and checks whether each gene is intact, cut off at a contig edge, truncated, or below the identity threshold.
4. **Phenotype & confidence call**: Applies the database's phenotype rules (checking extra genes and broken essential genes) to predict the **Best match type**, flags any **Problems**, and decides whether the call is **Typeable** or **Untypeable**.

---

## :lucide-calculator: Locus Scoring & Reconstruction

### 1. Stage 1 — Narrowing Down the Candidate Loci

Many surface antigen loci share identical copies of conserved flanking or core genes (such as *galF*, *wza*, *gnd*, or *ugd*). Rather than aligning duplicate sequences over and over, Kaptive aligns each unique gene sequence once against your assembly in a fast first pass using [`rammappy`](https://github.com/tomdstanton/rammappy).

To score each locus in the database:

1. **Ignore tiny partial matches**: Gene alignments covering less than `50%` of the reference gene length are excluded from Stage-1 scoring so small conserved motifs don't add noise.
2. **Keep the best hit per gene**: If a reference gene matches more than one spot in the assembly, Kaptive takes its single strongest hit.
3. **Weight by gene completeness**: For every locus, Kaptive adds up the alignment scores of its matched *expected* genes and multiplies that sum by the fraction of expected genes found:

$$\text{Stage 1 score} = (\text{sum of matched expected gene scores}) \times \frac{\text{expected genes found}}{\text{expected genes in locus}}$$

Why multiply by completeness? A locus can easily rack up a high raw score from shared core genes alone, even if the variable genes in the middle of the locus are completely missing. Scaling by completeness pushes complete (or near-complete) loci to the top.

If no locus scores above zero, Kaptive reports no match. Otherwise, the top `3` loci (`n_best = 3`) move on to Stage 2.

### 2. Stage 2 — Full-Length Locus Alignment & Completeness Gate

Looking at individual genes isn't always enough to separate very closely related loci, or cases where one locus is a longer variant carrying an extra inserted gene cassette. In Stage 2, Kaptive aligns the **full-length nucleotide sequence** of each shortlisted candidate locus against the same assembly index:

1. **Trimming repeated regions**: Overlapping full-locus alignments are trimmed (`10%` max overlap) so multi-copy sequences like insertion sequences (IS elements) aren't counted twice.
2. **Joining pieces on the same contig**: Nearby alignments on the same contig and strand (within the length of the longest locus in the database) are merged into contiguous **locus pieces**.
3. **Checking for expected genes**: Merged pieces are only kept if they physically overlap at least one expected gene hit from that locus.

#### How Kaptive ranks the Stage-2 candidates

For each candidate locus, Kaptive adds up the alignment scores across its retained pieces—and then applies a **75% completeness gate**:

* **When at least one candidate is $\ge 75\%$ complete** (from Stage 1), Kaptive multiplies each candidate's full-locus alignment score by its Stage-1 gene completeness:

$$\text{Stage 2 score} = (\text{full-locus alignment score}) \times \text{Stage 1 completeness}$$

* **When every candidate is $< 75\%$ complete** (for example, a heavily fragmented or partially deleted locus), Kaptive compares the raw full-locus alignment scores directly without multiplying by completeness.

!!! tip "Why gate completeness weighting at 75%?"
    * **Above 75% completeness**, weighting prevents a "super-locus" false positive. For example, if your genome carries a complete `21`-gene locus (`21/21`) and the database also contains a closely related `23`-gene locus that shares those `21` genes plus two extra genes (`21/23`), minor sequence variation could otherwise let the `23`-gene locus edge ahead in raw alignment score even though two of its genes are missing.
    * **Below 75% completeness**, only a few conserved genes may remain in the assembly. A shorter reference locus naturally gets a higher *fraction* of genes found (e.g. `4/10` beats `4/20`) without actually being a better match. Using the raw alignment score below `75%` stops short loci from winning by accident.

The highest-scoring candidate becomes your **Best match locus**, and its contig intervals (ordered from start to end of the reference locus) form the initial [`LocusPieces`](../reference/serotyping/models.md#kaptive.serotyping.models.LocusPieces).

### 3. Refining Gene Hits, Piece Boundaries & Coverage

Once the winning locus is chosen, Kaptive runs full base-by-base alignment on the winning locus's expected genes, any matched extra genes, and any non-overlapping genes from other loci:

* **Preserving natural operon overlaps**: Duplicate hits of the *same* expected gene are trimmed at `10%` overlap, while distinct expected genes of the winning locus are allowed to overlap by up to `50%`—preserving the small coding overlaps commonly seen between neighbouring genes in polysaccharide operons. Extra and other-locus genes use a strict `10%` cutoff so they don't crowd out expected genes.
* **Expanding piece boundaries**: If an in-locus gene hit extends slightly past the edge of a locus piece, Kaptive expands that piece outward so the full gene sits inside the locus coordinates.
* **Locus coverage & identity**: Overall `Coverage` is the total aligned base pairs of expected genes inside the locus divided by the total expected-gene base pairs in the reference locus (capped at `100%`). Measuring coverage across expected genes rather than the raw contig span means an IS element inserted inside your locus won't distort coverage (instead, it shows up in `Length discrepancy`, e.g. `1200 bp`). Overall `Identity` is the mean amino acid identity across expected genes found inside the locus.

---

## :lucide-flask-conical: Phenotype & Confidence Evaluation

### 1. Checking the Health of Each Gene

Kaptive extracts each retained gene hit from your assembly, translates it into a protein sequence **stopping at the first stop codon** (so downstream frameshifts don't muddy the alignment), and aligns that protein against the reference translation. Each hit is assigned a [`GeneState`](../reference/serotyping/models.md#kaptive.serotyping.models.GeneState):

* **Normal**: The translated protein covers at least `95%` of the reference protein length and meets the database's minimum amino acid identity threshold (`id_threshold`).
* **Partial (`,partial`)**: The alignment runs off the edge of an assembly contig (within `--partial-edge-tolerance`, `5 bp` by default). Because we can't tell whether the rest of the gene on another contig is intact, Kaptive gives it the benefit of the doubt and does **not** mark it as truncated.
* **Truncated (`,truncated` / `!`)**: The gene isn't cut off at a contig edge, yet its translated protein stops short of `95%` of the reference protein length—pointing to a premature stop codon, frameshift, or internal deletion. *(Unexpected genes from other loci found outside the locus region are never flagged as truncated, and outside-locus hits below `id_threshold` are dropped as background noise.)*
* **Below identity threshold (`,below_id_threshold` / `*`)**: Any gene hit whose amino acid identity falls below the database's `id_threshold` is tagged with `,below_id_threshold` in the TSV detail columns (alongside `,partial` or `,truncated` if applicable). Full-length expected genes inside the locus that fall below `id_threshold` set the `*` problem flag and mark the call `Untypeable` (unless `--below-threshold` is used).

### 2. Predicting the Phenotype (`[phenotype_logic]`)

Every locus starts with a default phenotype from the database—for example `KL1` $\rightarrow$ `K1`, or `unknown (KL125)` when no experimental serotype has been defined for that locus yet.

Databases can also define rules in their `.toml` metadata file (see [Curation](../db/curation.md#phenotype-logic)) that modify the predicted phenotype when specific gene patterns are seen in the assembly:

1. **Extra genes (`extra_genes`)**: Additional genes (often located outside the locus) that alter the surface antigen. An extra-gene rule matches when **all** of its listed genes are present and **not truncated** (intact or contig-edge partial).
2. **Broken locus genes (`inactive_genes`)**: Essential genes in the winning locus whose disruption knocks out or changes polysaccharide production (for instance, a truncated *wcaJ* or *wzy* resulting in a `Capsule null` phenotype). An inactive-gene rule triggers **strictly when an expected gene is observed to be `Truncated`**—never simply because a gene is missing (`-`) in a fragmented assembly or falls below the identity threshold (`*`).

Triggered rules update the phenotype in two ways:

* **Replacement rules** overwrite the default locus phenotype completely. If more than one replacement rule matches at the same time, the rule with the highest `priority` wins; if priorities are tied, the more specific rule requiring **more `extra_genes`** wins.
* **Suffix rules (`as_suffix = true`)** append extra labels onto the resolved phenotype in descending `priority` order.
