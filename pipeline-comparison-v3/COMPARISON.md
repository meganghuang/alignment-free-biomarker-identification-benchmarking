# Three-way comparison, v3 — with scKAR clustered on its own k-mers

Supersedes `../pipeline-comparison-v2/`. v2 reported that scKAR agreed with the
standard pipeline at ARI 0.801 and flagged, as a caveat, that scKAR had been run
in `GENE_EXPRESSION` mode and was therefore clustering on *the same CellRanger
matrix the standard arm uses*. v3 replaces that caveat with a measurement:
scKAR was re-run clustering on its own reference-subtracted 31-mers
(`../scKAR-PBMC/v4-5580bc-kmerclustering/`), changing nothing else.

> **Corrected 2026-12-04.** The v4 number below (ARI 0.050) was a
> matrix-construction artifact, not a property of reference subtraction. With a
> corrected builder the same arm reaches ARI 0.359, and dropping reference
> subtraction raises it to 0.423. The sections below have been revised; see
> [SCKAR_V5_KMER_CLUSTERING.md](SCKAR_V5_KMER_CLUSTERING.md) for the correction
> run and `../scKAR-PBMC/v5-5580bc-noreffilter/` for its outputs.

![Comparison](comparison_v3.png)

## Headline

| clustering input | ARI vs standard clusters | ARI vs standard general cell type |
|---|---|---|
| scKAR v3 — CellRanger gene matrix | **0.800** | 0.430 |
| scKAR v4 — own 31-mers, ref-subtracted, *per-chunk builder (artifact)* | 0.050 | 0.028 |
| **scKAR v5 — own 31-mers, ref-subtracted, merged builder** | **0.359** | 0.327 |
| **scKAR v5 — own 31-mers, no reference subtraction** | **0.423** | 0.321 |
| k-mer pipeline — its own 28-mers | **0.556** | — |

Every row is measured on the same 5,497 barcodes shared by all arms. The second
column was labelled "ARI vs standard cell type" before this revision; it is in
fact computed against `GeneralCellType` (6 coarse types), so it is now named for
what it measures. Agreement against the 13 fine `CellType` labels is a different
number and is reported separately in `partition_agreement_v3.csv`
(scKAR v3 0.675, v5 no-subtraction 0.335, v5 ref-subtracted 0.296, v4 0.030).
The two v5 arms agree with each other at ARI 0.590.

**The v2 number was an artifact of the shared input**, and clustering scKAR on
its own features does cost accuracy — but far less than v4 suggested. **Most of
the v4 collapse was a bug in how the clustering matrix was assembled**, not a
property of the features: `create_adj_list` flushes its k-mer map every ~2 GB of
input, so each `adj_N.csv` covers only a block of ~700 consecutive barcodes, and
v4's builder filtered those chunk rows independently instead of merging them per
k-mer. Every v4 feature was therefore non-zero inside a single block, and its 15
clusters each sit inside one or two adjacent blocks — it clustered the chunk
boundaries. Merging the rows per k-mer removes the effect, and the residual cost
of reference subtraction is ~0.06 ARI.

**The k-mer pipeline is the control that makes this interpretable.** It reaches
ARI 0.556 against the standard arm using only its own 28-mer counts, so this is
not a statement about k-mers being unable to resolve cell types. Corrected, the
two alignment-free arms are much closer than v3 implied (0.423 vs 0.556), and
the remaining difference tracks the filter:

- The k-mer pipeline keeps k-mers by **prevalence** (≥1% of cells), which
  selects abundant transcripts — exactly the sequence that distinguishes cell
  types.
- scKAR keeps k-mers by **absence from the reference transcriptome**, which
  removes that same sequence by construction. At the same 1% prevalence floor,
  subtraction cuts the surviving feature space from 422,772 to 58,825 31-mers
  and mean prevalence from 12.9 to 4.6 cells.

## Supporting evidence

**Cluster structure.** scKAR v3 on gene input produces 12 clusters spanning
17–1,049 cells, including a 17-cell platelet cluster (Jaccard 1.000 against the
standard labels) and a dendritic-cell cluster (0.838). scKAR v4 produced 15
clusters spanning 256–488 cells; that near-uniformity is now explained — the
clusters were the adjacency chunk blocks. With the corrected builder the size
spectrum returns: 12 clusters (17–1,066 cells) ref-subtracted and 14 clusters
(17–993) without subtraction.

**Output volume and contig composition.** Distinct significant 31-mers fall from
75,179 (v3) to 13,949 and distinct contigs from 1,838 to 161, and 137 of v4's
172 placed contigs (79.7%) sit on the `chrUn_GL000220v1` 45S rDNA scaffold.
**These numbers derive from the v4 clustering and therefore inherit its
artifact** — they are not evidence about reference subtraction. The DE half was
not re-run for either v5 arm, so there are no corrected values yet.

## Feature funnel

| stage | standard (genes) | k-mer (28-mers) | scKAR v3 (31-mers) | scKAR v4 (31-mers) |
|---|---|---|---|---|
| Tested for DE | 29,567 | 474,583 | 83,549 | — |
| Significant (distinct) | 13,941 | 89,970 | 75,179 | 13,949 |
| Contigs (distinct) | — | 4,162 | 1,838 | 161 |
| Placed on hg38 | — | 2,430 | 1,596 | 172 |
| On rDNA scaffold | — | not assessed | 911 (57.1%) | 137 (79.7%) |
| Overlap a GENCODE gene | — | not assessed | 550 | 30 |

The "on rDNA scaffold" and "overlap a gene" rows were not computed for the k-mer
arm, so its cells read "not assessed" rather than zero. The scKAR v4 column rests
on the artifactual clustering described above; no v5 column exists because the DE
stages were not re-run.

## Correction: what v4 got wrong

scKAR's own `KMER_ABUNDANCE` mode cannot run at this scale — it densifies
21,235,492 adjacency rows × 5,580 cells (~948 GB). v4 substituted a builder that
kept k-mers present in ≥56 cells (1%, the same floor the F-test applies). The
filter used no labels, so the independence the ARI depends on held; what it did
not do was merge the up-to-8 chunk rows belonging to one k-mer before counting
prevalence. v5 sorts the adjacency files by k-mer and groups them
(`../scKAR-PBMC/v5-5580bc-noreffilter/scripts/02-kmer_matrix_merged.py`), so
prevalence is counted over all 5,580 cells and each k-mer contributes one row.
After the fix, clusters in both v5 arms spread evenly across the chunk blocks
(median 15% of a cluster in its largest block, versus 84% in v4).

## Files

| file | contents |
|---|---|
| `comparison_v3.png` | the figure above |
| `pipeline_summary_v3.csv` | all four arms side by side |
| `partition_agreement_v3.csv` | ARI / NMI for every pair, v4 and v5 rows included |
| `feature_funnel_v3.csv` | the funnel |
| `four_way_barcodes.csv` | per-barcode join key: standard, k-mer, scKAR v3, scKAR v4 |
| `SCKAR_V5_KMER_CLUSTERING.md` | the correction run, in full |
| `sckar_v5_comparison.png` | ARI by scKAR clustering input |
| `sckar_v5_agreement.csv` | v5 ARI / NMI against every reference partition |
| `sckar_v5_barcode_clusters.csv` | per-barcode join key extended with scKAR v5 (both arms) |

## Not done

- Gene-level overlap of DE features across arms.
- The DE / contig / annotation stages under the corrected clustering.
- The k-mer pipeline at a 0.1% prevalence floor, which tests whether its missing
  platelet and dendritic clusters are caused by the 1% threshold. That run is in
  progress and will land in `../mykmerpipeline-PBMC/v1-28mer-0.1perc/`.
