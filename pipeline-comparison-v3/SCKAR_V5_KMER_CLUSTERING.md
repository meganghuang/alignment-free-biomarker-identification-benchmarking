# scKAR k-mer clustering, corrected (v5)

Does scKAR lose cell identity because it clusters on **reference-subtracted k-mers**, or because of
how its clustering matrix is built? This run separates the two. Everything is the 5K Human Donor4
PBMC 3' GEM-X dataset, 5,580 barcodes, scKAR's own 31-mers, the same prevalence floor
(>= 56 cells = 1%) and the same `graph-clustering.py` call
(leiden, min_genes 10, min_cells 3, k = 10, 40 PCs, resolution 0.6). The arms differ only in
`FILTER_REFERENCE_KMERS`.

## The v4 result was a matrix-construction artifact

`create_adj_list.cpp` flushes its k-mer map every ~2 GB of accumulated input, so each
`adj_N.csv` holds only a block of ~700 consecutive (barcode-sorted) cells, and one k-mer's counts
are split across up to 8 chunk files. v4's `01-build_kmer_matrix.py` applied its prevalence filter
**line by line** and never merged rows for the same k-mer, so every feature was block-local:
non-zero inside one ~700-cell block and zero everywhere else.

Cross-tabulating v4's 15 Leiden clusters against barcode-sorted position shows each cluster
confined to one or two adjacent blocks (median 84% of a cluster inside its single largest block).
v4 clustered the chunk boundaries, not the cells — which also explains its near-uniform
256-488 cell cluster sizes.

`02-kmer_matrix_merged.py` replaces that step: it sorts the adjacency files by k-mer
(`LC_ALL=C sort -t, -k1,1`) and groups them, so prevalence is counted over all 5,580 cells and each
k-mer contributes exactly one row. After the fix both arms' clusters span all 8 blocks
(median 15% in the largest block, i.e. no block preference).

## Agreement with the standard CellRanger-Seurat arm

![ARI by scKAR clustering input](sckar_v5_comparison.png)

| scKAR clustering input | ARI vs std clusters | NMI | ARI vs general cell type | ARI vs k-mer pipeline |
|---|---|---|---|---|
| own 31-mers, no ref subtraction (v5) | 0.423 | 0.567 | 0.321 | 0.611 |
| own 31-mers, ref-subtracted (v5) | 0.359 | 0.482 | 0.327 | 0.518 |
| own 31-mers, ref-subtracted, v4 per-chunk builder | 0.050 | 0.124 | 0.028 | 0.061 |
| gene-expression matrix (v3) | 0.800 | 0.846 | 0.430 | 0.545 |

All rows on the 5,497 barcodes shared by every arm. "General cell type" is
`GeneralCellType` (6 coarse types); agreement with the 13 fine `CellType` labels
is reported separately in `partition_agreement_v3.csv`.

The two v5 arms agree with each other at ARI 0.590. Full table: `sckar_v5_agreement.csv`;
per-barcode assignments for every arm: `sckar_v5_barcode_clusters.csv`.

## Reading

- **Reference subtraction costs ~0.06 ARI** (0.423 -> 0.359). The builder bug cost ~0.31.
  The earlier conclusion that scKAR's own k-mers carry essentially no cell identity does not
  survive the correction.
- With a correct matrix, scKAR's 31-mers reach 0.36-0.42 against the standard arm, in the same
  range as this repo's 28-mer pipeline (0.556), which is the independent cross-modality control.
- scKAR's 0.801 on the gene-expression matrix remains near-circular: it is two Leiden runs on the
  same CellRanger matrix the standard arm clusters, not cross-modality agreement.
- Subtraction removes 86% of the features that clear the prevalence floor (422,772 -> 58,825) and
  drops mean prevalence from 12.9 to 4.6 cells per k-mer; see
  `sckar_v5_feature_space.csv` in the scKAR arm folder.

## Scope

Only the clustering half was rerun. The F-test / DESeq2 / contig-assembly / annotation stages were
**not** rerun for either v5 arm, so all contig and annotation counts elsewhere in this repo are
still the v3/v4 numbers and are unaffected by this correction.

Provenance: Hoffman2 job `d1e7d387`, 2026-12-04, 16 cores / 192 GB, ~9 h wall
(8.5 h of it rebuilding the unfiltered adjacency from the cached per-cell jellyfish counts).
Run tree `/u/scratch/m/mhuang/claude/compare3/sckar_v5`.
