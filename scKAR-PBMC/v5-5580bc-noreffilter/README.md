# scKAR on PBMC — v5, 5,580 cells, k-mer clustering with the chunk-merging builder

Two arms, run together and differing in exactly one setting:
`FILTER_REFERENCE_KMERS`. Both cluster cells on scKAR's own 31-mers, both use the
same 5,580 UMI-deduplicated per-cell FASTQs, the same cached jellyfish counts, the
same prevalence floor (≥56 cells = 1%) and the same `graph-clustering.py` call
(leiden, min_genes 10, min_cells 3, k = 10, 40 PCs, resolution 0.6).

It exists to answer two questions `../v4-5580bc-kmerclustering/` could not:
**is v4's near-zero agreement real, and how much of it is reference subtraction?**

Neither answer matches v4. **v4's result was a matrix-construction artifact**, and
reference subtraction costs far less than it implied.

## The result

| clustering input | ARI vs standard clustering | ARI vs standard cell type |
|---|---|---|
| v3 — CellRanger gene matrix | 0.800 | 0.430 |
| v4 — own 31-mers, ref-subtracted, per-chunk builder | 0.050 | 0.028 |
| **v5 — own 31-mers, ref-subtracted, merged builder** | **0.359** | 0.327 |
| **v5 — own 31-mers, no reference subtraction** | **0.423** | 0.321 |
| (for scale) the k-mer pipeline's 28-mers | 0.556 | — |

All rows are measured on the 5,497 barcodes shared by every arm, and the second
column is `GeneralCellType` (6 coarse types), not the 13 fine `CellType` labels.
The two v5 arms agree with each other at ARI 0.590, and the no-subtraction arm
agrees with the k-mer pipeline at 0.611 — its closest match to any other arm,
as expected once both span a reference-inclusive k-mer space.

## What was wrong with v4

`create_adj_list.cpp` flushes its `kmer_map` every ~2 GB of accumulated input, so
each `adj_N.csv` holds only a block of ~700 consecutive (barcode-sorted) cells and
a single k-mer's counts are split across up to 8 chunk files. v4's
`01-build_kmer_matrix.py` applied the prevalence filter **line by line** and never
merged those rows, so every feature was non-zero inside one block and zero
everywhere else.

Cross-tabulating v4's 15 Leiden clusters against barcode-sorted position shows
each cluster confined to one or two adjacent blocks — a median 84% of a cluster
inside its single largest block. v4 clustered the chunk boundaries. That also
explains its near-uniform 256–488 cell clusters, which the v4 README read as
"partitioning without real structure".

`scripts/02-kmer_matrix_merged.py` replaces that step: it sorts the adjacency
files by k-mer (`LC_ALL=C sort -t, -k1,1`) and groups them, so prevalence is
counted over all 5,580 cells and each k-mer contributes exactly one row. After
the fix, clusters in both arms spread evenly across the blocks (median 15% in the
largest block) and the size spectrum returns: 12 clusters spanning 17–1,066 cells
ref-subtracted, 14 spanning 17–993 without subtraction.

## What reference subtraction actually costs

At the same 1% prevalence floor, measured on the same cells:

| | no ref subtraction | ref-subtracted |
|---|---|---|
| unique 31-mers in the adjacency | 25,009,251 | 15,623,409 |
| k-mers split across chunks | 6,879,287 | 2,679,856 |
| mean prevalence (cells per k-mer) | 12.91 | 4.61 |
| features at ≥56 cells | **422,772** | **58,825** |
| Leiden clusters at resolution 0.6 | 14 | 12 |

Subtraction removes 86% of the features that clear the floor and cuts mean
prevalence by a factor of 2.8 — consistent with it stripping abundant transcript
sequence — but costs only ~0.06 ARI once the builder is correct.

## Scope

**Only the clustering half was run.** The F-test, DESeq2, contig assembly and
annotation stages were not re-run for either arm, so this folder contains no DE
k-mers, contigs or annotation, and the contig-level numbers quoted in
`../v4-5580bc-kmerclustering/` and `../../pipeline-comparison-v3/` have not been
corrected. Bipartitions were written by `graph-clustering.py` (12 for the
no-subtraction arm, 10 ref-subtracted) but nothing consumed them.

Stage 1 was not recomputed from reads: `ref_filter` runs after `create_adj_list`
and writes `adj_N.filtered.csv` alongside it, so the unfiltered arm only needed
`create_adj_list` re-run against the cached per-cell jellyfish counts (~8.5 h of
the ~9 h total, 16 cores / 192 GB, Hoffman2 job `d1e7d387`).

## Layout

```
metadata/   cluster_v5_noref.csv, cluster_v5_ref.csv (per-barcode Leiden assignments)
results/    umap_v5_{noref,ref}.png, dendrogram_v5_{noref,ref}.png,
            hist_{noref,ref}.json (prevalence distributions),
            sckar_v5_feature_space.csv
scripts/    01-run_v5_stages.sh (the whole job), 02-kmer_matrix_merged.py (the builder)
```

Agreement tables and the cross-pipeline figure live in
`../../pipeline-comparison-v3/` (`sckar_v5_agreement.csv`,
`sckar_v5_barcode_clusters.csv`, `sckar_v5_comparison.png`,
`SCKAR_V5_KMER_CLUSTERING.md`).
