# k-mer pipeline on PBMC — clustering by gene, not by k-mer

**Status: scaffold.** Folder structure and intent only; no stage of this arm has
been run and `results/` and `comparison/` are empty.

## What changes

The k-mer count matrix is built exactly as in the default arm
(`../mykmerpipeline-PBMC/v1-28mer-1perc/`, BKC k = 28, `min_frac = 0.01`), but the
rows are **collapsed to genes before clustering** instead of being clustered as
individual 28-mers.

```
default arm   BKC counts -> prevalence filter -> k-mer x cell matrix -> Seurat on k-mers
this arm      BKC counts -> prevalence filter -> k-mer x cell matrix
                                                      |
                                              k-mer -> gene assignment
                                                      |
                                              gene x cell matrix -> Seurat on genes
```

The k-mer-to-gene assignment reuses the alignment machinery already written for
the default arm (`scripts/kmer_align.job`, `scripts/pos_to_gene_multi.py`,
`scripts/gene_matrix.py`, `scripts/summarize_genes.py` there): align retained
k-mers to hg38, map genomic positions to GENCODE v41 genes, then sum the per-cell
counts of all k-mers assigned to the same gene. Decisions to fix before the run:
how multi-mapping k-mers are handled (drop, split, or assign to all), and whether
k-mers with no gene assignment are discarded or kept as an unplaced bin.

## Why

It separates two things the default arm confounds. The default arm differs from
the standard gene-based pipeline both in its feature definition (k-mers, no
reference) and in the alignment-free quantification of those features. This arm
keeps the alignment-free quantification but restores gene-level features, so a
difference against the standard pipeline that survives here is attributable to
quantification rather than to the feature granularity.

## Layout

| folder | contents |
|---|---|
| `scripts/` | matrix construction, k-mer to gene collapse, Seurat clustering and annotation |
| `results/` | gene x cell matrix summaries, UMAPs, markers, QC |
| `comparison/` | agreement against the standard gene-based pipeline and the default k-mer arm |

## Comparison targets

- `../standard-gene-based-pipeline-PBMC/` — same feature space (genes), different
  quantification. The most direct comparison this repo supports; per-barcode
  partition agreement and a gene-level overlap of cluster markers are both
  well defined.
- `../mykmerpipeline-PBMC/v1-28mer-1perc/` — same counts, k-mer features. Isolates
  the effect of the collapse.

Join on barcode via the standard arm's `metadata/umap_coords.csv`.
