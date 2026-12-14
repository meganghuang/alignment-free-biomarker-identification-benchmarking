# k-mer pipeline on PBMC — assembly before matrix construction

**Status: scaffold.** Folder structure and intent only; no stage of this arm has
been run and `results/` and `comparison/` are empty.

## What changes

28-mers are assembled into unitigs **before** the count matrix is built, so the
matrix rows are contigs rather than raw k-mers.

```
default arm   BKC counts -> prevalence filter -> k-mer x cell matrix -> Seurat
                                                                          |
                                                            markers -> assembly (last step)
this arm      BKC counts -> assembly -> contig x cell matrix -> Seurat
```

Assembly operates on the per-cell BKC output before any prevalence cut, so the
per-cell count vectors that gate the merges in the default arm's
`assemble_contigs.py` (Pearson r >= 0.8 on the overlap of two k-mers) are still
available, but every counted k-mer is a candidate rather than only the marker
k-mers of an existing clustering. Decisions to fix before the run:

- **Scale.** The default arm assembles 132,874 marker k-mers. Here the candidate
  set is the full BKC output — 26,493,145 28-mers at k = 28 on this dataset —
  which is roughly 200x larger and will not run under the default arm's
  implementation unchanged. Either a de Bruijn assembler that scales
  (BCALM2 / Cuttlefish for unitigs) or a prevalence pre-cut looser than 1%.
- **Contig abundance.** How a contig's per-cell count is defined from its
  constituent k-mers: sum, mean, or median. Mean and median are robust to contig
  length; sum is not.
- **Where the % filter lands.** Prevalence filtering after assembly, on contigs,
  rather than on k-mers — and at what threshold, given that contig prevalence is
  by construction at least that of its most prevalent k-mer.

## Why

Assembling first removes the redundancy in the feature space before clustering
sees it. The default arm measured that redundancy downstream: 132,874 marker
k-mers collapsed to 4,162 contigs, a 96.9% collapse. If the same redundancy is
present in the clustering input, the k-mer matrix is counting one transcript many
times with correlated weights, and the clustering is implicitly weighting
transcripts by how many k-mers they happen to generate. This arm tests whether
removing that changes the partition.

## Layout

| folder | contents |
|---|---|
| `scripts/` | assembly, contig abundance quantification, matrix construction, Seurat |
| `results/` | assembly statistics, contig x cell matrix summaries, UMAPs, markers |
| `comparison/` | agreement against the standard gene-based pipeline and the default k-mer arm |

## Comparison targets

- `../mykmerpipeline-PBMC/v1-28mer-1perc/` — the primary comparison. Same data,
  same k, assembly moved from last step to first.
- `../mykmerpipeline-PBMC-kmerassemblyaftermatrix/` — same assembly, applied after
  the matrix and the prevalence filter. Isolates what the filter removes before
  assembly can use it.
- `../standard-gene-based-pipeline-PBMC/` — reference partition, per-barcode.
