# k-mer pipeline on PBMC — assembly after matrix construction and the % filter

**Status: scaffold.** Folder structure and intent only; no stage of this arm has
been run and `results/` and `comparison/` are empty.

## What changes

The k-mer count matrix is built exactly as in the default arm (BKC k = 28,
prevalence filter at `min_frac = 0.01`), and the **retained** k-mers are then
assembled into contigs. The matrix rows are collapsed to contigs and clustering
runs on the contig matrix.

```
default arm   BKC counts -> prevalence filter -> k-mer x cell matrix -> Seurat
                                                                          |
                                                            markers -> assembly (last step)
this arm      BKC counts -> prevalence filter -> k-mer x cell matrix
                                                      |
                                               assembly of retained k-mers
                                                      |
                                              contig x cell matrix -> Seurat
```

Scale is tractable here in a way it is not in the before-matrix arm: the filter
leaves 474,583 28-mers at a 1% floor, within reach of the default arm's
`assemble_contigs.py` (which handled 132,874). Decisions to fix before the run:

- **Contig abundance** from constituent k-mer counts: sum, mean, or median.
- **Correlation gate.** The default arm found the r >= 0.8 gate nearly inert on
  marker k-mers (contig counts moved <10% across r = 0.5 to 0.9). It may not be
  inert on the full retained set, which includes k-mers that overlap without
  co-varying; the sweep should be rerun rather than assumed.
- **Prevalence floor.** 1% matches the default arm. A 0.1% variant is already
  built at `../mykmerpipeline-PBMC/v1-28mer-0.1perc/` (2,989,019 k-mers) if the
  arm is to be repeated at the lower floor.

## Why

This is the cheap half of the assembly question. It asks whether collapsing the
feature space changes the clustering, holding the filter fixed, so any difference
against the before-matrix arm is attributable to what the prevalence filter
removes before assembly can chain it — specifically, low-prevalence k-mers that
would have bridged two otherwise disconnected unitigs.

## Layout

| folder | contents |
|---|---|
| `scripts/` | assembly of retained k-mers, row collapse, Seurat clustering and annotation |
| `results/` | assembly statistics, contig x cell matrix summaries, UMAPs, markers |
| `comparison/` | agreement against the standard gene-based pipeline and the default k-mer arm |

## Comparison targets

- `../mykmerpipeline-PBMC/v1-28mer-1perc/` — the primary comparison. Identical up
  to the matrix; assembly inserted before clustering instead of after.
- `../mykmerpipeline-PBMC-kmerassemblybeforematrix/` — same assembly, applied to
  unfiltered k-mers. The pair brackets the filter.
- `../standard-gene-based-pipeline-PBMC/` — reference partition, per-barcode.
