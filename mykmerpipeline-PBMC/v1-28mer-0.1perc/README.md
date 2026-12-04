# k-mer pipeline on PBMC — 0.1% prevalence floor

The published arm in `../v1-28mer-1perc/` filters 28-mers by prevalence at
`min_frac = 0.01`. This folder holds the same pipeline with **that one parameter
changed to 0.001** and nothing else altered. `0_txt_to_mtx.py` is unmodified —
`min_frac` is already a command-line argument.

![Threshold comparison](results/threshold_comparison.png)

## Scope — read this first

**Only the matrix-construction stage has been run at 0.1%.** The downstream
Seurat clustering, marker testing, contig assembly, BLAT placement, junction and
cCRE analyses present in `../v1-28mer-1perc/` have **not** been run on this
matrix. This folder contains the filtered k-mer set and the measurements that
come with it, not a complete second arm.

## Result

| | 1% floor | 0.1% floor |
|---|---|---|
| `min_frac` | 0.01 | **0.001** |
| floor, barcodes of 5,562 | ≥55 | **≥5** |
| 28-mers retained | 474,583 | **2,989,019** |
| fraction of 26,493,145 input k-mers | 1.79% | **11.28%** |
| matrix non-zeros | 284,040,502 | 317,672,566 |
| wall time | 1 h 06 m | 30 m 38 s |
| peak RSS | 78.1 GB | 80.5 GB |

Two things worth noting:

**The 1% run reproduced exactly.** Re-running the published configuration from
the same 17 GB input returned 474,583 k-mers — matching the figure in
`../v1-28mer-1perc/README.md` — so the two arms differ by the parameter and
nothing else.

**The added k-mers are very sparse.** Dropping the floor retains 6.3× more
k-mers but only 1.12× more non-zero entries. The 2.5 M newly admitted k-mers
appear in a handful of cells each, by construction: they sit between the 5- and
55-barcode bounds.

**The 1% set is a strict subset of the 0.1% set** (verified: 0 of 474,583
missing), as a monotone prevalence filter requires.

## Why this threshold

The published arm attributes its missing platelet and dendritic-cell clusters to
the 1% floor: `PPBP`, `PF4`, `FCER1A` and `CD1C` have no marker k-mers anywhere,
and platelets are 17 of 5,580 cells — **0.3%**, below a 1% floor but above a
0.1% one. This matrix is the input needed to test that explanation. Testing it
requires the downstream Seurat stage, which has not been run.

## Files

| file | contents |
|---|---|
| `results/kmer_ids_01perc.txt.gz` | the 2,989,019 retained 28-mers |
| `results/kmer_ids_1perc.txt.gz` | the 474,583 retained at 1%, regenerated for comparison |
| `results/threshold_comparison.csv` | the table above |
| `results/threshold_comparison.png` | the figure above |
| `metadata/cell_barcodes.txt` | 5,562 barcodes, the matrix column order |
| `scripts/01-txt_to_mtx.py` | unmodified filter script |
| `logs/` | `/usr/bin/time -v` records for both runs |

The two `kmer_matrix.mtx` files (3.7 GB at 1%, 4.4 GB at 0.1%) are too large for
the repository and remain on scratch at
`/u/scratch/m/mhuang/claude/compare3/kmer_thresh/`.

## Reproducing

```sh
python 0_txt_to_mtx.py bkc_output_28.txt 0.001 thresh0001
```

Note the script ignores any directory component in its third argument — it
writes to `dirname(<input>)/matrix_<name>/`, so pass a bare name.
