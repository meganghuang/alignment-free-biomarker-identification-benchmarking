# v2-28mer-1perc-kmerassemblyaftermatrix — assembly after the matrix and the % filter

The 1% k-mer matrix from `../v1-28mer-1perc/`, with the **retained** k-mers
assembled into unitigs and the matrix rows collapsed onto those contigs before
clustering. The per-cell count vectors exist at this stage, so the v1 arm's
Pearson gate on candidate overlap edges is applied and swept.

![UMAP by cluster](results/kmerassemblyaftermatrix_umap_cluster.png)

## What was run

```
BKC counts -> prevalence filter (min_frac 0.01) -> k-mer x cell matrix   [reused from v1]
                                                      |
                 unitigs over the retained k-mers (k-1 = 27 bp overlap),
                 each candidate edge gated on Pearson r of the two k-mers'
                 per-cell count vectors
                                                      |
                 sum the counts of every k-mer in a contig
                                                      |
                                        contig x cell matrix -> Seurat
```

A contig is a maximal non-branching path: the walk breaks at every branch point,
so no consensus or greedy extension is attempted. This matches v1's
`assemble_contigs.py` merge rule exactly; what differs is that v1 assembled only
the 132,874 marker k-mers of an existing clustering, as a last step, whereas
this arm assembles all 474,583 retained k-mers before clustering.

## Feature space

474,583 28-mers collapse to **31,322 contigs** at the
primary threshold r >= 0.8, a 93.4%
reduction (443,261 k-mers absorbed). Longest contig
2,036 bp; 15,728
contigs contain more than one k-mer; 2,269
reach >= 56 bp. The contig x cell matrix has 13,463,868 non-zeros.

### The correlation gate is not inert here

This is the arm's most transferable result, and it contradicts what v1 reported.

| r >= | contigs | multi-k-mer | mean length | longest | edges passing |
|---|---|---|---|---|---|
| 0.5 | 23,344 | 14,989 | 47.3 bp | 2,228 bp | 461,154 |
| 0.7 | 25,726 | 14,594 | 45.4 bp | 2,228 bp | 450,992 |
| **0.8** | **31,322** | 15,728 | 42.2 bp | 2,036 bp | 444,172 |
| 0.9 | 46,802 | 17,408 | 37.1 bp | 2,003 bp | 428,097 |

of 473,940 candidate k-1 overlap edges.

v1 reported the gate "nearly inert — contig counts move <10% across r = 0.5 to
0.9". **On the full retained set the contig count moves
23,344 -> 46,802, a factor of
2.0.** The v1 observation was
made on marker k-mers only — k-mers already selected for co-varying with a
cluster, which are exactly the k-mers whose overlapping neighbours also co-vary.
The full retained set includes many k-mers that overlap without co-varying, and
for those the gate does real work. **The v1 "gate is nearly inert" conclusion
does not generalise beyond marker k-mers.**

## Clustering

7 clusters over
5,522 cells of 5,562.

| cluster | cells | dominant standard label | purity |
|---|---|---|---|
| 0 | 1,127 | T cells | 90.7% |
| 1 | 1,047 | Monocytes | 96.2% |
| 2 | 1,036 | Monocytes | 41.5% |
| 3 | 1,023 | T cells | 99.6% |
| 4 | 906 | B cells | 99.7% |
| 5 | 318 | NK | 60.4% |
| 6 | 65 | Dendritic cells | 95.4% |

![UMAP with standard-pipeline labels](results/kmerassemblyaftermatrix_umap_GeneralCellType.png)

Cluster 6 is a 65-cell dendritic-cell cluster at 95.4% purity, which v1 did not
resolve. Against that, cluster 2 is a 1,036-cell cluster at only 41.5% purity —
a genuinely mixed monocyte/T population that the collapse failed to separate,
and the main reason this arm scores lowest of the four at fine resolution.

## Agreement with the reference partitions

Two tables are reported because they answer different questions, and they do
not agree. Each arm keeps a different set of cells — Seurat's
`min.features = 100` is far harsher on a 1,599-feature gene matrix than on a
474,583-feature k-mer matrix — so scoring each arm on its own cells confounds
partition quality with cell retention. Restricting all four arms and the
reference to the **4,421 barcodes they share** removes that confound, and it
changes the ranking.

![all four arms against the standard pipeline](comparison/v2_arms_summary.png)

| arm | ARI, 14 fine types | ARI, 6 lineages | NMI, fine | NMI, lineages |
|---|---|---|---|---|
| v1-28mer-1perc (baseline) | 0.5446 | 0.5673 | 0.6374 | 0.6667 |
| v2 gene clustering | 0.5460 | 0.5812 | 0.6694 | 0.7159 |
| v2 assembly before matrix | 0.5185 | **0.6475** | 0.6389 | 0.7269 |
| v2 assembly after matrix | 0.4939 | 0.5951 | 0.6076 | 0.6947 |

Common 4,421 barcodes, against the standard gene-based arm. This is
`comparison/agreement_common_cells.csv`. The per-arm-own-cells version is
`comparison/agreement.csv`; quote it only when the question is what an arm
delivers at its own operating point, and say so.

**No variant clearly beats the v1 default at fine cell-type resolution.** Gene
collapse ties it (0.546 vs 0.545); both assembly arms fall below it. The one
substantial gain anywhere is assembly-before-matrix at lineage level, 0.6475
against v1's 0.5673.


### Reading this arm specifically

Assembly after the matrix is the **weakest** of the four at fine cell-type
resolution (0.4939 against v1's 0.5446) and gains moderately at lineage level
(0.5951 against 0.5673). Collapsing 474,583 k-mers to 31,322 contigs removes
redundancy, but the redundancy was carrying subtype-discriminating signal:
averaging a transcript's k-mers into one feature discards the within-transcript
coverage variation that separated CD4 from CD8, and the mixed cluster 2 is what
that looks like.

![against the standard pipeline](comparison/kmerassemblyaftermatrix__vs_standard.png)

## Files

| path | contents |
|---|---|
| `scripts/arm_asm_post.py` | unitig construction, Pearson gate, row collapse |
| `scripts/v2_common.py` | shared encoding / unitig / MatrixMarket helpers |
| `scripts/v2_seurat.R` | shared Seurat driver, v1 parameters |
| `scripts/job_kmerassemblyaftermatrix.sh` | the Slurm job as submitted |
| `results/assembly_summary.json` | the sweep table above |
| `results/contigs.tsv.gz` | contig id, length, k-mer count, cells, total count, sequence |
| `results/clusters.csv` | per-barcode cluster, UMAP coords, standard labels |
| `comparison/` | agreement tables, contingency, figures, comparison code |

The contig x cell matrix stays on scratch at
`/u/scratch/m/mhuang/claude/v2arms/kmerassemblyaftermatrix/matrix/`.

## Caveats

- Counts are **summed** across a contig's k-mers, so a contig's count scales
  with its length. Mean would remove that bias but rounds sparse contigs to
  zero; sum was chosen for consistency with the gene arm, which also sums.
- Assembly is **forward-strand only**, inherited from v1's merge rule. A k-mer
  and its reverse complement are distinct features.
- No prevalence re-filter after the collapse: contigs inherit the k-mer-level
  1% floor.
- Single run, one seed, one resolution (0.2). No stability analysis.
