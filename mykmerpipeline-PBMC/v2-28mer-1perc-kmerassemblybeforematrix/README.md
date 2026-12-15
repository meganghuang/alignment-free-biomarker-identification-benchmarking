# v2-28mer-1perc-kmerassemblybeforematrix — assembly before matrix construction

Unitigs are built from the **unfiltered** BKC output, before any count matrix
exists, and the 1% prevalence floor is then applied to contigs rather than to
k-mers. This is the only arm that does not reuse the v1 matrix.

![UMAP by cluster](results/kmerassemblybeforematrix_umap_cluster.png)

## What was run

```
BKC counts (17.5 GB, 350 M records)
        |
  columnar binary store: (2-bit 28-mer, barcode index, count)
        |
  unitigs over ALL distinct 28-mers -- maximal non-branching paths
        |
  sum each contig's member k-mer counts per cell
        |
  prevalence floor >= 1% of cells, applied to CONTIGS
        |
                              contig x cell matrix -> Seurat
```

**No correlation gate is applied, and none can be.** v1's merge rule gates each
candidate overlap edge on the Pearson correlation of the two k-mers' per-cell
count vectors — but at this point in the pipeline no count matrix exists yet,
which is the whole premise of the arm. Contigs here are therefore maximal
non-branching paths of the de Bruijn graph on the full k-mer set: the standard
unitig definition, and the same walk the other arm uses with its gate disabled.
This is a real methodological difference from
`../v2-28mer-1perc-kmerassemblyaftermatrix/`, not an implementation shortcut,
and it is the reason the two assembly arms are not a clean A/B on filter
placement alone.

## Feature space

| | value |
|---|---|
| BKC records parsed | 348,941,465 |
| records dropped (non-ACGT or unknown barcode) | 0 |
| distinct 28-mers | 26,493,145 |
| **unitigs** | **1,213,791** |
| k-mers absorbed | 25,279,354 (95.4%) |
| contigs with >1 k-mer | 939,212 |
| longest contig | 1,065 bp |
| prevalence floor | >= 55 of 5,562 cells (1%) |
| **contigs retained** | **97,175** (8.01% of unitigs) |
| matrix non-zeros | 106,168,378 |

The 26,493,145 distinct 28-mers match the figure on record for this
dataset exactly, which is the cleanest available check that the 350 M-record
parse is complete — and no record was dropped.

**Moving the filter after assembly changes what survives.** Filtering k-mers
first keeps 474,583 of 26.5 M (1.79%); assembling first and filtering contigs
keeps 97,175 of 1,213,791 (8.01%).
A contig is at least as prevalent as its most prevalent k-mer, so assembling
first lets low-prevalence k-mers ride into the matrix on the back of a prevalent
neighbour — k-mers the 1%-of-cells floor would have deleted outright. That is
the mechanism this arm was built to test, and it gives a feature space
3.1x larger than the after-matrix arm's.

## Clustering

9 clusters over
5,526 cells of 5,562 — the finest
partition of any arm.

| cluster | cells | dominant standard label | purity |
|---|---|---|---|
| 0 | 1,234 | T cells | 98.4% |
| 1 | 1,079 | Monocytes | 97.0% |
| 2 | 948 | B cells | 97.9% |
| 3 | 932 | T cells | 92.9% |
| 4 | 476 | T cells | 63.4% |
| 5 | 378 | Monocytes | 85.7% |
| 6 | 330 | NK | 59.1% |
| 7 | 91 | T cells | 65.9% |
| 8 | 58 | Dendritic cells | 98.3% |

![UMAP with standard-pipeline labels](results/kmerassemblybeforematrix_umap_GeneralCellType.png)

Cluster 8 is a 58-cell dendritic-cell cluster at 98.3% purity — the cleanest
rare-population recovery in the whole comparison, and a population v1 missed
entirely. Clusters 1 and 5 split CD14 from CD16 monocytes.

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

This is the one arm with a substantial gain over the v1 default, and it is
**resolution-dependent**: at lineage level it reaches **0.6475** against v1's
0.5673, the best of the four; at 14-type resolution it falls to 0.5185, below
v1's 0.5446. The two numbers together say what assembly-before-matrix does — it
sharpens the myeloid / lymphoid / B boundaries and blurs subtypes inside them.
The low-prevalence k-mers it rescues carry lineage signal, not subtype signal.

![against the standard pipeline](comparison/kmerassemblybeforematrix__vs_standard.png)

Against v1 the partitions remain concordant (ARI 0.7453 over 5,526 shared
barcodes).

## Cost

One job on 8 cores, **1 h 49 m 28 s** elapsed, peak RSS **34.0 GB** of the
160 GB requested (`sacct -j 5180160`). From the job log: the 350 M-record parse
to the columnar store took 38 m 24 s, deduplicating to 26.5 M distinct k-mers a
further 1 m 41 s, the unitig build over all of them **2 m 19 s**, contig
aggregation plus the prevalence floor 8 m 05 s, and Seurat 45 m 37 s.

The unitig build being the cheap step is worth recording: the scaling concern
that motivated reaching for BCALM2 or Cuttlefish did not materialise. A sorted
`uint64` 2-bit encoding with vectorised `searchsorted` for the four possible
successors handles 26.5 M k-mers in under three minutes, so no external
assembler was needed.

## Files

| path | contents |
|---|---|
| `scripts/arm_asm_pre.py` | BKC parse, unitig build, contig matrix, prevalence floor |
| `scripts/v2_common.py` | shared encoding / unitig / MatrixMarket helpers |
| `scripts/v2_seurat.R` | shared Seurat driver, v1 parameters |
| `scripts/job_kmerassemblybeforematrix.sh` | the Slurm job as submitted |
| `results/assembly_summary.json` | the table above |
| `results/contigs.tsv.gz` | contig id, length, k-mer count, cells, total count, sequence |
| `results/clusters.csv` | per-barcode cluster, UMAP coords, standard labels |
| `comparison/` | agreement tables, contingency, figures, comparison code |

The contig x cell matrix stays on scratch at
`/u/scratch/m/mhuang/claude/v2arms/kmerassemblybeforematrix/matrix/`.

## Caveats

- **No correlation gate** (see above). Against the after-matrix arm this
  confounds filter placement with gate presence; a gate-free run of the
  after-matrix arm would be needed to separate them.
- Counts are **summed** across a contig's k-mers, so a contig's count scales
  with its length.
- Assembly is **forward-strand only**; a k-mer and its reverse complement are
  distinct features.
- Single run, one seed, one resolution (0.2). No stability analysis.
