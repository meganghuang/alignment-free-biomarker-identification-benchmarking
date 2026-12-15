# v2-28mer-1perc-geneclustering — k-mer matrix, clustered by gene

The 1% k-mer count matrix from `../v1-28mer-1perc/` with its rows collapsed to
genes before clustering. Everything upstream of the collapse is reused from v1,
and every Seurat parameter downstream of it is identical, so a difference
against v1 is attributable to the feature definition and nothing else.

![UMAP by cluster](results/geneclustering_umap_cluster.png)

## What was run

```
BKC counts -> prevalence filter (min_frac 0.01) -> k-mer x cell matrix   [reused from v1]
                                                      |
                     bowtie -v 0 -a -m 100 --best against GRCh38 no-alt
                                                      |
                     bedtools intersect with GENCODE v41 gene bodies
                                                      |
                     sum the counts of every k-mer assigned to one gene
                                                      |
                                           gene x cell matrix -> Seurat
```

A k-mer is assigned to a gene only when **every** one of its alignment loci falls
in the same Ensembl gene. K-mers that align nowhere, overlap no gene, or straddle
two genes are dropped rather than split.

## Feature space

| | count | of 474,583 |
|---|---|---|
| retained 28-mers in | 474,583 | 100% |
| no exact match in hg38 | 66,074 | 13.9% |
| >100 alignment loci, suppressed by `-m` | 56,941 | 12.0% |
| aligned, overlapping no gene body | 1,643 | 0.3% |
| aligned to >1 gene (ambiguous, dropped) | 146,881 | 30.9% |
| **assigned to exactly one gene** | **203,044** | **42.8%** |

Those 203,044 k-mers collapse onto **1,599 distinct genes**
(every one resolved to a symbol), giving a 1,599 x 5,562 matrix with
1,336,907 non-zeros. Median 69 k-mers per gene; the largest are
`NEAT1` (1,738), `MT-ND5` (1,273) and `CD74` (1,230).

Three things about that 1,599. It is a **297-fold** reduction in feature count.
It is small in absolute terms — the standard pipeline works with tens of
thousands of genes — because a 1% prevalence floor keeps only k-mers present in
>=55 of 5,562 cells, and those come from a few hundred very highly expressed
transcripts. And only 42.8% of the retained k-mers survive the assignment at
all. **This arm is not "the k-mer pipeline at gene resolution"; it is the k-mer
pipeline's surviving features at gene resolution.**

The 30.9% ambiguous fraction is mostly GENCODE's overlapping gene models
(readthrough transcripts, antisense genes sharing a locus), not mismapping.

## Clustering

7 clusters over 4,458 cells of 5,562.
`min.features = 100` drops 1,104 cells (19.8%), because on a 1,599-feature matrix
many cells have fewer than 100 detected features. This is the largest cell loss
of any arm and it matters for the comparison below.

| cluster | cells | dominant standard label | purity |
|---|---|---|---|
| 0 | 1,046 | T cells | 98.2% |
| 1 | 964 | B cells | 96.7% |
| 2 | 958 | Monocytes | 87.6% |
| 3 | 873 | T cells | 96.1% |
| 4 | 348 | NK | 56.9% |
| 5 | 258 | Monocytes | 98.8% |
| 6 | 11 | Platelets | 100.0% |

![UMAP with standard-pipeline labels](results/geneclustering_umap_GeneralCellType.png)

**This arm recovers populations the v1 k-mer arm could not.** Cluster 6 is an
11-cell platelet cluster at 100% purity, and clusters 2 and 5 separate CD14 from
CD16 monocytes — v1 produced neither. Markers are interpretable with no
alignment step: `TRAT1`/`PRKCQ-AS1` (cluster 0), `IGLC3`/`VPREB3`/`TCL1A`
(B naive), `S100A12`/`VCAN` (CD14 Mono), `CDKN1C`/`RHOC` (CD16 Mono),
`GNLY`/`NKG7` (NK).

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

Gene collapse **ties** the v1 default at fine resolution (0.5460 vs 0.5446) and
gains modestly at lineage level (0.5812 vs 0.5673). On each arm's own cells it
scores 0.5445 against v1's 0.4826, but that apparent +0.06 is an artifact of the
1,104 cells this arm discards — they are the low-complexity cells hardest to
assign, and dropping them flatters the score. The defensible conclusion is that
**restoring gene-level features does not improve the partition; it improves
interpretability and rare-population recovery.**

![against the standard pipeline](comparison/geneclustering__vs_standard.png)

Against v1 itself the two partitions are highly concordant (ARI 0.7613 over
4,428 shared barcodes) — mostly the same structure, read through different
features.

## Files

| path | contents |
|---|---|
| `scripts/align_kmers.sh` | k-mer FASTA -> bowtie -> BED -> bedtools gene join |
| `scripts/arm_gene.py` | gene assignment and matrix row collapse |
| `scripts/v2_common.py` | shared encoding / unitig / MatrixMarket helpers |
| `scripts/v2_seurat.R` | shared Seurat driver, v1 parameters |
| `scripts/job_geneclustering.sh` | the Slurm job as submitted |
| `results/gene_assignment_stats.json` | the assignment table above |
| `results/gene_ids.tsv` | Ensembl ID, symbol, k-mers per gene |
| `results/bowtie.log` | alignment summary |
| `results/clusters.csv` | per-barcode cluster, UMAP coords, standard labels |
| `results/top_markers_per_cluster.csv` | top 20 markers per cluster |
| `comparison/` | agreement tables, contingency, figures, comparison code |

The gene x cell matrix stays on scratch at
`/u/scratch/m/mhuang/claude/v2arms/geneclustering/matrix/`.

## Caveats

- **Cell retention differs from the other arms** (4,458 vs ~5,522). Any
  cross-arm number not taken from `agreement_common_cells.csv` is confounded.
- **Ambiguous k-mers are dropped, not split.** 146,881 k-mers (30.9%) carry
  signal this arm discards. Assigning them proportionally is untested.
- **`-m 100` is load-bearing, not inert.** It suppressed 56,941 k-mers (12.0%)
  with more than 100 loci. Those appear in the "no exact match" row of the
  bowtie log and are absent from the feature space; a different cap would give
  a different gene set.
- Counts are **summed** across a gene's k-mers, so a gene's count scales with
  how many distinct k-mers it generates — a length/coverage bias that UMI gene
  counts do not have.
- Single run, one random seed, one resolution (0.2). No stability analysis.
