#!/usr/bin/env python3
"""v2-28mer-1perc-geneclustering: collapse the 1% k-mer count matrix to genes.

Input : matrix_1perc/{kmer_matrix.mtx,kmer_ids.txt,cell_barcodes.txt}
        kmer_gene.tsv  (kmer_row_index -> ENSG, from bowtie + bedtools)
Output: a gene x cell MatrixMarket matrix plus assignment statistics.
"""
import os, sys, json, collections
import numpy as np
from scipy import sparse

MATRIX = sys.argv[1]
MAPTSV = sys.argv[2]
OUT    = sys.argv[3]
GTF    = sys.argv[4]
MAXLOCI = int(os.environ.get("GENE_MAX_LOCI", "100"))
os.makedirs(OUT, exist_ok=True)

kmers = [l.strip() for l in open(f"{MATRIX}/kmer_ids.txt")]
cells = [l.strip() for l in open(f"{MATRIX}/cell_barcodes.txt")]
nk, nc = len(kmers), len(cells)
print(f"{nk:,} k-mers x {nc:,} cells", flush=True)

# ---- k-mer -> gene ---------------------------------------------------------
# kmer_gene.tsv: kmer_row_index <TAB> chrom:pos <TAB> ENSG-or-"."
# (bedtools intersect -loj, so every alignment locus appears at least once)
loci  = collections.defaultdict(set)   # kmer row -> distinct alignment loci
genes = collections.defaultdict(set)   # kmer row -> distinct ENSG
with open(MAPTSV) as fh:
    for line in fh:
        a = line.rstrip("\n").split("\t")
        r = int(a[0])
        loci[r].add(a[1])
        if len(a) > 2 and a[2] not in (".", ""):
            genes[r].add(a[2])
loci = {r: len(v) for r, v in loci.items()}

assigned, n_multi, n_nogene, n_toomany = {}, 0, 0, 0
for r, gs in genes.items():
    if loci[r] > MAXLOCI:
        n_toomany += 1
    elif len(gs) == 1:
        assigned[r] = next(iter(gs))
    else:
        n_multi += 1
n_unaligned = nk - len(loci)
n_nogene = len(loci) - len(genes)
stats = dict(n_kmers=nk, n_cells=nc, n_unaligned=n_unaligned,
             n_aligned_no_gene=n_nogene, n_multi_gene=n_multi,
             n_over_max_loci=n_toomany, n_assigned=len(assigned),
             max_loci_cutoff=MAXLOCI)
print(json.dumps(stats, indent=1), flush=True)
if not assigned:
    sys.exit("no k-mers assigned to a gene — check the bowtie/bedtools stage")

gene_list = sorted(set(assigned.values()))
gene_ix = {g: i for i, g in enumerate(gene_list)}
row2gene = np.full(nk, -1, dtype=np.int32)
for r, g in assigned.items():
    row2gene[r] = gene_ix[g]
print(f"{len(gene_list):,} distinct genes", flush=True)

# ---- stream the mtx, summing k-mer counts within each gene -----------------
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v2_common import read_mtx_chunks, write_mtx

print("streaming kmer_matrix.mtx ...", flush=True)
rr, cc, vv = [], [], []
gen = read_mtx_chunks(f"{MATRIX}/kmer_matrix.mtx")
mr, mc, mnnz = next(gen)
print(f"  {mr:,} x {mc:,}, {mnnz:,} non-zeros", flush=True)
assert mr == nk and mc == nc, f"matrix dims {mr}x{mc} != labels {nk}x{nc}"
done = 0
for r0, c0, v in gen:
    g = row2gene[r0]
    keep = g >= 0
    rr.append(g[keep].astype(np.int32))
    cc.append(c0[keep].astype(np.int32))
    vv.append(v[keep].astype(np.int64))
    done += len(v)
    print(f"  ... {done:,}/{mnnz:,}", flush=True)
G = sparse.coo_matrix(
    (np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))),
    shape=(len(gene_list), nc), dtype=np.int64).tocsr()
G.sum_duplicates()
print(f"gene matrix {G.shape[0]:,} x {G.shape[1]:,}, {G.nnz:,} non-zeros", flush=True)

# ---- ENSG -> symbol --------------------------------------------------------
sym = {}
want = {g.split(".")[0] for g in gene_list}
with open(GTF) as fh:
    for line in fh:
        if line[0] == "#":
            continue
        f = line.split("\t", 9)
        if f[2] != "gene":
            continue
        attr = f[8]
        i = attr.find('gene_id "'); gid = attr[i + 9:attr.find('"', i + 9)].split(".")[0]
        if gid in want:
            j = attr.find('gene_name "')
            if j >= 0:
                sym[gid] = attr[j + 11:attr.find('"', j + 11)]
labels = [sym.get(g.split(".")[0], g) for g in gene_list]
# Seurat requires unique row names
seen = collections.Counter()
uniq = []
for L in labels:
    seen[L] += 1
    uniq.append(L if seen[L] == 1 else f"{L}.{seen[L]}")
print(f"{sum(1 for g in gene_list if g.split('.')[0] in sym):,} of {len(gene_list):,} "
      f"genes resolved to a symbol", flush=True)

write_mtx(f"{OUT}/matrix.mtx", G)
open(f"{OUT}/features.txt", "w").write("\n".join(uniq) + "\n")
open(f"{OUT}/cell_barcodes.txt", "w").write("\n".join(cells) + "\n")
with open(f"{OUT}/gene_ids.tsv", "w") as fh:
    fh.write("ensembl_id\tsymbol\tn_kmers\n")
    nkm = collections.Counter(assigned.values())
    for g, L in zip(gene_list, uniq):
        fh.write(f"{g}\t{L}\t{nkm[g]}\n")
stats["n_genes"] = len(gene_list)
stats["matrix_nnz"] = int(G.nnz)
stats["n_symbol_resolved"] = int(sum(1 for g in gene_list if g.split(".")[0] in sym))
json.dump(stats, open(f"{OUT}/gene_assignment_stats.json", "w"), indent=1)
print("ARM_GENE_DONE", flush=True)
