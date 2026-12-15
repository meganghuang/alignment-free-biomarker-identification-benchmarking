#!/usr/bin/env python3
"""v2-28mer-1perc-kmerassemblybeforematrix: assemble unitigs from the UNFILTERED
BKC k-mer output, then build the count matrix on contigs and apply the 1%
prevalence floor to contigs rather than to k-mers.

No count matrix exists at assembly time, so the v1 arm's per-cell Pearson gate
cannot be evaluated here. Contigs are maximal non-branching paths of the de
Bruijn graph on the full k-mer set -- the standard unitig definition.

Pass 1 converts the 17.5 GB BKC text to a columnar binary store so every later
step is vectorised.
"""
import os, sys, json, time
import numpy as np
from scipy import sparse

BKC    = sys.argv[1]
BCFILE = sys.argv[2]
OUT    = sys.argv[3]
WORK   = sys.argv[4]
MIN_FRAC = float(os.environ.get("MIN_FRAC", "0.01"))
CHUNK    = int(os.environ.get("BKC_CHUNK", "20000000"))
os.makedirs(OUT, exist_ok=True); os.makedirs(WORK, exist_ok=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v2_common import K, encode_block, unitigs, path_sequence, write_mtx
import pandas as pd

t0 = time.time()
def log(m): print(f"[{time.time()-t0:7.1f}s] {m}", flush=True)

cells = [l.strip() for l in open(BCFILE)]
nc = len(cells)
bc_codes, bok = encode_block(np.frombuffer("".join(cells).encode(),
                                           dtype=np.uint8).reshape(nc, -1))
assert bok.all(), "non-ACGT barcode"
bc_sort = np.argsort(bc_codes); bc_sorted = bc_codes[bc_sort]
log(f"{nc:,} barcodes")

# ---- pass 1: text -> columnar binary --------------------------------------
fk = open(f"{WORK}/kmer.u64", "wb"); fb = open(f"{WORK}/bc.i32", "wb")
fv = open(f"{WORK}/cnt.i32", "wb")
nrec = nbad = 0
it = pd.read_csv(BKC, sep="\t", header=None, usecols=[1, 2, 3],
                 names=["lane", "bc", "kmer", "cnt"], chunksize=CHUNK,
                 dtype={"bc": str, "kmer": str, "cnt": np.int64}, engine="c")
for ci, df in enumerate(it):
    kb = np.array(df["kmer"].to_numpy(), dtype=f"S{K}").view(np.uint8).reshape(-1, K)
    kc, ok = encode_block(kb)
    bb = np.array(df["bc"].to_numpy(), dtype="S16").view(np.uint8).reshape(-1, 16)
    bcc, bok2 = encode_block(bb)
    pos = np.searchsorted(bc_sorted, bcc)
    pos_c = np.clip(pos, 0, nc - 1)
    hit = bc_sorted[pos_c] == bcc
    keep = ok & bok2 & hit
    nbad += int((~keep).sum()); nrec += int(keep.sum())
    fk.write(kc[keep].tobytes())
    fb.write(bc_sort[pos_c[keep]].astype(np.int32).tobytes())
    fv.write(df["cnt"].to_numpy()[keep].astype(np.int32).tobytes())
    log(f"  chunk {ci}: {nrec:,} records kept")
fk.close(); fb.close(); fv.close()
log(f"pass 1 done: {nrec:,} records, {nbad:,} dropped (non-ACGT or unknown barcode)")

kmer = np.memmap(f"{WORK}/kmer.u64", dtype=np.uint64, mode="r")
U = np.unique(np.asarray(kmer))
n = U.size
log(f"{n:,} distinct {K}-mers in the unfiltered BKC output")

# ---- unitigs over the whole k-mer set --------------------------------------
paths = unitigs(U, K)
paths.sort(key=lambda p: -len(p))
npath = len(paths)
lens = np.array([len(p) + K - 1 for p in paths])
log(f"{npath:,} unitigs (collapse {1 - npath/n:.1%}), max {int(lens.max())} bp, "
    f"{int((lens > K).sum()):,} multi-k-mer")

row2contig = np.empty(n, dtype=np.int32)
for ci, p in enumerate(paths):
    row2contig[np.asarray(p, dtype=np.int64)] = ci

# ---- aggregate per-cell counts onto contigs --------------------------------
bcol = np.memmap(f"{WORK}/bc.i32", dtype=np.int32, mode="r")
vcol = np.memmap(f"{WORK}/cnt.i32", dtype=np.int32, mode="r")
rows = np.empty(nrec, dtype=np.int32)
STEP = 50_000_000
for s in range(0, nrec, STEP):
    e = min(s + STEP, nrec)
    rows[s:e] = row2contig[np.searchsorted(U, np.asarray(kmer[s:e]))]
log("record -> contig mapping done")
C = sparse.coo_matrix((np.asarray(vcol, dtype=np.int64),
                       (rows, np.asarray(bcol))),
                      shape=(npath, nc), dtype=np.int64).tocsr()
C.sum_duplicates()
log(f"contig matrix {C.shape[0]:,} x {C.shape[1]:,}, {C.nnz:,} nnz")

# ---- 1% prevalence floor, applied to contigs -------------------------------
ncell = np.diff(C.indptr)
min_cells = max(1, int(MIN_FRAC * nc))
keep = np.nonzero(ncell >= min_cells)[0]
Cf = C[keep]
log(f"prevalence floor >= {min_cells} cells: {len(keep):,} / {npath:,} contigs retained "
    f"({len(keep)/npath:.4%}), {Cf.nnz:,} nnz")

ids = [f"contig{i}_n{len(paths[i])}_L{len(paths[i])+K-1}" for i in keep.tolist()]
write_mtx(f"{OUT}/matrix.mtx", Cf)
open(f"{OUT}/features.txt", "w").write("\n".join(ids) + "\n")
open(f"{OUT}/cell_barcodes.txt", "w").write("\n".join(cells) + "\n")
ncf = np.diff(Cf.indptr); totf = np.asarray(Cf.sum(axis=1)).ravel()
with open(f"{OUT}/contigs.fasta", "w") as fa, open(f"{OUT}/contigs.tsv", "w") as tb:
    tb.write("contig_id\tlength\tn_kmers\tn_cells\ttotal_count\tsequence\n")
    for j, i in enumerate(keep.tolist()):
        s = path_sequence(paths[i], U, K)
        fa.write(f">{ids[j]}\n{s}\n")
        tb.write(f"{ids[j]}\t{len(s)}\t{len(paths[i])}\t{ncf[j]}\t{int(totf[j])}\t{s}\n")

json.dump(dict(k=K, n_records=int(nrec), n_dropped=int(nbad), n_cells=nc,
               n_kmers_total=int(n), n_unitigs=int(npath),
               kmers_collapsed=int(n - npath),
               max_contig_len=int(lens.max()),
               n_multi_kmer=int((lens > K).sum()),
               min_frac=MIN_FRAC, min_cells=int(min_cells),
               n_contigs_retained=int(len(keep)),
               matrix_nnz=int(Cf.nnz), gate="none (no count matrix at assembly time)"),
          open(f"{OUT}/assembly_summary.json", "w"), indent=1)
log("ARM_ASM_PRE_DONE")
