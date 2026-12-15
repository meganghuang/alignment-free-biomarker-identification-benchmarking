#!/usr/bin/env python3
"""v2-28mer-1perc-kmerassemblyaftermatrix: assemble the RETAINED k-mers into
unitigs after the matrix and the 1% prevalence filter, then collapse the matrix
rows onto contigs.

The per-cell count vectors exist at this stage, so the v1 arm's Pearson gate on
candidate k-1 overlap edges is applied, and swept over r for comparability with
the v1 report.
"""
import os, sys, json
import numpy as np
from scipy import sparse

MATRIX = sys.argv[1]
OUT    = sys.argv[2]
R_MIN  = float(os.environ.get("ASM_R", "0.8"))
SWEEP  = [float(x) for x in os.environ.get("ASM_SWEEP", "0.5,0.7,0.8,0.9").split(",")]
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v2_common import K, encode_strings, unitigs, path_sequence, read_mtx_chunks, write_mtx

kmers = [l.strip() for l in open(f"{MATRIX}/kmer_ids.txt")]
cells = [l.strip() for l in open(f"{MATRIX}/cell_barcodes.txt")]
nk, nc = len(kmers), len(cells)
print(f"{nk:,} k-mers x {nc:,} cells", flush=True)

codes, ok = encode_strings(kmers)
if not ok.all():
    print(f"WARNING: {int((~ok).sum())} k-mers contain non-ACGT and are dropped", flush=True)
order = np.argsort(codes[ok], kind="stable")
rows_in = np.nonzero(ok)[0][order]      # original matrix row for each sorted k-mer
U = codes[ok][order]
assert np.all(np.diff(U) > 0), "duplicate k-mers in kmer_ids.txt"
n = U.size

# ---- load the count matrix in the sorted-k-mer row order -------------------
print("loading kmer_matrix.mtx ...", flush=True)
newrow = np.full(nk, -1, dtype=np.int64)
newrow[rows_in] = np.arange(n)
rr, cc, vv = [], [], []
gen = read_mtx_chunks(f"{MATRIX}/kmer_matrix.mtx")
mr, mc, mnnz = next(gen)
assert mr == nk and mc == nc, f"matrix dims {mr}x{mc} != labels {nk}x{nc}"
print(f"  {mr:,} x {mc:,}, {mnnz:,} non-zeros", flush=True)
done = 0
for r0, c0, v in gen:
    nr = newrow[r0]
    keep = nr >= 0
    rr.append(nr[keep].astype(np.int32)); cc.append(c0[keep].astype(np.int32))
    vv.append(v[keep].astype(np.float32))
    done += len(v); print(f"  ... {done:,}/{mnnz:,}", flush=True)
M = sparse.csr_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))),
                      shape=(n, nc), dtype=np.float32)
del rr, cc, vv
print(f"matrix in assembly order: {M.shape[0]:,} x {M.shape[1]:,}, {M.nnz:,} nnz", flush=True)

# ---- Pearson gate on candidate overlap edges -------------------------------
nf = float(nc)
s1 = np.asarray(M.sum(axis=1)).ravel()
s2 = np.asarray(M.multiply(M).sum(axis=1)).ravel()
mean = s1 / nf
sd = np.sqrt(np.maximum(s2 / nf - mean ** 2, 0))
indptr, indices, data = M.indptr, M.indices, M.data
n_cand = 0
n_pass = {r: 0 for r in set(SWEEP) | {R_MIN}}

def pearson(i, j):
    ai, bi = indptr[i], indptr[i + 1]
    aj, bj = indptr[j], indptr[j + 1]
    if sd[i] <= 0 or sd[j] <= 0:
        return 0.0
    ii, jj = indices[ai:bi], indices[aj:bj]
    common, pi, pj = np.intersect1d(ii, jj, assume_unique=True, return_indices=True)
    dot = float(np.dot(data[ai:bi][pi], data[aj:bj][pj])) if common.size else 0.0
    return (dot / nf - mean[i] * mean[j]) / (sd[i] * sd[j])

_cache = {}
def gate(r):
    def f(i, j):
        global n_cand
        key = (i, j)
        if key not in _cache:
            _cache[key] = pearson(i, j)
            n_cand += 1
        v = _cache[key] >= r
        if v:
            n_pass[r] += 1
        return v
    return f

summary = {"k": K, "n_kmers": int(n), "n_cells": nc, "primary_r": R_MIN, "sweep": {}}
for r in sorted(set(SWEEP) | {R_MIN}):
    paths = unitigs(U, K, edge_ok=gate(r))
    lens = np.array([len(p) + K - 1 for p in paths])
    summary["sweep"][str(r)] = dict(n_contigs=len(paths),
                                    n_multi=int((lens > K).sum()),
                                    max_len=int(lens.max()),
                                    mean_len=round(float(lens.mean()), 1),
                                    n_ge_56bp=int((lens >= 2 * K).sum()))
    print(f"r>={r}: {len(paths):,} contigs, max {int(lens.max())} bp, "
          f"{int((lens > K).sum()):,} multi-k-mer", flush=True)
    if r == R_MIN:
        primary = paths
summary["candidate_edges"] = int(n_cand)
summary["edges_passed"] = {str(k): int(v) for k, v in n_pass.items()}

# ---- collapse matrix rows onto contigs -------------------------------------
primary.sort(key=lambda p: -len(p))
row2contig = np.empty(n, dtype=np.int32)
nkm = np.empty(len(primary), dtype=np.int32)
for ci, p in enumerate(primary):
    row2contig[np.asarray(p, dtype=np.int64)] = ci
    nkm[ci] = len(p)
S = sparse.csr_matrix((np.ones(n), (row2contig, np.arange(n))), shape=(len(primary), n))
C = (S @ M).tocsr()
C.data = np.rint(C.data).astype(np.int64)
C.eliminate_zeros()
print(f"contig matrix {C.shape[0]:,} x {C.shape[1]:,}, {C.nnz:,} nnz "
      f"(collapse {1 - len(primary)/n:.1%})", flush=True)

ids = [f"contig{i}_n{len(p)}_L{len(p)+K-1}" for i, p in enumerate(primary)]
write_mtx(f"{OUT}/matrix.mtx", C)
open(f"{OUT}/features.txt", "w").write("\n".join(ids) + "\n")
open(f"{OUT}/cell_barcodes.txt", "w").write("\n".join(cells) + "\n")
with open(f"{OUT}/contigs.fasta", "w") as fa, open(f"{OUT}/contigs.tsv", "w") as tb:
    tb.write("contig_id\tlength\tn_kmers\tn_cells\ttotal_count\tsequence\n")
    ncell = np.diff(C.indptr)
    tot = np.asarray(C.sum(axis=1)).ravel()
    for i, p in enumerate(primary):
        s = path_sequence(p, U, K)
        fa.write(f">{ids[i]}\n{s}\n")
        tb.write(f"{ids[i]}\t{len(s)}\t{len(p)}\t{ncell[i]}\t{int(tot[i])}\t{s}\n")
summary["n_contigs"] = len(primary)
summary["matrix_nnz"] = int(C.nnz)
summary["kmers_collapsed"] = int(n - len(primary))
json.dump(summary, open(f"{OUT}/assembly_summary.json", "w"), indent=1)
print("ARM_ASM_POST_DONE", flush=True)
