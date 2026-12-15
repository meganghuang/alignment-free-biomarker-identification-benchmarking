#!/usr/bin/env python3
"""Shared helpers for the three v2 k-mer pipeline variant arms.

2-bit k-mer encoding, de Bruijn unitig construction, and matrix row collapse.
k is fixed at 28 to match the BKC run that produced the counts.
"""
import numpy as np

K = 28
_CODE = np.full(256, 255, dtype=np.uint8)
for b, v in zip(b"ACGT", range(4)):
    _CODE[b] = v
_DEC = np.frombuffer(b"ACGT", dtype=np.uint8)


def encode_block(arr_u8):
    """(n, K) uint8 ASCII -> (n,) uint64 2-bit codes. Rows containing a
    non-ACGT base come back flagged in the returned boolean mask."""
    codes = _CODE[arr_u8]
    bad = (codes == 255).any(axis=1)
    codes = np.where(codes == 255, 0, codes).astype(np.uint64)
    out = np.zeros(arr_u8.shape[0], dtype=np.uint64)
    for j in range(arr_u8.shape[1]):
        out = (out << np.uint64(2)) | codes[:, j]
    return out, ~bad


def encode_strings(seqs):
    a = np.frombuffer("".join(seqs).encode(), dtype=np.uint8).reshape(len(seqs), -1)
    return encode_block(a)


def decode(code, k=K):
    out = bytearray(k)
    c = int(code)
    for j in range(k - 1, -1, -1):
        out[j] = _DEC[c & 3]
        c >>= 2
    return out.decode()


def decode_many(codes, k=K):
    codes = np.asarray(codes, dtype=np.uint64)
    chars = np.empty((codes.size, k), dtype=np.uint8)
    c = codes.copy()
    for j in range(k - 1, -1, -1):
        chars[:, j] = _DEC[(c & np.uint64(3)).astype(np.uint8)]
        c >>= np.uint64(2)
    return chars


def neighbours(U, k=K):
    """For a SORTED unique uint64 k-mer array, return successor and predecessor
    index tables (n, 4) of int32, -1 where the neighbour is absent from the set.
    Self-edges (homopolymer loops) are removed."""
    n = U.size
    suf_mask = np.uint64((1 << (2 * (k - 1))) - 1)
    own = np.arange(n, dtype=np.int32)

    def lookup(cand):
        pos = np.searchsorted(U, cand)
        pos_c = np.clip(pos, 0, n - 1)
        hit = U[pos_c] == cand
        idx = np.where(hit, pos_c.astype(np.int32), np.int32(-1))
        return np.where(idx == own, np.int32(-1), idx)

    base_s = (U & suf_mask) << np.uint64(2)
    succ = np.stack([lookup(base_s | np.uint64(b)) for b in range(4)], axis=1)
    base_p = U >> np.uint64(2)
    pred = np.stack([lookup((np.uint64(b) << np.uint64(2 * (k - 1))) | base_p)
                     for b in range(4)], axis=1)
    return succ, pred


def unitigs(U, k=K, edge_ok=None):
    """Maximal non-branching paths through the de Bruijn graph on k-mer set U
    (sorted, unique, uint64). Returns a list of index paths.

    edge_ok(i, j) -> bool, optional, is consulted for every candidate k-1
    overlap edge; an edge it rejects is deleted from the graph before degrees
    are computed, which is how the per-cell correlation gate is applied.
    """
    n = U.size
    succ, pred = neighbours(U, k)

    if edge_ok is not None:
        si, sb = np.nonzero(succ >= 0)
        for i, b in zip(si.tolist(), sb.tolist()):
            j = int(succ[i, b])
            if not edge_ok(i, j):
                succ[i, b] = -1
        # rebuild pred consistently with the surviving successor edges
        pred = np.full_like(pred, -1)
        slot = np.zeros(n, dtype=np.int8)
        si, sb = np.nonzero(succ >= 0)
        for i, b in zip(si.tolist(), sb.tolist()):
            j = int(succ[i, b])
            if slot[j] < 4:
                pred[j, slot[j]] = i
                slot[j] += 1

    outdeg = (succ >= 0).sum(axis=1).astype(np.int8)
    indeg = (pred >= 0).sum(axis=1).astype(np.int8)
    nxt = np.where(outdeg == 1, succ.max(axis=1), np.int32(-1)).astype(np.int32)
    prv = np.where(indeg == 1, pred.max(axis=1), np.int32(-1)).astype(np.int32)

    # i extends to nxt[i] only if that successor has exactly one predecessor
    ext = nxt.copy()
    has = ext >= 0
    ext[has] = np.where(prv[ext[has]] == np.nonzero(has)[0].astype(np.int32),
                        ext[has], np.int32(-1))

    is_start = np.ones(n, dtype=bool)
    inner = ext[ext >= 0]
    is_start[inner] = False

    paths = []
    seen = np.zeros(n, dtype=bool)
    ext_l = ext.tolist()
    for i in np.nonzero(is_start)[0].tolist():
        path = [i]
        seen[i] = True
        j = ext_l[i]
        while j >= 0 and not seen[j]:
            path.append(j)
            seen[j] = True
            j = ext_l[j]
        paths.append(path)
    # anything left is on a pure cycle: break it at an arbitrary node
    for i in np.nonzero(~seen)[0].tolist():
        if seen[i]:
            continue
        path = [i]
        seen[i] = True
        j = ext_l[i]
        while j >= 0 and not seen[j]:
            path.append(j)
            seen[j] = True
            j = ext_l[j]
        paths.append(path)
    return paths


def path_sequence(path, U, k=K):
    chars = decode_many(U[np.asarray(path, dtype=np.int64)], k)
    return (chars[0].tobytes() + chars[1:, -1].tobytes()).decode()


def read_mtx_chunks(path, chunk=8_000_000):
    """Yield (row0, col0, val) int arrays from a MatrixMarket coordinate file.
    Indices are returned 0-based. Header dims are yielded first as a 3-tuple."""
    import pandas as pd
    with open(path) as fh:
        fh.readline()
        nr, nc, nnz = (int(x) for x in fh.readline().split())
    yield (nr, nc, nnz)
    it = pd.read_csv(path, sep=r"\s+", skiprows=2, header=None,
                     names=["r", "c", "v"], dtype=np.int64, chunksize=chunk)
    for df in it:
        a = df.to_numpy()
        yield (a[:, 0] - 1, a[:, 1] - 1, a[:, 2])


def write_mtx(path, M, dtype_int=True):
    """Write a scipy CSR/COO matrix as MatrixMarket coordinate integer general."""
    C = M.tocoo()
    order = np.lexsort((C.row, C.col))
    r = (C.row[order] + 1).astype(np.int64)
    cc = (C.col[order] + 1).astype(np.int64)
    v = C.data[order]
    v = v.astype(np.int64) if dtype_int else v
    with open(path, "wb") as fh:
        fh.write(b"%%MatrixMarket matrix coordinate integer general\n")
        fh.write(f"{M.shape[0]} {M.shape[1]} {len(v)}\n".encode())
        CH = 4_000_000
        for s in range(0, len(v), CH):
            blk = np.column_stack((r[s:s + CH], cc[s:s + CH], v[s:s + CH]))
            fh.write(b"".join(b"%d %d %d\n" % tuple(x) for x in blk.tolist()))
