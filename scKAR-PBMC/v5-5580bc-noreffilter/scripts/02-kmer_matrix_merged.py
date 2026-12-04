#!/usr/bin/env python3
"""kmer_matrix_merged.py - prevalence-filtered k-mer x cell matrix, merged across adjacency chunks.

scKAR's create_adj_list flushes its k-mer map every ~2 GB of input, so each
adj_*.csv covers only a block of consecutive cells and a single k-mer's counts
are split across up to one row per chunk.  Filtering those rows independently
(as 01-build_kmer_matrix.py does) yields block-local features and partitions the
cells by chunk boundary.  This script groups the rows of a k-mer-sorted
concatenation of the adjacency files, so prevalence is counted over all cells
and each k-mer contributes exactly one row.

Modes
  hist  SORTED_ADJ N_CELLS OUT_JSON      - prevalence distribution only, no matrix
  build SORTED_ADJ TPM_SUM MIN_CELLS OUT - dense matrix in expression.csv layout
"""
import sys, json, collections


def groups(path):
    """Yield (kmer, [(cell_idx, value), ...]) from a file sorted on field 1."""
    cur, pairs, nrows = None, [], 0
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split(",")
            kmer = parts[0]
            if kmer != cur:
                if cur is not None:
                    yield cur, pairs, nrows
                cur, pairs, nrows = kmer, [], 0
            it = iter(parts[1:])
            pairs.extend(zip(it, it))
            nrows += 1
    if cur is not None:
        yield cur, pairs, nrows


def mode_hist(path, n_cells, out_json):
    floors = [2, 5, 10, 28, 56, 112, 279, 558, 1116]
    at_floor = collections.Counter()
    lines = uniq = multi = 0
    max_rows = 0
    total_prev = 0
    for kmer, pairs, nrows in groups(path):
        prev = len(pairs)
        uniq += 1
        lines += nrows
        total_prev += prev
        if nrows > 1:
            multi += 1
        max_rows = max(max_rows, nrows)
        for f in floors:
            if prev >= f:
                at_floor[f] += 1
        if uniq % 2000000 == 0:
            print(f"  scanned uniq={uniq} lines={lines}", flush=True)
    out = {"lines": lines, "unique_kmers": uniq, "kmers_split_across_chunks": multi,
           "max_chunk_rows_per_kmer": max_rows,
           "mean_prevalence": total_prev / uniq if uniq else 0,
           "n_cells": n_cells,
           "kmers_at_floor": {str(f): at_floor[f] for f in floors}}
    print(json.dumps(out, indent=2), flush=True)
    with open(out_json, "w") as fh:
        json.dump(out, fh, indent=2)


def mode_build(path, tpm_sum, min_cells, out):
    barcodes = [l.split("\t")[0] for l in open(tpm_sum)]
    n_cells = len(barcodes)
    print(f"cells={n_cells} min_cells={min_cells}", flush=True)
    kept = scanned = 0
    with open(out, "w") as o:
        o.write("," + ",".join(barcodes) + "\n")
        for kmer, pairs, _ in groups(path):
            scanned += 1
            if len(pairs) < min_cells:
                continue
            row = ["0"] * n_cells
            for idx, val in pairs:
                row[int(idx)] = val
            o.write(kmer + "," + ",".join(row) + "\n")
            kept += 1
            if kept % 20000 == 0:
                print(f"  kept={kept} scanned={scanned}", flush=True)
    print(f"scanned={scanned} kept={kept} min_cells={min_cells}", flush=True)


if __name__ == "__main__":
    m = sys.argv[1]
    if m == "hist":
        mode_hist(sys.argv[2], int(sys.argv[3]), sys.argv[4])
    elif m == "build":
        mode_build(sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5])
    else:
        sys.exit("mode must be hist or build")
