#!/usr/bin/env python3

import sys
import os
from collections import defaultdict

# ---------------------------------------------------------------------
# Command-line arguments
# ---------------------------------------------------------------------

if len(sys.argv) != 4:
    print("Usage: python txt_to_mtx.py <input_file> <min_frac> <output_name>")
    sys.exit(1)

INPUT_FILE = sys.argv[1]
MIN_FRAC = float(sys.argv[2])
OUTPUT_NAME = sys.argv[3]

if not os.path.isfile(INPUT_FILE):
    print(f"Error: Input file '{INPUT_FILE}' not found.")
    sys.exit(1)

# ---------------------------------------------------------------------
# Output directory (next to input file)
# ---------------------------------------------------------------------

BASE_DIR = os.path.dirname(os.path.abspath(INPUT_FILE))
OUTPUT_DIR = os.path.join(BASE_DIR, f"matrix_{OUTPUT_NAME}")
os.makedirs(OUTPUT_DIR, exist_ok=True)

MATRIX_FILE = os.path.join(OUTPUT_DIR, "kmer_matrix.mtx")
ROWS_FILE = os.path.join(OUTPUT_DIR, "kmer_ids.txt")
COLS_FILE = os.path.join(OUTPUT_DIR, "cell_barcodes.txt")

# ---------------------------------------------------------------------
# First pass: collect barcodes and kmer -> set(barcodes)
# ---------------------------------------------------------------------

kmer_barcodes = defaultdict(set)
barcodes = set()

with open(INPUT_FILE) as f:
    for line in f:
        if not line.strip():
            continue
        _, barcode, kmer, count = line.strip().split()
        barcodes.add(barcode)
        kmer_barcodes[kmer].add(barcode)

num_barcodes = len(barcodes)
num_kmers_original = len(kmer_barcodes)
min_barcodes = max(1, int(MIN_FRAC * num_barcodes))

print(f"Total barcodes: {num_barcodes}")
print(f"Original k-mers: {num_kmers_original}")
print(f"Min barcodes per k-mer: {min_barcodes}")

# ---------------------------------------------------------------------
# Filter k-mers
# ---------------------------------------------------------------------

kept_kmers = {
    kmer for kmer, bcs in kmer_barcodes.items()
    if len(bcs) >= min_barcodes
}

num_kmers_kept = len(kept_kmers)
fraction_kept = num_kmers_kept / num_kmers_original if num_kmers_original else 0

print(
    f"K-mers kept: {num_kmers_kept} / {num_kmers_original} "
    f"({fraction_kept:.4f})"
)

# ---------------------------------------------------------------------
# Assign indices
# ---------------------------------------------------------------------

barcode_list = sorted(barcodes)
kmer_list = sorted(kept_kmers)

barcode_to_col = {bc: i + 1 for i, bc in enumerate(barcode_list)}
kmer_to_row = {km: i + 1 for i, km in enumerate(kmer_list)}

# ---------------------------------------------------------------------
# Second pass: build sparse matrix
# ---------------------------------------------------------------------

matrix = defaultdict(int)

with open(INPUT_FILE) as f:
    for line in f:
        if not line.strip():
            continue
        _, barcode, kmer, count = line.strip().split()
        if kmer not in kept_kmers:
            continue

        row = kmer_to_row[kmer]
        col = barcode_to_col[barcode]
        matrix[(row, col)] += int(count)

# ---------------------------------------------------------------------
# Write Matrix Market file
# ---------------------------------------------------------------------

with open(MATRIX_FILE, "w") as out:
    out.write("%%MatrixMarket matrix coordinate integer general\n")
    out.write(f"{len(kmer_list)} {len(barcode_list)} {len(matrix)}\n")
    for (row, col), val in matrix.items():
        out.write(f"{row} {col} {val}\n")

# ---------------------------------------------------------------------
# Write row / column labels
# ---------------------------------------------------------------------

with open(ROWS_FILE, "w") as f:
    for km in kmer_list:
        f.write(km + "\n")

with open(COLS_FILE, "w") as f:
    for bc in barcode_list:
        f.write(bc + "\n")

# ---------------------------------------------------------------------
# Done
# ---------------------------------------------------------------------

print(f"Done. Files written to: {OUTPUT_DIR}")
