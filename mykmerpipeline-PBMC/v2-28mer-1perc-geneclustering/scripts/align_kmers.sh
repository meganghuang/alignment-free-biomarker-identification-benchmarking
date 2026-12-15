#!/bin/bash
# align_kmers.sh <kmer_ids.txt> <outdir> <threads> [max_alignments]
# Writes <outdir>/kmer_gene.tsv : kmer_row_index <TAB> chrom:pos <TAB> ENSG-or-"."
set -eo pipefail
IDS=$1; OUT=$2; THREADS=${3:-8}; MAXA=${4:-100}
REF=/u/scratch/m/mhuang/genomes/GRCh38/GCA_000001405.15_GRCh38_no_alt_analysis_set
GENES=/u/scratch/m/mhuang/scripts/kmer_bedtools_work/genes.sorted.bed
BOWTIE=/u/home/m/mhuang/.local/bin/bowtie
BEDTOOLS=/u/home/m/mhuang/bedtools2/bin/bedtools
mkdir -p "$OUT"

# FASTA named by 0-based row index, so the SAM stays small
awk '{print ">" NR-1 "\n" $0}' "$IDS" > "$OUT/kmers.fa"
echo "FASTA records: $(grep -c '^>' "$OUT/kmers.fa")"

# -v 0 exact matches, -a all of them, -m caps hyper-repetitive k-mers
# (poly-A and similar would otherwise emit millions of alignments each)
"$BOWTIE" -f -S -v 0 -a -m "$MAXA" --best -p "$THREADS" -x "$REF" \
    "$OUT/kmers.fa" "$OUT/kmers.sam" 2> "$OUT/bowtie.log"
tail -8 "$OUT/bowtie.log"

awk -F'\t' 'BEGIN{OFS="\t"} $1!~/^@/ && and($2,4)==0 {print $3, $4-1, $4+27, $1}' \
    "$OUT/kmers.sam" | sort -k1,1 -k2,2n > "$OUT/kmers.bed"
echo "alignment loci: $(wc -l < "$OUT/kmers.bed")"

# NOT -sorted: genes.sorted.bed is in lexicographic chromosome order while
# genome.sizes is karyotypic, so sorted mode streams chr1 then exits 1 at chr2 --
# leaving a plausible-looking but single-chromosome output file. Unsorted mode
# loads the 2.8 MB gene BED into memory and exits 0 with the complete join.
"$BEDTOOLS" intersect -a "$OUT/kmers.bed" -b "$GENES" -loj \
  | awk -F'\t' 'BEGIN{OFS="\t"} {print $4, $1":"$2, $8}' \
  | sort -u > "$OUT/kmer_gene.tsv"
echo "kmer_gene.tsv rows: $(wc -l < "$OUT/kmer_gene.tsv")"
rm -f "$OUT/kmers.sam"
