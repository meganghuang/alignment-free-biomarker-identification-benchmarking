#SBATCH --time=20:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=20G
#SBATCH --account=pi_mcdb

set -eo pipefail
echo "=== kmerassemblybeforematrix on $(hostname) partition $SLURM_JOB_PARTITION cpus $SLURM_CPUS_PER_TASK $(date) ==="
free -g | head -2
S=/u/scratch/m/mhuang
PY=$S/claude/scKAR/envs/sckar_py/bin/python
RS=$S/claude/envs/seurat5_r44/bin/Rscript
MATRIX=$S/claude/compare3/kmer_thresh/matrix_1perc
STD=$S/scripts/bkc_counts/barcode_celltype_STD.csv
GTF=$S/genomes/GRCh38/gencode.v41.annotation.gtf
ARM=$S/claude/v2arms/kmerassemblybeforematrix
mkdir -p $ARM
export R_LIBS=$S/claude/envs/rlib_presto:${R_LIBS:-}

echo "=== unitigs over the UNFILTERED BKC output, then contig matrix $(date) ==="
MIN_FRAC=0.01 BKC_CHUNK=20000000 $PY arm_asm_pre.py \
    $S/scripts/bkc_counts/bkc_output_28.txt \
    $MATRIX/cell_barcodes.txt $ARM/matrix $ARM/work
rm -rf $ARM/work

echo "=== Seurat $(date) ==="
V2_DIR=$ARM/matrix V2_OUT=$ARM/seurat V2_LABEL=v2-asm-before-matrix V2_STD_ANNOT=$STD \
  V2_THREADS=$SLURM_CPUS_PER_TASK $RS v2_seurat.R

echo "=== collecting deliverables $(date) ==="
mkdir -p ./out
cp $ARM/seurat/*.png $ARM/seurat/*.pdf $ARM/seurat/*.csv ./out/ 2>/dev/null || true
cp $ARM/matrix/*.json $ARM/matrix/*.tsv ./out/ 2>/dev/null || true
cp $ARM/matrix/features.txt ./out/features.txt 2>/dev/null || true
gzip -f ./out/cluster_markers.csv 2>/dev/null || true
gzip -f ./out/contigs.tsv 2>/dev/null || true
ls -lh ./out | head -40
echo "=== kmerassemblybeforematrix COMPLETE $(date) ==="
