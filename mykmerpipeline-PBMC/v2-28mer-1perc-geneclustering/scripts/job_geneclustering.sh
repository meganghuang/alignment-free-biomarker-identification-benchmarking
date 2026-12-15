#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=16G
#SBATCH --account=pi_mcdb

set -eo pipefail
echo "=== geneclustering on $(hostname) partition $SLURM_JOB_PARTITION cpus $SLURM_CPUS_PER_TASK $(date) ==="
free -g | head -2
S=/u/scratch/m/mhuang
PY=$S/claude/scKAR/envs/sckar_py/bin/python
RS=$S/claude/envs/seurat5_r44/bin/Rscript
MATRIX=$S/claude/compare3/kmer_thresh/matrix_1perc
STD=$S/scripts/bkc_counts/barcode_celltype_STD.csv
GTF=$S/genomes/GRCh38/gencode.v41.annotation.gtf
ARM=$S/claude/v2arms/geneclustering
mkdir -p $ARM
export R_LIBS=$S/claude/envs/rlib_presto:${R_LIBS:-}

echo "=== bowtie + bedtools on all $(wc -l < $MATRIX/kmer_ids.txt) retained k-mers $(date) ==="
bash align_kmers.sh $MATRIX/kmer_ids.txt $ARM/aln $SLURM_CPUS_PER_TASK 100

echo "=== collapse matrix rows to genes $(date) ==="
$PY arm_gene.py $MATRIX $ARM/aln/kmer_gene.tsv $ARM/matrix $GTF

echo "=== Seurat $(date) ==="
V2_DIR=$ARM/matrix V2_OUT=$ARM/seurat V2_LABEL=v2-geneclustering V2_STD_ANNOT=$STD \
  V2_THREADS=$SLURM_CPUS_PER_TASK $RS v2_seurat.R

echo "=== collecting deliverables $(date) ==="
mkdir -p ./out
cp $ARM/seurat/*.png $ARM/seurat/*.pdf $ARM/seurat/*.csv ./out/ 2>/dev/null || true
cp $ARM/matrix/*.json $ARM/matrix/*.tsv ./out/ 2>/dev/null || true
cp $ARM/matrix/features.txt ./out/features.txt 2>/dev/null || true
gzip -f ./out/cluster_markers.csv 2>/dev/null || true
cp $ARM/aln/bowtie.log ./out/ 2>/dev/null || true
ls -lh ./out | head -40
echo "=== geneclustering COMPLETE $(date) ==="
