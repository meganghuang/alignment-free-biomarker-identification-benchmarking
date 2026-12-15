#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=16G
#SBATCH --account=pi_mcdb

set -eo pipefail
echo "=== comparison on $(hostname) $(date) ==="
S=/u/scratch/m/mhuang
PY=$S/claude/scKAR/envs/sckar_py/bin/python
RS=$S/claude/envs/seurat5_r44/bin/Rscript
STD=$S/scripts/bkc_counts/barcode_celltype_STD.csv
V1RDS=$S/claude/runs/15231823_seurat/plots/sample_seurat4.rds
COMMON=$S/claude/v2arms/common
mkdir -p $COMMON ./out

echo "=== per-barcode clusters from the v1-28mer-1perc Seurat object $(date) ==="
if [ ! -s $COMMON/v1_clusters.csv ]; then
  $RS extract_v1_clusters.R $V1RDS $COMMON/v1_clusters.csv
fi
head -3 $COMMON/v1_clusters.csv

echo "=== agreement against the standard arm and v1 $(date) ==="
ARGS=""
for a in geneclustering kmerassemblybeforematrix kmerassemblyaftermatrix; do
  f=$S/claude/v2arms/$a/seurat/clusters.csv
  if [ -s "$f" ]; then ARGS="$ARGS $a=$f"; else echo "MISSING $f"; fi
done
echo "arms: $ARGS"
$PY compare_arms.py ./out $STD $COMMON/v1_clusters.csv $ARGS
cp $COMMON/v1_clusters.csv ./out/
ls -lh ./out
echo "=== COMPARISON COMPLETE $(date) ==="
