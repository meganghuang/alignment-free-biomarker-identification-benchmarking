#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=12G
#SBATCH --account=pi_mcdb

set -u
S=/u/scratch/m/mhuang/claude
FULL=$S/compare3/sckar_full
BASE=$S/compare3/sckar_v5
WORK=$(pwd)
export PATH="$S/scKAR/shimbin:$S/scKAR/envs/sckar_tools/bin:/u/home/m/mhuang/userApps/bin:$PATH"
export PYTHONNOUSERSITE=1
export R_LIBS_USER=""
mkdir -p $BASE/src $BASE/tmp $BASE/logs $BASE/noref/data/expression_matrix $BASE/ref/data/expression_matrix
export TMPDIR=$BASE/tmp
cp $WORK/kmer_matrix_merged.py $BASE/src/

echo "=== host $(hostname) partition ${SLURM_JOB_PARTITION:-?} cpus $SLURM_CPUS_PER_TASK start $(date) ==="
echo "--- preflight ---"
which python3
python3 -c "import scanpy,pandas,numpy;print('scanpy',scanpy.__version__,'numpy',numpy.__version__)"
nproc; free -g | sed -n 2p
LC_ALL=C sort -c -k1,1 $FULL/data/tpm_sum.csv && echo "tpm_sum sorted: yes" || echo "tpm_sum sorted: NO"
wc -l $FULL/data/tpm_sum.csv

# ---------- stage A: adjacency WITHOUT reference subtraction ----------
if [ -f $BASE/noref/data/adj/.done ]; then
  echo "[A] unfiltered adjacency already present, skipping"
else
  echo "[A] building unfiltered adjacency $(date)"
  cp -f $FULL/data/tpm_sum.csv $BASE/noref/data/tpm_sum.csv
  ln -sfn $FULL/data/jellyfish $BASE/noref/data/jellyfish
  cp -f $S/scKAR/repo/src/kmer-filtering/create_adj_list.cpp $BASE/src/
  cd $BASE/src
  g++ -O2 -std=c++17 -pthread create_adj_list.cpp -o create_adj_list
  mkdir -p $BASE/noref/data/adj
  if ! ./create_adj_list $BASE/noref/data > $BASE/logs/create_adj.log 2>&1; then
    echo "[A] create_adj_list FAILED"; tail -20 $BASE/logs/create_adj.log; exit 1
  fi
  touch $BASE/noref/data/adj/.done
  echo "[A] done $(date)"
fi
ls -lh $BASE/noref/data/adj
du -sh $BASE/noref/data/adj

# ---------- stage B: sort both adjacency sets by k-mer ----------
for ARM in noref ref; do
  if [ "$ARM" = "noref" ]; then IN="$BASE/noref/data/adj/adj_*.csv"; else IN="$FULL/data/adj/adj_*.filtered.csv"; fi
  OUTS=$BASE/tmp/${ARM}_sorted.csv
  if [ -s $OUTS ]; then echo "[B] $ARM already sorted"; else
    echo "[B] sorting $ARM $(date)"
    LC_ALL=C sort -t, -k1,1 -S 24G --parallel=8 -T $TMPDIR -o $OUTS $IN
    echo "[B] $ARM sorted $(date)"
  fi
  ls -lh $OUTS
done

# ---------- stage C: prevalence histograms (merged across chunks) ----------
for ARM in noref ref; do
  H=$BASE/logs/hist_${ARM}.json
  if [ -s $H ]; then echo "[C] $ARM histogram cached"; else
    echo "[C] histogram $ARM $(date)"
    python3 $BASE/src/kmer_matrix_merged.py hist $BASE/tmp/${ARM}_sorted.csv 5580 $H > $BASE/logs/hist_${ARM}.log 2>&1
    echo "[C] $ARM done $(date)"
  fi
  cat $H
  cp -f $H $WORK/
done

# ---------- stage D: pick one prevalence floor for both arms ----------
python3 - <<'PY' > $BASE/logs/floor.txt
import json
CAP = 600000
h = {a: json.load(open(f"/u/scratch/m/mhuang/claude/compare3/sckar_v5/logs/hist_{a}.json")) for a in ("noref","ref")}
floors = [56, 112, 279, 558, 1116]
chosen = None
for f in floors:
    big = max(h[a]["kmers_at_floor"][str(f)] for a in h)
    print(f"floor {f}: noref={h['noref']['kmers_at_floor'][str(f)]} ref={h['ref']['kmers_at_floor'][str(f)]} max={big}")
    if chosen is None and big <= CAP:
        chosen = f
if chosen is None:
    chosen = floors[-1]
    print(f"NOTE: no floor in the ladder fits under cap {CAP}; using {chosen}")
print(f"FLOOR={chosen}")
PY
cat $BASE/logs/floor.txt
cp -f $BASE/logs/floor.txt $WORK/
FLOOR=$(grep '^FLOOR=' $BASE/logs/floor.txt | cut -d= -f2)
echo "chosen prevalence floor: $FLOOR cells"

# ---------- stage E: build matrices and cluster, identical parameters ----------
for ARM in noref ref; do
  M=$BASE/$ARM/data/expression_matrix/kmer_abundance.csv
  if [ -s $M ]; then echo "[E] $ARM matrix cached"; else
    echo "[E] building $ARM matrix at floor $FLOOR $(date)"
    python3 $BASE/src/kmer_matrix_merged.py build $BASE/tmp/${ARM}_sorted.csv $FULL/data/tpm_sum.csv $FLOOR $M \
      > $BASE/logs/build_${ARM}.log 2>&1
    tail -2 $BASE/logs/build_${ARM}.log
  fi
  ls -lh $M
  if [ -s $BASE/$ARM/data/clustering_results/cluster.csv ]; then echo "[E] $ARM clustering cached"; else
    echo "[E] clustering $ARM (leiden, min_genes 10, min_cells 3, k=10, pcs=40, res=0.6) $(date)"
    cd $S/scKAR/repo/src/clustering
    if ! python3 graph-clustering.py $M leiden 10 3 10 40 0.6 > $BASE/logs/clust_${ARM}.log 2>&1; then
      echo "[E] clustering $ARM FAILED"; tail -25 $BASE/logs/clust_${ARM}.log
    fi
    echo "[E] $ARM clustering finished $(date)"
  fi
  if [ -s $BASE/$ARM/data/clustering_results/cluster.csv ]; then
    cp -f $BASE/$ARM/data/clustering_results/cluster.csv $WORK/cluster_${ARM}.csv
    echo "cluster sizes ($ARM):"; cut -d, -f2 $WORK/cluster_${ARM}.csv | tail -n +2 | sort | uniq -c | sort -rn
    echo "bipartitions ($ARM): $(ls -1 $BASE/$ARM/data/clustering_results/bipartitions 2>/dev/null | wc -l)"
  fi
  tail -5 $BASE/logs/build_${ARM}.log > $WORK/build_${ARM}.log 2>/dev/null || true
  tail -20 $BASE/logs/clust_${ARM}.log > $WORK/clust_${ARM}.log 2>/dev/null || true
done

echo "=== finished $(date) ==="
ls -lh $WORK/*.csv $WORK/*.json $WORK/*.log 2>/dev/null || true
