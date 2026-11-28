cd -- "$(dirname -- "$(realpath -- "${BASH_SOURCE[0]}")")" || exit 1

MAX_JOBS=1  # Default: sequential execution

# Parse command-line arguments
while [[ $# -gt 0 ]]; do
    case "$1" in
        -j|--jobs)
            MAX_JOBS="$2"
            shift 2
            ;;
        -h|--help)
            echo "Usage: $0 [-j|--jobs N]"
            echo "  -j, --jobs N   Maximum parallel jobs (default: 1)"
            exit 0
            ;;
        *)
            echo "Unknown option: $1"
            exit 1
            ;;
    esac
done

run_parallel() {
    "$@" &

    while (( $(jobs -rp | wc -l) >= MAX_JOBS )); do
        wait -n
    done
}


DATA_DIR="${PWD}/../data"

if [ ! -d "$DATA_DIR" ]; then
        echo "Creating directory for benchmark result data."
        mkdir -p $DATA_DIR
fi

echo "=== Downloading benchmark results to ${DATA_DIR}... ==="

# random mixed changelists
wget https://zenodo.org/records/23667029/files/dynamic_hypergraph_changelists_mixed.zip?download=1 -O $DATA_DIR/dynamic_hypergraph_changelists_mixed.zip
unzip $DATA_DIR/dynamic_hypergraph_changelists_mixed.zip -d $DATA_DIR/random_mixed_changelists
rm -rf $DATA_DIR/dynamic_hypergraph_changelists_mixed.zip

# random walk changelists
wget https://zenodo.org/records/23667029/files/dynamic_hypergraph_changelists_random_walk.zip?download=1 -O $DATA_DIR/dynamic_hypergraph_changelists_random_walk.zip
unzip $DATA_DIR/dynamic_hypergraph_changelists_random_walk.zip -d $DATA_DIR/random_walk_changelists
rm -rf $DATA_DIR/dynamic_hypergraph_changelists_random_walk.zip 

# rta changelists
wget https://zenodo.org/records/23667029/files/dynamic_hypergraph_changelists_rta.zip?download=1 -O $DATA_DIR/dynamic_hypergraph_changelists_rta.zip
unzip $DATA_DIR/dynamic_hypergraph_changelists_rta.zip -d $DATA_DIR/rta_changelists
rm -rf $DATA_DIR/dynamic_hypergraph_changelists_rta.zip 


mkdir -p ../build || exit
cd ../build || exit

cmake .. --preset=default
make MtKaHyPar -j


RESULTS_DIR=benchmark_results/raw # Results will be stored in this directory

mkdir -p "../$RESULTS_DIR" || exit 

# SEEDS=(0 42 31415 271828 1618033)
# KS=(4 10 32)
SEEDS=(0)
KS=(4)

# ===============
# Main Benchmark
# ===============

GRAPH_DIRS_AND_CHANGELISTS_ENDINGS=(
  "random_mixed_changelists reduced_25.random_mixed_changes_20"
  "random_walk_changelists reduced_25_bfs.random_walk_changes_20"
  "rta_changelists reduced_25.rta_changes_20"
)

for graph_and_changelist in "${GRAPH_DIRS_AND_CHANGELISTS_ENDINGS[@]}"; do
  read -r GRAPH_DIR CHANGELIST_ENDING <<< "$graph_and_changelist"
  echo "Running benchmarks for graph directory: $GRAPH_DIR with changelist ending: $CHANGELIST_ENDING"
  mkdir -p "../$RESULTS_DIR/$GRAPH_DIR"
  for k in "${KS[@]}"; do
    for seed in "${SEEDS[@]}"; do
        for graph in $(ls $DATA_DIR/$GRAPH_DIR); do
          echo "Running Greedy Strategy for graph $graph with k=$k and seed=$seed"
          run_parallel ./mt-kahypar/application/MtKaHyPar -h $DATA_DIR/$GRAPH_DIR/$graph/$graph.hgr --d-changes-file $DATA_DIR/$GRAPH_DIR/$graph/${graph%.hgr}.$CHANGELIST_ENDING --preset-type=mutable -o km1 -k $k -e 0.03 -v 0 --p-enable-community-detection=0 --d-setup-moves-count 1 --d-strategy "greedy" --seed $seed --d-result-folder "../$RESULTS_DIR/$GRAPH_DIR/" --d-server 1
          echo "Incremental Refiner Strategy for graph $graph with k=$k and seed=$seed"
          run_parallel ./mt-kahypar/application/MtKaHyPar -h $DATA_DIR/$GRAPH_DIR/$graph/$graph.hgr --d-changes-file $DATA_DIR/$GRAPH_DIR/$graph/${graph%.hgr}.$CHANGELIST_ENDING --preset-type=mutable -o km1 -k $k -e 0.03 -v 0 --p-enable-community-detection=0 --d-setup-moves-count 1 --d-strategy "localFM_rebalance_vcycle" --d-sb-threshold 5 --d-fm-buffer -1 --seed $seed --d-result-folder "../$RESULTS_DIR/$GRAPH_DIR/" --d-stop-vcycle 0 --d-server 1
          echo "Running Vcycle 5% Strategy for graph $graph with k=$k and seed=$seed"
          run_parallel ./mt-kahypar/application/MtKaHyPar -h $DATA_DIR/$GRAPH_DIR/$graph/$graph.hgr --d-changes-file $DATA_DIR/$GRAPH_DIR/$graph/${graph%.hgr}.$CHANGELIST_ENDING --preset-type=mutable -o km1 -k $k -e 0.03 -v 0 --p-enable-community-detection=0 --d-setup-moves-count 1 --d-strategy "localFM_rebalance_vcycle" --d-sb-threshold 5 --d-fm-buffer 100 --seed $seed --d-result-folder "../$RESULTS_DIR/$GRAPH_DIR/" --d-vcycle-step-size-pct 0.05 --d-server 1
          echo "Running Vcycle 10% Strategy for graph $graph with k=$k and seed=$seed"
          run_parallel ./mt-kahypar/application/MtKaHyPar -h $DATA_DIR/$GRAPH_DIR/$graph/$graph.hgr --d-changes-file $DATA_DIR/$GRAPH_DIR/$graph/${graph%.hgr}.$CHANGELIST_ENDING --preset-type=mutable -o km1 -k $k -e 0.03 -v 0 --p-enable-community-detection=0 --d-setup-moves-count 1 --d-strategy "localFM_rebalance_vcycle" --d-sb-threshold 5 --d-fm-buffer 100 --seed $seed --d-result-folder "../$RESULTS_DIR/$GRAPH_DIR/" --d-vcycle-step-size-pct 0. --d-server 1
          echo "Running Local FM Strategy for graph $graph with k=$k and seed=$seed"
          run_parallel ./mt-kahypar/application/MtKaHyPar -h $DATA_DIR/$GRAPH_DIR/$graph/$graph.hgr --d-changes-file $DATA_DIR/$GRAPH_DIR/$graph/${graph%.hgr}.$CHANGELIST_ENDING --preset-type=mutable -o km1 -k $k -e 0.03 -v 0 --p-enable-community-detection=0 --d-setup-moves-count 1 --d-strategy "localFM_rebalance_vcycle" --d-sb-threshold 5 --d-fm-buffer 100 --seed $seed --d-result-folder "../$RESULTS_DIR/$GRAPH_DIR/" --d-stop-vcycle 0 --d-server 1
          echo "Running Greedy Vcycle 5% Strategy for graph $graph with k=$k and seed=$seed"
          run_parallel ./mt-kahypar/application/MtKaHyPar -h $DATA_DIR/$GRAPH_DIR/$graph/$graph.hgr --d-changes-file $DATA_DIR/$GRAPH_DIR/$graph/${graph%.hgr}.$CHANGELIST_ENDING --preset-type=mutable -o km1 -k $k -e 0.03 -v 0 --p-enable-community-detection=0 --d-setup-moves-count 1 --d-strategy "greedy_vcycle" --seed $seed --d-result-folder "../$RESULTS_DIR/$GRAPH_DIR/" --d-vcycle-step-size-pct 0.05 --d-server 1
          echo "Running Greedy Vcycle 10% Strategy for graph $graph with k=$k and seed=$seed"
          run_parallel ./mt-kahypar/application/MtKaHyPar -h $DATA_DIR/$GRAPH_DIR/$graph/$graph.hgr --d-changes-file $DATA_DIR/$GRAPH_DIR/$graph/${graph%.hgr}.$CHANGELIST_ENDING --preset-type=mutable -o km1 -k $k -e 0.03 -v 0 --p-enable-community-detection=0 --d-setup-moves-count 1 --d-strategy "greedy_vcycle" --seed $seed --d-result-folder "../$RESULTS_DIR/$GRAPH_DIR/" --d-vcycle-step-size-pct 0.1 --d-server 1
          echo "Running Static Repartition for graph $graph with k=$k and seed=$seed"
          run_parallel ./mt-kahypar/application/MtKaHyPar -h $DATA_DIR/$GRAPH_DIR/$graph/$graph.hgr --d-changes-file $DATA_DIR/$GRAPH_DIR/$graph/${graph%.hgr}.$CHANGELIST_ENDING --preset-type=mutable -o km1 -k $k -e 0.03 -v 0 --p-enable-community-detection=0 --d-setup-moves-count 1 --d-strategy "repartition" --seed $seed --d-result-folder "../$RESULTS_DIR/$GRAPH_DIR/"
        done
    done
  done
done

# ===================
# FM Buffer Benchmark
# ===================

GRAPH_DIR="random_mixed_changelists"
CHANGELIST_ENDING="reduced_25.random_mixed_changes_20"
FM_BUFFER_RESULTS_DIR="${RESULTS_DIR}/random_mixed_changelists_fm_buffer"

mkdir -p "../$FM_BUFFER_RESULTS_DIR" || exit

# fm buffer sizes
TS=(0 5 10 100 1000 10000)
for k in "${KS[@]}"; do
  for seed in "${SEEDS[@]}"; do
    for graph in $(ls $DATA_DIR/$GRAPH_DIR); do
      for t in "${TS[@]}"; do
        echo "Running benchmark for graph $graph with k=$k and seed=$seed and fm buffer size=$t"
        run_parallel ./mt-kahypar/application/MtKaHyPar -h $DATA_DIR/$GRAPH_DIR/$graph/$graph.hgr --d-changes-file $DATA_DIR/$GRAPH_DIR/$graph/${graph%.hgr}.$CHANGELIST_ENDING --preset-type=mutable -o km1 -k $k -e 0.03 -v 0 --p-enable-community-detection=0 --d-setup-moves-count 1 --d-strategy "localFM_rebalance_vcycle" --d-sb-threshold 5 --d-fm-buffer $t --d-vcycle-step-size-pct 0.1 --seed $seed --d-result-folder "../$FM_BUFFER_RESULTS_DIR/" --d-stop-vcycle 0
      done
    done
  done
done

# ======================
# Small Blocks Benchmark
# =====================

GRAPH_DIR="random_mixed_changelists"
CHANGELIST_ENDING="reduced_25.random_mixed_changes_20"
SMALL_BLOCKS_RESULTS_DIR="${RESULTS_DIR}/random_mixed_changelists_small_blocks"

mkdir -p "../$SMALL_BLOCKS_RESULTS_DIR" || exit

# Small block sizes
TAUS_SUFFIXES=(0 1 2 3 5 10 20 100 2147483647)

for k in "${KS[@]}"; do
  for seed in "${SEEDS[@]}"; do
    for graph in $(ls $DATA_DIR/$GRAPH_DIR); do
        for tau in "${TAUS_SUFFIXES[@]}"; do
          echo "Running benchmark for graph $graph with k=$k and seed=$seed and small block size=$tau"
          run_parallel ./mt-kahypar/application/MtKaHyPar -h $DATA_DIR/$GRAPH_DIR/$graph/$graph.hgr --d-changes-file $DATA_DIR/$GRAPH_DIR/$graph/${graph%.hgr}.$CHANGELIST_ENDING --preset-type=mutable -o km1 -k $k -e 0.03 -v 0 --p-enable-community-detection=0 --d-setup-moves-count 1 --d-strategy "localFM_rebalance_vcycle" --d-sb-threshold $tau --d-fm-buffer 100 --d-vcycle-step-size-pct 0.1 --seed $seed --d-result-folder "../$SMALL_BLOCKS_RESULTS_DIR/" --d-stop-vcycle 0 --d-output-file-suffix "sb_$tau"
      done
    done
  done
done

# ===========
# Vcycle Step
# ===========

GRAPH_DIR="random_mixed_changelists"
CHANGELIST_ENDING="reduced_25.random_mixed_changes_20"
VSTEP_RESULTS_DIR="${RESULTS_DIR}/random_mixed_changelists_vcycle_step"

mkdir -p "../$VSTEP_RESULTS_DIR" || exit

# Vcycle step sizes
VSTEPS=(0.01 0.05 0.1 0.2)

for k in "${KS[@]}"; do
  for seed in "${SEEDS[@]}"; do
    for graph in $(ls $DATA_DIR/$GRAPH_DIR); do
      for vstep in "${VSTEPS[@]}"; do
        echo "Running benchmark for graph $graph with k=$k and seed=$seed and vcycle step size=$vstep"
        run_parallel ./mt-kahypar/application/MtKaHyPar -h $DATA_DIR/$GRAPH_DIR/$graph/$graph.hgr --d-changes-file $DATA_DIR/$GRAPH_DIR/$graph/${graph%.hgr}.$CHANGELIST_ENDING --preset-type=mutable -o km1 -k $k -e 0.03 -v 0 --p-enable-community-detection=0 --d-setup-moves-count 1 --d-strategy "localFM_rebalance_vcycle" --d-sb-threshold 5 --d-fm-buffer 100 --d-vcycle-step-size-pct $vstep --seed $seed --d-result-folder "../$VSTEP_RESULTS_DIR/" --d-stop-vcycle 0
      done
      echo "Running static repartition for graph $graph with k=$k and seed=$seed"
      run_parallel ./mt-kahypar/application/MtKaHyPar -h $DATA_DIR/$GRAPH_DIR/$graph/$graph.hgr --d-changes-file $DATA_DIR/$GRAPH_DIR/$graph/${graph%.hgr}.$CHANGELIST_ENDING --preset-type=mutable -o km1 -k $k -e 0.03 -v 0 --p-enable-community-detection=0 --d-setup-moves-count 1 --d-strategy "repartition" --seed $seed --d-result-folder "../$VSTEP_RESULTS_DIR/"
    done
  done
done
