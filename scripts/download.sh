DATA_DIR="${PWD}/../benchmark_results/data"

if [ ! -d "$DATA_DIR" ]; then
        echo "Creating directory for benchmark result data."
        mkdir -p $DATA_DIR
fi

echo "=== Downloading benchmark results to ${DATA_DIR}... ==="

# main benchmark
wget https://zenodo.org/records/23667029/files/main_benchmark.zip?download=1 -O $DATA_DIR/main_benchmark.zip
unzip $DATA_DIR/main_benchmark.zip -d $DATA_DIR
rm -rf $DATA_DIR/main_benchmark.zip

# fm buffer
wget https://zenodo.org/records/23667029/files/fm_buffer.zip?download=1 -O $DATA_DIR/fm_buffer.zip
unzip $DATA_DIR/fm_buffer.zip -d $DATA_DIR
rm -rf $DATA_DIR/fm_buffer.zip

# small blocks
wget https://zenodo.org/records/23667029/files/small_blocks.zip?download=1 -O $DATA_DIR/small_blocks.zip
unzip $DATA_DIR/small_blocks.zip -d $DATA_DIR
rm -rf $DATA_DIR/small_blocks.zip

# vcycle step size
wget https://zenodo.org/records/23667029/files/vcycle_stepsize.zip?download=1 -O $DATA_DIR/vcycle_stepsize.zip
unzip $DATA_DIR/vcycle_stepsize.zip -d $DATA_DIR
rm -rf $DATA_DIR/vcycle_stepsize.zip

echo "=== Finished unpacking datasets to ${DATA_DIR} ==="