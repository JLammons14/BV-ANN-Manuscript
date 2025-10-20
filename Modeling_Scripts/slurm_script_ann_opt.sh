#!/bin/bash
#SBATCH -J ANN_optimization                  # Job name
#SBATCH --nodes=1                            # Number of nodes
#SBATCH --ntasks-per-node=1                  # Number of tasks per node
#SBATCH --cpus-per-task=1                   # Number of CPU cores per task
#SBATCH --mem=1G                            # Total memory per node
#SBATCH -t 200:00:00                         # Time limit hrs:min:sec
#SBATCH -o batch_log/ANN_optimization-%j-%a.o          
#SBATCH -e batch_log/ANN_optimization-%j-%a.e         
#SBATCH --array=1-100                         # Job array size (adjust based on total combinations)

# Change to the directory where the job was submitted
cd $SLURM_SUBMIT_DIR

# Load required modules and activate the conda environment
module purge
eval "$(conda shell.bash hook)"


echo "SLURM_JOB_ID: $SLURM_JOB_ID"
echo "SLURM_ARRAY_TASK_ID: $SLURM_ARRAY_TASK_ID"
export CUDA_VISIBLE_DEVICES=-1
export TF_CPP_MIN_LOG_LEVEL=2


## Params
drop_args=(0 1)                             # Dropout options: 0 = No dropout, 1 = Dropout
seed_args=(1 2 3 4 5)                         # Seed indices corresponding to seed_array in Python script
subset_args=(1 2 3 4 5 6 7)               # Data subset indices (adjust based on your datasets)
nodes_layer1_args=(4 8 10 12 14 18 20 22 24 26 28 30 32 34 36 38)             # Number of nodes in the first hidden layer
nodes_layer2_args=(4 8 10 12 14 18 20 22 24 26 28 30 32 34 36 38)          # Number of nodes in the second hidden layer (0 for single-layer models)
batch_size_args=(0 1)                       # Batch size indices: 0 = 32, 1 = 16
reg_strength_args=(0.001 0.0001)            # Regularization strengths: 0.001 and 0.0001


## Loop through params
combinations=()

for drop_arg in "${drop_args[@]}"; do
  for seed_arg in "${seed_args[@]}"; do
    for subset_arg in "${subset_args[@]}"; do
      for nodes_layer1_arg in "${nodes_layer1_args[@]}"; do
        for nodes_layer2_arg in "${nodes_layer2_args[@]}"; do
          for batch_size_arg in "${batch_size_args[@]}"; do
            if [ "$drop_arg" -eq 1 ]; then
              
              for reg_strength in "${reg_strength_args[@]}"; do
                combinations+=("$drop_arg $seed_arg $subset_arg $nodes_layer1_arg $nodes_layer2_arg $batch_size_arg $reg_strength")
              done
            else
              
              combinations+=("$drop_arg $seed_arg $subset_arg $nodes_layer1_arg $nodes_layer2_arg $batch_size_arg 0.0")
            fi
          done
        done
      done
    done
  done
done

total_combinations=${#combinations[@]}
echo "Total valid parameter combinations: $total_combinations"


### Assigning params as jobs
combinations_per_task=$(( (total_combinations + SLURM_ARRAY_TASK_COUNT - 1) / SLURM_ARRAY_TASK_COUNT ))

# Determine the range of combinations for this array task
start_index=$(( (SLURM_ARRAY_TASK_ID - 1) * combinations_per_task ))
end_index=$(( SLURM_ARRAY_TASK_ID * combinations_per_task - 1 ))
if [ "$end_index" -ge "$total_combinations" ]; then
  end_index=$(( total_combinations - 1 ))
fi

echo "Processing combinations from index $start_index to $end_index"


## loop jobs
for idx in $(seq $start_index $end_index); do
  params=(${combinations[$idx]})
  drop_arg=${params[0]}
  seed_arg=${params[1]}
  subset_arg=${params[2]}
  nodes_layer1=${params[3]}
  nodes_layer2=${params[4]}
  batch_size_arg=${params[5]}
  reg_strength=${params[6]}

  echo "Running combination index $idx:"
  echo "drop_arg=$drop_arg, seed_arg=$seed_arg, subset_arg=$subset_arg, nodes_layer1=$nodes_layer1, nodes_layer2=$nodes_layer2, batch_size_arg=$batch_size_arg, reg_strength=$reg_strength"

  # Execute the Python script with the specified arguments
  python ANN_opt_script.py \
    $drop_arg \
    $seed_arg \
    $subset_arg \
    $nodes_layer1 \
    $nodes_layer2 \
    $batch_size_arg \
    $reg_strength
done

