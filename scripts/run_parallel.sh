#!/bin/bash

# =============================================================================
# Parallel Job Runner for EVENT2 Analysis
# =============================================================================
# This script runs multiple parallel jobs of an analysis with automatic:
# - Event distribution across jobs
# - Reproducible seed generation
# - Sequential output folder naming
# - Multithreading support
# =============================================================================

# ======================== CONFIGURATION ======================================

# Path to the analysis executable
EXECUTABLE="../analyses/thetag/thetag"

# Number of events per job
EVENTS_PER_JOB=500000

# Number of parallel jobs
NUM_JOBS=20

# Extra arguments to pass to the executable
EXTRA_ARGS="-beta 0"

# Output directory prefix (folders will be named: output_001, output_002, ...)
OUTPUT_PREFIX="output"

# Maximum number of concurrent jobs (for CPU throttling)
MAX_CONCURRENT=10

# Starting job index: auto-detects last output folder and continues from there
# Set to 1 to start fresh, or leave as "auto" to continue from last folder
# Example: if output_020 exists, next batch will start at output_021
START_JOB_INDEX="auto"

# Seed offset: adds this value to all seeds from the table
# Change this value between runs to get different seeds without overlap
# Example: SEED_OFFSET=0 for first run, SEED_OFFSET=100000 for second run
SEED_OFFSET=0

# =============================================================================

# Seed table for uncorrelated random number generation
# Inspired by seed_table.h - provides pairs of uncorrelated seeds
# Each entry is a pair (seed1, seed2) that are statistically independent
SEED_TABLE=(
  # Index 0-1
  12345 67890
  # Index 2-3
  24680 13579
  # Index 4-5
  11111 22222
  # Index 6-7
  33333 44444
  # Index 8-9
  55555 66666
  # Index 10-11
  77777 88888
  # Index 12-13
  99999 10101
  # Index 14-15
  20202 30303
  # Index 16-17
  40404 50505
  # Index 18-19
  60606 70707
  # Index 20-21
  80808 90909
  # Index 22-23
  11223 34455
  # Index 24-25
  66778 89900
  # Index 26-27
  12321 23432
  # Index 28-29
  34543 45654
  # Index 30-31
  56765 67876
  # Index 32-33
  78987 89098
  # Index 34-35
  90109 10210
  # Index 36-37
  21321 32432
  # Index 38-39
  43543 54654
  # Index 40-41
  76543 21098
  # Index 42-43
  87654 32109
  # Index 44-45
  98765 43210
  # Index 46-47
  13698 74125
  # Index 48-49
  25814 96307
  # Index 50-51
  36925 18520
  # Index 52-53
  47036 29631
  # Index 54-55
  58147 30742
  # Index 56-57
  69258 41853
  # Index 58-59
  70369 52964
)

# Function to get seed pair from table with combination scheme
# Usage: get_seeds <job_index>
# Returns: seed1 and seed2 via global variables SEED1 and SEED2
#
# Combination scheme:
# - For job_index <= num_pairs: use table directly (jobs 1-30)
# - For job_index > num_pairs: combine two different table entries
#   * seed1 comes from entry at index i1 (first seed of pair i1)
#   * seed2 comes from entry at index i2 (second seed of pair i2)
#   * Skip diagonal where i1 == i2 to avoid duplicates
#
# This allows for num_pairs * (num_pairs - 1) = 870 unique combinations for 30 pairs
get_seeds() {
  local job_index=$1
  local table_size=${#SEED_TABLE[@]}
  local num_pairs=$((table_size / 2))

  if [ $job_index -le $num_pairs ]; then
    # Direct lookup for first 30 jobs
    local array_index=$(((job_index - 1) * 2))
    SEED1=$((${SEED_TABLE[$array_index]} + SEED_OFFSET))
    SEED2=$((${SEED_TABLE[$((array_index + 1))]} + SEED_OFFSET))
  else
    # Combination scheme for jobs beyond the table size
    # Map job_index to a unique combination, skipping diagonal (i1 == i2)
    local adjusted_index=$((job_index - num_pairs - 1))
    local i1=$((adjusted_index / (num_pairs - 1)))
    local i2=$((adjusted_index % (num_pairs - 1)))

    # Skip diagonal: if i2 >= i1, increment i2 to skip the duplicate
    if [ $i2 -ge $i1 ]; then
      i2=$((i2 + 1))
    fi

    # Get seed1 from pair i1 (first seed of the pair)
    local array_index1=$((i1 * 2))
    SEED1=$((${SEED_TABLE[$array_index1]} + SEED_OFFSET))

    # Get seed2 from pair i2 (second seed of the pair)
    local array_index2=$((i2 * 2 + 1))
    SEED2=$((${SEED_TABLE[$array_index2]} + SEED_OFFSET))
  fi
}

# Auto-detect starting job index if set to "auto"
if [ "$START_JOB_INDEX" = "auto" ]; then
  # Find the highest numbered output directory
  MAX_EXISTING=0
  for dir in ${OUTPUT_PREFIX}_*; do
    if [ -d "$dir" ]; then
      # Extract number from directory name (e.g., output_042 -> 42)
      NUM=$(echo "$dir" | sed "s/^${OUTPUT_PREFIX}_0*//")
      if [[ "$NUM" =~ ^[0-9]+$ ]] && [ "$NUM" -gt "$MAX_EXISTING" ]; then
        MAX_EXISTING=$NUM
      fi
    fi
  done
  START_JOB_INDEX=$((MAX_EXISTING + 1))
  echo "Auto-detected starting index: $START_JOB_INDEX"
else
  echo "Using manual starting index: $START_JOB_INDEX"
fi

# Calculate total events
TOTAL_EVENTS=$((EVENTS_PER_JOB * NUM_JOBS))

echo "========================================"
echo "Parallel Job Configuration"
echo "========================================"
echo "Executable:        $EXECUTABLE"
echo "Total Events:      $TOTAL_EVENTS"
echo "Number of Jobs:    $NUM_JOBS"
echo "Events per Job:    $EVENTS_PER_JOB"
echo "Max Concurrent:    $MAX_CONCURRENT"
echo "Extra Arguments:   $EXTRA_ARGS"
echo "Starting Index:    $START_JOB_INDEX"
echo "Seed Offset:       $SEED_OFFSET"
echo "========================================"
echo ""

# Function to run a single job
run_job() {
  local job_id=$1
  local events=$2
  local seed1=$3
  local seed2=$4
  local output_dir=$5
  local log_file="${output_dir}/${seed1}_${seed2}.log"

  echo "[Job $job_id] Starting with $events events (seeds: $seed1, $seed2) -> $output_dir"

  # Redirect all output to log file
  {
    echo "========================================"
    echo "Job $job_id Execution Log"
    echo "========================================"
    echo "Started: $(date)"
    echo "Events: $events"
    echo "Seed1: $seed1"
    echo "Seed2: $seed2"
    echo "Output Directory: $output_dir"
    echo "Command: $EXECUTABLE -nev $events -seed1 $seed1 -seed2 $seed2 -out $output_dir $EXTRA_ARGS"
    echo "========================================"
    echo ""

    $EXECUTABLE -nev $events -seed1 $seed1 -seed2 $seed2 -out $output_dir $EXTRA_ARGS

    local exit_code=$?
    echo ""
    echo "========================================"
    echo "Finished: $(date)"
    echo "Exit Code: $exit_code"
    echo "========================================"

    return $exit_code
  } >"$log_file" 2>&1

  local exit_code=$?
  if [ $exit_code -eq 0 ]; then
    echo "[Job $job_id] Completed successfully (log: $log_file)"
  else
    echo "[Job $job_id] FAILED with exit code $exit_code (log: $log_file)"
  fi

  return $exit_code
}

# Export function for parallel execution
export -f run_job
export EXECUTABLE EXTRA_ARGS

# Create job list
JOB_LIST=()
for ((i = 1; i <= NUM_JOBS; i++)); do
  # All jobs get the same number of events
  EVENTS=$EVENTS_PER_JOB

  # Get uncorrelated seeds from seed table
  get_seeds $i

  # Generate output directory name with zero-padded number
  # Use START_JOB_INDEX as offset for folder numbering
  FOLDER_NUM=$((START_JOB_INDEX + i - 1))
  OUTPUT_DIR=$(printf "${OUTPUT_PREFIX}_%03d" $FOLDER_NUM)

  # Create output directory if it doesn't exist
  mkdir -p "$OUTPUT_DIR"

  JOB_LIST+=("$i $EVENTS $SEED1 $SEED2 $OUTPUT_DIR")
done

echo "Starting parallel execution..."
echo ""

# Track start time
START_TIME=$(date +%s)

# Run jobs in parallel with limited concurrency
printf "%s\n" "${JOB_LIST[@]}" | xargs -P $MAX_CONCURRENT -I {} bash -c 'run_job {}'

# Track end time
END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))

echo ""
echo "========================================"
echo "Execution Complete"
echo "========================================"
echo "Total Time: ${ELAPSED}s"
LAST_FOLDER=$((START_JOB_INDEX + NUM_JOBS - 1))
echo "Output directories: ${OUTPUT_PREFIX}_$(printf "%03d" $START_JOB_INDEX) to ${OUTPUT_PREFIX}_$(printf "%03d" $LAST_FOLDER)"
echo ""
echo "To merge results, use:"
echo "  ./merge_parallel_results ${OUTPUT_PREFIX}_* merged_output"
echo "========================================"
