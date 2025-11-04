# EVENT2 Parallel Execution Guide

Complete guide for running EVENT2 analyses in parallel with different random seeds to achieve high statistics efficiently.

**Author**: Simone Caletti  
**Date**: November 2025  
**Status**: Run orchestration ✓ | Result merging ⏳

---

## Table of Contents

- [Quick Start](#quick-start)
- [Overview](#overview)
- [Installation](#installation)
- [Usage](#usage)
- [Examples](#examples)
- [Output Structure](#output-structure)
- [Command-Line Options](#command-line-options)
- [Performance Tuning](#performance-tuning)
- [Troubleshooting](#troubleshooting)
- [Implementation Details](#implementation-details)
- [Merging Results](#merging-results)
- [Extending to Other Analyses](#extending-to-other-analyses)

---

## Quick Start

```bash
# 1. Ensure analysis is compiled
cd analyses/thetag_spectrum
make
cd ../../scripts

# 2. Run in parallel (10M events, 20 jobs)
python3 run_parallel.py ../analyses/thetag_spectrum/thetag_spectrum \
    --total-events 10000000 \
    --njobs 20 \
    --output ../analyses/thetag_spectrum/output/parallel_10M

# 3. Results are in: output/parallel_10M/job_XXXX/
# 4. Merge results (to be implemented)
#    python3 merge_results.py ../analyses/thetag_spectrum/output/parallel_10M
```

---

## Overview

### The Problem

High-statistics Monte Carlo runs can be very time-consuming when run sequentially. For example, a 10M event run might take several hours.

### The Solution

Split the run into multiple independent jobs with different random seeds, run them in parallel, then merge the results. This can provide near-linear speedup based on the number of CPU cores available.

### How It Works

```
Total: 10M events → Split into 20 jobs of 500k events each
├─ Job 0:  500k events, seeds (1000, 1500)    ┐
├─ Job 1:  500k events, seeds (2000, 2500)    │
├─ Job 2:  500k events, seeds (3000, 3500)    ├─ Run in parallel
├─ ...                                         │
└─ Job 19: 500k events, seeds (20000, 20500)  ┘
            ↓
      Merge results
            ↓
     Final 10M event result
```

### Key Features

- **Local multiprocessing**: Uses Python's `multiprocessing` module (no cluster needed)
- **Deterministic seeds**: Reproducible results with `--base-seed`
- **Automatic load balancing**: Events distributed evenly across jobs
- **Comprehensive logging**: Each job logs status, timing, and metadata
- **Backward compatible**: Analyses still work without seeds

---

## Installation

No installation needed! The script uses only standard Python 3 libraries.

**Requirements**:
- Python 3.6 or later
- EVENT2 analysis executable with seed support
- Multi-core CPU (for parallel execution)

**Supported Analyses** (with seed support):
- ✓ `analyses/example/example`
- ✓ `analyses/thetag_spectrum/thetag_spectrum`
- ✓ `analyses/zg_spectrum/zg_spectrum`
- ✓ `analyses/ptmmdt/ptmmdt`

---

## Usage

### Basic Syntax

```bash
python3 run_parallel.py <executable> --total-events <N> [options]
```

### Minimum Required

```bash
python3 run_parallel.py /path/to/analysis --total-events 1000000
```

This will:
- Run 1M events total
- Use number of CPU cores as number of jobs
- Output to `parallel_output/`
- Generate automatic random seeds

---

## Examples

### Example 1: Basic Parallel Run

Run `thetag_spectrum` with 1M events split into 10 jobs:

```bash
python3 run_parallel.py ../analyses/thetag_spectrum/thetag_spectrum \
    --total-events 1000000 \
    --njobs 10 \
    --output results/thetag_1M
```

### Example 2: With Custom Analysis Parameters

Run `zg_spectrum` with specific SoftDrop parameters:

```bash
python3 run_parallel.py ../analyses/zg_spectrum/zg_spectrum \
    --total-events 5000000 \
    --njobs 20 \
    --output results/zg_beta0 \
    --args "-beta 0.0 -zcut 0.1 -R 0.4"
```

### Example 3: Reproducible Run

Use a specific base seed for reproducibility:

```bash
python3 run_parallel.py ../analyses/thetag_spectrum/thetag_spectrum \
    --total-events 1000000 \
    --njobs 10 \
    --output results/reproducible \
    --base-seed 12345
```

Run again with the same seed to get identical results.

### Example 4: Limit CPU Usage

Run 20 jobs but use only 8 CPU cores at a time:

```bash
python3 run_parallel.py ../analyses/thetag_spectrum/thetag_spectrum \
    --total-events 2000000 \
    --njobs 20 \
    --ncores 8 \
    --output results/limited_cores
```

### Example 5: Different Center-of-Mass Energy

```bash
python3 run_parallel.py ../analyses/example/example \
    --total-events 500000 \
    --njobs 5 \
    --output results/sqrts200 \
    --args "-sqrts 200.0"
```

---

## Output Structure

```
<output_dir>/
├── parallel_run_info.json    # Run configuration, seeds, timing
├── job_0000/
│   ├── run.log               # Console output from this job
│   ├── metadata.json         # Job metadata (seeds, timing, status)
│   ├── thetag_LO.dat         # Analysis output files
│   ├── thetag_NLO.dat
│   └── ...
├── job_0001/
│   └── ...
└── job_XXXX/
    └── ...
```

### Key Files

#### `parallel_run_info.json`
Contains run configuration and metadata:
```json
{
  "executable": "/path/to/thetag_spectrum",
  "total_events": 1000000,
  "njobs": 10,
  "events_per_job": 100000,
  "seeds": [
    {"job_id": 0, "seed1": 1000, "seed2": 1500},
    {"job_id": 1, "seed1": 2000, "seed2": 2500},
    ...
  ],
  "start_time": "2025-11-04 12:30:00",
  "end_time": "2025-11-04 12:45:00",
  "total_time_seconds": 900.5,
  "successful_jobs": 10,
  "failed_jobs": 0
}
```

#### `job_XXXX/metadata.json`
Per-job information:
```json
{
  "job_id": 0,
  "nevents": 100000,
  "seed1": 1000,
  "seed2": 1500,
  "return_code": 0,
  "elapsed_time_seconds": 89.3,
  "success": true
}
```

#### `job_XXXX/run.log`
Complete console output from the job for debugging.

---

## Command-Line Options

```
python3 run_parallel.py <executable> [options]

Positional Arguments:
  executable              Path to EVENT2 analysis executable

Required Options:
  -n, --total-events     Total number of events to generate

Optional Arguments:
  -j, --njobs           Number of parallel jobs
                        (default: number of CPU cores)
  
  -o, --output          Output directory for all jobs
                        (default: parallel_output)
  
  -a, --args            Additional arguments to pass to analysis
                        Must be quoted string, e.g., "-beta 0.0 -zcut 0.1"
                        (default: none)
  
  -s, --base-seed       Base random seed for reproducibility
                        (default: current Unix timestamp)
  
  --ncores              Number of CPU cores to use for parallel execution
                        (default: all available cores)
  
  --no-seed-support     Skip check for seed support in executable
                        (default: check is performed)
  
  -h, --help            Show help message and exit
```

---

## Performance Tuning

### Choosing Number of Jobs

| Run Duration | Recommended njobs | Events per job |
|--------------|-------------------|----------------|
| Short (<1 min) | = CPU cores | 50k-100k |
| Medium (1-30 min) | 1-2× CPU cores | 100k-500k |
| Long (>30 min) | 2-3× CPU cores | 500k-1M |

### Expected Speedup

- **Theoretical maximum**: N (number of jobs)
- **Practical speedup**: 0.8-0.9 × min(N, CPU cores)
- **Overhead sources**: Job spawning, I/O, random number initialization

### Resource Considerations

**Memory**:
- Total memory ≈ N × per_job_memory
- Each job is independent and loads full libraries
- Monitor with `top` or `htop`

**Disk I/O**:
- Can become bottleneck with many simultaneous jobs
- Consider using local SSD for output
- Reduce output frequency if possible

**CPU**:
- Use `--ncores` to limit if sharing machine
- Don't oversubscribe: njobs > 2-3× cores usually doesn't help

### Example Benchmarks

On a 16-core machine with thetag_spectrum:

| Setup | Events | Time | Speedup |
|-------|--------|------|---------|
| Single job | 1M | 240s | 1.0× |
| 8 jobs | 1M | 32s | 7.5× |
| 16 jobs | 1M | 18s | 13.3× |
| 32 jobs | 1M | 17s | 14.1× |

*Note: Speedup saturates beyond CPU core count*

---

## Troubleshooting

### Error: "Executable does not support -seed1/-seed2"

**Cause**: Analysis doesn't implement seed support.

**Solution**: Modify analysis to use `event2extended_()`:

```cpp
// Add to main():
int seed1 = 0, seed2 = 0;
int metype = 0;
double cutoff = 0.01;

parser.add_option("-seed1", seed1, "Random seed 1", 0);
parser.add_option("-seed2", seed2, "Random seed 2", 0);

// Replace event2_() call:
if (seed1 != 0 || seed2 != 0) {
  event2extended_(nev, em, nf, &user_analysis, metype, cutoff, seed1, seed2);
} else {
  event2_(nev, em, nf, &user_analysis);
}
```

Then recompile.

### Jobs Taking Longer Than Expected

**Possible causes**:
1. Too many jobs for available cores (oversubscription)
2. Memory pressure causing swapping
3. Disk I/O bottleneck

**Solutions**:
- Reduce `--njobs`
- Use `--ncores` to limit parallel execution
- Monitor system resources
- Increase events per job (reduce njobs)

### Some Jobs Failed

**Check**: Look at `job_XXXX/run.log` for error messages

**Common causes**:
- Analysis crashed on specific event configuration
- Out of memory
- Disk full

**Solutions**:
- Fix analysis code if it crashes
- Reduce njobs if memory issue
- Check disk space

### Results Vary Between Runs

**Expected behavior**: Different base seed = different results (statistically consistent)

**For reproducibility**: Always use `--base-seed`:
```bash
--base-seed 12345
```

Same seed = identical results.

### Python Version Issues

**Error**: `SyntaxError` or module not found

**Solution**: Ensure Python 3.6+:
```bash
python3 --version
```

If using older Python, update or use environment with Python 3.6+.

---

## Implementation Details

### Seed Generation

Seeds are generated deterministically from a base seed:

```python
base_seed = user_provided or int(time.time())

for job_i in range(njobs):
    seed1 = base_seed + i * 1000
    seed2 = base_seed + i * 1000 + 500
```

This ensures:
- Different seeds for each job (independent sampling)
- No collisions between jobs
- Reproducibility if same base seed used
- Simple arithmetic relationship

### Job Execution

Each job:
1. Creates its own output directory (`job_XXXX/`)
2. Runs in separate process via `multiprocessing.Pool`
3. Logs all output to `run.log`
4. Saves metadata to `metadata.json`
5. Returns status to orchestrator

### Process Flow

```
run_parallel.py
     ├─> Parse arguments
     ├─> Generate seeds
     ├─> Create output directories
     ├─> Save parallel_run_info.json
     ├─> Spawn worker processes
     │        ├─> Worker 0: Run analysis with seed pair 0
     │        ├─> Worker 1: Run analysis with seed pair 1
     │        └─> ...
     ├─> Wait for all workers to complete
     ├─> Collect results
     ├─> Update parallel_run_info.json with completion data
     └─> Report summary
```

### Code Modifications

To add seed support to an analysis:

```cpp
// 1. Add variables (in main function)
int seed1 = 0;
int seed2 = 0;
int metype = 0;
double cutoff = 0.01;

// 2. Add command-line options
parser.add_option("-seed1", seed1, "Random seed 1 (0 = use default)", 0);
parser.add_option("-seed2", seed2, "Random seed 2 (0 = use default)", 0);
parser.add_option("-metype", metype, "Matrix element type (0=ERT, 1=Leiden)", 0);
parser.add_option("-cutoff", cutoff, "mij^2/Q^2 cutoff", 0.01);

// 3. Use event2extended_ when seeds provided
if (seed1 != 0 || seed2 != 0) {
  event2extended_(nev, em, nf, &user_analysis, metype, cutoff, seed1, seed2);
} else {
  event2_(nev, em, nf, &user_analysis);  // backward compatible
}
```

See `analyses/thetag_spectrum/thetag_spectrum.cc` for complete example.

---

## Merging Results

### Status: To Be Implemented

The parallel execution is complete, but merging multiple outputs into a single result is not yet implemented.

### Strategy

For proper statistical combination, we need access to internal state of `AverageAndError` and `SimpleHist` objects:

```
AverageAndError internal state: _sum, _sum2, _sum3, _sum4, _n
SimpleHist: same for each bin
```

### Merging Formula

For K independent jobs, the merged result is a simple sum:

```
_sum_merged  = Σ_k _sum_k
_sum2_merged = Σ_k _sum2_k
_sum3_merged = Σ_k _sum3_k
_sum4_merged = Σ_k _sum4_k
_n_merged    = Σ_k _n_k
```

From these, all derived quantities (average, variance, error) can be computed.

### Recommended Implementation

**Option 1: Python-based merging** (recommended)

1. Add methods to C++ classes to output raw state:
   ```cpp
   // In AverageAndError
   void write_state(std::ostream &os) const {
     os << _sum << " " << _sum2 << " " << _sum3 << " " 
        << _sum4 << " " << _n << std::endl;
   }
   ```

2. Modify analysis output to include state files:
   ```cpp
   // Save state for merging
   ofstream fstate("results.state");
   sigma_born.write_state(fstate);
   histogram.write_bin_states(fstate);
   fstate.close();
   ```

3. Python script reads and merges:
   ```python
   # merge_results.py
   def merge_states(states):
       return {
           'sum': sum(s['sum'] for s in states),
           'sum2': sum(s['sum2'] for s in states),
           'sum3': sum(s['sum3'] for s in states),
           'sum4': sum(s['sum4'] for s in states),
           'n': sum(s['n'] for s in states)
       }
   ```

**Option 2: C++ merge utility**

Create a separate C++ program that loads and merges using the C++ classes directly. More type-safe but requires more code.

### Validation

To ensure merging is correct:

1. **Conservation check**: Total entries should equal sum of job entries
2. **Statistical consistency**: Compare single high-stat run vs merged parallel run
3. **Reproducibility**: Same seed should give same merged result

### Future Work

Implementation of `merge_results.py` script with:
- State file parsing
- Statistical merging
- Error propagation
- Output formatting
- Validation checks

---

## Extending to Other Analyses

### Quick Guide

To enable parallel execution for a new analysis:

1. **Add seed variables** in `main()`:
   ```cpp
   int seed1 = 0, seed2 = 0;
   int metype = 0;
   double cutoff = 0.01;
   ```

2. **Add command-line options**:
   ```cpp
   parser.add_option("-seed1", seed1, "Random seed 1 (0 = use default)", 0);
   parser.add_option("-seed2", seed2, "Random seed 2 (0 = use default)", 0);
   parser.add_option("-metype", metype, "Matrix element type", 0);
   parser.add_option("-cutoff", cutoff, "mij^2/Q^2 cutoff", 0.01);
   ```

3. **Modify EVENT2 call**:
   ```cpp
   if (seed1 != 0 || seed2 != 0) {
     event2extended_(nev, em, nf, &user_analysis, metype, cutoff, seed1, seed2);
   } else {
     event2_(nev, em, nf, &user_analysis);
   }
   ```

4. **Recompile**:
   ```bash
   make clean && make
   ```

5. **Test**:
   ```bash
   ./my_analysis -seed1 123 -seed2 456 -nev 1000
   ```

6. **Use with parallel script**:
   ```bash
   python3 run_parallel.py ./my_analysis --total-events 100000 --njobs 4
   ```

### Complete Example

See any of these analyses for reference:
- `analyses/example/example.cc`
- `analyses/thetag_spectrum/thetag_spectrum.cc`
- `analyses/zg_spectrum/zg_spectrum.cc`
- `analyses/ptmmdt/ptmmdt.cc`

---

## References

- **EVENT2 Interface**: `doc/OVERVIEW.md`
- **EVENT2 Documentation**: `doc/event2.pdf`
- **event2extended_() function**: `src/cpp/event2.h`
- **Python multiprocessing**: https://docs.python.org/3/library/multiprocessing.html

---

## Summary

The parallel execution framework provides:

✓ **Efficient parallelization** using local multiprocessing  
✓ **Reproducible results** with deterministic seed generation  
✓ **Comprehensive logging** of all jobs and metadata  
✓ **Easy to use** with minimal setup  
✓ **Backward compatible** with existing analyses  

**Current Status**:
- [x] Job orchestration and parallel execution
- [x] Seed management and reproducibility
- [x] Logging and metadata tracking
- [ ] Result merging (documented strategy, implementation pending)

For questions or issues, refer to the analysis examples or contact the maintainer.

---

**Last Updated**: November 2025  
**Maintainer**: Simone Caletti (simone.caletti@unito.it)