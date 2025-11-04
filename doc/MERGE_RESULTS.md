# Merging Parallel EVENT2 Results

Complete guide for merging results from parallel EVENT2 runs with proper statistical treatment.

**Author**: Simone Caletti  
**Date**: November 2025  
**Status**: Fully implemented ✓

---

## Table of Contents

- [Quick Start](#quick-start)
- [Overview](#overview)
- [How It Works](#how-it-works)
- [Modifying Analyses for Merge Support](#modifying-analyses-for-merge-support)
- [Using the Merge Utility](#using-the-merge-utility)
- [Examples](#examples)
- [Implementation Details](#implementation-details)
- [Validation](#validation)
- [Troubleshooting](#troubleshooting)

---

## Quick Start

```bash
# 1. Modify your analysis to save state files (see below)
# 2. Run parallel jobs
cd scripts
python3 run_parallel.py ../analyses/thetag_spectrum/thetag_spectrum \
    --total-events 1000000 \
    --njobs 10 \
    --output ../analyses/thetag_spectrum/output/parallel_run

# 3. Compile merge utility
cd scripts
make

# 4. Merge results
./merge_parallel_results ../analyses/thetag_spectrum/output/parallel_run thetag_LO
```

Result: `parallel_run/merged_thetag_LO.dat` with properly combined statistics.

---

## Overview

### The Problem

After running multiple parallel jobs with different random seeds, each job produces independent statistical samples stored in separate output directories (`job_0000/`, `job_0001/`, etc.). These must be merged correctly to obtain the final high-statistics result.

### The Solution

The merge process:
1. **Serialization**: Each analysis saves binary state files containing internal statistics (_sum, _sum2, _sum3, _sum4, _n)
2. **Merging**: The merge utility loads these state files and combines them using proper statistical formulas
3. **Output**: Produces merged results with correct errors and statistics

### Key Features

- **Statistically correct**: Proper combination of means, variances, and higher moments
- **Binary format**: Efficient storage and no precision loss
- **Type-safe**: Uses C++ classes directly
- **Validates compatibility**: Checks histogram binning matches
- **Extensible**: Easy to add new observables

---

## How It Works

### Statistical Merging Formula

For `K` independent jobs, each with internal state:
- `_sum_k`, `_sum2_k`, `_sum3_k`, `_sum4_k`, `_n_k`

The merged result is:
```
_sum_merged  = Σ_k _sum_k
_sum2_merged = Σ_k _sum2_k
_sum3_merged = Σ_k _sum3_k
_sum4_merged = Σ_k _sum4_k
_n_merged    = Σ_k _n_k
```

From these merged values, all derived quantities can be computed:
- `average = _sum_merged / _n_merged`
- `variance = (_sum2_merged - _sum_merged²/_n_merged) / (_n_merged - 1)`
- `error = sqrt(variance / _n_merged)`

### For Histograms

Each bin contains an `AverageAndError` object. Bins are merged independently using the formula above.

### Why This Works

The sum of sums equals the total sum. The sum of sum-of-squares equals the total sum-of-squares. This preserves all statistical information needed to compute correct errors.

---

## Modifying Analyses for Merge Support

To enable merging for an analysis, add state file output to the `write_output()` function.

### Step 1: Include Required Headers

Already included if you use `SimpleHist.hh` and `AverageAndError.hh`.

### Step 2: Save State Files

Add this code to your `write_output()` function:

```cpp
void write_output() {
  // ... existing output code ...
  
  // Save state files for merging
  string state_suffix = ".state";
  
  // Save histogram states
  {
    string state_file = outpath + "/" + outfile_lo + state_suffix;
    ofstream fstate(state_file, ios::binary);
    if (fstate) {
      thetag_lo.serialize(fstate);
      fstate.close();
      cout << "State saved: " << state_file << endl;
    }
  }
  
  {
    string state_file = outpath + "/" + outfile_nlo + state_suffix;
    ofstream fstate(state_file, ios::binary);
    if (fstate) {
      thetag_nlo.serialize(fstate);
      fstate.close();
      cout << "State saved: " << state_file << endl;
    }
  }
  
  // Save cross section states (if needed)
  {
    string state_file = outpath + "/sigma_born.state";
    ofstream fstate(state_file, ios::binary);
    if (fstate) {
      sigma_born.serialize(fstate);
      fstate.close();
    }
  }
}
```

### Complete Example

Here's a modified `write_output()` for `thetag_spectrum`:

```cpp
void write_output() {
  // Create output directory if it doesn't exist
  if (outpath != "." && !IOUtils::create_directory(outpath)) {
    cerr << "Cannot create output directory, aborting" << endl;
    return;
  }
  
  string state_suffix = ".state";
  
  // Write LO histogram (text)
  string fullpath_lo = outpath + "/" + outfile_lo;
  {
    ofstream fout(fullpath_lo);
    write_header(fout, "Total LO contribution");
    fout << "# LO thetag spectrum:" << endl;
    fout << "# " << endl;
    thetag_lo.output(fout);
    fout.close();
    cout << "Total LO results written to " << fullpath_lo << endl;
  }
  
  // Save LO histogram state (binary)
  {
    string state_file = fullpath_lo + state_suffix;
    ofstream fstate(state_file, ios::binary);
    if (fstate) {
      thetag_lo.serialize(fstate);
      fstate.close();
      cout << "State saved: " << state_file << endl;
    }
  }
  
  // Write NLO histogram (text)
  string fullpath_nlo = outpath + "/" + outfile_nlo;
  {
    ofstream fout(fullpath_nlo);
    write_header(fout, "Total NLO contribution");
    fout << "# NLO thetag spectrum:" << endl;
    fout << "# " << endl;
    thetag_nlo.output(fout);
    fout.close();
    cout << "Total NLO results written to " << fullpath_nlo << endl;
  }
  
  // Save NLO histogram state (binary)
  {
    string state_file = fullpath_nlo + state_suffix;
    ofstream fstate(state_file, ios::binary);
    if (fstate) {
      thetag_nlo.serialize(fstate);
      fstate.close();
      cout << "State saved: " << state_file << endl;
    }
  }
}
```

### What Gets Saved

For each output file `xxx.dat`, a binary state file `xxx.dat.state` is created containing:
- Histogram metadata (xmin, xmax, nbins, binning type)
- Bin edges
- For each bin: _sum, _sum2, _sum3, _sum4, _n

File size: approximately `(nbins × 40 bytes) + overhead` ≈ 1-10 KB per histogram.

---

## Using the Merge Utility

### Build

```bash
cd scripts
make
```

This creates the `merge_parallel_results` executable.

### Basic Usage

```bash
./merge_parallel_results <output_dir> <result_prefix>
```

**Arguments**:
- `output_dir`: Directory containing `job_XXXX/` subdirectories
- `result_prefix`: Prefix of result files to merge (without `.dat` or `.state`)

**Example**:
```bash
./merge_parallel_results ../analyses/thetag_spectrum/output/parallel_run thetag_LO
```

This will:
1. Find all `job_XXXX/thetag_LO.dat.state` files
2. Load and merge them
3. Write `parallel_run/merged_thetag_LO.dat` (text output)
4. Write `parallel_run/merged_thetag_LO.dat.state` (binary state for re-merging)

### Output

The merge utility produces:
- **Terminal output**: Progress and summary statistics
- **Merged .dat file**: Standard histogram output format
- **Merged .state file**: Binary state for potential re-merging

---

## Examples

### Example 1: Single Histogram

Run parallel jobs:
```bash
python3 run_parallel.py ../analyses/thetag_spectrum/thetag_spectrum \
    -n 1000000 -j 10 -o results/parallel_run
```

Merge:
```bash
./merge_parallel_results results/parallel_run thetag_LO
```

Output: `results/parallel_run/merged_thetag_LO.dat`

### Example 2: Multiple Histograms

If your analysis produces multiple outputs (`thetag_LO.dat`, `thetag_NLO.dat`, etc.), merge each separately:

```bash
./merge_parallel_results results/parallel_run thetag_LO
./merge_parallel_results results/parallel_run thetag_NLO
./merge_parallel_results results/parallel_run thetag_lead_LO
./merge_parallel_results results/parallel_run thetag_sub_LO
```

### Example 3: Shell Script for Batch Merging

Create `merge_all.sh`:
```bash
#!/bin/bash

OUTPUT_DIR=$1
PREFIXES="thetag_LO thetag_NLO thetag_lead_LO thetag_sub_LO thetag_lead_NLO thetag_sub_NLO"

for PREFIX in $PREFIXES; do
    echo "Merging $PREFIX..."
    ./merge_parallel_results $OUTPUT_DIR $PREFIX
    echo ""
done

echo "All merges complete!"
```

Usage:
```bash
chmod +x merge_all.sh
./merge_all.sh results/parallel_run
```

---

## Implementation Details

### C++ Classes Extended

#### AverageAndError

Added methods:
```cpp
// Merge another AverageAndError into this one
void merge(const AverageAndError& other);

// Save/load binary state
void serialize(std::ostream& os) const;
void deserialize(std::istream& is);

// Write human-readable state (for debugging)
void write_state(std::ostream& os, const std::string& prefix = "") const;
```

#### SimpleHist

Added methods:
```cpp
// Merge another SimpleHist into this one (checks compatibility)
void merge(const SimpleHist& other);

// Save/load binary state
void serialize(std::ostream& os) const;
void deserialize(std::istream& is);

// Write human-readable state (for debugging)
void write_state(std::ostream& os, const std::string& hist_name = "") const;
```

### Binary Format

The binary state file format is:

**For AverageAndError** (40 bytes):
```
double _sum      (8 bytes)
double _sum2     (8 bytes)
double _sum3     (8 bytes)
double _sum4     (8 bytes)
uint64_t _n      (8 bytes)
```

**For SimpleHist**:
```
Header:
  double _xmin             (8 bytes)
  double _xmax             (8 bytes)
  uint32_t _nbins          (4 bytes)
  bool _uniform_binning    (1 byte)
  bool _log_binning        (1 byte)

Edges:
  double edges[_nbins+1]   (8 × (_nbins+1) bytes)

Bin data:
  AverageAndError bins[_nbins]  (40 × _nbins bytes)
```

Total size ≈ `14 + 8×(_nbins+1) + 40×_nbins` bytes

Example: 10 bins → 14 + 88 + 400 = 502 bytes

### Merge Algorithm

```cpp
// Pseudocode
merged = load_first_histogram()
for each remaining_histogram:
    temp = load_histogram()
    check_compatibility(merged, temp)
    for each bin:
        merged.bins[i].merge(temp.bins[i])
```

The actual merge operation:
```cpp
merged._sum += other._sum;
merged._sum2 += other._sum2;
merged._sum3 += other._sum3;
merged._sum4 += other._sum4;
merged._n += other._n;
```

---

## Validation

### How to Verify Merge Correctness

#### Test 1: Compare Single vs Merged Parallel

```bash
# Single run
./thetag_spectrum -nev 100000 -out single_run

# Parallel run + merge
python3 run_parallel.py ./thetag_spectrum -n 100000 -j 10 -o parallel_run
./merge_parallel_results parallel_run thetag_LO

# Compare
diff single_run/thetag_LO.dat parallel_run/merged_thetag_LO.dat
```

Results should be **statistically consistent** (within error bars), not identical.

#### Test 2: Conservation Checks

The merge utility automatically reports:
- Total entries: should equal sum of job entries
- Integral: should be sum of job integrals
- Check these in the output

#### Test 3: Reproducibility

```bash
# Run 1
python3 run_parallel.py ./thetag_spectrum -n 100000 -j 10 -o run1 -s 12345
./merge_parallel_results run1 thetag_LO

# Run 2 (same seed)
python3 run_parallel.py ./thetag_spectrum -n 100000 -j 10 -o run2 -s 12345
./merge_parallel_results run2 thetag_LO

# Compare
diff run1/merged_thetag_LO.dat run2/merged_thetag_LO.dat
```

Results should be **identical** (bit-for-bit).

#### Test 4: Double Merge

```bash
# Run two separate parallel runs
python3 run_parallel.py ./thetag_spectrum -n 50000 -j 5 -o run_a -s 1000
python3 run_parallel.py ./thetag_spectrum -n 50000 -j 5 -o run_b -s 2000

# Merge each
./merge_parallel_results run_a thetag_LO
./merge_parallel_results run_b thetag_LO

# Copy merged states to a new location and merge them
mkdir combined
cp run_a/merged_thetag_LO.dat.state combined/thetag_LO.dat.state
cp run_b/merged_thetag_LO.dat.state combined/thetag_LO_2.dat.state
# Manual merge of two merged files (requires wrapper script)

# Compare with direct merge of all 10 jobs
python3 run_parallel.py ./thetag_spectrum -n 100000 -j 10 -o direct -s 1000
./merge_parallel_results direct thetag_LO

# Should be statistically consistent
```

---

## Troubleshooting

### Error: "Cannot merge histograms: different number of bins"

**Cause**: Jobs used different histogram configurations.

**Solution**: Ensure all parallel jobs use the same analysis parameters. Check that you're merging outputs from the same analysis run.

### Error: "Cannot merge histograms: incompatible bin edges"

**Cause**: Histogram binning differs between jobs (shouldn't happen for uniform binning).

**Solution**: This usually indicates corrupted state files or mixing results from different analyses. Re-run the parallel jobs.

### Error: "No state files found"

**Cause**: Analysis didn't create `.state` files.

**Solution**: Modify your analysis to call `histogram.serialize()` (see [Modifying Analyses](#modifying-analyses-for-merge-support)).

### Warning: "Cannot open [state_file], skipping"

**Cause**: Job failed or didn't complete.

**Solution**: Check `job_XXXX/run.log` for errors. The merge will continue with available jobs but statistics will be lower.

### Merged result has fewer entries than expected

**Cause**: Some jobs failed or were skipped.

**Check**: 
```bash
# Count successful jobs
ls parallel_run/job_*/thetag_LO.dat.state | wc -l

# Compare with total jobs
cat parallel_run/parallel_run_info.json | grep njobs
```

**Solution**: Re-run failed jobs or accept lower statistics.

### Errors differ from single high-stats run

**Expected**: Small differences due to random sampling are normal.

**Concerning**: Large differences (>3σ) may indicate:
- Bug in merge implementation (unlikely if validation passed)
- Seed issues (jobs not actually using different seeds)
- Numerical precision problems (extremely unlikely with binary format)

**Debug**: Run validation tests above.

---

## Advanced Usage

### Merge Subsets of Jobs

To merge only specific jobs, temporarily move unwanted job directories:

```bash
mkdir temp_jobs
mv parallel_run/job_0005 temp_jobs/
mv parallel_run/job_0009 temp_jobs/

./merge_parallel_results parallel_run thetag_LO

# Restore
mv temp_jobs/* parallel_run/
```

### Re-merge Already Merged Results

The merge utility saves `.state` files for merged results. These can be manually combined (requires wrapper script).

### Parallel Merging (Future Enhancement)

For very large numbers of jobs, consider hierarchical merging:
1. Merge jobs 0-99 → merged_0
2. Merge jobs 100-199 → merged_1
3. ...
4. Merge merged_0, merged_1, ...

This is faster for 100+ jobs but currently requires manual scripting.

---

## Summary

The merge utility provides:

✓ **Statistically correct merging** of parallel run results  
✓ **Binary state files** for efficient storage  
✓ **Type-safe C++ implementation** using existing classes  
✓ **Compatibility checking** to prevent errors  
✓ **Simple command-line interface**  
✓ **Comprehensive validation** tools  

**Workflow**:
1. Modify analysis to save state files (`histogram.serialize()`)
2. Run parallel jobs (`run_parallel.py`)
3. Compile merge utility (`make` in scripts/)
4. Merge results (`./merge_parallel_results`)
5. Validate (compare with single run)

For questions or issues, refer to the examples or contact the maintainer.

---

**Last Updated**: November 2025  
**Maintainer**: Simone Caletti (simone.caletti@unito.it)