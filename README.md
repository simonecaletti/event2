# EVENT2

Custom version of the EVENT2 Monte Carlo program written by M. Seymour.
Modifications implemented on top of the C++ interface written by G. Soyez (last edit 2014-09-26).

## Requirements

### Build Dependencies

- **C++ compiler** (g++ or clang++)
- **Fortran compiler** (gfortran)
- **FastJet** (version 3.x or later)
  - Website: http://fastjet.fr/
  - The Makefile will automatically detect FastJet via `fastjet-config` in your PATH
  - Alternatively, you can install FastJet locally at `../../fastjet/` relative to the project root
- **FastJet Contrib** (fjcontrib)
  - Required for jet substructure tools (e.g., SoftDrop)
  - Website: https://fastjet.hepforge.org/contrib/
  - Must be compiled with the same FastJet installation

## Quick Start

```bash
# Build everything
make

# Run the example analysis
cd analyses/example 
./example -nev 500000 -out output
```

## Project Structure

```
event2/
├── README.md                    # This file
├── Makefile                     # Top-level build system
├── doc/                         # Documentation
│   ├── OVERVIEW.md             # Comprehensive C++ interface guide
│   ├── event2.pdf              # Original documentation
│   └── examples/               # Analysis documentation
├── src/                         # Source code
│   ├── cpp/                    # C++ headers
│   │   ├── event2.h           # Main C++ interface
│   │   ├── AverageAndError.hh # Statistical analysis tools
│   │   └── SimpleHist.hh      # Histogram utilities
│   └── fortran/               # Fortran source
│       └── event2_03-stripped.f
├── lib/                         # Compiled libraries (generated)
│   └── libevent2.a
├── analyses/                    # Analysis programs
│   └── example/                 # example analysis (to be compared with doc/event2.pdf results)
│       ├── example.cc
│       ├── Makefile 
│       ├── thrust.hh            # Analysis specific library 
│       ├── thrust2.hh 
│       └── output/
└── build/                       # Build artifacts (generated)
```

## Key Features

- **C++ Interface**: Modern C++ wrapper around Fortran core
- **FastJet Integration**: Seamless integration with FastJet for jet clustering
- **Statistical Tools**: Built-in histogram and error analysis utilities
- **Extensible**: Easy to create new analyses
- **Parallel Execution**: Run high-statistics analyses efficiently using multiple CPU cores

## Parallel Execution

For high-statistics runs, EVENT2 supports parallel execution with different random seeds:

```bash
# 1. Run 10M events in parallel using 20 jobs
cd scripts
python3 run_parallel.py ../analyses/thetag_spectrum/thetag_spectrum \
    --total-events 10000000 \
    --njobs 20 \
    --output ../analyses/thetag_spectrum/output/parallel_10M

# 2. Build merge utility (if not already built)
make

# 3. Merge results
./merge_parallel_results ../analyses/thetag_spectrum/output/parallel_10M thetag_LO
```

See documentation for complete guides:
- `doc/PARALLEL_EXECUTION.md` - Parallel execution guide
- `doc/MERGE_RESULTS.md` - Merging parallel results
- Quick start, usage examples, and performance tuning
- How to add seed support to new analyses

## Documentation

- See `doc/OVERVIEW.md` for a comprehensive guide to the C++ interface
- See `doc/PARALLEL_EXECUTION.md` for parallel execution guide
- See `doc/MERGE_RESULTS.md` for merging parallel results
- See `doc/examples/README_zg_spectrum.md` for the z_g spectrum analysis
- See `doc/event2.pdf` for original EVENT2 documentation

## References

1. **Catani-Seymour Dipole Subtraction:**
   - S. Catani & M.H. Seymour, Phys. Lett. B378 (1996) 287
   - S. Catani & M.H. Seymour, Nucl. Phys. B485 (1997) 291, arXiv:hep-ph/9605323

2. **EVENT2 Software:**
   - Mike Seymour, Version 0.3 (November 1997)
