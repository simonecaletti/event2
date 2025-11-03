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

# Run the z_g spectrum analysis
cd analyses/zg_spectrum
./zg_spectrum -nev 100000 -sqrts 91.19 -zcut 0.1 -out output/results.dat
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

## Documentation

- See `doc/OVERVIEW.md` for a comprehensive guide to the C++ interface
- See `doc/examples/README_zg_spectrum.md` for the z_g spectrum analysis
- See `doc/event2.pdf` for original EVENT2 documentation

## References

1. **Catani-Seymour Dipole Subtraction:**
   - S. Catani & M.H. Seymour, Phys. Lett. B378 (1996) 287
   - S. Catani & M.H. Seymour, Nucl. Phys. B485 (1997) 291, arXiv:hep-ph/9605323

2. **EVENT2 Software:**
   - Mike Seymour, Version 0.3 (November 1997)
