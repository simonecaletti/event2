# EVENT2 C++ Interface - Comprehensive Overview

## Table of Contents
1. [Introduction](#introduction)
2. [Architecture Transformation](#architecture-transformation)
3. [Core Components](#core-components)
4. [FastJet Integration](#fastjet-integration)
5. [Example Analyses](#example-analyses)
6. [Building and Compilation](#building-and-compilation)
7. [Modifying the Software](#modifying-the-software)
8. [Physics and Technical Details](#physics-and-technical-details)
9. [References](#references)

---

## Introduction

This is a modified version of **EVENT2**, a Monte Carlo event generator for e+e- annihilation to jets at next-to-leading order (NLO) in αs. The original Fortran code by Mike Seymour (based on the Catani-Seymour dipole subtraction method, Phys. Lett. B378 (1996) 287) has been transformed into a callable library with a C++ interface.

### Key Features

- **Library Architecture**: Fortran event generation core callable from C++
- **Flexible Interface**: Three levels of parameter control
- **FastJet Integration**: Direct support for jet algorithms and grooming
- **Modern Analysis Tools**: C++ classes for statistical analysis and histogramming
- **Example Programs**: `zg_spectrum.cc` demonstrates jet substructure analysis with SoftDrop

---

## Architecture Transformation

### Original vs. Modified Structure

#### Original Code (`mLR.f`)
```fortran
PROGRAM main
  - Standalone Fortran program
  - Hardcoded: NF=5, EM=500 GeV, NEV=50M events
  - Command-line: Only random seeds
  - Analysis: Built-in DEMO subroutine
  - Output: Fortran I/O
END
```

#### Modified Code (`event2_03-stripped.f`)
```fortran
LIBRARY with three entry points:
  - EVENT2: Simple interface (backward compatible)
  - EVENT2EXTENDED: Control over MEtype, cutoff, seeds
  - EVENT2FULL: Full control including sampling parameters
  - Main program: COMMENTED OUT
  - Demo analysis: REMOVED (analysis now in C++)
```

### Key Modifications

1. **Commented out main program**
2. **Removed built-in DEMO subroutine** 
3. **Added three-tier API**:
   - `EVENT2`: Basic interface with defaults
   - `EVENT2EXTENDED`: Adds physics/technical parameters
   - `EVENT2FULL`: Complete control over all settings
4. **Added parameter passing**: Seeds, cutoffs, matrix element types, sampling powers

---

## Core Components

### 1. Fortran Library (`event2_03-stripped.f`)

The event generation engine implementing NLO calculations via dipole subtraction.

#### Three Entry Points

**Level 1: EVENT2 (Simple)**
```fortran
SUBROUTINE EVENT2(NEV,EM,NFL,USER)
  - NEV: Number of events
  - EM: Center-of-mass energy (GeV)
  - NFL: Number of active quark flavors
  - USER: Analysis callback function
  
  Default parameters:
  - MEtype = 1 (Leiden matrix elements)
  - cutoff = 1e-8
  - seeds = 123450, 678900
  - npow1, npow2 = 2, 2
```

**Level 2: EVENT2EXTENDED (Configurable)**
```fortran
SUBROUTINE EVENT2EXTENDED(NEV,EM,NFL,USER,UME,UCUT,USEED1,USEED2)
  Additional parameters:
  - UME: Matrix element type (0=ERT, 1=Leiden, 2=Giele-Glover)
  - UCUT: Phase space cutoff (m_ij^2/Q^2)
  - USEED1, USEED2: Random number seeds
```

**Level 3: EVENT2FULL (Full Control)**
```fortran
SUBROUTINE EVENT2FULL(NEV,EM,NFL,USER,UME,UCO,USD1,USD2,UNP1,UNP2)
  Additional parameters:
  - UNP1, UNP2: Importance sampling powers
```

#### Event Generation Logic

For each event, the generator produces **17 user callbacks**:

| Call # | N | NA | itype | Description | Count |
|--------|---|----|----|-------------|-------|
| 1 | 2 | 0 | 0 | 2-parton tree level (LO) | 1 |
| 2 | 2 | 1 | 2 | 2-parton virtual corrections | 1 |
| 3 | 3 | 1 | 0 | 3-parton tree level (real) | 1 |
| 4-5 | 2 | 1 | 1 | 3→2 subtraction terms | 2 |
| 6 | 3 | 2 | 2 | 3-parton virtual | 1 |
| 7 | 4 | 2 | 0 | 4-parton tree level | 1 |
| 8-17 | 3 | 2 | 1 | 4→3 subtraction terms | 10 |
| 18 | 0 | 0 | 0 | **End-of-event marker** | 1 |

**Callback Parameters:**
- **N**: Number of final-state partons (0 = end-of-event)
- **NA**: Order in αs (0=LO, 1=NLO first part, 2=NLO second part)
- **itype**: 0=real emission, 1=counterterm, 2=virtual
- **p[7][4]**: Momentum array
- **weight**: Event weight for integration

### 2. C++ Interface Header (`event2.h`)

Provides C++ declarations for Fortran functions and common blocks.

```cpp
extern "C" {
  // Function pointer type for user analysis
  typedef void (*user_ptr)(int &N, int &NA, int &itype, 
                           double p[7][4], double &weight);

  // Three entry points
  void event2_(int &nev, double &em, int &nf, user_ptr user);
  
  void event2extended_(int &nev, double &em, int &nf, user_ptr user, 
                       int &metype, double &cutoff, 
                       int &seed1, int &seed2);
  
  void event2full_(int &nev, double &em, int &nf, user_ptr user, 
                   int &metype, double &cutoff, 
                   int &seed1, int &seed2,
                   int &npow1, int &npow2);

  // Access to Fortran COMMON blocks
  extern struct concom {
    double CF, CA, TR;      // SU(3) color factors
    double pi, pisq;        // π and π²
    double HF;              // = TR
    double cutoff, cutup;   // Phase space cutoffs
    double cq;              // Σ e_q²
    double fpal2;           // (4π α_em)²
    double onf;             // 1/nf
    int nf;                 // Number of flavors
    int MEtype;             // Matrix element type
  } concom_;

  extern struct subcom {
    double CFsub, CAsub, TFsub;  // Color structure fractions
    double ggsub, qqsub, qpsub;  // Final state type fractions
  } subcom_;
}
```

#### Momentum Array Structure

Array `p[7][4]` with components `p[particle][component]`:
- **p[0..N-1][0..3]**: Final-state parton 4-momenta (px, py, pz, E)
- **p[4][0..3]**: Total final-state 4-momentum
- **p[5][0..3]**: Electron 4-momentum (incoming)
- **p[6][0..3]**: Positron 4-momentum (incoming)

**Important:** C++ indexing is `p[particle][component]`, reversed from Fortran `p(component,particle)`

### 3. Statistical Analysis Tools

#### AverageAndError.hh

A lightweight class for computing weighted averages and statistical errors.

```cpp
class AverageAndError {
  void add_entry(double x);        // Add weighted event
  double sum() const;              // Total sum
  double average() const;          // Mean value
  double error() const;            // Standard error on mean
  double error_on_sum() const;     // Error on sum
  double variance() const;         // Unbiased sample variance
  double sd() const;               // Standard deviation
};
```

**Key Features:**
- Tracks sum, sum², sum³, sum⁴ for statistical moments
- Computes error propagation automatically
- Handles uint64_t for large event counts
- Thread-safe for independent instances

#### SimpleHist.hh

A minimalistic histogram class for differential cross-sections.

```cpp
class SimpleHist {
  SimpleHist(double xmin, double xmax, unsigned int nbins);
  void add_entry(double x, double weight = 1.0);
  double bin_content(unsigned int i) const;
  double bin_error(unsigned int i) const;
  double bin_diff_xsec(unsigned int i) const;
  double integral() const;
  double integral_error() const;
  void output(std::ostream &os) const;
};
```

**Key Features:**
- Uniform binning with configurable range
- Integrates `AverageAndError` for proper error handling
- Automatic differential cross-section calculation (divides by bin width)
- Clean output formatting for data files

---

## FastJet Integration

The example programs demonstrate full FastJet integration for jet analysis.

### Converting EVENT2 to FastJet Format

```cpp
// In user analysis callback
vector<PseudoJet> event(N);
for (int i = 0; i < N; i++) {
  event[i] = p[i];  // Direct assignment works!
}
```

**Why this works:** FastJet's `PseudoJet` has a constructor accepting arrays:
```cpp
PseudoJet(const double p[4]);  // Expects (px, py, pz, E)
```

This matches EVENT2's momentum layout: `p[i][0..3]` = (px, py, pz, E).

### Jet Clustering Example

```cpp
// Define jet algorithm
JetDefinition jet_def(ee_genkt_algorithm, R, -1.0);

// Cluster the event
ClusterSequence cs(event, jet_def);
vector<PseudoJet> jets = sorted_by_pt(cs.inclusive_jets());

// Access jet properties
for (const PseudoJet &jet : jets) {
  double pt = jet.pt();
  double eta = jet.eta();
  vector<PseudoJet> constituents = jet.constituents();
}
```

### Jet Grooming: SoftDrop Example

The **SoftDrop** grooming technique removes soft wide-angle radiation:

```cpp
#include <fastjet/contrib/SoftDrop.hh>

// Create SoftDrop groomer
contrib::SoftDrop sd(beta, zcut, R0);

// Apply to jet
PseudoJet groomed_jet = sd(leading_jet);

// Check if grooming found substructure
if (groomed_jet.structure_of<contrib::SoftDrop>().has_substructure()) {
  // Extract groomed momentum sharing
  double zg = groomed_jet.structure_of<contrib::SoftDrop>().zg();
  
  // Extract groomed angular separation
  double thetag = groomed_jet.structure_of<contrib::SoftDrop>().thetag();
}
```

**SoftDrop condition:** `z > z_cut × (θ/R₀)^β`
- β=0: Modified Mass-Drop Tagger (mMDT)
- β>0: Angular-dependent grooming

---

## Example Analyses

### Example: z_g Spectrum Analysis (`zg_spectrum.cc`)

Computes the NLO differential cross-section for groomed momentum sharing z_g.

**Key Features:**
- Leading jet selection (highest pt)
- SoftDrop grooming with configurable parameters
- Differential cross-section histogramming
- Full error propagation with `AverageAndError`
- Command-line interface

**Quick Start:**
```bash
# Build
make

# Run with defaults (100k events, Z mass, mMDT)
./zg_spectrum

# Custom parameters
./zg_spectrum -nev 1000000 -sqrts 500 -beta 0 -zcut 0.1 -out results.dat
```

**Analysis Structure:**
```cpp
void user_analysis(int &N, int &NA, int &itype, 
                   double p[7][4], double &weight) {
  // End-of-event marker
  if (N == 0) {
    iev++;
    return;
  }

  // Born level
  if (NA == 0) {
    sigma_born.add_entry(weight);
    return;
  }

  // NLO real emissions only (jets with substructure)
  if (NA != 1) return;

  // Convert to FastJet
  vector<PseudoJet> event(N);
  for (int i = 0; i < N; i++) {
    event[i] = p[i];
  }

  // Cluster jets
  ClusterSequence cs(event, jet_def);
  vector<PseudoJet> jets = sorted_by_pt(cs.inclusive_jets());

  // Select leading jet
  const PseudoJet &leading_jet = jets[0];
  
  // Apply energy threshold
  if (leading_jet.E() < Emin) return;

  // Accumulate NLO cross section
  sigma_nlo.add_entry(weight);

  // Apply SoftDrop
  PseudoJet groomed_jet = sd(leading_jet);

  // Extract z_g and histogram
  if (groomed_jet.structure_of<contrib::SoftDrop>().has_substructure()) {
    double zg = groomed_jet.structure_of<contrib::SoftDrop>().zg();
    zg_nlo.add_entry(zg, weight);
  }
}
```

**Output Format:**
```
# Header with parameters and cross-sections
# bin_center    bin_content    bin_error    d_sigma/dz_g    error
1.000000e-01   1.234567e+02   1.111111e+01  2.469134e+03   2.222222e+02
1.100000e-01   2.345678e+02   1.532088e+01  4.691356e+03   3.064176e+02
...
```

**Command-Line Options:**
```
-nev <n>        Number of events (default: 100000)
-sqrts <E>      Center-of-mass energy in GeV (default: 91.19)
-R <R>          Jet radius (default: 0.4)
-beta <beta>    SoftDrop beta parameter (default: 0.0)
-zcut <zcut>    SoftDrop z_cut threshold (default: 0.1)
-Eminfrac <f>   Min jet energy as fraction of beam (default: 0.8)
-out <file>     Output file (default: zg_spectrum.dat)
-h, --help      Show help message
```

---

## Building and Compilation

### Makefile

The provided Makefile is configured for the `zg_spectrum` analysis:

```makefile
# Main target
all: zg_spectrum

# Build Fortran library
libevent2.a: event2_03-stripped.f
	gfortran -O3 -c event2_03-stripped.f
	ar cru libevent2.a event2_03-stripped.o
	ranlib libevent2.a

# Build z_g spectrum analysis
zg_spectrum: zg_spectrum.o libevent2.a
	g++ zg_spectrum.o -L. -levent2 -lgfortran $(FASTJET_LIBS) -o zg_spectrum

zg_spectrum.o: zg_spectrum.cc SimpleHist.hh AverageAndError.hh event2.h
	g++ $(CXXFLAGS) $(FASTJET_CXX) -c zg_spectrum.cc
```

### Build Steps

```bash
# Navigate to directory
cd hepsoftware/event2_Simone/event2

# Build everything
make

# Clean build
make clean
make

# Remove all generated files
make distclean
```

### FastJet Configuration

The Makefile auto-detects FastJet:
```makefile
FASTJET_PREFIX = ../../fastjet
FASTJET_CXX = $(shell $(FASTJET_PREFIX)/bin/fastjet-config --cxxflags)
FASTJET_LIBS = $(shell $(FASTJET_PREFIX)/bin/fastjet-config --libs --plugins)
```

If auto-detection fails, edit `FASTJET_PREFIX` in the Makefile to point to your FastJet installation.

---

## Modifying the Software

### 1. Creating a New Observable

```cpp
#include "event2.h"
#include "AverageAndError.hh"
#include <fastjet/ClusterSequence.hh>

AverageAndError my_observable_lo, my_observable_nlo;

void my_analysis(int &N, int &NA, int &itype,
                 double p[7][4], double &weight) {
  if (N == 0) return;  // Skip end-of-event
  
  // Convert to FastJet
  vector<PseudoJet> event(N);
  for (int i = 0; i < N; i++) {
    event[i] = p[i];
  }
  
  // Cluster jets
  JetDefinition jet_def(ee_genkt_algorithm, 0.4, -1.0);
  vector<PseudoJet> jets = jet_def(event);
  
  // Calculate observable
  double obs = /* your calculation */;
  
  // Fill by order
  if (NA == 0) {
    my_observable_lo.add_entry(obs * weight);
  } else if (NA >= 1) {
    my_observable_nlo.add_entry(obs * weight);
  }
}

int main() {
  int nev = 100000;
  double em = 91.19;
  int nf = 5;
  
  event2_(nev, em, nf, &my_analysis);
  
  cout << "LO:  " << my_observable_lo.average() 
       << " ± " << my_observable_lo.error() << endl;
  cout << "NLO: " << my_observable_nlo.average()
       << " ± " << my_observable_nlo.error() << endl;
  
  return 0;
}
```

### 2. Using Histograms

```cpp
#include "SimpleHist.hh"

SimpleHist my_hist(0.0, 1.0, 50);  // 50 bins from 0 to 1

void analysis(int &N, int &NA, int &itype,
              double p[7][4], double &weight) {
  if (N == 0) return;
  
  double value = /* calculate something */;
  
  if (NA == 1) {  // NLO only
    my_hist.add_entry(value, weight);
  }
}

// Later, output results
my_hist.output(cout);

// Or to file
ofstream fout("results.dat");
my_hist.output(fout);
```

### 3. Analyzing All Jets

```cpp
void all_jets_analysis(int &N, int &NA, int &itype,
                       double p[7][4], double &weight) {
  if (N == 0 || NA != 1) return;
  
  vector<PseudoJet> event(N);
  for (int i = 0; i < N; i++) event[i] = p[i];
  
  // Cluster
  JetDefinition jet_def(ee_genkt_algorithm, 0.4, -1.0);
  vector<PseudoJet> jets = jet_def(event);
  
  // Loop over all jets
  for (const PseudoJet &jet : jets) {
    if (jet.E() < Emin) continue;
    
    // Apply grooming
    PseudoJet groomed = sd(jet);
    
    if (groomed.structure_of<contrib::SoftDrop>().has_substructure()) {
      double zg = groomed.structure_of<contrib::SoftDrop>().zg();
      hist.add_entry(zg, weight);
    }
  }
}
```

### 4. Customizing Generator Parameters

```cpp
int main() {
  int nev = 1000000;
  double em = 500.0;       // 500 GeV collider
  int nf = 5;
  
  // Extended control
  int metype = 1;          // Leiden normalization
  double cutoff = 1e-10;   // Tighter cutoff
  int seed1 = 987654;
  int seed2 = 123456;
  
  event2extended_(nev, em, nf, &my_analysis,
                  metype, cutoff, seed1, seed2);
  
  return 0;
}
```

### 5. Different Jet Algorithms

```cpp
// Durham algorithm (kt in e+e-)
JetDefinition durham_def(ee_kt_algorithm);
ClusterSequence cs_durham(event, durham_def);
vector<PseudoJet> jets = cs_durham.exclusive_jets_ycut(0.01);

// Cambridge/Aachen
JetDefinition ca_def(ee_genkt_algorithm, R, 0.0);

// Anti-kt (genkt with p=-1)
JetDefinition antikt_def(ee_genkt_algorithm, R, -1.0);
```

---

## Physics and Technical Details

### Matrix Element Types

| MEtype | Name | Description | Normalization |
|--------|------|-------------|---------------|
| 0 | ERT | Ellis-Ross-Terrano | 2-parton σ = 1 |
| 1 | Leiden | Leiden convention (default) | Physical σ in nb |
| 2 | Giele-Glover | Alternative | Physical σ in nb |

**Recommendation:** Use MEtype=1 (Leiden) for physical cross-sections in nanobarns.

### Phase Space Cutoffs

- **cutoff**: Lower threshold for m_ij²/Q² (default: 10⁻⁸)
  - Events with any m_ij²/Q² < cutoff are **rejected**
  - Smaller values = more accurate but slower
  - Typical range: 10⁻¹⁰ to 10⁻⁶

- **cutup**: Upper threshold (default: 1, i.e., no upper limit)
  - Events with any m_ij²/Q² > cutup are **marked** (KEEP=.TRUE.)
  - Used for internal optimization

### Importance Sampling

Parameters **npow1** and **npow2** control sampling efficiency:
- Default: npow1 = npow2 = 2
- Higher values: More sampling near singular regions
- Typical range: 1 to 4

### QCD Constants

Automatically initialized in EVENT2:

| Constant | Value | Description |
|----------|-------|-------------|
| CF | 4/3 | Fundamental color factor |
| CA | 3 | Adjoint color factor |
| TR | 1/2 | Trace normalization |
| π | 3.14159... | Pi |
| α_em | 1/128 | Electromagnetic coupling |

### Event Weight Interpretation

The weight passed to the user analysis function represents:
```
weight = (normalization) × (matrix element) × (phase space) / (jacobian) / (n_events)
```

For physical cross-sections:
- Sum all weights: `Σ weight` = total cross-section (in nb for MEtype=1)
- LO contribution: weights with NA=0
- NLO contribution: weights with NA=1 or NA=2

Combining orders:
```
σ_total = σ_LO + (α_s/2π) × σ_NLO
```

### NLO Structure

Each event produces 17 callbacks:
- **1 Born** (2-parton, NA=0)
- **1 Virtual** (2-parton loop, NA=1)
- **1 Real + 2 Subtractions** (3-parton, NA=1)
- **1 Virtual** (3-parton loop, NA=2)
- **1 Real + 10 Subtractions** (4-parton, NA=2)
- **1 End-of-event** (N=0)

This structure implements the Catani-Seymour dipole subtraction method, ensuring cancellation of soft and collinear divergences.

---

## Comparison Table: Original vs Modified

| Feature | Original (mLR.f) | Modified (event2_03-stripped.f) |
|---------|------------------|----------------------------------|
| **Architecture** | Standalone program | Library with C++ interface |
| **Main program** | Required, hardcoded | Commented out, flexible |
| **Analysis location** | Fortran DEMO subroutine | C++ user callback |
| **Parameter control** | Limited (cmd line seeds) | Three-tier API with full control |
| **Physics parameters** | Hardcoded in source | Runtime configurable |
| **Random seeds** | Command-line arguments | Function parameters |
| **Matrix element type** | Fixed (MEtype=1) | Configurable (0, 1, or 2) |
| **Phase space cutoff** | Fixed (10⁻⁸) | Configurable |
| **Sampling parameters** | Fixed (2, 2) | Configurable (npow1, npow2) |
| **Language** | Pure Fortran 77 | Fortran 77 + C++ |
| **Output** | Fortran WRITE statements | C++ streams, flexible |
| **Statistical tools** | Manual accumulation | AverageAndError class |
| **FastJet support** | None | Direct integration |
| **Extensibility** | Requires modifying Fortran | Easy C++ extensions |

---

## File Structure

```
event2_Simone/
├── event2/
│   ├── event2_03-stripped.f    # Modified Fortran library
│   ├── event2.h                # C++ interface header
│   ├── AverageAndError.hh      # Statistical analysis class
│   ├── SimpleHist.hh           # Histogram class (new)
│   ├── zg_spectrum.cc          # Example: z_g spectrum (new)
│   ├── multifractal.cc         # Example: energy flow analysis
│   ├── ptmmdt.cc               # Example: mMDT analysis
│   ├── Makefile                # Build system for zg_spectrum
│   ├── Makefile.bak            # Original Makefile
│   ├── libevent2.a             # Compiled library (generated)
│   ├── README_zg_spectrum.md   # User guide for zg_spectrum
│   └── IMPLEMENTATION_NOTES.md # Technical documentation
└── OVERVIEW.md                 # This documentation

Dependencies:
├── fastjet/                    # FastJet installation
│   ├── include/
│   ├── lib/
│   └── bin/fastjet-config
└── [Standard libraries]        # gfortran, g++, libstdc++
```

---

## Frequently Asked Questions

### Q1: Why are there 17 callbacks per event?

**A:** EVENT2 uses the Catani-Seymour dipole subtraction method for NLO calculations. Each event needs real emission contributions, virtual corrections, and subtraction terms to cancel divergences locally.

### Q2: How do I get physical cross-sections in nanobarns?

**A:** Use `MEtype=1` (Leiden) or `MEtype=2` (Giele-Glover), then sum all weights:
```cpp
if (NA == 0) sigma_born.add_entry(weight);
else         sigma_nlo.add_entry(weight);

// Final: σ_total = σ_born + (α_s/2π) × σ_nlo (in nb)
```

### Q3: Can I use EVENT2 for hadron colliders?

**A:** No. EVENT2 is specifically designed for e+e- collisions. For pp/pp̄ collisions, use MCFM, NLOJET++, Sherpa, or MadGraph5_aMC@NLO.

### Q4: How do I parallelize EVENT2 runs?

**A:** Run multiple instances with different random seeds:
```bash
./zg_spectrum -nev 1000000 -out run1.dat &
./zg_spectrum -nev 1000000 -out run2.dat &
./zg_spectrum -nev 1000000 -out run3.dat &
wait
# Combine results statistically
```

### Q5: What FastJet algorithms work best for e+e-?

**Recommended algorithms:**
- **Durham (ee_kt_algorithm)**: Standard for e+e-, uses exclusive jets
- **Generalized kt (ee_genkt_algorithm)**: Flexible, parameter p
  - p = 1: kt algorithm
  - p = 0: Cambridge/Aachen
  - p = -1: anti-kt

### Q6: How do I cite this software?

**For EVENT2:**
- S. Catani and M.H. Seymour, Nucl. Phys. B 485 (1997) 291-419, arXiv:hep-ph/9605323
- S. Catani and M.H. Seymour, Phys. Lett. B 378 (1996) 287-301

**For C++ interface:**
- G. Soyez (2014), unpublished modifications

**For FastJet:**
- M. Cacciari, G.P. Salam and G. Soyez, Eur. Phys. J. C 72 (2012) 1896, arXiv:1111.6097

**For SoftDrop:**
- A.J. Larkoski, S. Marzani, G. Soyez, J. Thaler, JHEP 05 (2014) 146, arXiv:1402.2657

---

## References

### Primary References

1. **Catani-Seymour Dipole Subtraction:**
   - S. Catani & M.H. Seymour, Phys. Lett. B378 (1996) 287
   - S. Catani & M.H. Seymour, Nucl. Phys. B485 (1997) 291, arXiv:hep-ph/9605323

2. **EVENT2 Software:**
   - Mike Seymour, Version 0.3 (November 1997)

3. **C++ Interface:**
   - G. Soyez (2014-09-26) - Added EVENT2EXTENDED and parameter control

### FastJet and Jet Substructure

4. **FastJet:**
   - M. Cacciari, G.P. Salam, G. Soyez, Eur. Phys. J. C72 (2012) 1896, arXiv:1111.6097
   - http://fastjet.fr

5. **SoftDrop/mMDT:**
   - A.J. Larkoski, S. Marzani, G. Soyez, J. Thaler, JHEP 05 (2014) 146, arXiv:1402.2657

### Related Tools

6. **Other NLO Generators:**
   - MCFM (hadron colliders)
   - NLOJET++ (jets at NLO)
   - Sherpa (multi-purpose event generator)
   - MadGraph5_aM