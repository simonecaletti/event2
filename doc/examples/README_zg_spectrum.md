# z_g Spectrum Analysis with EVENT2 and FastJet

## Overview

This program computes the NLO differential cross-section for the groomed momentum sharing `z_g` of the leading jet in e+e- collisions. It uses:

- **EVENT2**: NLO event generator for e+e- → jets
- **FastJet**: Jet clustering with e+e- algorithms
- **SoftDrop**: Jet grooming technique to extract `z_g`

## What is z_g?

The groomed momentum sharing `z_g` is defined through the SoftDrop procedure:

1. Cluster the jet with Cambridge/Aachen algorithm
2. Recursively de-cluster: jet → subjet₁ + subjet₂
3. Calculate symmetry: `z = min(p_T1, p_T2) / (p_T1 + p_T2)`
4. Calculate angle: `θ = ΔR(subjet₁, subjet₂)`
5. Check condition: `z > z_cut · (θ/R₀)^β`
6. If condition passes: **z_g = z** (stop)
7. If condition fails: recurse into harder subjet

For β=0 (mMDT), this reduces to: `z > z_cut`

## Building

### Prerequisites

- `gfortran` (Fortran compiler)
- `g++` (C++ compiler)
- FastJet library with RecursiveTools contrib

### Compilation

```bash
make
```

This will:
1. Compile the Fortran EVENT2 library
2. Build `zg_spectrum` executable

## Usage

### Basic Usage

```bash
./zg_spectrum
```

Runs with default parameters:
- 100,000 events
- √s = 91.19 GeV (Z mass)
- R = 0.4 (jet radius)
- β = 0.0 (mMDT)
- z_cut = 0.1
- Min jet energy = 0.8 × E_beam

### Command-Line Options

```bash
./zg_spectrum [options]

Options:
  -nev <n>        Number of events (default: 100000)
  -sqrts <E>      Center-of-mass energy in GeV (default: 91.19)
  -R <R>          Jet radius (default: 0.4)
  -beta <beta>    SoftDrop beta parameter (default: 0.0)
  -zcut <zcut>    SoftDrop z_cut threshold (default: 0.1)
  -Eminfrac <f>   Min jet energy as fraction of beam (default: 0.8)
  -out <file>     Output file (default: zg_spectrum.dat)
  -h, --help      Show help message
```

### Examples

**Standard mMDT (β=0):**
```bash
./zg_spectrum -nev 1000000 -zcut 0.1 -out zg_mmdt.dat
```

**SoftDrop with β=2:**
```bash
./zg_spectrum -nev 1000000 -beta 2 -zcut 0.1 -out zg_sd_beta2.dat
```

**LEP energy (√s = 91.19 GeV):**
```bash
./zg_spectrum -nev 500000 -sqrts 91.19 -out zg_lep.dat
```

**Higher energy (√s = 500 GeV):**
```bash
./zg_spectrum -nev 500000 -sqrts 500 -out zg_500gev.dat
```

## Output Format

The output file contains:

```
# Header with run parameters
# Cross sections (Born and NLO)
# 
# Histogram data:
# bin_center    bin_content    bin_error    d_sigma/dz_g    error
0.050000e+00   1.234567e+02   1.111111e+01  2.469134e+03   2.222222e+02
0.060000e+00   2.345678e+02   1.532088e+01  4.691356e+03   3.064176e+02
...
```

### Columns:

1. **bin_center**: Center of z_g bin
2. **bin_content**: Sum of weights in bin (cross-section × Δz_g)
3. **bin_error**: Statistical error on bin_content
4. **d_sigma/dz_g**: Differential cross-section (in nb)
5. **error**: Statistical error on d_sigma/dz_g

## Physics Details

### Algorithm

1. **Event Generation**: EVENT2 generates e+e- → jets at NLO
2. **Jet Clustering**: FastJet e+e- generalized kt (anti-kt variant)
3. **Leading Jet**: Select highest p_T jet
4. **Energy Cut**: Require E_jet > Emin_frac × E_beam
5. **SoftDrop Grooming**: Apply SoftDrop to extract z_g
6. **Histogram**: Fill z_g spectrum with NLO weights

### Leading Jet Selection

In e+e- collisions:
- Leading jet = highest transverse momentum (p_T)
- Usually the jet closer to the beam axis
- Contains most of the event energy in back-to-back topology

### SoftDrop Parameters

- **β = 0**: Modified Mass-Drop Tagger (mMDT)
  - Pure angular-independent cut: z > z_cut
  - Recommended for robust grooming
  
- **β > 0**: Standard SoftDrop
  - Angular-dependent: z > z_cut · (θ/R₀)^β
  - β=1: Linear suppression
  - β=2: Quadratic suppression

- **z_cut**: Typical values 0.05–0.2
  - Lower z_cut: More aggressive grooming
  - Higher z_cut: More conservative

### NLO Accuracy

The calculation includes:
- Born (2-parton) contribution
- Real emission (3-parton) at O(α_s)
- Virtual corrections (2-parton loops) at O(α_s)
- Dipole subtractions (cancels divergences)

**Note**: Only NLO real emissions (NA=1) contribute to jets with substructure, so only these are histogrammed.

## Code Structure

```
zg_spectrum.cc
├── Global variables (parameters, histograms)
├── user_analysis()        # Called by EVENT2 for each sub-event
│   ├── Convert momenta to FastJet
│   ├── Cluster jets
│   ├── Select leading jet
│   ├── Apply SoftDrop
│   └── Extract z_g and fill histogram
├── write_output()         # Save results to file
└── main()                 # Setup and run
```

## Troubleshooting

### FastJet not found

If you get compilation errors about FastJet:

```bash
# Edit Makefile and set FASTJET_PREFIX to your installation
FASTJET_PREFIX = /path/to/your/fastjet

# Or set it on command line
make FASTJET_PREFIX=/path/to/fastjet
```

### Empty histogram

If z_g histogram is empty:

**Possible causes:**
1. Energy threshold too high → Lower `-Eminfrac`
2. No jets found → Lower energy threshold or check jet algorithm
3. z_cut too high → No jets pass SoftDrop condition

**Solutions:**
```bash
# Lower energy threshold
./zg_spectrum -Eminfrac 0.5

# Lower z_cut
./zg_spectrum -zcut 0.05

# More events for statistics
./zg_spectrum -nev 1000000
```

### Large statistical errors

**Solution:** Increase number of events:
```bash
./zg_spectrum -nev 5000000
```

## Example Plots

To plot the results (using Python):

```python
import numpy as np
import matplotlib.pyplot as plt

# Load data (skip comment lines)
data = np.loadtxt('zg_spectrum.dat')
zg = data[:, 0]          # bin centers
dsigma = data[:, 3]      # differential cross-section
error = data[:, 4]       # errors

# Plot
plt.errorbar(zg, dsigma, yerr=error, fmt='o-', label='NLO')
plt.xlabel(r'$z_g$')
plt.ylabel(r'$d\sigma/dz_g$ [nb]')
plt.yscale('log')
plt.legend()
plt.grid(True, alpha=0.3)
plt.savefig('zg_spectrum.pdf')
plt.show()
```

## References

### SoftDrop/mMDT
- A.J. Larkoski, S. Marzani, G. Soyez, J. Thaler  
  "Soft Drop"  
  JHEP 05 (2014) 146, arXiv:1402.2657

### EVENT2
- S. Catani & M.H. Seymour  
  "A general algorithm for calculating jet cross sections in NLO QCD"  
  Nucl. Phys. B 485 (1997) 291, arXiv:hep-ph/9605323

### FastJet
- M. Cacciari, G.P. Salam, G. Soyez  
  "FastJet User Manual"  
  Eur. Phys. J. C 72 (2012) 1896, arXiv:1111.6097

## Extensions

### Possible modifications:

1. **Multiple jets**: Analyze all jets, not just leading
2. **Different algorithms**: Try Durham (ee_kt_algorithm)
3. **Other observables**: Extract θ_g, mass, etc.
4. **2D histograms**: z_g vs θ_g
5. **Comparison**: LO vs NLO contributions

See `OVERVIEW.md` for detailed information on modifying the code.

## Contact

For questions about:
- **EVENT2**: See original documentation
- **This implementation**: Check `OVERVIEW.md`
- **FastJet**: http://fastjet.fr

---

*Version: 1.0*  
*Last updated: 2024*