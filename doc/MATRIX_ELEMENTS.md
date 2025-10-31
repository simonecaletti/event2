# Matrix Elements and NLO Structure in EVENT2

## Overview

EVENT2 is a Monte Carlo event generator for e⁺e⁻ annihilation to jets at next-to-leading order (NLO) in αₛ, based on the Catani-Seymour dipole subtraction method (Phys. Lett. B378 (1996) 287).

## What EVENT2 Computes

### Summary Table

| Process | Order | Partons Required | NA Value | Included in EVENT2 |
|---------|-------|------------------|----------|-------------------|
| 2-jet   | LO    | 2 (qq̄)           | 0        | ✓ Yes             |
| 2-jet   | NLO   | 2 (virtual) + 3 (real) | 1        | ✓ Yes             |
| 3-jet   | LO    | 3 (qq̄g)          | 1        | ✓ Yes             |
| 3-jet   | NLO   | 3 (virtual) + 4 (real) | 2        | ✓ Yes             |
| 4-jet   | LO    | 4 (qq̄gg or qq̄q'q̄') | 2        | ✓ Yes             |
| 4-jet   | NLO   | 4 (virtual) + 5 (real) | —        | ✗ **NO**          |

### Important Limitation

**EVENT2 does NOT include 5-parton matrix elements**, therefore it **cannot** compute 4-jet production at NLO. The maximum parton multiplicity is 4, which is sufficient for:
- 2-jet production at NLO
- 3-jet production at NLO  
- 4-jet production at LO only

**Important:** 4-jet production at NLO would require 5-parton matrix elements, which are **not implemented** in EVENT2.

## The NA Parameter

**NA** represents the power of αₛ in the matrix element:

- **NA=0**: O(αₛ⁰) = Leading Order (LO) for 2-jet production
- **NA=1**: O(αₛ¹) = NLO for 2-jet, LO for 3-jet production
- **NA=2**: O(αₛ²) = NLO for 3-jet, LO for 4-jet production

## Event Structure

Each event produces **17 callbacks** to the user analysis function:

| Callback | N (partons) | NA | itype | Description | Count |
|----------|-------------|----|----|-------------|-------|
| 1 | 2 | 0 | 0 | Born (tree-level 2-parton qq̄) | 1 |
| 2 | 2 | 1 | 2 | Virtual (2-parton one-loop) | 1 |
| 3 | 3 | 1 | 0 | Real (tree-level 3-parton) | 1 |
| 4-5 | 2 | 1 | 1 | Subtractions (3→2 dipole) | 2 |
| 6 | 3 | 2 | 2 | Virtual (3-parton one-loop) | 1 |
| 7 | 4 | 2 | 0 | Real (tree-level 4-parton) | 1 |
| 8-17 | 3 | 2 | 1 | Subtractions (4→3 dipole) | 10 |
| 18 | 0 | 0 | 0 | End-of-event marker | 1 |

**Total: 18 callbacks per event**

The comment in the source code states "17 times per event" because the end-of-event marker (N=0) is not counted as an analysis callback.

### Callback Parameters

- **N**: Number of final-state partons (0 = end-of-event marker)
- **NA**: Order in αₛ (0=LO, 1=NLO first part, 2=NLO second part)
- **itype**: Event type
  - 0 = real emission (tree-level)
  - 1 = counterterm (dipole subtraction)
  - 2 = virtual correction (one-loop)
- **p[7][4]**: Momentum array
- **weight**: Event weight for integration

## Matrix Element Implementations

EVENT2 provides **three different matrix element implementations**, selected by the `METYPE` parameter:

### 1. ERT Method (METYPE = 0)

**Ellis-Ross-Terrano** analytic formulas using invariant amplitudes.

#### 2-Parton Matrix Element
- **Subroutine**: `MATTWO` (line 504)
- **Process**: e⁺e⁻ → qq̄
- **Normalization**: Unity (1.0) for ERT convention
- **Result**: M = 1

#### 3-Parton Matrix Element
- **Subroutine**: `MATTHR` (line 530)
- **Process**: e⁺e⁻ → qq̄g
- **Includes**: Color factors CF, but not αₛ/2π
- **Formula**:
```
M = CF × 16π² × (E₁² + E₂²) / (Q² × s₁₃ × s₂₃)
```
where E₁ = Q² - s₂₃, E₂ = Q² - s₁₃

#### 4-Parton Matrix Element
- **Subroutine**: `MATFOR` (line 675)
- **Process**: e⁺e⁻ → qq̄gg or qq̄q'q̄'
- **Includes**: Color factors CF, CA, TR, but not (αₛ/2π)²

The 4-parton matrix element is computed using five component functions:
```fortran
A = ERTA(P,1,2,3,4) + permutations  ! CF contribution
B = ERTB(P,1,2,3,4) + permutations  ! CF-CA interference
C = ERTC(P,1,2,3,4) + permutations  ! CA contribution
DD = ERTD(P,1,2,3,4) + permutations  ! TR contribution (distinct flavors)
DS = ERTD(P,2,1,3,4) + permutations  ! TR contribution (same flavor)
E = ERTE(P,1,2,3,4) + permutations  ! CF-CA interference

M = CF·(A+B+E) + CA·[C-(B+E)/2] + nf·TR·[DD+(DS-DD/2)/nf]
```

**Key Functions** (lines 1202-1340):
- `ERTA(P,I,J,K,L)`: Color structure type A
- `ERTB(P,I,J,K,L)`: Color structure type B
- `ERTC(P,I,J,K,L)`: Color structure type C
- `ERTD(P,I,J,K,L)`: Color structure type D
- `ERTE(P,I,J,K,L)`: Color structure type E

Each function computes specific terms in the squared matrix element with different color factor contributions.

### 2. Leiden Method (METYPE = 1)

Similar to ERT but with different normalization.
- Used for cross-checking
- Matrix elements contracted with lepton currents
- Functions: `LEIA`, `LEIB`, `LEIC`, `LEID`, `LEIE` (lines 1341-1700)
- Cross-section normalized to Born e⁺e⁻ → qq̄ in nanobarns

### 3. Giele-Glover Method (METYPE = 2)

**SFMEE library** implementing helicity amplitudes using spinor methods.

**Main Interface**:
- **Subroutine**: `SFMEE(npar, nloop, eetot)` (line 1928)
- Calls specialized routines based on parton multiplicity:
  - `npar=2`: `SFEE2J` → e⁺e⁻ → qq̄
  - `npar=3`: `SFEE3J` → e⁺e⁻ → qq̄g
  - `npar=4`: `SFEE4J` → e⁺e⁻ → qq̄gg or qq̄q'q̄'

**Core Functions**:
- **`EEQ2GN(n, nloop, rl, rr, zhl, zhr, rmz, rgz)`** (line 2187)
  - Computes e⁺e⁻ → qq̄ + n gluons (n = 0, 1, 2)
  - Uses spinor products and helicity amplitudes
  - Handles both γ and Z exchange
  - Based on: Berends, Giele & Kuijf, Nucl. Phys. B321 (1989) 595
  - NLO: Giele & Glover, Phys. Rev. D46 (1992) 1980
  
- **`EEQ4(rl, rr, rmz, rgz, I1, I2, I3, I4)`** (line 2732)
  - Computes e⁺e⁻ → qq̄q'q̄'
  - Modified to enable simple summing over permutations

**Helicity Amplitude Helpers**:
- `HPMPM`: Helicity configuration +−+−
- `HPMMP`: Helicity configuration +−−+
- `SETSPN`: Sets up Weyl-van der Waerden spinors
- `SQUAR`: Squares amplitudes and sums over helicities
- `CONGAT`: Complex conjugation with energy sign correction

Reference: Berends, Giele, Kuijf — "Exact expressions for processes involving a vector boson and up to five partons"

## Virtual Corrections (One-Loop)

### 2-Parton One-Loop (NA=1)
- **Subroutine**: `VIRTWO` (line 776)
- **Method**: Poles removed, finite remainder taken
- **Result**: CF·(π²−8) times Born + subtraction terms

**Special Functions:**
- `ERTV(P)` (line 871): Virtual terms not proportional to tree-level
- `LEIV(P,K)`: One-loop hadronic tensor contracted with -K^μ K^ν

### 3-Parton One-Loop (NA=2)
- **Subroutine**: `VIRTHR` (line 802)
- **Components**:
  - Terms proportional to tree-level: CF and CA contributions
  - Finite non-proportional terms: `ERTV` or `LEIV` functions
- **Includes**: Logarithms of invariant mass ratios and dilogarithms

**Helper Functions**:
- `ERTV(P)` (line 871): Non-trivial virtual contributions (ERT method)
- `LEIV(P,K)` (line 912): Hadronic tensor contracted with external momentum (Leiden)

Both use dilogarithm function and complex analytical expressions involving:
```
R(x,y) = ln(x)ln(y) - ln(x)ln(1-x) - ln(y)ln(1-y) + π²/6 - Li₂(x) - Li₂(y)
```

## Dipole Subtraction

The Catani-Seymour method uses local counterterms to cancel soft and collinear divergences.

### 3-Parton Subtraction (3→2)
- **Subroutine**: `SUBTHR` (line 985)
- **Permutations**: 2 (NPERM3=2)
- **Splitting function**: CF·[2/(1-y) - (1+z)]
- **Kinematics**: Maps 3-parton phase space to 2-parton using dipole variables

### 4-Parton Subtraction (4→3)
- **Subroutine**: `SUBFOR` (line 1045)
- **Permutations**: 10 (NPERM4=10)
- **Splitting functions**:
  - Quark-gluon: CF or (CF - CA/2) depending on color flow
  - Gluon splitting: CA with specific kinematic factors
- **Also uses**: Contracted matrix element `CONTHR` for soft gluon limits

## Color Factors

Standard QCD color factors used throughout:

```fortran
CF = (CA² - 1) / (2 × CA) = 4/3    ! Fundamental representation
CA = 3                              ! Adjoint representation (gluons)
TR = 1/2                            ! Normalization
nf = Number of active quark flavors
```

These are set in common block `/CONCOM/` and applied to separate color structures in the matrix elements.

## Phase Space Generation

### 2-Parton Phase Space
- **Subroutine**: `GENTWO` (line 251)
- **Weight**: 1/(16π·s)
- **Variables**: Cosine of scattering angle, azimuthal angle

### 3-Parton Phase Space
- **Subroutine**: `GENTHR` (line 302)
- **Method**: Dipole emission from 2-parton configuration
- **Variables**: Energy fractions x₁, x₂
- **Weight**: s/(32π²)

### 4-Parton Phase Space
- **Subroutine**: `GENFOR` (line 349)
- **Method**: Dipole emission from 3-parton configuration
- **Variables**: Energy fractions x₁, x₂ for splitting
- **Weight**: s/(32π²)

### Importance Sampling
- Powers NPOW1, NPOW2 control sampling of soft/collinear regions
- Default: NPOW1=2, NPOW2=2
- Sampling enhanced near singular regions: x → 1

## Infrared Safety

### Cutoff Parameters
- **CUTOFF**: Hard cutoff on invariant masses (yᵢⱼ = 2pᵢ·pⱼ/s)
- **CUTUP**: Upper cutoff for special treatment
- Events with yᵢⱼ < CUTOFF are rejected
- Events with CUTOFF < yᵢⱼ < CUTUP flagged with KEEP=.TRUE.

These cutoffs ensure:
1. Numerical stability in matrix element evaluation
2. Proper cancellation of IR divergences between real and virtual
3. Physical cross sections for infrared-safe observables

## Using the Matrix Elements

### In User Analysis Code

```fortran
SUBROUTINE USER_ANALYSIS(N, NA, ITYPE, P, WEIGHT)
  INTEGER N, NA, ITYPE
  DOUBLE PRECISION P(4,7), WEIGHT
  
  ! N = 0: End of event marker
  IF (N == 0) RETURN
  
  ! Born contribution (2-parton, NA=0)
  IF (N == 2 .AND. NA == 0) THEN
    ! Leading order 2-jet
  ENDIF
  
  ! NLO real emission (3-parton, NA=1)
  IF (N == 3 .AND. NA == 1 .AND. ITYPE == 0) THEN
    ! 2-jet NLO real
  ENDIF
  
  ! NLO real emission (4-parton, NA=2)
  IF (N == 4 .AND. NA == 2 .AND. ITYPE == 0) THEN
    ! 3-jet NLO real (or 4-jet LO)
  ENDIF
  
  ! Virtual corrections
  IF (ITYPE == 2) THEN
    ! One-loop contributions
  ENDIF
  
END SUBROUTINE
```

### Combining Orders

For a complete NLO calculation:
- **LO**: Sum weights with NA=0
- **NLO**: Sum all weights (NA=0,1,2; all ITYPE)

For differential distributions:
- Accumulate weighted histograms for each contribution
- IR-safe observables will show proper cancellation

## Matrix Element Type Selection

Set via `METYPE` parameter:

| METYPE | Method | Normalization | Use Case |
|--------|--------|---------------|----------|
| 0 | ERT | 1 | Fast, analytical |
| 1 | Leiden | Born cross-section | Physical units |
| 2 | Giele-Glover (SFMEE) | Born cross-section (nb) | Independent check |

**Recommendation:** Use `METYPE=0` (ERT) for production runs. Use `METYPE=2` for cross-checking results.

## Limitations

1. **No 5-parton matrix elements:** Cannot compute 4-jet production at NLO
2. **e⁺e⁻ collisions only:** Not applicable to hadron colliders
3. **Massless partons:** No heavy quark mass effects
4. **Fixed order:** No resummation or parton shower
5. **No photon/Z mass effects in METYPE=0:** Use METYPE=2 for precise electroweak corrections

## Summary

EVENT2 provides a complete NLO calculation for 2-jet and 3-jet production in e⁺e⁻ annihilation:
- **Maximum parton multiplicity:** 4 partons
- **Maximum αₛ order:** O(αₛ²)
- **Two independent implementations** for cross-checking
- **Catani-Seymour dipole subtraction** for IR safety
- **Flexible analysis interface** via user callback function

For 4-jet production at NLO or higher multiplicities, use modern tools like Sherpa, MCFM, or MadGraph5_aMC@NLO.

## References

1. **Catani-Seymour Method**: S. Catani & M.H. Seymour, Phys. Lett. **B378** (1996) 287
2. **ERT Formulas**: R.K. Ellis, D.A. Ross & A.E. Terrano, Nucl. Phys. **B178** (1981) 421
3. **Giele-Glover**: W.T. Giele & E.W.N. Glover, Phys. Rev. **D46** (1992) 1980
4. **Helicity Amplitudes**: F.A. Berends, W.T. Giele & H. Kuijf, Nucl. Phys. **B321** (1989) 595
5. **Original EVENT2**: M.H. Seymour, Computer Physics Communications **90** (1995) 95-101

## Source Code Locations

| Component | File | Line | Subroutine |
|-----------|------|------|------------|
| Main loop | event2_03-stripped.f | 153-240 | EVENT2FULL |
| 2-parton ME (ERT) | event2_03-stripped.f | 504 | MATTWO |
| 3-parton ME (ERT) | event2_03-stripped.f | 530 | MATTHR |
| 4-parton ME (ERT) | event2_03-stripped.f | 675 | MATFOR |
| ERTA function | event2_03-stripped.f | 1202 | ERTA |
| ERTB function | event2_03-stripped.f | 1229 | ERTB |
| ERTC function | event2_03-stripped.f | 1250 | ERTC |
| ERTD function | event2_03-stripped.f | 1303 | ERTD |
| ERTE function | event2_03-stripped.f | 1322 | ERTE |
| 2-parton virtual | event2_03-stripped.f | 776 | VIRTWO |
| 3-parton virtual | event2_03-stripped.f | 802 | VIRTHR |
| 3→2 subtraction | event2_03-stripped.f | 985 | SUBTHR |
| 4→3 subtraction | event2_03-stripped.f | 1045 | SUBFOR |
| SFMEE interface | event2_03-stripped.f | 1928 | SFMEE |
| e⁺e⁻→qq̄+ng (GG) | event2_03-stripped.f | 2187 | EEQ2GN |
| e⁺e⁻→qq̄q'q̄' (GG) | event2_03-stripped.f | 2732 | EEQ4 |

---

**Last Updated**: 2024  
**EVENT2 Version**: 0.3 (November 1997)