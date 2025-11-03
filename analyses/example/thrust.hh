#ifndef THRUST_HH
#define THRUST_HH

#include <cmath>
#include <algorithm>
#include <iostream>

// ----------------------------------------------------------------------
// Thrust (Farhi) for N = 2..4 final-state particles using the NNLOJET
// discrete candidate scan:
//
// *** IMPORTANT: This algorithm ASSUMES MASSLESS PARTICLES ***
// For massive particles, the algorithm can give thrust > 1.0, which is
// physically impossible. The NNLOJET code is designed for high-energy
// quarks/gluons where massless approximation is valid.
//
// Candidates:
//   - Always: all single-particle directions
//   - If N==4: add pair sums (0+1), (0+2), (0+3)
// Selection variable:
//   Tpar = 2 * pp5,
//     where for singles   pp5 = |p_i| (3-mom magnitude),
//           for pairs     pp5 = |p_i + p_j| (3-mom magnitude)
// Normalization:
//   smoms = Σ_i |p_i|
// Outputs:
//   - Thrust T
//   - 1 - T
//   - Thrust axis (unit 3-vector)
// Data layout (NNLOJET convention):
//   p[i][0] = px, p[i][1] = py, p[i][2] = pz, p[i][3] = E
//
//  Author:
//    - Simone Caletti, 31/10/2025
//      (simone.caletti@unito.it)
//
//
// VERIFICATION: This is a direct translation of NNLOJET's set_Taxis
// subroutine from Observables.f90. The algorithm is correct for massless
// particles but may fail for massive ones.
// ----------------------------------------------------------------------

struct ThrustAxis {
  double nx{0.0}, ny{0.0}, nz{1.0};
};

// Core routine: returns T and (by reference) the thrust axis
inline double compute_thrust_and_axis(int N, double p[7][4],
                                      ThrustAxis &axis_out) {
  axis_out = ThrustAxis{}; // reset

  if (N < 2 || N > 4) {
    std::cerr << "compute_thrust_and_axis supports N=2..4 final-state particles\n";
    return -1.0;
  }

  // Scalar sum of 3-momenta magnitudes
  double smoms = 0.0;
  for (int i = 0; i < N; ++i) {
    const double px = p[i][0], py = p[i][1], pz = p[i][2];
    smoms += std::sqrt(px*px + py*py + pz*pz);
  }
  if (smoms == 0.0) return 0.0;

  // Build candidate list (max 7 when N==4: 4 singles + 3 pairs)
  struct Cand { double E, p5, vx, vy, vz; };
  Cand cand[7];
  int ncand = 0;

  // Singles: pp(1:4) = p_i, pp5 = |p_i|
  // This matches NNLOJET which uses E_i, relying on E_i = |p_i| for massless particles
  for (int i = 0; i < N; ++i) {
    const double px = p[i][0], py = p[i][1], pz = p[i][2];
    const double pmag = std::sqrt(px*px + py*py + pz*pz);
    cand[ncand++] = Cand{ p[i][3], pmag, px, py, pz };
  }

  // Pairs for N==4: only (0+1), (0+2), (0+3), mirroring NNLOJET npar==6 branch
  if (N == 4) {
    for (int j = 1; j < 4; ++j) {
      const double pxs = p[0][0] + p[j][0];
      const double pys = p[0][1] + p[j][1];
      const double pzs = p[0][2] + p[j][2];
      const double Es  = p[0][3] + p[j][3];
      const double pabs = std::sqrt(pxs*pxs + pys*pys + pzs*pzs);
      cand[ncand++] = Cand{ Es, pabs, pxs, pys, pzs };
    }
  }

  // Pick candidate with maximum Tpar = 2 * pp5
  double best_Tpar = 0.0;
  int    ithrust   = -1;
  for (int i = 0; i < ncand; ++i) {
    const double Tpar = 2.0 * cand[i].p5;
    if (Tpar > best_Tpar) { best_Tpar = Tpar; ithrust = i; }
  }
  if (ithrust < 0 || best_Tpar == 0.0) return 0.0;

  // Thrust value
  const double T = best_Tpar / smoms;

  // Thrust axis: n = 2 * pp_vec / Tpar (normalize defensively)
  double nx = 2.0 * cand[ithrust].vx / best_Tpar;
  double ny = 2.0 * cand[ithrust].vy / best_Tpar;
  double nz = 2.0 * cand[ithrust].vz / best_Tpar;
  const double nrm = std::sqrt(nx*nx + ny*ny + nz*nz);
  if (nrm > 0.0) { nx /= nrm; ny /= nrm; nz /= nrm; }

  axis_out.nx = nx; axis_out.ny = ny; axis_out.nz = nz;
  return T;
}

// Return only Thrust (keeps your existing shape)
inline double compute_thrust(int N, double p[7][4]) {
  ThrustAxis dummy;
  return compute_thrust_and_axis(N, p, dummy);
}

// Return 1 - Thrust
inline double compute_one_minus_thrust(int N, double p[7][4]) {
  ThrustAxis dummy;
  const double T = compute_thrust_and_axis(N, p, dummy);
  if (T < 0.0) return -1.0;
  return 1.0 - T;
}

// Compute only the thrust axis (returns false on error)
inline bool compute_thrust_axis(int N, double p[7][4], ThrustAxis &axis_out) {
  const double T = compute_thrust_and_axis(N, p, axis_out);
  return (T >= 0.0);
}

#endif // THRUST_HH
