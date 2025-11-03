#ifndef THRUST_HH
#define THRUST_HH

#include <cmath>
#include <iostream>

//----------------------------------------------------------------------
// Thrust computation for 2, 3, and 4 particle final states
//
// Thrust is defined as:
//   T = max_n [ (sum_i |p_i · n|) / (sum_i |p_i|) ]
// where n is a unit vector (the thrust axis)
//
// Properties:
//   - Range: 0.5 ≤ T ≤ 1.0
//   - T = 1.0: perfectly collimated (2-jet)
//   - T = 0.5: isotropic (spherical)
//   - T ~ 2/3: typical 3-jet configuration
//
// Implementation:
//   - 2 particles: Returns 1.0 (trivial, no computation)
//   - 3 particles: Analytical maximum over candidate axes
//   - 4 particles: Iterative algorithm with multiple starting points
//
// Author:
//   - Simone Caletti, 31/10/2025
//     (simone.caletti@unito.it)
//
// Reference:
//   E. Farhi, Phys. Rev. Lett. 39 (1977) 1587
//----------------------------------------------------------------------

// Forward declarations
double compute_thrust_for_axis(int N, double p[7][4], double nx, double ny, double nz, double p_total);
double iterate_thrust_axis(int N, double p[7][4], double nx, double ny, double nz, double p_total);
double compute_thrust_4particles(double p[7][4]);
double compute_thrust(int N, double p[7][4]);

//----------------------------------------------------------------------
// Helper function: compute thrust for a given axis
//----------------------------------------------------------------------
inline double compute_thrust_for_axis(int N, double p[7][4], double nx, double ny, double nz, double p_total) {
  double thrust_sum = 0.0;
  for (int i = 0; i < N; i++) {
    double proj = std::fabs(p[i][0]*nx + p[i][1]*ny + p[i][2]*nz);
    thrust_sum += proj;
  }
  return thrust_sum / p_total;
}

//----------------------------------------------------------------------
// Helper function: iteratively find thrust axis starting from initial direction
// Uses the algorithm: n_new = sum_i sign(p_i · n_old) * p_i
// normalized to unit vector
//----------------------------------------------------------------------
inline double iterate_thrust_axis(int N, double p[7][4], double nx, double ny, double nz, double p_total) {
  const int max_iterations = 100;
  const double tolerance = 1e-8;

  for (int iter = 0; iter < max_iterations; iter++) {
    // Compute new axis direction
    double new_nx = 0.0, new_ny = 0.0, new_nz = 0.0;

    for (int i = 0; i < N; i++) {
      double dot = p[i][0]*nx + p[i][1]*ny + p[i][2]*nz;
      double sign = (dot >= 0) ? 1.0 : -1.0;
      new_nx += sign * p[i][0];
      new_ny += sign * p[i][1];
      new_nz += sign * p[i][2];
    }

    // Normalize
    double norm = std::sqrt(new_nx*new_nx + new_ny*new_ny + new_nz*new_nz);
    if (norm == 0.0) break;

    new_nx /= norm;
    new_ny /= norm;
    new_nz /= norm;

    // Check convergence
    double diff = std::fabs(new_nx - nx) + std::fabs(new_ny - ny) + std::fabs(new_nz - nz);
    if (diff < tolerance) {
      nx = new_nx;
      ny = new_ny;
      nz = new_nz;
      break;
    }

    nx = new_nx;
    ny = new_ny;
    nz = new_nz;
  }

  return compute_thrust_for_axis(N, p, nx, ny, nz, p_total);
}

//----------------------------------------------------------------------
// Compute thrust for 4 particles using iterative algorithm
//----------------------------------------------------------------------
inline double compute_thrust_4particles(double p[7][4]) {
  // Compute total momentum magnitude
  double p_total = 0.0;
  for (int i = 0; i < 4; i++) {
    double px = p[i][0];
    double py = p[i][1];
    double pz = p[i][2];
    p_total += std::sqrt(px*px + py*py + pz*pz);
  }

  if (p_total == 0.0) return 0.0;

  double max_thrust = 0.0;

  // Try each particle direction as starting point
  for (int i = 0; i < 4; i++) {
    double px = p[i][0];
    double py = p[i][1];
    double pz = p[i][2];
    double p_mag = std::sqrt(px*px + py*py + pz*pz);

    if (p_mag == 0.0) continue;

    double nx = px / p_mag;
    double ny = py / p_mag;
    double nz = pz / p_mag;

    double thrust = iterate_thrust_axis(4, p, nx, ny, nz, p_total);
    if (thrust > max_thrust) {
      max_thrust = thrust;
    }
  }

  // Try directions along sums of pairs of particles
  for (int i = 0; i < 4; i++) {
    for (int j = i+1; j < 4; j++) {
      double px_sum = p[i][0] + p[j][0];
      double py_sum = p[i][1] + p[j][1];
      double pz_sum = p[i][2] + p[j][2];
      double p_sum_mag = std::sqrt(px_sum*px_sum + py_sum*py_sum + pz_sum*pz_sum);

      if (p_sum_mag == 0.0) continue;

      double nx = px_sum / p_sum_mag;
      double ny = py_sum / p_sum_mag;
      double nz = pz_sum / p_sum_mag;

      double thrust = iterate_thrust_axis(4, p, nx, ny, nz, p_total);
      if (thrust > max_thrust) {
        max_thrust = thrust;
      }
    }
  }

  // Try directions along sums of triples
  for (int i = 0; i < 4; i++) {
    for (int j = i+1; j < 4; j++) {
      for (int k = j+1; k < 4; k++) {
        double px_sum = p[i][0] + p[j][0] + p[k][0];
        double py_sum = p[i][1] + p[j][1] + p[k][1];
        double pz_sum = p[i][2] + p[j][2] + p[k][2];
        double p_sum_mag = std::sqrt(px_sum*px_sum + py_sum*py_sum + pz_sum*pz_sum);

        if (p_sum_mag == 0.0) continue;

        double nx = px_sum / p_sum_mag;
        double ny = py_sum / p_sum_mag;
        double nz = pz_sum / p_sum_mag;

        double thrust = iterate_thrust_axis(4, p, nx, ny, nz, p_total);
        if (thrust > max_thrust) {
          max_thrust = thrust;
        }
      }
    }
  }

  return max_thrust;
}

//----------------------------------------------------------------------
// Main thrust computation function
//
// Parameters:
//   N: Number of particles (must be 2, 3, or 4)
//   p: Momentum array [particle][component] where components are [px, py, pz, E]
//      (NNLOJET convention)
//
// Reference:
// Returns:
//   Thrust value (0.5 to 1.0) for valid events
//   -1.0 on error (unsupported number of particles)
//
// Usage:
//   double thrust = compute_thrust(N, p);
//   if (thrust > 0) {
//     // Use thrust value for analysis
//   }
//----------------------------------------------------------------------
inline double compute_thrust(int N, double p[7][4]) {
  if (N < 2 || N > 4) {
    std::cerr << "Warning: compute_thrust only supports 2, 3, or 4 particles, got " << N << std::endl;
    return -1.0;
  }

  // For 2 particles: thrust is always 1.0 (perfect back-to-back)
  if (N == 2) {
    return 1.0;
  }

  // For 4 particles, use specialized iterative algorithm
  if (N == 4) {
    return compute_thrust_4particles(p);
  }

  // For 3 particles: compute total momentum magnitude
  double p_total = 0.0;
  for (int i = 0; i < 3; i++) {
    double px = p[i][0];
    double py = p[i][1];
    double pz = p[i][2];
    p_total += std::sqrt(px*px + py*py + pz*pz);
  }

  if (p_total == 0.0) return 0.0;

  // For 3 particles: test candidate axes analytically
  double max_thrust = 0.0;

  // Test each particle direction as candidate thrust axis
  for (int i = 0; i < 3; i++) {
    double px = p[i][0];
    double py = p[i][1];
    double pz = p[i][2];
    double p_mag = std::sqrt(px*px + py*py + pz*pz);

    if (p_mag == 0.0) continue;

    // Normalized thrust axis
    double nx = px / p_mag;
    double ny = py / p_mag;
    double nz = pz / p_mag;

    // Compute thrust for this axis
    double thrust_sum = 0.0;
    for (int j = 0; j < 3; j++) {
      double proj = std::fabs(p[j][0]*nx + p[j][1]*ny + p[j][2]*nz);
      thrust_sum += proj;
    }

    double thrust = thrust_sum / p_total;
    if (thrust > max_thrust) {
      max_thrust = thrust;
    }
  }

  // For 3 particles, also test axes along sums of pairs
  for (int i = 0; i < 3; i++) {
    for (int j = i+1; j < 3; j++) {
      // Sum of momenta i and j
      double px_sum = p[i][0] + p[j][0];
      double py_sum = p[i][1] + p[j][1];
      double pz_sum = p[i][2] + p[j][2];
      double p_sum_mag = std::sqrt(px_sum*px_sum + py_sum*py_sum + pz_sum*pz_sum);

      if (p_sum_mag == 0.0) continue;

      // Test this direction
      double nx = px_sum / p_sum_mag;
      double ny = py_sum / p_sum_mag;
      double nz = pz_sum / p_sum_mag;

      double thrust_sum = 0.0;
      for (int k = 0; k < 3; k++) {
        double proj = std::fabs(p[k][0]*nx + p[k][1]*ny + p[k][2]*nz);
        thrust_sum += proj;
      }

      double thrust = thrust_sum / p_total;
      if (thrust > max_thrust) {
        max_thrust = thrust;
      }
    }
  }

  return max_thrust;
}

//----------------------------------------------------------------------
// Return 1 - Thrust
//
// This function is provided for API compatibility with thrust.hh
//
// Parameters:
//   N: Number of particles (must be 2, 3, or 4)
//   p: Momentum array [particle][component] where components are [px, py, pz, E]
//      (NNLOJET convention)
//
// Returns:
//   1 - Thrust value (0.0 to 0.5 for valid events)
//   -1.0 on error (unsupported number of particles)
//
// Usage:
//   double one_minus_thrust = compute_one_minus_thrust(N, p);
//   if (one_minus_thrust >= 0) {
//     // Use 1-T value for analysis
//   }
//----------------------------------------------------------------------
inline double compute_one_minus_thrust(int N, double p[7][4]) {
  const double T = compute_thrust(N, p);
  if (T < 0.0) return -1.0;
  return 1.0 - T;
}

#endif // THRUST_HH
