// Test program for thrust computation
// Demonstrates thrust calculation for 2, 3, and 4 particle configurations
// All particles are massless (E² = p²)
// NNLOJET convention: p[i][0]=px, p[i][1]=py, p[i][2]=pz, p[i][3]=E

#include <iostream>
#include <iomanip>
#include <cmath>
#include "thrust2.hh"

using namespace std;

//----------------------------------------------------------------------
// Helper functions
//----------------------------------------------------------------------

void check_onshell(const char* description, int N, double p[7][4]) {
  cout << "\n" << description << endl;
  cout << "On-shell check (massless particles: E² - p² = 0):" << endl;
  bool all_onshell = true;
  for (int i = 0; i < N; i++) {
    double px = p[i][0], py = p[i][1], pz = p[i][2];
    double E = p[i][3];
    double p2 = px*px + py*py + pz*pz;
    double m2 = E*E - p2;
    cout << "  p" << i+1 << ": E²=" << setw(10) << E*E
         << ", p²=" << setw(10) << p2
         << ", m²=" << setw(12) << m2;
    if (fabs(m2) > 1e-10) {
      cout << " ❌ OFF-SHELL";
      all_onshell = false;
    } else {
      cout << " ✓";
    }
    cout << endl;
  }
  if (!all_onshell) {
    cout << "  *** WARNING: Some particles are off-shell! ***" << endl;
  }
}

void check_momentum_conservation(int N, double p[7][4]) {
  double px_sum = 0.0, py_sum = 0.0, pz_sum = 0.0;
  for (int i = 0; i < N; i++) {
    px_sum += p[i][0];
    py_sum += p[i][1];
    pz_sum += p[i][2];
  }

  cout << "Momentum conservation check (spatial components):" << endl;
  cout << "  Total px = " << setw(12) << px_sum;
  if (fabs(px_sum) > 1e-10) cout << " ❌ NOT CONSERVED";
  else cout << " ✓";
  cout << endl;

  cout << "  Total py = " << setw(12) << py_sum;
  if (fabs(py_sum) > 1e-10) cout << " ❌ NOT CONSERVED";
  else cout << " ✓";
  cout << endl;

  cout << "  Total pz = " << setw(12) << pz_sum;
  if (fabs(pz_sum) > 1e-10) cout << " ❌ NOT CONSERVED";
  else cout << " ✓";
  cout << endl;

  if (fabs(px_sum) > 1e-10 || fabs(py_sum) > 1e-10 || fabs(pz_sum) > 1e-10) {
    cout << "  *** WARNING: Momentum is NOT conserved! ***" << endl;
  }
}

void print_event(const char* description, int N, double p[7][4], double thrust) {
  cout << "\n" << description << endl;
  cout << "Number of particles: " << N << endl;
  for (int i = 0; i < N; i++) {
    cout << "  p" << i+1 << ": (px=" << setw(8) << p[i][0]
         << ", py=" << setw(8) << p[i][1]
         << ", pz=" << setw(8) << p[i][2]
         << ", E=" << setw(8) << p[i][3] << ")" << endl;
  }
  cout << "Thrust = " << setprecision(6) << thrust << endl;
}

int main() {
  cout << "======================================" << endl;
  cout << "Thrust Computation Test Program" << endl;
  cout << "======================================" << endl;

  // Test 1: Perfect back-to-back (2 particles)
  {
    double p[7][4] = {0};
    p[0][0] = 0.0; p[0][1] = 0.0; p[0][2] = 50.0; p[0][3] = 50.0;  // px, py, pz, E
    p[1][0] = 0.0; p[1][1] = 0.0; p[1][2] = -50.0; p[1][3] = 50.0;

    check_onshell("Test 1: Back-to-back event (2 particles)", 2, p);
    check_momentum_conservation(2, p);
    double thrust = compute_thrust(2, p);
    print_event("Test 1: Back-to-back event (2 particles)", 2, p, thrust);
    cout << "Expected: 1.0 (perfect 2-jet)" << endl;
  }

  // Test 2: Mercedes configuration (3 particles, 120 degrees apart)
  {
    double p[7][4] = {0};
    double E = 30.0;
    double sqrt3over2 = sqrt(3.0)/2.0;  // Exact value
    p[0][0] = 0.0;          p[0][1] = 0.0; p[0][2] = E;      p[0][3] = E;
    p[1][0] = E*sqrt3over2; p[1][1] = 0.0; p[1][2] = -E*0.5; p[1][3] = E;
    p[2][0] = -E*sqrt3over2; p[2][1] = 0.0; p[2][2] = -E*0.5; p[2][3] = E;

    check_onshell("Test 2: Mercedes configuration (3 particles)", 3, p);
    check_momentum_conservation(3, p);
    double thrust = compute_thrust(3, p);
    print_event("Test 2: Mercedes configuration (3 particles)", 3, p, thrust);
    cout << "Expected: ~0.667 (planar 3-jet)" << endl;
  }

  // Test 3: Pencil-like event (3 particles nearly collinear)
  {
    double p[7][4] = {0};
    // Particle 1: main jet along +z with small transverse component
    double px1 = 0.3, py1 = 0.2, pz1 = 40.0;
    p[0][0] = px1; p[0][1] = py1; p[0][2] = pz1;
    p[0][3] = sqrt(px1*px1 + py1*py1 + pz1*pz1);

    // Particle 2: opposite jet along -z with small transverse component
    double px2 = 0.2, py2 = 0.3, pz2 = -35.0;
    p[1][0] = px2; p[1][1] = py2; p[1][2] = pz2;
    p[1][3] = sqrt(px2*px2 + py2*py2 + pz2*pz2);

    // Particle 3: balances momentum (massless: E = |p|)
    // Must conserve momentum: sum(px) = 0, sum(py) = 0, sum(pz) = 0
    double px3 = -(px1 + px2);  // -0.5
    double py3 = -(py1 + py2);  // -0.5
    double pz3 = -(pz1 + pz2);  // -5.0
    p[2][0] = px3; p[2][1] = py3; p[2][2] = pz3;
    p[2][3] = sqrt(px3*px3 + py3*py3 + pz3*pz3);  // E = |p| ≈ 5.025

    check_onshell("Test 3: Pencil-like event (3 particles)", 3, p);
    check_momentum_conservation(3, p);
    double thrust = compute_thrust(3, p);
    print_event("Test 3: Pencil-like event (3 particles)", 3, p, thrust);
    cout << "Expected: ~0.937 (jet-like, nearly collinear)" << endl;
  }

  // Test 4: 4-particle event (two back-to-back pairs with soft radiation)
  {
    double p[7][4] = {0};
    p[0][0] = 0.0; p[0][1] = 0.0; p[0][2] = 40.0; p[0][3] = 40.0;
    p[1][0] = 0.0; p[1][1] = 0.0; p[1][2] = -40.0; p[1][3] = 40.0;
    // Two soft particles perpendicular to main axis (must conserve momentum)
    p[2][0] = 5.0; p[2][1] = 0.0; p[2][2] = 0.0; p[2][3] = 5.0;
    p[3][0] = -5.0; p[3][1] = 0.0; p[3][2] = 0.0; p[3][3] = 5.0;

    check_onshell("Test 4: 4-particle event", 4, p);
    check_momentum_conservation(4, p);
    double thrust = compute_thrust(4, p);
    print_event("Test 4: 4-particle event", 4, p, thrust);
    cout << "Expected: 0.889 (2 jets with soft radiation, 80/90)" << endl;
  }

  // Test 5: Symmetric 4-particle cross (massless configuration)
  {
    double p[7][4] = {0};
    // For massless particles in xy-plane, E = |p| for each
    double pmag = 20.0;
    p[0][0] = pmag;  p[0][1] = 0.0;   p[0][2] = 0.0;   p[0][3] = pmag;
    p[1][0] = -pmag; p[1][1] = 0.0;   p[1][2] = 0.0;   p[1][3] = pmag;
    p[2][0] = 0.0;   p[2][1] = pmag;  p[2][2] = 0.0;   p[2][3] = pmag;
    p[3][0] = 0.0;   p[3][1] = -pmag; p[3][2] = 0.0;   p[3][3] = pmag;

    check_onshell("Test 5: Symmetric 4-particle cross", 4, p);
    check_momentum_conservation(4, p);
    double thrust = compute_thrust(4, p);
    print_event("Test 5: Symmetric 4-particle cross", 4, p, thrust);
    cout << "Expected: ~0.707 (2D cross configuration, sqrt(2)/2)" << endl;
  }

  cout << "\n======================================" << endl;
  cout << "All tests completed!" << endl;
  cout << "======================================" << endl;

  return 0;
}
