// Test program for thrust computation
// Demonstrates thrust calculation for 2, 3, and 4 particle configurations
// All particles are massless (E² = p²)

#include <iostream>
#include <iomanip>
#include <cmath>
#include "thrust.hh"

using namespace std;

//----------------------------------------------------------------------
// Helper functions
//----------------------------------------------------------------------

void check_onshell(const char* description, int N, double p[7][4]) {
  cout << "\n" << description << endl;
  cout << "On-shell check (massless particles: E² - p² = 0):" << endl;
  bool all_onshell = true;
  for (int i = 0; i < N; i++) {
    double E = p[i][0];
    double px = p[i][1], py = p[i][2], pz = p[i][3];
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

void print_event(const char* description, int N, double p[7][4], double thrust) {
  cout << "\n" << description << endl;
  cout << "Number of particles: " << N << endl;
  for (int i = 0; i < N; i++) {
    cout << "  p" << i+1 << ": (E=" << setw(8) << p[i][0] 
         << ", px=" << setw(8) << p[i][1]
         << ", py=" << setw(8) << p[i][2]
         << ", pz=" << setw(8) << p[i][3] << ")" << endl;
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
    p[0][0] = 50.0; p[0][1] = 0.0; p[0][2] = 0.0; p[0][3] = 50.0;  // E, px, py, pz
    p[1][0] = 50.0; p[1][1] = 0.0; p[1][2] = 0.0; p[1][3] = -50.0;
    
    check_onshell("Test 1: Back-to-back event (2 particles)", 2, p);
    double thrust = compute_thrust(2, p);
    print_event("Test 1: Back-to-back event (2 particles)", 2, p, thrust);
    cout << "Expected: 1.0 (perfect 2-jet)" << endl;
  }

  // Test 2: Mercedes configuration (3 particles, 120 degrees apart)
  {
    double p[7][4] = {0};
    double E = 30.0;
    double sqrt3over2 = sqrt(3.0)/2.0;  // Exact value
    p[0][0] = E; p[0][1] = 0.0;          p[0][2] = 0.0; p[0][3] = E;
    p[1][0] = E; p[1][1] = E*sqrt3over2; p[1][2] = 0.0; p[1][3] = -E*0.5;
    p[2][0] = E; p[2][1] = -E*sqrt3over2; p[2][2] = 0.0; p[2][3] = -E*0.5;
    
    check_onshell("Test 2: Mercedes configuration (3 particles)", 3, p);
    double thrust = compute_thrust(3, p);
    print_event("Test 2: Mercedes configuration (3 particles)", 3, p, thrust);
    cout << "Expected: ~0.667 (planar 3-jet)" << endl;
  }

  // Test 3: Pencil-like event (3 particles nearly collinear)
  {
    double p[7][4] = {0};
    p[0][0] = 40.0; p[0][1] = 0.0; p[0][2] = 0.0; p[0][3] = 40.0;
    p[1][0] = 35.0; p[1][1] = 0.0; p[1][2] = 0.0; p[1][3] = -35.0;
    // Fix: make particle 3 massless (E² = px² + py² + pz²)
    double px3 = 1.0, py3 = 1.0, pz3 = -4.5;
    p[2][0] = sqrt(px3*px3 + py3*py3 + pz3*pz3);  // E = |p| = 4.717
    p[2][1] = px3; p[2][2] = py3; p[2][3] = pz3;
    
    check_onshell("Test 3: Pencil-like event (3 particles)", 3, p);
    double thrust = compute_thrust(3, p);
    print_event("Test 3: Pencil-like event (3 particles)", 3, p, thrust);
    cout << "Expected: ~0.997 (jet-like, close to 2-jet)" << endl;
  }

  // Test 4: 4-particle event (two back-to-back pairs with soft radiation)
  {
    double p[7][4] = {0};
    p[0][0] = 40.0; p[0][1] = 0.0; p[0][2] = 0.0; p[0][3] = 40.0;
    p[1][0] = 30.0; p[1][1] = 0.0; p[1][2] = 0.0; p[1][3] = -30.0;
    // Two soft particles perpendicular to main axis
    p[2][0] = 5.0; p[2][1] = 5.0; p[2][2] = 0.0; p[2][3] = 0.0;
    p[3][0] = 5.0; p[3][1] = -5.0; p[3][2] = 0.0; p[3][3] = 0.0;
    
    check_onshell("Test 4: 4-particle event", 4, p);
    double thrust = compute_thrust(4, p);
    print_event("Test 4: 4-particle event", 4, p, thrust);
    cout << "Expected: ~0.875 (2 jets with soft radiation)" << endl;
  }

  // Test 5: Symmetric 4-particle cross (massless configuration)
  {
    double p[7][4] = {0};
    // For massless particles in xy-plane, E = |p| for each
    double pmag = 20.0;
    p[0][0] = pmag; p[0][1] = pmag;  p[0][2] = 0.0;   p[0][3] = 0.0;
    p[1][0] = pmag; p[1][1] = -pmag; p[1][2] = 0.0;   p[1][3] = 0.0;
    p[2][0] = pmag; p[2][1] = 0.0;   p[2][2] = pmag;  p[2][3] = 0.0;
    p[3][0] = pmag; p[3][1] = 0.0;   p[3][2] = -pmag; p[3][3] = 0.0;
    
    check_onshell("Test 5: Symmetric 4-particle cross", 4, p);
    double thrust = compute_thrust(4, p);
    print_event("Test 5: Symmetric 4-particle cross", 4, p, thrust);
    cout << "Expected: 0.707 (2D cross configuration)" << endl;
  }

  cout << "\n======================================" << endl;
  cout << "All tests completed!" << endl;
  cout << "======================================" << endl;

  return 0;
}