// Compute the LO and NLO total cross sections for 2jet production
// This is a simple example analysis that demonstrates how to:
// 1. Separate Born (LO) and NLO contributions
// 2. Apply basic jet cuts
// 3. Compute color factor decomposition

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <algorithm>
#include "event2.h"
#include "AverageAndError.hh"
#include "IOUtils.hh"
#include "CLIUtils.hh"
#include <fastjet/ClusterSequence.hh>
#include "thrust2.hh"

using namespace std;
using namespace fastjet;

// Global variables
int nev;
double em;
unsigned int iev = 0;
// Analysis parameters
double R = 0.4;           // Jet radius
double pt_min = 5.0;      // Minimum jet pt in GeV
int n_jets_min = 2;       // Minimum number of jets required
string outpath = ".";     // Output directory path
string outfile = "example_results.dat";

// Cross section accumulators with proper error tracking
AverageAndError sigma_lo;      // Leading order (Born) cross section
AverageAndError sigma_nlo;     // Next-to-leading order cross section
double sigma_total;   // Total cross section (LO + NLO)

// Average Thrust
AverageAndError thrust_lo;
AverageAndError thrust_nlo;
double thrust_total;

// alphaS/2/pi - multiply NLO correction by this
double alphaS_over_2_pi = 0.018789808917197;

// Event counters
int n_lo_events = 0;
int n_nlo_events = 0;
int n_nnlo_events = 0;

//----------------------------------------------------------------------
// User analysis function called by EVENT2 for each event
void user_analysis(int &N, int &NA, int &itype, double p[7][4], double &weight) {
  // End of event marker
  if (N == 0) {
    iev++;
    if (iev % 10000 == 0) {
      cout << "Processed " << iev << " events" << endl;
    }
    return;
  }

  // Convert EVENT2 momenta to FastJet format
  vector<PseudoJet> event(N);
  for (int i = 0; i < N; i++) {
    event[i] = p[i];
  }

  // Born level (LO) contribution
  if (NA == 0) {
    n_lo_events++;
    sigma_lo.add_entry(weight);
  }

  else if (NA == 1) {
      n_nlo_events++;
      sigma_nlo.add_entry(weight);
  }

  if (NA == 1) {
    //cout << "NA = 1 and N = " << N << endl;
    double T = compute_one_minus_thrust(N, p);
    thrust_lo.add_entry(T*weight);
  }

  else if (NA == 2) {
      //cout << "NA = 2 and N = " << N << endl;
      double T = compute_one_minus_thrust(N, p);
      //cout << "Event with NA=2, N=4:" << endl;
      //cout << "  p1: (px=" << p[0][0] << ", py=" << p[0][1] << ", pz=" << p[0][2] << ", E=" << p[0][3] << ")" << endl;
      //cout << "  p2: (px=" << p[1][0] << ", py=" << p[1][1] << ", pz=" << p[1][2] << ", E=" << p[1][3] << ")" << endl;
      //cout << "  p3: (px=" << p[2][0] << ", py=" << p[2][1] << ", pz=" << p[2][2] << ", E=" << p[2][3] << ")" << endl;
      //cout << "  p4: (px=" << p[3][0] << ", py=" << p[3][1] << ", pz=" << p[3][2] << ", E=" << p[3][3] << ")" << endl;
      //cout << "  1 - T = " << T << endl;
      //cout << "  T = " << compute_thrust(N, p) << endl;
      thrust_nlo.add_entry(T*weight);
  }

}

//---------------------------------------------------
// Write results to output file
void write_output() {
  // Create output directory if it doesn't exist
  if (outpath != "." && !IOUtils::create_directory(outpath)) {
    cerr << "Cannot create output directory, aborting" << endl;
    return;
    }

  // Construct full output path
  string fullpath = outpath + "/" + outfile;

  // Open output file
  ofstream fout(fullpath);

  // Write header
  fout << "# epem->qqb@NLO" << endl;
  fout << "# " << endl;
  fout << "# Event2 parameters:" << endl;
  fout << "#   Number of events: " << iev << endl;
  fout << "#   sqrt(s) = " << em << " GeV" << endl;
  fout << "#   Number of flavors: " << concom_.nf << endl;
  fout << "# " << endl;
  fout << "# Event statistics:" << endl;
  fout << "#   LO events generated: " << n_lo_events << endl;
  fout << "#   NLO events generated: " << n_nlo_events << endl;
  fout << "#   NNLO events generated: " << n_nnlo_events << endl;
  fout << "# " << endl;
  fout << "# Cross sections (in nb):" << endl;
  fout << "# " << endl;

  // Write main results
  fout << "sigma_LO (A)     = " << sigma_lo.sum() << " +- " << sigma_lo.error_on_sum() << " nb" << endl;
  fout << "sigma_NLO/sigma_NLO (B/A)     = " << sigma_nlo.sum()/sigma_lo.sum() << " +- " << sigma_nlo.error_on_sum() << " nb" << endl;
  fout << "sigma_total   = " << sigma_lo.sum() + alphaS_over_2_pi*sigma_nlo.sum() << " nb" << endl;
  fout << endl;

  // Write Thrust results (Born level only - NLO/NNLO have unphysical particles)
  fout << "# " << endl;
  fout << "# Thrust (computed only for Born-level events):" << endl;
  fout << "# " << endl;
  fout << "Average 1-Thrust (Born) = " << thrust_lo.sum()/sigma_lo.sum() << " +- "
       << sqrt(pow(thrust_lo.error_on_sum()/sigma_lo.sum(), 2) +
               pow(thrust_lo.sum()*sigma_lo.error_on_sum()/(sigma_lo.sum()*sigma_lo.sum()), 2)) << endl;

  fout.close();

  cout << "Results written to " << fullpath << endl;
}

//----------------------------------------------------------------------
// Main program
int main(int argc, char** argv) {
  // Set up command-line argument parser
  int nf = 5;  // Number of active flavors
  CLIUtils::ArgumentParser parser(argv[0], "Compute LO and NLO total cross sections for 2jet production");

  parser.add_option("-nev", nev, "Number of events", 100000);
  parser.add_option("-sqrts", em, "Center-of-mass energy in GeV", 91.19);
  parser.add_option("-out", outpath, "Output directory path", string("."));
  parser.add_option("-outfile", outfile, "Output file name", string("example_results.dat"));

  // Parse command-line arguments
  if (!parser.parse(argc, argv)) {
    return 0;  // Help was printed or error occurred
  }

  // Remove trailing slash from output path if present
  outpath = IOUtils::remove_trailing_slash(outpath);

  // Print configuration
  cout << "========================================" << endl;
  cout << "2jet Production Cross Section Analysis" << endl;
  cout << "========================================" << endl;
  cout << "Events: " << nev << endl;
  cout << "sqrt(s) = " << em << " GeV" << endl;
  cout << "Number of flavors: " << nf << endl;
  cout << "Output directory: " << outpath << endl;
  cout << "Output file: " << outfile << endl;
  cout << "========================================" << endl;

  // Run EVENT2 event generation and analysis
  event2_(nev, em, nf, &user_analysis);

  // Write results to file
  write_output();

  // Print summary to terminal
  cout << endl;
  cout << "========================================" << endl;
  cout << "Summary of Results" << endl;
  cout << "========================================" << endl;
  cout << "Processed events: " << iev << endl;
  cout << endl;
  cout << "Cross sections:" << endl;
  cout << "  sigma_LO (A) = " << sigma_lo.sum() << " +- "
       << sigma_lo.error_on_sum() << " nb" << endl;
  cout << "  sigma_NLO (B/A) = " << sigma_nlo.sum()/sigma_lo.sum() << endl;
  //cout << "  sigma_total = " << sigma_lo.sum() + alphaS_over_2_pi*sigma_lo.sum() << " nb" << endl;
  cout << "Thrust average (Born level only):" << endl;
  cout << "  Thrust LO (C/A) = " << thrust_lo.sum()/sigma_lo.sum() << endl;
  cout << "  Thrust NLO (D/A) = " << thrust_nlo.sum()/sigma_lo.sum() << endl;
  cout << endl;
  //cout << "Note: Thrust computed only for Born-level events." << endl;
  //cout << "      NLO/NNLO events contain unphysical particles (dipole subtraction)." << endl;
  //cout << endl;

  cout << "========================================" << endl;

  return 0;
}
