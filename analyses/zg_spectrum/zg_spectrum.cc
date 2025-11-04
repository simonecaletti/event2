// Compute the NLO spectrum for z_g (groomed momentum sharing)
// using SoftDrop jet grooming on the leading jet (highest pt)
// with separate contributions from CF, CA, and TR*nf color factors

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <algorithm>
#include "event2.h"
#include "SimpleHist.hh"
#include "AverageAndError.hh"
#include "IOUtils.hh"
#include "CLIUtils.hh"
#include <fastjet/ClusterSequence.hh>
#include <fastjet/contrib/SoftDrop.hh>

using namespace std;
using namespace fastjet;



// Global variables
int nev;
double em;
unsigned int iev = 0;

// Analysis parameters
double R = 0.4;           // Jet radius
double Emin_frac = 0.8;   // Min jet energy as fraction of beam energy
double beta_sd = 0.0;     // SoftDrop beta parameter (beta=0 is mMDT)
double zcut = 0.1;        // SoftDrop z_cut threshold
double R0 = 1.0;          // Angular normalization for SoftDrop
string outpath = ".";  // Output directory path
string outfile = "zg_spectrum.dat";
string outfile_cf = "zg_spectrum_CF.dat";
string outfile_ca = "zg_spectrum_CA.dat";
string outfile_tr = "zg_spectrum_TR.dat";

// Histograms
SimpleHist zg_lo(0.0, 0.5, 50);     // LO z_g spectrum
SimpleHist zg_nlo(0.0, 0.5, 50);    // NLO z_g spectrum (total)

// Color factor decomposition histograms
SimpleHist zg_cf(0.0, 0.5, 50);     // CF contribution
SimpleHist zg_ca(0.0, 0.5, 50);     // CA contribution
SimpleHist zg_tr(0.0, 0.5, 50);     // TR*nf contribution

// Cross sections (using AverageAndError for proper error tracking)
AverageAndError sigma_born;
AverageAndError sigma_nlo;
AverageAndError sigma_cf;
AverageAndError sigma_ca;
AverageAndError sigma_tr;

// Jet definition and groomer
JetDefinition jet_def;
contrib::SoftDrop sd(beta_sd, zcut, R0);

//----------------------------------------------------------------------
// User analysis function
void user_analysis(int &N, int &NA, int &itype, double p[7][4], double &weight) {
  // End of event marker
  if (N == 0) {
    iev++;
    if (iev % 10000 == 0) {
      cout << "Processed " << iev << " events" << endl;
    }
    return;
  }

  // Born level contribution
  if (NA == 0) {
    sigma_born.add_entry(weight);
    return;
  }

  // Only process NLO real emissions (NA=1)
  if (NA != 1) return;

  // Convert EVENT2 momenta to FastJet format
  vector<PseudoJet> event(N);
  for (int i = 0; i < N; i++) {
    event[i] = p[i];
  }

  // Cluster jets
  ClusterSequence cs(event, jet_def);
  vector<PseudoJet> jets = sorted_by_pt(cs.inclusive_jets());

  // Require at least one jet
  if (jets.empty()) return;

  // Select leading jet (highest pt)
  const PseudoJet &leading_jet = jets[0];

  // Apply energy threshold
  double Emin = em * 0.5 * Emin_frac;
  if (leading_jet.E() < Emin) return;

  // Accumulate NLO cross section
  sigma_nlo.add_entry(weight);

  // Apply SoftDrop grooming
  PseudoJet groomed_jet = sd(leading_jet);

  // Check if grooming found substructure
  if (groomed_jet.structure_of<contrib::SoftDrop>().has_substructure()) {
    // Extract z_g (groomed momentum sharing)
    double zg_value = groomed_jet.structure_of<contrib::SoftDrop>().zg();
    
    // Fill histogram (NLO contribution)
    zg_nlo.add_entry(zg_value, weight);
    
    // Get color factor decomposition from EVENT2
    // These are the fractional contributions: CF*CFsub + CA*CAsub + TR*nf*TFsub = 1
    double cf_frac = subcom_.CFsub;
    double ca_frac = subcom_.CAsub;
    double tr_frac = subcom_.TFsub;
    
    // Fill color-decomposed histograms
    zg_cf.add_entry(zg_value, weight * cf_frac);
    zg_ca.add_entry(zg_value, weight * ca_frac);
    zg_tr.add_entry(zg_value, weight * tr_frac);
    
    // Accumulate color-decomposed cross sections
    sigma_cf.add_entry(weight * cf_frac);
    sigma_ca.add_entry(weight * ca_frac);
    sigma_tr.add_entry(weight * tr_frac);
  }
}

//----------------------------------------------------------------------
// Write header to output file
void write_header(ofstream &fout, const string &description) {
  fout << "# z_g spectrum for leading jet with SoftDrop grooming" << endl;
  fout << "# " << description << endl;
  fout << "# " << endl;
  fout << "# Event2 parameters:" << endl;
  fout << "#   nev = " << iev << endl;
  fout << "#   sqrt(s) = " << em << " GeV" << endl;
  fout << "# " << endl;
  fout << "# Analysis parameters:" << endl;
  fout << "#   Jet algorithm: e+e- generalized kt with R = " << R << endl;
  fout << "#   Min jet energy: " << Emin_frac << " * E_beam" << endl;
  fout << "#   SoftDrop beta = " << beta_sd << endl;
  fout << "#   SoftDrop z_cut = " << zcut << endl;
  fout << "#   SoftDrop R0 = " << R0 << endl;
  fout << "# " << endl;
  fout << "# Cross sections:" << endl;
  fout << "#   sigma_born = " << sigma_born.sum() << " +- " << sigma_born.error_on_sum() << " nb" << endl;
  fout << "#   sigma_nlo  = " << sigma_nlo.sum() << " +- " << sigma_nlo.error_on_sum() << " nb" << endl;
  fout << "# " << endl;
  fout << "# Color factor decomposition:" << endl;
  fout << "#   sigma_CF   = " << sigma_cf.sum() << " +- " << sigma_cf.error_on_sum() << " nb" << endl;
  fout << "#   sigma_CA   = " << sigma_ca.sum() << " +- " << sigma_ca.error_on_sum() << " nb" << endl;
  fout << "#   sigma_TR*nf = " << sigma_tr.sum() << " +- " << sigma_tr.error_on_sum() << " nb" << endl;
  fout << "# " << endl;
}

//----------------------------------------------------------------------
// Write output
void write_output() {
  // Create output directory if it doesn't exist
  if (outpath != "." && !IOUtils::create_directory(outpath)) {
    cerr << "Cannot create output directory, aborting" << endl;
    return;
  }
  
  // Construct full output paths
  string fullpath = outpath + "/" + outfile;
  string fullpath_cf = outpath + "/" + outfile_cf;
  string fullpath_ca = outpath + "/" + outfile_ca;
  string fullpath_tr = outpath + "/" + outfile_tr;
  
  // Write total NLO z_g spectrum
  {
    ofstream fout(fullpath);
    write_header(fout, "Total NLO contribution");
    fout << "# z_g spectrum (NLO only, jets with substructure):" << endl;
    fout << "# " << endl;
    zg_nlo.output(fout);
    fout.close();
    cout << "Total NLO results written to " << fullpath << endl;
  }
  
  // Write CF contribution
  {
    ofstream fout(fullpath_cf);
    write_header(fout, "CF color factor contribution (CF = 4/3)");
    fout << "# z_g spectrum - CF contribution:" << endl;
    fout << "# " << endl;
    zg_cf.output(fout);
    fout.close();
    cout << "CF contribution written to " << fullpath_cf << endl;
  }
  
  // Write CA contribution
  {
    ofstream fout(fullpath_ca);
    write_header(fout, "CA color factor contribution (CA = 3)");
    fout << "# z_g spectrum - CA contribution:" << endl;
    fout << "# " << endl;
    zg_ca.output(fout);
    fout.close();
    cout << "CA contribution written to " << fullpath_ca << endl;
  }
  
  // Write TR*nf contribution
  {
    ofstream fout(fullpath_tr);
    write_header(fout, "TR*nf color factor contribution (TR*nf = nf/2)");
    fout << "# z_g spectrum - TR*nf contribution:" << endl;
    fout << "# " << endl;
    zg_tr.output(fout);
    fout.close();
    cout << "TR*nf contribution written to " << fullpath_tr << endl;
  }
}

//----------------------------------------------------------------------
// Main program
int main(int argc, char** argv) {
  // Set up command-line argument parser
  int nf = 5;  // Number of active flavors
  int metype = 0;  // Matrix element type (0=ERT; 1=Leiden)
  double cutoff = 0.01;  // mij^2/Q^2 cutoff
  int seed1 = 0;  // Random seed 1 (0 = use default)
  int seed2 = 0;  // Random seed 2 (0 = use default)
  
  CLIUtils::ArgumentParser parser(argv[0], "Compute NLO z_g spectrum with color factor decomposition");
  
  parser.add_option("-nev", nev, "Number of events", 100000);
  parser.add_option("-sqrts", em, "Center-of-mass energy in GeV", 91.19);
  parser.add_option("-R", R, "Jet radius", 0.4);
  parser.add_option("-beta", beta_sd, "SoftDrop beta parameter", 0.0);
  parser.add_option("-zcut", zcut, "SoftDrop z_cut threshold", 0.1);
  parser.add_option("-Eminfrac", Emin_frac, "Min jet energy as fraction of beam", 0.8);
  parser.add_option("-out", outpath, "Output directory path", string("."));
  parser.add_option("-seed1", seed1, "Random seed 1 (0 = use default)", 0);
  parser.add_option("-seed2", seed2, "Random seed 2 (0 = use default)", 0);
  parser.add_option("-metype", metype, "Matrix element type (0=ERT, 1=Leiden)", 0);
  parser.add_option("-cutoff", cutoff, "mij^2/Q^2 cutoff", 0.01);
  
  // Parse command-line arguments
  if (!parser.parse(argc, argv)) {
    return 0;  // Help was printed or error occurred
  }
  
  // Remove trailing slash from output path if present
  outpath = IOUtils::remove_trailing_slash(outpath);

  // Initialize jet definition (e+e- generalized kt with p=-1 gives anti-kt)
  jet_def = JetDefinition(ee_genkt_algorithm, R, -1.0);
  
  // Reinitialize SoftDrop with potentially updated parameters
  sd = contrib::SoftDrop(beta_sd, zcut, R0);

  // Print configuration
  cout << "========================================" << endl;
  cout << "z_g Spectrum Analysis" << endl;
  cout << "========================================" << endl;
  cout << "Events: " << nev << endl;
  cout << "sqrt(s) = " << em << " GeV" << endl;
  cout << "Jet algorithm: e+e- gen-kt (anti-kt) with R = " << R << endl;
  cout << "Min jet energy: " << Emin_frac << " * E_beam = " 
       << Emin_frac * em * 0.5 << " GeV" << endl;
  cout << "SoftDrop: beta = " << beta_sd << ", z_cut = " << zcut
       << ", R0 = " << R0 << endl;
  cout << "Output directory: " << outpath << endl;
  cout << "Output files: " << outfile << ", " << outfile_cf << ", " 
       << outfile_ca << ", " << outfile_tr << endl;
  if (seed1 != 0 || seed2 != 0) {
    cout << "Random seeds: seed1 = " << seed1 << ", seed2 = " << seed2 << endl;
  }
  cout << "========================================" << endl;

  // Run EVENT2 with extended parameters to support custom seeds
  if (seed1 != 0 || seed2 != 0) {
    event2extended_(nev, em, nf, &user_analysis, metype, cutoff, seed1, seed2);
  } else {
    // Use default EVENT2 function if no seeds specified
    event2_(nev, em, nf, &user_analysis);
  }

  // Write results
  write_output();

  // Print summary
  cout << endl;
  cout << "Summary:" << endl;
  cout << "  Processed events: " << iev << endl;
  cout << "  Born cross-section: " << sigma_born.sum() << " +- " 
       << sigma_born.error_on_sum() << " nb" << endl;
  cout << "  NLO cross-section:  " << sigma_nlo.sum() << " +- " 
       << sigma_nlo.error_on_sum() << " nb" << endl;
  cout << endl;
  cout << "  Color decomposition:" << endl;
  cout << "    CF contribution:   " << sigma_cf.sum() << " +- " 
       << sigma_cf.error_on_sum() << " nb" << endl;
  cout << "    CA contribution:   " << sigma_ca.sum() << " +- " 
       << sigma_ca.error_on_sum() << " nb" << endl;
  cout << "    TR*nf contribution: " << sigma_tr.sum() << " +- " 
       << sigma_tr.error_on_sum() << " nb" << endl;
  cout << endl;
  cout << "  z_g histogram entries: " << zg_nlo.total_entries() << endl;
  cout << "  z_g histogram integral: " << zg_nlo.integral() << " +- " 
       << zg_nlo.integral_error() << " nb" << endl;

  return 0;
}