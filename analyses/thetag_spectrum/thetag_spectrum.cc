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
double Emin_frac = 0.0;   // Min jet energy as fraction of beam energy
double beta_sd = 1.0;     // SoftDrop beta parameter (beta=0 is mMDT)
double zcut = 0.1;        // SoftDrop z_cut threshold
string outpath = ".";  // Output directory path
string outfile_lo = "thetag_spectrum_LO.dat";
string outfile_nlo = "thetag_spectrum_NLO.dat"; // LO + NLO ?
string outfile_cf = "thetag_spectrum_CF.dat";
string outfile_ca = "thetag_spectrum_CA.dat";
string outfile_tr = "thetag_spectrum_TR.dat";

// Histograms
SimpleHist thetag_lo(0.0, 1.0, 50);     // LO JADE thetag
SimpleHist thetag_nlo(0.0, 1.0, 50);    // NLO JADE thetag

// Color factor decomposition histograms
SimpleHist thetag_cf(0.0, 1.0, 50);     // CF contribution
SimpleHist thetag_ca(0.0, 1.0, 50);     // CA contribution
SimpleHist thetag_tr(0.0, 1.0, 50);     // TR*nf contribution

// Cross sections
AverageAndError sigma_lo;
AverageAndError sigma_nlo;
AverageAndError sigma_cf;
AverageAndError sigma_ca;
AverageAndError sigma_tr;

// Jet definition and groomer
JetDefinition jet_def;
contrib::SoftDrop sd(beta_sd, zcut);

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

  // Convert EVENT2 momenta to FastJet format
  vector<PseudoJet> event(N);
  for (int i = 0; i < N; i++) {
    //event[i] = p[i];
    event[i] = PseudoJet(p[i][0], p[i][1], p[i][2], p[i][3]); // better to be explicit
  }

  // LO level contribution for JSS observables
  // starts at NA == 1 with 3 particles
  if (NA == 1 && N == 3) {
    sigma_lo.add_entry(weight);

    // Cluster jets
    ClusterSequence cs(event, jet_def);
    vector<PseudoJet> jets = sorted_by_pt(cs.inclusive_jets());

    // Require at least one
    if (jets.empty()) return;

    // Select leaing jet
    const PseudoJet &leading_jet = jets[0];

    // Apply SoftDrop and measure thetag
    PseudoJet leading_jet_sd = sd(leading_jet);
    if( leading_jet_sd.structure_of<contrib::SoftDrop>().has_substructure()) {
        // extract thetag value
        double thetag_value = leading_jet_sd.structure_of<contrib::SoftDrop>().delta_R();
        // fill the histogram
        thetag_lo.add_entry(thetag_value, weight);
    }

    return;
  }


  // NLO contribution for JSS observables
  // is NA=2
  if (NA == 2) {
      sigma_nlo.add_entry(weight);

      // Cluster jets
      ClusterSequence cs(event, jet_def);
      vector<PseudoJet> jets = sorted_by_pt(cs.inclusive_jets());

      // Require at least one
      if (jets.empty()) return;

      // Select leaing jet
      const PseudoJet &leading_jet = jets[0];

      // Apply SoftDrop and measure thetag
      PseudoJet leading_jet_sd = sd(leading_jet);
      if( leading_jet_sd.structure_of<contrib::SoftDrop>().has_substructure()) {
          // extract thetag value
          double thetag_value = leading_jet_sd.structure_of<contrib::SoftDrop>().delta_R();
          // fill the histogram
          thetag_nlo.add_entry(thetag_value, weight);
      }

      return;
  }

   /*
    // Get color factor decomposition from EVENT2
    // These are the fractional contributions: CF*CFsub + CA*CAsub + TR*nf*TFsub = 1
    double cf_frac = subcom_.CFsub;
    double ca_frac = subcom_.CAsub;
    double tr_frac = subcom_.TFsub;

    // Fill color-decomposed histograms
    thetag_cf.add_entry(thetag_value, weight * cf_frac);
    thetag_ca.add_entry(thetag_value, weight * ca_frac);
    thetag_tr.add_entry(thetag_value, weight * tr_frac);

    // Accumulate color-decomposed cross sections
    sigma_cf.add_entry(weight * cf_frac);
    sigma_ca.add_entry(weight * ca_frac);
    sigma_tr.add_entry(weight * tr_frac);
  }
  */
}

//----------------------------------------------------------------------
// Write header to output file
void write_header(ofstream &fout, const string &description) {
  fout << "# theta_g spectrum for leading jet with SoftDrop grooming" << endl;
  fout << "# " << description << endl;
  fout << "# " << endl;
  fout << "# Event2 parameters:" << endl;
  fout << "#   nev = " << iev << endl;
  fout << "#   sqrt(s) = " << em << " GeV" << endl;
  fout << "# " << endl;
  fout << "# Analysis parameters:" << endl;
  fout << "#   Jet algorithm: e+e- generalized kt with R = " << R << endl;
  // fout << "#   Min jet energy: " << Emin_frac << " * E_beam" << endl;
  fout << "#   SoftDrop beta = " << beta_sd << endl;
  fout << "#   SoftDrop z_cut = " << zcut << endl;
  //fout << "#   SoftDrop R0 = " << R0 << endl;
  fout << "# " << endl;
  fout << "# Cross sections:" << endl;
  fout << "#   sigma_lo = " << sigma_lo.sum() << " +- " << sigma_lo.error_on_sum() << " nb" << endl;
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
  string fullpath_lo = outpath + "/" + outfile_lo;
  string fullpath_nlo = outpath + "/" + outfile_nlo;
  string fullpath_cf = outpath + "/" + outfile_cf;
  string fullpath_ca = outpath + "/" + outfile_ca;
  string fullpath_tr = outpath + "/" + outfile_tr;

  // Write total LO thetag spectrum
  {
    ofstream fout(fullpath_lo);
    write_header(fout, "Total LO contribution");
    fout << "# LO thetag spectrum:" << endl;
    fout << "# " << endl;
    thetag_lo.output(fout);
    fout.close();
    cout << "Total LO results written to " << fullpath_lo << endl;
  }

  // Write total NLO thetag spectrum
  {
    ofstream fout(fullpath_nlo);
    write_header(fout, "Total NLO contribution");
    fout << "# NLO thetag spectrum:" << endl;
    fout << "# " << endl;
    thetag_nlo.output(fout);
    fout.close();
    cout << "Total NLO results written to " << fullpath_nlo << endl;
  }

  // Write CF contribution
  {
    ofstream fout(fullpath_cf);
    write_header(fout, "CF color factor contribution (CF = 4/3)");
    fout << "# theta_g spectrum - CF contribution:" << endl;
    fout << "# " << endl;
    thetag_cf.output(fout);
    fout.close();
    cout << "CF contribution written to " << fullpath_cf << endl;
  }

  // Write CA contribution
  {
    ofstream fout(fullpath_ca);
    write_header(fout, "CA color factor contribution (CA = 3)");
    fout << "# theta_g spectrum - CA contribution:" << endl;
    fout << "# " << endl;
    thetag_ca.output(fout);
    fout.close();
    cout << "CA contribution written to " << fullpath_ca << endl;
  }

  // Write TR*nf contribution
  {
    ofstream fout(fullpath_tr);
    write_header(fout, "TR*nf color factor contribution (TR*nf = nf/2)");
    fout << "# theta_g spectrum - TR*nf contribution:" << endl;
    fout << "# " << endl;
    thetag_tr.output(fout);
    fout.close();
    cout << "TR*nf contribution written to " << fullpath_tr << endl;
  }
}

//----------------------------------------------------------------------
// Main program
int main(int argc, char** argv) {
  // Set up command-line argument parser
  int nf = 5;  // Number of active flavors
  CLIUtils::ArgumentParser parser(argv[0], "Compute NLO theta_g spectrum with color factor decomposition");

  parser.add_option("-nev", nev, "Number of events", 100000);
  parser.add_option("-sqrts", em, "Center-of-mass energy in GeV", 91.19);
  parser.add_option("-R", R, "Jet radius", 0.4);
  parser.add_option("-beta", beta_sd, "SoftDrop beta parameter", 1.0);
  parser.add_option("-zcut", zcut, "SoftDrop z_cut threshold", 0.1);
  // parser.add_option("-Eminfrac", Emin_frac, "Min jet energy as fraction of beam", 0.8);
  parser.add_option("-out", outpath, "Output directory path", string("."));

  // Parse command-line arguments
  if (!parser.parse(argc, argv)) {
    return 0;  // Help was printed or error occurred
  }

  // Remove trailing slash from output path if present
  outpath = IOUtils::remove_trailing_slash(outpath);

  // Initialize jet definition (e+e- generalized kt with p=-1 gives anti-kt)
  jet_def = JetDefinition(ee_genkt_algorithm, R, -1.0);

  // Reinitialize SoftDrop with potentially updated parameters
  sd = contrib::SoftDrop(beta_sd, zcut);

  // Print configuration
  cout << "========================================" << endl;
  cout << "theta_g Spectrum Analysis" << endl;
  cout << "========================================" << endl;
  cout << "Events: " << nev << endl;
  cout << "sqrt(s) = " << em << " GeV" << endl;
  cout << "Jet algorithm: e+e- gen-kt (anti-kt) with R = " << R << endl;
  // cout << "Min jet energy: " << Emin_frac << " * E_beam = "
  //     << Emin_frac * em * 0.5 << " GeV" << endl;
  cout << "SoftDrop: beta = " << beta_sd << ", z_cut = " << zcut << endl;
  cout << "Output directory: " << outpath << endl;
  cout << "Output files: " << outfile_lo << ", " << outfile_nlo << ", " << outfile_cf << ", "
       << outfile_ca << ", " << outfile_tr << endl;
  cout << "========================================" << endl;

  // Run EVENT2 with default parameters
  event2_(nev, em, nf, &user_analysis);

  // Write results
  write_output();

  // Print summary
  cout << endl;
  cout << "Summary:" << endl;
  cout << "  Processed events: " << iev << endl;
  cout << "  Born cross-section: " << sigma_lo.sum() << " +- "
       << sigma_lo.error_on_sum() << " nb" << endl;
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
  cout << "  theta_g histogram entries: " << thetag_nlo.total_entries() << endl;
  cout << "  theta_g histogram integral: " << thetag_nlo.integral() << " +- "
       << thetag_nlo.integral_error() << " nb" << endl;

  return 0;
}
