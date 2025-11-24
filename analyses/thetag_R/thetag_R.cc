// Compute the NLO spectrum for z_g (groomed momentum sharing)
// using SoftDrop jet grooming on the leading jet (highest pt)
// with separate contributions from CF, CA, and TR*nf color factors

#include <iostream>
#include <fstream>
#include <limits>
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
#include <fastjet/JadePlugin.hh>
#include <fastjet/contrib/Recluster.hh>
#include <memory>

using namespace std;
using namespace fastjet;

// Global variables
int nev;
double em;
unsigned int iev = 0;

// Analysis parameters
double Emin_frac = 0.0;   // Min jet energy as fraction of beam energy
double beta_sd = 1.0;     // SoftDrop beta parameter (beta=0 is mMDT)
double zcut = 0.1;        // SoftDrop z_cut threshold
double R = 0.4;           // Jet radius parameter
double p = 1.0;           // ee_genkt_algorithm power parameter

double alphaS_over_2_pi = 0.018789808917197;

string outpath = ".";  // Output directory path
string outfile_lo_lead = "thetag_lead_LO.dat";
string outfile_lo_sub  = "thetag_sub_LO.dat";
string outfile_lo      = "thetag_LO.dat";
string outfile_nlo_lead = "thetag_lead_NLO.dat"; // NLO only
string outfile_nlo_sub = "thetag_sub_NLO.dat"; // NLO only
string outfile_nlo = "thetag_NLO.dat"; // NLO only
string outfile_cf = "thetag_CF.dat";
string outfile_ca = "thetag_CA.dat";
string outfile_tr = "thetag_TR.dat";

// Histograms
SimpleHist thetag_lo_lead(0.001, 1.0, 50, true);          // LO JADE thetag from leading jet
SimpleHist thetag_lo_sub(0.001, 1.0, 50, true);           // same but subleading jet
SimpleHist thetag_lo(0.001, 1.0, 50, true);               // sum of leading and subleading
SimpleHist thetag_nlo_lead(0.001, 1.0, 50, true);         // NLO JADE thetag from leading jet
SimpleHist thetag_nlo_sub(0.001, 1.0, 50, true);          // same but subleading
SimpleHist thetag_nlo(0.001, 1.0, 50, true);              // sum of leading and subleading

// Color factor decomposition histograms
SimpleHist thetag_cf(0.001, 1.0, 50, true);     // CF contribution
SimpleHist thetag_ca(0.001, 1.0, 50, true);     // CA contribution
SimpleHist thetag_tr(0.001, 1.0, 50, true);     // TR*nf contribution

// Cross sections
AverageAndError sigma_2jet_born;
AverageAndError sigma_2jet_nlo;
AverageAndError sigma_3jet_nlo;
AverageAndError sigma_cf;
AverageAndError sigma_ca;
AverageAndError sigma_tr;

// DBG
int n1 = 0;
int n2 = 0;
int n3 = 0;
int n4 = 0;

// Color factors
double CF = 4.0/3.0;
double CA = 3;
double TR = 0.5;
int NF = 5;

// Jet definition and groomer
JetDefinition jet_def;
//JadePlugin* p_jade_plugin = nullptr;
//Recluster* p_recluster = nullptr;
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

  // compute Born total cross section
  if (NA == 0) {
      sigma_2jet_born.add_entry(weight);

      return;
  }

  // LO level contribution for JSS observables
  // starts at NA == 1 with 3 particles
  if (NA == 1) {
    n1 ++;
    sigma_2jet_nlo.add_entry(weight);

    // Cluster jets (exclusive 2-jet clustering)
    ClusterSequence cs(event, jet_def);
    //vector<PseudoJet> jets = sorted_by_E(cs.exclusive_jets(2));
    // Inclusive jet clustering with finite R
    vector<PseudoJet> jets = sorted_by_E(cs.inclusive_jets(2));

    //  Require at least 2 jets
    // Note: changes wrt to thetag analysis
    if (jets.size() < 2) return;

    // Select leading jet
    const PseudoJet &leading_jet = jets[0];
    const PseudoJet &subleading_jet = jets[1];

    // Apply SoftDrop and measure thetag to both
    PseudoJet leading_jet_sd    = sd(leading_jet);
    PseudoJet subleading_jet_sd = sd(subleading_jet);
    if( leading_jet_sd.structure_of<contrib::SoftDrop>().has_substructure()) {
        // extract thetag value
        double thetag_value = leading_jet_sd.structure_of<contrib::SoftDrop>().delta_R();
        //cout << "thetag = " << thetag_value << endl;
        // fill the histogram
        thetag_lo_lead.add_entry(thetag_value/R, alphaS_over_2_pi*weight);
        thetag_lo.add_entry(thetag_value/R, alphaS_over_2_pi*weight);
    }
    if( subleading_jet_sd.structure_of<contrib::SoftDrop>().has_substructure()) {
        // extract thetag value
        double thetag_value = subleading_jet_sd.structure_of<contrib::SoftDrop>().delta_R();
        //cout << "thetag = " << thetag_value << endl;
        // fill the histogram
        thetag_lo_sub.add_entry(thetag_value/R, alphaS_over_2_pi*weight);
        thetag_lo.add_entry(thetag_value/R, alphaS_over_2_pi*weight);
    }
    if (!leading_jet_sd.structure_of<contrib::SoftDrop>().has_substructure() && !subleading_jet_sd.structure_of<contrib::SoftDrop>().has_substructure()) {
        n2 ++;
    }

    return;
  }

  // NLO level contribution for JSS observables
  // starts at NA == 2 (4 partons or 3 partons and 1 loop)
  if (NA == 2) {
    n3 ++;
    sigma_3jet_nlo.add_entry(weight);

    // Cluster jets (exclusive 2-jet clustering)
    ClusterSequence cs(event, jet_def);
    //vector<PseudoJet> jets = sorted_by_E(cs.exclusive_jets(2));
    // Inclusive jet clustering with finite R
    vector<PseudoJet> jets = sorted_by_E(cs.inclusive_jets(2));

    // Require at least 2 jets
    // Note: changes wrt to thetag analysis
    if (jets.size() < 2) return;

    // Select leading jet
    const PseudoJet &leading_jet = jets[0];
    const PseudoJet &subleading_jet = jets[1];

    // Apply SoftDrop and measure thetag to both
    PseudoJet leading_jet_sd    = sd(leading_jet);
    PseudoJet subleading_jet_sd = sd(subleading_jet);
    if( leading_jet_sd.structure_of<contrib::SoftDrop>().has_substructure()) {
        // extract thetag value
        double thetag_value = leading_jet_sd.structure_of<contrib::SoftDrop>().delta_R();
        //cout << "thetag = " << thetag_value << endl;
        // fill the histogram
        thetag_nlo_lead.add_entry(thetag_value/R, alphaS_over_2_pi*alphaS_over_2_pi*weight);
        thetag_nlo.add_entry(thetag_value/R, alphaS_over_2_pi*alphaS_over_2_pi*weight);

        // Get color factor decomposition from EVENT2
        // These are the fractional contributions: CF*CFsub + CA*CAsub + TR*nf*TFsub = 1
        // (for NLO only)
        double cf_frac = subcom_.CFsub;
        double ca_frac = subcom_.CAsub;
        double tr_frac = subcom_.TFsub;

        // Fill color-decomposed histograms
        thetag_cf.add_entry(thetag_value/R, alphaS_over_2_pi*alphaS_over_2_pi*CF*CF*weight * cf_frac);
        thetag_ca.add_entry(thetag_value/R, alphaS_over_2_pi*alphaS_over_2_pi*CF*CA*weight * ca_frac);
        thetag_tr.add_entry(thetag_value/R, alphaS_over_2_pi*alphaS_over_2_pi*CF*NF*TR*weight * tr_frac);

        // Accumulate color-decomposed cross sections
        sigma_cf.add_entry(weight * cf_frac);
        sigma_ca.add_entry(weight * ca_frac);
        sigma_tr.add_entry(weight * tr_frac);

    }
    if( subleading_jet_sd.structure_of<contrib::SoftDrop>().has_substructure()) {
        // extract thetag value
        double thetag_value = subleading_jet_sd.structure_of<contrib::SoftDrop>().delta_R();
        //cout << "thetag = " << thetag_value << endl;
        // fill the histogram
        thetag_nlo_sub.add_entry(thetag_value/R, alphaS_over_2_pi*alphaS_over_2_pi*weight);
        thetag_nlo.add_entry(thetag_value/R, alphaS_over_2_pi*alphaS_over_2_pi*weight);

        // Get color factor decomposition from EVENT2
        // These are the fractional contributions: CF*CFsub + CA*CAsub + TR*nf*TFsub = 1
        // (for NLO only)
        double cf_frac = subcom_.CFsub;
        double ca_frac = subcom_.CAsub;
        double tr_frac = subcom_.TFsub;

        // Fill color-decomposed histograms
        thetag_cf.add_entry(thetag_value/R, alphaS_over_2_pi*alphaS_over_2_pi*CF*CF*weight * cf_frac);
        thetag_ca.add_entry(thetag_value/R, alphaS_over_2_pi*alphaS_over_2_pi*CF*CA*weight * ca_frac);
        thetag_tr.add_entry(thetag_value/R, alphaS_over_2_pi*alphaS_over_2_pi*CF*NF*TR*weight * tr_frac);

        // Accumulate color-decomposed cross sections
        sigma_cf.add_entry(weight * cf_frac);
        sigma_ca.add_entry(weight * ca_frac);
        sigma_tr.add_entry(weight * tr_frac);

    }
    if (!leading_jet_sd.structure_of<contrib::SoftDrop>().has_substructure() && !subleading_jet_sd.structure_of<contrib::SoftDrop>().has_substructure()) {
        n4 ++;
    }

    return;
  }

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
  fout << "#   Jet algorithm: e+e- kt (exclusive clustering)" << endl;
  // fout << "#   Min jet energy: " << Emin_frac << " * E_beam" << endl;
  fout << "#   SoftDrop beta = " << beta_sd << endl;
  fout << "#   SoftDrop z_cut = " << zcut << endl;
  //fout << "#   SoftDrop R0 = " << R0 << endl;
  fout << "# " << endl;
  fout << "# Cross sections:" << endl;
  fout << "#   sigma_born 2jet = " << sigma_2jet_born.sum() << " +- " << sigma_2jet_born.error_on_sum() << " nb" << endl;
  fout << "#   sigma_born 2jet NLO only = " << alphaS_over_2_pi*sigma_2jet_nlo.sum() << " +- " << alphaS_over_2_pi*sigma_2jet_nlo.error_on_sum() << " nb" << endl;
  fout << "#   sigma_born 3jet NLO only = " << alphaS_over_2_pi*alphaS_over_2_pi*sigma_3jet_nlo.sum() << " +- " << alphaS_over_2_pi*alphaS_over_2_pi*sigma_3jet_nlo.error_on_sum() << " nb" << endl;
  fout << "# " << endl;
  fout << "# Color factor decomposition:" << endl;
  fout << "#   sigma_CF   = " << alphaS_over_2_pi*alphaS_over_2_pi*CF*CF*sigma_cf.sum() << " +- " << alphaS_over_2_pi*alphaS_over_2_pi*CF*CF*sigma_cf.error_on_sum() << " nb" << endl;
  fout << "#   sigma_CA   = " << alphaS_over_2_pi*alphaS_over_2_pi*CF*CA*sigma_ca.sum() << " +- " << alphaS_over_2_pi*alphaS_over_2_pi*CF*CA*sigma_ca.error_on_sum() << " nb" << endl;
  fout << "#   sigma_TR*nf = " << alphaS_over_2_pi*alphaS_over_2_pi*CF*NF*TR*sigma_tr.sum() << " +- " << alphaS_over_2_pi*alphaS_over_2_pi*CF*NF*TR*sigma_tr.error_on_sum() << " nb" << endl;
  fout << "#   Sum of color contributions = " << alphaS_over_2_pi*alphaS_over_2_pi*(CF*CF*sigma_cf.sum() + CF*CA*sigma_ca.sum() + CF*NF*TR*sigma_tr.sum()) << " nb" << endl;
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
  string fullpath_lo_lead = outpath + "/" + outfile_lo_lead;
  string fullpath_lo_sub = outpath + "/" + outfile_lo_sub;
  string fullpath_lo = outpath + "/" + outfile_lo;
  string fullpath_nlo_lead = outpath + "/" + outfile_nlo_lead;
  string fullpath_nlo_sub = outpath + "/" + outfile_nlo_sub;
  string fullpath_nlo = outpath + "/" + outfile_nlo;

  string fullpath_cf = outpath + "/" + outfile_cf;
  string fullpath_ca = outpath + "/" + outfile_ca;
  string fullpath_tr = outpath + "/" + outfile_tr;

  // Write total LO thetag leading jet distrib
  {
    ofstream fout(fullpath_lo_lead);
    write_header(fout, "Total LO leading jet contribution");
    fout << "# LO thetag spectrum (leading):" << endl;
    fout << "# " << endl;
    thetag_lo_lead.output(fout);
    fout.close();
    cout << "Total leading jet LO results written to " << fullpath_lo_lead << endl;
  }

  // Write total LO thetag subleading jet distrib
  {
    ofstream fout(fullpath_lo_sub);
    write_header(fout, "Total LO subleading jet contribution");
    fout << "# LO thetag spectrum (subleading):" << endl;
    fout << "# " << endl;
    thetag_lo_sub.output(fout);
    fout.close();
    cout << "Total subleading jet LO results written to " << fullpath_lo_sub << endl;
  }

  // Write total LO thetag spectrum (leading + subleading)
  {
    ofstream fout(fullpath_lo);
    write_header(fout, "Total LO contribution");
    fout << "# LO thetag spectrum:" << endl;
    fout << "# " << endl;
    thetag_lo.output(fout);
    fout.close();
    cout << "Total LO results written to " << fullpath_lo << endl;
  }

  // Write total NLO thetag leading jet distrib
  {
    ofstream fout(fullpath_nlo_lead);
    write_header(fout, "Total NLO leading jet contribution");
    fout << "# NLO thetag spectrum (leading):" << endl;
    fout << "# " << endl;
    thetag_nlo_lead.output(fout);
    fout.close();
    cout << "Total leading jet NLO results written to " << fullpath_nlo_lead << endl;
  }

  // Write total NLO thetag subleading jet distrib
  {
    ofstream fout(fullpath_nlo_sub);
    write_header(fout, "Total NLO subleading jet contribution");
    fout << "# NLO thetag spectrum (subleading):" << endl;
    fout << "# " << endl;
    thetag_nlo_sub.output(fout);
    fout.close();
    cout << "Total subleading jet NLO results written to " << fullpath_nlo_sub << endl;
  }

  // Write total NLO thetag spectrum (leading + subleading)
  {
    ofstream fout(fullpath_nlo);
    write_header(fout, "Total NLO contribution");
    fout << "# NLO thetag spectrum:" << endl;
    fout << "# " << endl;
    thetag_nlo.output(fout);
    fout.close();
    cout << "Total NLO results written to " << fullpath_nlo << endl;
  }
  // Write CF color contributions to NLO thetag spectrum (leading + subleading)
  {
    ofstream fout(fullpath_cf);
    write_header(fout, "CF color contribution to NLO");
    fout << "# CF NLO thetag spectrum:" << endl;
    fout << "# " << endl;
    thetag_cf.output(fout);
    fout.close();
    cout << "CF color contribution to NLO results written to " << fullpath_cf << endl;
  }
  // Write CA color contributions to NLO thetag spectrum (leading + subleading)
  {
    ofstream fout(fullpath_ca);
    write_header(fout, "CA color contribution to NLO");
    fout << "# CA NLO thetag spectrum:" << endl;
    fout << "# " << endl;
    thetag_ca.output(fout);
    fout.close();
    cout << "CA color contribution to NLO results written to " << fullpath_ca << endl;
  }
  // Write TR color contributions to NLO thetag spectrum (leading + subleading)
  {
    ofstream fout(fullpath_tr);
    write_header(fout, "TR color contribution to NLO");
    fout << "# TR NLO thetag spectrum:" << endl;
    fout << "# " << endl;
    thetag_tr.output(fout);
    fout.close();
    cout << "TR color contribution to NLO results written to " << fullpath_tr << endl;
  }

}

//----------------------------------------------------------------------
// Main program
int main(int argc, char** argv) {
  // Set up command-line argument parser
  int nf = 5;  // Number of active flavors
  int metype;  // Matrix element type (0=ERT; 1=Leiden) - set by parser default
  double cutoff;  // mij^2/Q^2 cutoff - set by parser default
  int seed1 = 0;  // Random seed 1 (0 = use default)
  int seed2 = 0;  // Random seed 2 (0 = use default)

  CLIUtils::ArgumentParser parser(argv[0], "Compute NLO theta_g spectrum with color factor decomposition");

  parser.add_option("-nev", nev, "Number of events", 100000);
  parser.add_option("-sqrts", em, "Center-of-mass energy in GeV", 91.19);
  parser.add_option("-beta", beta_sd, "SoftDrop beta parameter", 1.0);
  parser.add_option("-zcut", zcut, "SoftDrop z_cut threshold", 0.1);
  // parser.add_option("-Eminfrac", Emin_frac, "Min jet energy as fraction of beam", 0.8);
  parser.add_option("-out", outpath, "Output directory path", string("."));
  parser.add_option("-seed1", seed1, "Random seed 1 (0 = use default)", 0);
  parser.add_option("-seed2", seed2, "Random seed 2 (0 = use default)", 0);
  parser.add_option("-metype", metype, "Matrix element type (0=ERT, 1=Leiden)", 1);
  parser.add_option("-cutoff", cutoff, "mij^2/Q^2 cutoff", 1e-8);
  parser.add_option("-R", R, "Jet radius parameter", 0.4);
  parser.add_option("-p", p, "ee_genkt_algorithm power parameter", 1.0);

  // Parse command-line arguments
  if (!parser.parse(argc, argv)) {
    return 0;  // Help was printed or error occurred
  }

  // Remove trailing slash from output path if present
  outpath = IOUtils::remove_trailing_slash(outpath);

  // Initialize jet definition (e+e- kt algorithm for exclusive clustering)
  // jet_def = JetDefinition(ee_kt_algorithm);
  jet_def = JetDefinition(ee_genkt_algorithm, R, p);

  // Initialize SoftDrop, e+e- version is different from default!
  sd = contrib::SoftDrop(beta_sd, zcut,
                         contrib::SoftDrop::theta_E,
                         R,  // R0
                         std::numeric_limits<double>::infinity(),
                         contrib::SoftDrop::larger_E);

  // Print configuration
  cout << "========================================" << endl;
  cout << "theta_g Spectrum Analysis" << endl;
  cout << "========================================" << endl;
  cout << "Events: " << nev << endl;
  cout << "sqrt(s) = " << em << " GeV" << endl;
  cout << "Jet algorithm: e+e- generalized kt (p=" << p << ", R=" << R << ")" << endl;
  // cout << "Min jet energy: " << Emin_frac << " * E_beam = "
  //     << Emin_frac * em * 0.5 << " GeV" << endl;
  cout << "SoftDrop: beta = " << beta_sd << ", z_cut = " << zcut << endl;
  cout << "Output directory: " << outpath << endl;
  cout << "Output files: " << outfile_lo_lead << ", " << outfile_lo_sub << ", " << outfile_lo << ", " << outfile_nlo_lead << ", " << outfile_nlo_sub << ", " << outfile_nlo << endl;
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
  cout << "  Born 2jet cross-section: " << sigma_2jet_born.sum() << " +- "
       << sigma_2jet_born.error_on_sum() << " nb" << endl;
  cout << "  NLO only 2jet cross-section: " << alphaS_over_2_pi*sigma_2jet_nlo.sum() << " +- "
            << alphaS_over_2_pi*sigma_2jet_nlo.error_on_sum() << " nb" << endl;
  cout << "  NLO only 3jet cross-section: " << alphaS_over_2_pi*alphaS_over_2_pi*sigma_3jet_nlo.sum() << " +- "
                 << alphaS_over_2_pi*alphaS_over_2_pi*sigma_3jet_nlo.error_on_sum() << " nb" << endl;
  cout << endl;
  cout << "  Color decomposition:" << endl;
  cout << "    CF contribution:   " << alphaS_over_2_pi*alphaS_over_2_pi*CF*CF*sigma_cf.sum() << " +- "
       << alphaS_over_2_pi*alphaS_over_2_pi*CF*CF*sigma_cf.error_on_sum() << " nb" << endl;
  cout << "    CA contribution:   " << alphaS_over_2_pi*alphaS_over_2_pi*CF*CA*sigma_ca.sum() << " +- "
       << alphaS_over_2_pi*alphaS_over_2_pi*CF*CA*sigma_ca.error_on_sum() << " nb" << endl;
  cout << "    TR*nf contribution: " << alphaS_over_2_pi*alphaS_over_2_pi*CF*NF*TR*sigma_tr.sum() << " +- "
       << alphaS_over_2_pi*alphaS_over_2_pi*CF*NF*TR*sigma_tr.error_on_sum() << " nb" << endl;
  cout << "  Sum of color contributions = " << alphaS_over_2_pi*alphaS_over_2_pi*(CF*CF*sigma_cf.sum() + CF*CA*sigma_ca.sum() + CF*NF*TR*sigma_tr.sum()) << " nb" << endl;
  cout << endl;
  cout << "Acceptance ratio:" << endl;
  cout << " 2jet NLO only events: " << n1 << endl;
  cout << " Fraction of LO 3jet events with no subtructure: " << (double)n2/n1 << endl;
  cout << " 3jet NLO only events: " << n3 << endl;
  cout << " Fraction of NLO 3jet events with no substructure: " << (double)n4/n3 << endl;

  return 0;
}
