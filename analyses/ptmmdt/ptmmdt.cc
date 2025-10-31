// Compute the NLO spectrum for pt_mMDT.
//
// In practice, since there can only be at most two particles in the
// jet, we do use ee coordinates and implement a ee mMDT condition o
// the energies by hand.

#include <iostream>
#include <fstream>
#include <sstream>
#include "event2.h"
#include <fastjet/ClusterSequence.hh>
#include "SimpleHist.hh"
#include "IOUtils.hh"
#include "CLIUtils.hh"
#include "seed_table.h"

// what is computed so far:
//
//  - the born-level total cross-section
//
//  - the NLO cross-section
//
//  - the plain jet mass (cross-section)
//
//  - the NLO correction to the plain jet mass
//    receives contributions from 2->4 real and 2->3 one loop events
//    This one is split in the 3 colour channels

using namespace std;
using namespace fastjet;

// define things globally (not very elegant but simpler)
int nev;  // the total number of events requested (should probably be moved elsewhere) 
double em;

//----------------------------------------------------------------------
// a container for the analysis
class Analysis{
public:
  // ctor with initialisation of all internal structures needed to
  // store the analysis
  void init(const string &output_path, double eminfrac, double jet_R, double z_cut){
    // analysis parameters
    outpath = IOUtils::remove_trailing_slash(output_path);
    outfile = "ptmmdt.dat";
    Emin = em*0.5*eminfrac;
    R    = jet_R;
    zcut = z_cut;
    
    // initialise things
    iev = 0;
    _save_interval = 10;
    sigma_born = 0.0;
    sigma_nlo = sigma_nlo_mmdt = 0.0;
    sigma_nlo_local = sigma_nlo_mmdt_local = 0.0;

    jet_def = JetDefinition(ee_genkt_algorithm, R, -1.0);

    // info going to the header
    header << "# NLO pt_mMDT cross-section calculation" << endl;
    header << "# " << endl;
    header << "# Analysis parameters:" << endl;
    header << "#   Emin = "  << Emin << endl;
    header << "#   R    = "  << R << endl;
    header << "#   zcut = "  << zcut << endl;
    header << "#"  << endl;
  }

  /// analyse an event
  void analyse_event(int &N, int &NA, double p[7][4], double &weight){
    // we want to compute the born cross-section
    // this does not need any specific treatment
    if (N==0){
      _finish_event();
      return;
    }
   
    //--------------------------------------------------
    // treat Born events
    //
    // Bin the Born-level cross-section
    if (NA==0){
      sigma_born += weight;
      sigma_born += weight;
      return;
    }

    //--------------------------------------------------
    // treat O(alphas) events
    // discard O(alpahs^2) events
    if (NA>1) return;
    assert(NA==1);

    // get the event record
    vector<PseudoJet> event(N);
    for (int i=0;i<N;i++){
      event[i] = p[i];
    }

    vector<PseudoJet> jets = SelectorEMin(Emin)(jet_def(event));
    
    // loop over the jets
    for (unsigned int i=0;i<jets.size();i++){
      const PseudoJet &jet = jets[i];

      // compute the NLO cross-section
      sigma_nlo_local += weight;

      // mMDT x-section
      vector<PseudoJet> constits = jet.constituents();
      if (constits.size()==1){
        sigma_nlo_mmdt_local += weight;
      } else {
        // check if the condition is satisfied
        const double &E1 = constits[0].E();
        const double &E2 = constits[1].E();
        if (min(E1,E2)/(E1+E2)>=zcut){
          sigma_nlo_mmdt_local += weight;
        } else {
          if (max(E1,E2)>Emin)
            sigma_nlo_mmdt_local += weight;
        }
      }
    }
  }

  /// save the analysis to a file
  void write(){
    // Create output directory if needed
    if (outpath != "." && !IOUtils::create_directory(outpath)) {
      cerr << "Cannot create output directory, aborting write" << endl;
      return;
    }

    // Construct full output path
    string fullpath = IOUtils::join_paths(outpath, outfile);
    
    ofstream of(fullpath.c_str());
    
    of << header.str();
    of << "# nev = " << iev << endl;
    of << "#" << endl;
    of << "# sigma_born     = " << sigma_born     << endl;
    of << "# sigma_nlo      = " << sigma_nlo      << endl;
    of << "# sigma_nlo_mMDT = " << sigma_nlo_mmdt << endl;
    of.close();
  }

  ostringstream header;

protected:
  
  /// operations to perform at the end of each event
  void _finish_event(){
    iev++;

    sigma_nlo += sigma_nlo_local;
    sigma_nlo_mmdt += sigma_nlo_mmdt_local;
    
    if (iev%_save_interval==0){
      write();
      if (iev == 15*_save_interval) _save_interval*=10;
    }
  
    sigma_nlo_local = sigma_nlo_mmdt_local = 0.0;
  }

  // paramters and internal tools
  JetDefinition jet_def;
  double R, Emin;
  double zcut;
  
  /// info about the events
  unsigned int iev;
  unsigned int _save_interval;

  // results
  double sigma_born, sigma_nlo, sigma_nlo_mmdt, sigma_nlo_local, sigma_nlo_mmdt_local;

  // the header that will be printed in the event file
  string outpath;
  string outfile;
};

Analysis analysis;

//----------------------------------------------------------------------
void user_analysis(int &N, int &NA, int &itype, double p[7][4], double &weight){
  analysis.analyse_event(N, NA, p, weight);
}


int main(int argc, char** argv){
  // Set up command-line argument parser
  CLIUtils::ArgumentParser parser(argv[0], "Compute NLO pt_mMDT cross-sections");

  // Event2 parameters (with original defaults)
  int metype = 1;
  int rseq = 1;
  double co = 1e-8;
  int nf = 5;
  int npow1 = 2;
  int npow2 = 2;

  // Analysis parameters (with original defaults)
  double Eminfrac = 0.95;
  double R = 0.4;
  double zcut = 0.1;
  string outpath = ".";

  // Add CLI options (only those originally using CmdLine)
  parser.add_option("-nev", nev, "Number of events", 1000000000);
  parser.add_option("-sqrts", em, "Center-of-mass energy in GeV", 1000.0);
  parser.add_option("-metype", metype, "Matrix element type", 1);
  parser.add_option("-rseq", rseq, "Random seed sequence", 1);
  parser.add_option("-cutoff", co, "Cutoff parameter", 1e-8);
  parser.add_option("-npow1", npow1, "Power parameter 1", 2);
  parser.add_option("-npow2", npow2, "Power parameter 2", 2);
  parser.add_option("-out", outpath, "Output directory path", string("."));
  parser.add_option("-Eminfrac", Eminfrac, "Min jet energy as fraction of beam", 0.95);
  parser.add_option("-R", R, "Jet radius", 0.4);
  parser.add_option("-zcut", zcut, "mMDT z_cut threshold", 0.1);

  // Parse command-line arguments
  if (!parser.parse(argc, argv)) {
    return 0;  // Help was printed or error occurred
  }

  // Initialize analysis
  analysis.init(outpath, Eminfrac, R, zcut);

  // header for the file output
  analysis.header << "# Event2 parameters:" << endl;
  analysis.header << "#   requested = "    << nev << endl;
  analysis.header << "#   sqrts = "  << em << endl;
  analysis.header << "#   metype = " << metype << endl;
  analysis.header << "#   rseq = "   << rseq << endl;
  analysis.header << "#   cutoff = " << co << endl;
  analysis.header << "#   npow1 = "  << npow1 << endl;
  analysis.header << "#   npow2 = "  << npow2 << endl;
  analysis.header << "# " << endl;
  
  // run things!
  int seed1 = (int) __seed_table[2*rseq-2];
  int seed2 = (int) __seed_table[2*rseq-1];
  event2full_(nev, em, nf, &user_analysis, 
	      metype, co, seed1, seed2,
	      npow1, npow2);

  // and make sure things get printed out!
  analysis.write();

  return 0;
}