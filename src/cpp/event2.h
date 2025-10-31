#ifndef __EVENT2_03_H__
#define __EVENT2_03_H__

extern "C" {
  /// the function type for the user-defined analysis
  ///  \param N      the number of particles in the final-state (0=end-of-event)
  ///  \param NA     alphas order
  ///  \param itype  0=real; 1=counterterm; 2-finite virtual
  ///  \param p      event record:
  ///     0..N-1: final state
  ///     4:      total momentum
  ///     5-6:    incoming
  ///  \param weight event weight
  typedef void (*user_ptr)(int &N, 
			   int &NA, 
			   int &itype, 
			   double p[7][4], 
			   double &weight);


  /// information about various constants
  extern struct concom{
    double CF, CA, TR;  ///< SU(3) constants
    double pi, pisq;    ///< pi and pi^2
    double HF;          ///< =TR
    
    double cutoff;   ///< generator m_ij^2/Q^2 cutoff 
    double cutup;    ///< upper m_ij^2/Q^2 cutoff 
    double cq;       ///< \sum e_q^2
    double fpal2;    ///< (4 pi ae,)^2 with aem=1/128

    double onf;   ///< 1/nf
    int nf;       ///< number of flavours
    int MEtype;   ///< type of matrix-element
  } concom_;

  /// colour-structure information for events with 4 partons in the
  /// final state
  extern struct subcom{
    double CFsub;   ///< the CF^2 fraction
    double CAsub;   ///< the CF CA fraction
    double TFsub;   ///< the CF nf TR fraction
    
    double ggsub;   ///< the qqgg fraction
    double qqsub;   ///< the qqqqbar fraction
    double qpsub;   ///< the qqq'qbar' fraction
  } subcom_;

  /// generate the event and process them
  ///  \param nev   requested number of events
  ///  \param em    centre-of-mass energy
  ///  \param nf    number of flavours
  ///  \param user  pointer to the user_defined analysis  
  void event2_(int &nev, double &em, int &nf, user_ptr user);

  /// an extended version of the above allowing more tweaks
  ///
  /// Basic arguments (same as above):
  ///  \param nev   requested number of events
  ///  \param em    centre-of-mass energy
  ///  \param nf    number of flavours
  ///  \param user  pointer to the user_defined analysis  
  ///
  /// Added parameters
  ///  \param metype  type of matrix element (0=ERT; 1=Leiden)
  ///  \param cutoff  mij^2/Q^2 cutoff
  ///  \param seed1   arndom generator initial seed (first half)
  ///  \param seed2   arndom generator initial seed (second half)
  void event2extended_(int &nev, double &em, int &nf, user_ptr user, 
                       int &metype, double &cutoff, int &seed1, int &seed2);

  /// a yet more extended version of the above allowing more tweaks
  ///
  /// Basic arguments (same as above):
  ///  \param nev   requested number of events
  ///  \param em    centre-of-mass energy
  ///  \param nf    number of flavours
  ///  \param user  pointer to the user_defined analysis  
  ///
  /// Added parameters
  ///  \param metype  type of matrix element (0=ERT; 1=Leiden)
  ///  \param cutoff  mij^2/Q^2 cutoff
  ///  \param seed1   random generator initial seed (first half)
  ///  \param seed2   random generator initial seed (second half)
  ///  \param npow1   sampling param1
  ///  \param npow2   sampling param2
  void event2full_(int &nev, double &em, int &nf, user_ptr user, 
		   int &metype, double &cutoff, int &seed1, int &seed2,
		   int &npow1, int &npow2);

}


#endif  // __EVENT2_03_H__
