!-------------------------------------------------------------------------------
! NNLOJET
!-------------------------------------------------------------------------------
!
! MODULE: Observables [external members: `_obs` and `_jet`]
!
! DESCRIPTION:
!> Module to facilitate the evaluation of observables and their management.
!>
!> EvalObs_mod is a collection of all evaluation functions.
!>
!> Observables_mod registers the observables for different process types
!> and supplies a function to compute the whole set and store the result in a
!> cache. Each Observable_t has a name and an identifier for it's
!> evaluation. Initialization allows to pick the relevant observables and
!> associate each one with a unique name. Here, we can also pick more
!> suitable names for the same evaluation function such as:
!> -----
!>   eval_minv34 : invariant of particles 3 & 4
!>     > for process "ZJ" map it to the name `mll` [lepton-pair]
!>     > for process "WJ" map it to the name `mln` [lepton & neutrino]
!>   eval_pT4 : transverse momentum of 4
!>     > for process "ZJ" map it to the name `pTl+` [lepton^+]
!>     > for process "WJ" map it to the name `ETmiss` [neutrino: missing ET]
!> -----
!> Any attempt to evaluate an unregistered observable will error out, which
!> is a desirable feature.
!>
!> Module also performs the successive jet recombination algorithm.
!> The interface is intentionally chosen very similar to FastJet to allow for
!> an easy transition to the external library if desired.
!> In order to use FastJet compile with `make jet=fastjet`
!> Native implementation was validated against FastJet and performs better
!
!> We also accommodate certain jet observables that cannot be used in the
!> histogramming but can be used in selectors and are only active during
!> the jet recombination. These observables receive negative identifiers
!> and are treated separately in Selectors_mod and directly passed to
!> the Jet algorithm
!-------------------------------------------------------------------------------


!-------------------------------------------------------------------------------
module EvalObs_mod
!-------------------------------------------------------------------------------
  use ObsHelper_mod
  use KinData_mod
  implicit none
  public



  private :: list_cache

  !--------------------------!
  !  Observable identifiers  !
  !--------------------------!

  ! number of reconstructed jets
  integer, parameter :: id_njets                  = 1
  ! number of FS partons = `nproto`
  integer, parameter :: id_npartons               = 2
  ! 1st jet (leading)
  integer, parameter :: id_pt_j1                  = 3
  integer, parameter :: id_e_j1                   = 4
  integer, parameter :: id_y_j1                   = 5
  integer, parameter :: id_abs_y_j1               = 6
  integer, parameter :: id_eta_j1                 = 7
  integer, parameter :: id_abs_eta_j1             = 8
  ! 2nd jet (sub-leading)
  integer, parameter :: id_pt_j2                  = 9
  integer, parameter :: id_e_j2                   = 10
  integer, parameter :: id_y_j2                   = 11
  integer, parameter :: id_abs_y_j2               = 12
  integer, parameter :: id_eta_j2                 = 13
  integer, parameter :: id_abs_eta_j2             = 14
  ! 3rd jet
  integer, parameter :: id_pt_j3                  = 15
  integer, parameter :: id_e_j3                   = 16
  integer, parameter :: id_y_j3                   = 17
  integer, parameter :: id_abs_y_j3               = 18
  integer, parameter :: id_eta_j3                 = 19
  integer, parameter :: id_abs_eta_j3             = 20
  ! 4th jet
  integer, parameter :: id_pt_j4                  = 21
  integer, parameter :: id_e_j4                   = 22
  integer, parameter :: id_y_j4                   = 23
  integer, parameter :: id_abs_y_j4               = 24
  integer, parameter :: id_eta_j4                 = 25
  integer, parameter :: id_abs_eta_j4             = 26
  ! 5th jet
  integer, parameter :: id_pt_j5                  = 27
  integer, parameter :: id_e_j5                   = 28
  integer, parameter :: id_y_j5                   = 29
  integer, parameter :: id_abs_y_j5               = 30
  integer, parameter :: id_eta_j5                 = 31
  integer, parameter :: id_abs_eta_j5             = 32
  ! sum pt
  integer, parameter :: id_sum_pt_jets            = 33
  ! di-jet invariant mass (j1+j2)
  integer, parameter :: id_minv_j12               = 34
  ! tri-jet invariant mass (j1+j2+j3)
  integer, parameter :: id_minv_j123              = 35
  integer, parameter :: id_deltay_j23             = 36
  integer, parameter :: id_deltay_j13             = 37
  ! di-jet invariant mass (j4+j5)
  integer, parameter :: id_minv_j45               = 38
  ! more di-jet observables
  integer, parameter :: id_deltapt_j12            = 39
  integer, parameter :: id_deltaeta_j12           = 40
  integer, parameter :: id_avgeta_j12             = 41
  integer, parameter :: id_avgeta_j123            = 42
  integer, parameter :: id_deltay_j12             = 43
  integer, parameter :: id_deltaphi_j12           = 44
  integer, parameter :: id_chi_j12                = 45
  integer, parameter :: id_ystar_j12              = 46
  integer, parameter :: id_yboost_j12             = 47
  integer, parameter :: id_max_abs_y_j12          = 48
  integer, parameter :: id_pt_j12                 = 49
  integer, parameter :: id_dR_j12                 = 50
  ! more tri-jet observables
  integer, parameter :: id_ystar_j123             = 51
  integer, parameter :: id_ymax_j123              = 52
  integer, parameter :: id_abs_ymax_j123          = 53
  integer, parameter :: id_deltaphi_j13           = 54
  integer, parameter :: id_deltaphi_j23           = 55
  ! observables on the most forward and most backward jet
  integer, parameter :: id_deltaeta_jfb           = 56
  integer, parameter :: id_deltay_jfb             = 57
  integer, parameter :: id_deltaphi_jfb           = 58
  ! avergae of pt's
  integer, parameter :: id_ptavg_j12              = 59
  integer, parameter :: id_ptavg_j123             = 60
  integer, parameter :: id_ptavg_jall             = 61
  integer, parameter :: id_ptavg_geom_j12         = 62
  integer, parameter :: id_ptavg_geom_jall        = 63
  integer, parameter :: id_etavg_j12              = 64
  integer, parameter :: id_etavg_j123             = 65
  integer, parameter :: id_etavg_jall             = 66
  integer, parameter :: id_etavg_geom_jall        = 67
  integer, parameter :: id_et2_j12                = 68
  ! H_T (only jet momenta)
  integer, parameter :: id_ht_jets                = 69
  ! funky parton-level observables that are IR safe (technical)
  integer, parameter :: id_ht_part                = 70
  integer, parameter :: id_yb_part                = 71
  integer, parameter :: id_ys_part                = 72
  ! tau Jet observables (used in H+J)
  integer, parameter :: id_tau_j1                 = 73
  integer, parameter :: id_sum_tau_jets           = 74
  integer, parameter :: id_max_tau_jet            = 75
  !>----- "perfect" jet observables (no cuts applied)
  integer, parameter :: id_pt_j1_nocut            = 76
  integer, parameter :: id_pt_j2_nocut            = 77
  integer, parameter :: id_ht_jall_nocut          = 78
  integer, parameter :: id_ptavg_j12_nocut        = 79
  integer, parameter :: id_ptavg_jall_nocut       = 80
  integer, parameter :: id_ptavg_geom_j12_nocut   = 81
  integer, parameter :: id_ptavg_geom_jall_nocut  = 82
  !>----- jet observables using R=1 jets
  integer, parameter :: id_pt_j1_R1               = 83
  integer, parameter :: id_pt_j2_R1               = 84
  integer, parameter :: id_ht_jall_R1             = 85
  integer, parameter :: id_ptavg_j12_R1           = 86
  integer, parameter :: id_ptavg_jall_R1          = 87
  integer, parameter :: id_ptavg_geom_j12_R1      = 88
  integer, parameter :: id_ptavg_geom_jall_R1     = 89
  !>----- gauge-boson production
  ! 1st lepton [npar-1]
  integer, parameter :: id_pt_l1                  = 90
  integer, parameter :: id_E_l1                   = 91
  integer, parameter :: id_y_l1                   = 92
  integer, parameter :: id_abs_y_l1               = 93
  ! 2nd lepton [npar]
  integer, parameter :: id_pt_l2                  = 94
  integer, parameter :: id_E_l2                   = 95
  integer, parameter :: id_y_l2                   = 96
  integer, parameter :: id_abs_y_l2               = 97
  ! 3rd lepton [npar-3]
  integer, parameter :: id_pt_l3                  = 98
  integer, parameter :: id_E_l3                   = 99
  integer, parameter :: id_y_l3                   = 100
  integer, parameter :: id_abs_y_l3               = 101
  ! 4th lepton [npar-2]
  integer, parameter :: id_pt_l4                  = 102
  integer, parameter :: id_E_l4                   = 103
  integer, parameter :: id_y_l4                   = 104
  integer, parameter :: id_abs_y_l4               = 105
  ! gauge boson: l1+l2
  integer, parameter :: id_pt_V                   = 106
  integer, parameter :: id_minv_V                 = 107
  integer, parameter :: id_y_V                    = 108
  integer, parameter :: id_abs_y_V                = 109
  integer, parameter :: id_eta_V                  = 110
  integer, parameter :: id_abs_eta_V              = 111
  integer, parameter :: id_mt_V                   = 112
  integer, parameter :: id_et_V                   = 113
  integer, parameter :: id_xF_V                   = 114
  integer, parameter :: id_E_V                    = 115
  integer, parameter :: id_ptsq_V                 = 116
  ! gauge boson: l3+l4
  integer, parameter :: id_pt_V2                  = 117
  integer, parameter :: id_minv_V2                = 118
  integer, parameter :: id_y_V2                   = 119
  integer, parameter :: id_abs_y_V2               = 120
  integer, parameter :: id_eta_V2                 = 121
  integer, parameter :: id_abs_eta_V2             = 122
  integer, parameter :: id_mt_V2                  = 123
  integer, parameter :: id_et_V2                  = 124
  ! gauge boson: l1+l2+p3
  integer, parameter :: id_pt_V2l1p               = 125
  integer, parameter :: id_y_V2l1p                = 126
  integer, parameter :: id_abs_y_V2l1p            = 127
  integer, parameter :: id_eta_V2l1p              = 128
  integer, parameter :: id_abs_eta_V2l1p          = 129
  ! gauge boson: l1+l2+l3+l5
  integer, parameter :: id_pt_V4l                 = 130
  integer, parameter :: id_minv_V4l               = 131
  integer, parameter :: id_y_V4l                  = 132
  integer, parameter :: id_minv_V23               = 133
  integer, parameter :: id_minv_V14               = 134
  integer, parameter :: id_abs_y_V4l              = 135
  integer, parameter :: id_eta_V4l                = 136
  integer, parameter :: id_abs_eta_V4l            = 137
  integer, parameter :: id_minv_mZ1               = 138
  integer, parameter :: id_minv_mZ2               = 139
  integer, parameter :: id_minv_mZSFOS1st         = 140
  integer, parameter :: id_minv_mZSFOS2nd         = 141
  integer, parameter :: id_minv_mZSFOS3rd         = 142
  integer, parameter :: id_minv_mZSFOS4th         = 143
  integer, parameter :: id_minv_mZ2SFOS           = 144
  integer, parameter :: id_et_3l                  = 145
  integer, parameter :: id_et_4l                  = 146
  ! ordering switch of the SFOS lepton pairs close to mZ
  integer, parameter :: id_minvSFOS_vs_mZ         = 147
  ! Collins-Soper frame (angles wrt l1)
  integer, parameter :: id_cos_theta_CS           = 148
  integer, parameter :: id_cos_theta_CS_0PT       = 149
  integer, parameter :: id_theta_CS               = 150
  integer, parameter :: id_phi_CS                 = 151
  ! projectors for the angular coefficients A_i [1606.00689]
  integer, parameter :: id_proj_A0                = 152
  integer, parameter :: id_proj_A1                = 153
  integer, parameter :: id_proj_A2                = 154
  integer, parameter :: id_proj_A3                = 155
  integer, parameter :: id_proj_A4                = 156
  integer, parameter :: id_proj_A5                = 157
  integer, parameter :: id_proj_A6                = 158
  integer, parameter :: id_proj_A7                = 159
  integer, parameter :: id_proj_A0mA2             = 160
  integer, parameter :: id_proj_A0mA2alt          = 161
  integer, parameter :: id_pt_jl1                 = 162
  integer, parameter :: id_pt_jl2                 = 163
  integer, parameter :: id_ht_jl1                 = 164
  integer, parameter :: id_ht_jl2                 = 165

  ! Helicity frame (angles wrt l1)
  integer, parameter :: id_cos_theta_2D           = 166
  integer, parameter :: id_cos_theta_HF           = 167
  integer, parameter :: id_theta_HF               = 168
  integer, parameter :: id_phi_HF                 = 169
  ! projectors for the angular coefficients A_i [1606.00689] HELICITY FRAME
  integer, parameter :: id_proj_A0_HF             = 170
  integer, parameter :: id_proj_A1_HF             = 171
  integer, parameter :: id_proj_A2_HF             = 172
  integer, parameter :: id_proj_A3_HF             = 173
  integer, parameter :: id_proj_A4_HF             = 174
  integer, parameter :: id_proj_A5_HF             = 175
  integer, parameter :: id_proj_A6_HF             = 176
  integer, parameter :: id_proj_A7_HF             = 177
  integer, parameter :: id_proj_A0mA2_HF          = 178
  integer, parameter :: id_proj_f0                = 179
  integer, parameter :: id_proj_f1                = 180
  integer, parameter :: id_proj_f2                = 181
  ! Helicity frame (angles wrt l1)
  integer, parameter :: id_cos_theta_HF_lp        = 182
  integer, parameter :: id_theta_HF_lp            = 183
  integer, parameter :: id_phi_HF_lp              = 184
  ! projectors for the angular coefficients A_i [1606.00689]
  integer, parameter :: id_proj_A0_HF_lp          = 185
  integer, parameter :: id_proj_A1_HF_lp          = 186
  integer, parameter :: id_proj_A2_HF_lp          = 187
  integer, parameter :: id_proj_A3_HF_lp          = 188
  integer, parameter :: id_proj_A4_HF_lp          = 189
  integer, parameter :: id_proj_A5_HF_lp          = 190
  integer, parameter :: id_proj_A6_HF_lp          = 191
  integer, parameter :: id_proj_A7_HF_lp          = 192
  integer, parameter :: id_proj_A0mA2_HF_lp       = 193
  ! CC Lepton projection variables
  integer, parameter :: id_lp_l1                  = 194
  integer, parameter :: id_lp_l2                  = 195
  ! Vjj (leading + sub-leading jet)
  integer, parameter :: id_pt_Vjj                 = 196
  ! Vj ( V + leading jet)
  integer, parameter :: id_pt_Vj                  = 197
  integer, parameter :: id_ptavg_Vj               = 198
  integer, parameter :: id_minv_Vj                = 199
  integer, parameter :: id_ystar_Vj               = 200
  integer, parameter :: id_yboost_Vj              = 201
  integer, parameter :: id_deltaphi_l1j1          = 202
  integer, parameter :: id_deltaphi_l1j2          = 203
  integer, parameter :: id_deltaphi_l1j3          = 204
  integer, parameter :: id_deltaphi_l2j1          = 205
  integer, parameter :: id_deltaphi_l2j2          = 206
  integer, parameter :: id_deltaphi_l2j3          = 207
  ! Vj ( V + closest jet)
  integer, parameter :: id_idx_Vclj               = 208
  integer, parameter :: id_ptrat_Vclj             = 209
  !>----- Two leptons ordered in pt
  ! leading lepton [npar, npar-1]
  integer, parameter :: id_idx_2l_1st             = 210
  integer, parameter :: id_pt_2l_1st              = 211
  integer, parameter :: id_y_2l_1st               = 212
  integer, parameter :: id_abs_y_2l_1st           = 213
  ! sub-leading lepton [npar, npar-1]
  integer, parameter :: id_idx_2l_2nd             = 214
  integer, parameter :: id_pt_2l_2nd              = 215
  integer, parameter :: id_y_2l_2nd               = 216
  integer, parameter :: id_abs_y_2l_2nd           = 217
  ! l1,l2 separation [npar, npar-1]
  integer, parameter :: id_deltaphi_l1l2          = 218
  integer, parameter :: id_deltay_l1l2            = 219
  integer, parameter :: id_abs_deltay_l1l2        = 220
  integer, parameter :: id_abscosthetastar_eta    = 221
  integer, parameter :: id_ptt_l1l2               = 222
  integer, parameter :: id_absptt_l1l2            = 223
  integer, parameter :: id_absat_l1l2             = 224
  integer, parameter :: id_deltaR_l1l2            = 225
  integer, parameter :: id_pt_l1l2                = 226
  integer, parameter :: id_ptavg_l1l2             = 227
  integer, parameter :: id_ptavg_geom_l1l2        = 228
  !>----- H -> Z/gamma* gamma --> 2 l gamma decay
  ! leading lepton [npar-1, npar-2]
  integer, parameter :: id_idx_2l1p_1stl          = 229
  integer, parameter :: id_pt_2l1p_1stl           = 230
  integer, parameter :: id_y_2l1p_1stl            = 231
  integer, parameter :: id_abs_y_2l1p_1stl        = 232
  integer, parameter :: id_pt_2l1p_V              = 233
  ! sub-leading lepton [npar-1, npar-2]
  integer, parameter :: id_idx_2l1p_2ndl          = 234
  integer, parameter :: id_pt_2l1p_2ndl           = 235
  integer, parameter :: id_y_2l1p_2ndl            = 236
  integer, parameter :: id_abs_y_2l1p_2ndl        = 237
  !>----- H -> ZZ --> 4 l decay
  ! leading lepton [npar, npar-1, npar-2, npar-3]
  integer, parameter :: id_idx_4l_1st             = 238
  integer, parameter :: id_pt_4l_1st              = 239
  integer, parameter :: id_y_4l_1st               = 240
  integer, parameter :: id_abs_y_4l_1st           = 241
  integer, parameter :: id_dR_j1_4l_1st           = 242
  ! sub-leading lepton [npar, npar-1, npar-2, npar-3]
  integer, parameter :: id_idx_4l_2nd             = 243
  integer, parameter :: id_pt_4l_2nd              = 244
  integer, parameter :: id_y_4l_2nd               = 245
  integer, parameter :: id_abs_y_4l_2nd           = 246
  integer, parameter :: id_dR_j1_4l_2nd           = 247
  ! third-leading lepton [npar, npar-1, npar-2, npar-3]
  integer, parameter :: id_idx_4l_3rd             = 248
  integer, parameter :: id_pt_4l_3rd              = 249
  integer, parameter :: id_y_4l_3rd               = 250
  integer, parameter :: id_abs_y_4l_3rd           = 251
  integer, parameter :: id_dR_j1_4l_3rd           = 252
  ! least-leading lepton [npar, npar-1, npar-2, npar-3]
  integer, parameter :: id_idx_4l_4th             = 253
  integer, parameter :: id_pt_4l_4th              = 254
  integer, parameter :: id_y_4l_4th               = 255
  integer, parameter :: id_abs_y_4l_4th           = 256
  integer, parameter :: id_dR_j1_4l_4th           = 257
  !>----- more
  integer, parameter :: id_ht_full                = 258
  integer, parameter :: id_min_dR_l1j             = 259
  integer, parameter :: id_min_dR_l2j             = 260
  integer, parameter :: id_min_dR_l3j             = 261
  integer, parameter :: id_min_dR_l4j             = 262
  integer, parameter :: id_min_dR_l12j            = 263
  integer, parameter :: id_min_dR_l34j            = 264
  integer, parameter :: id_min_dR_l1234j          = 265
  integer, parameter :: id_min_dR_Vj              = 266
  integer, parameter :: id_dR_l12                 = 267
  integer, parameter :: id_dR_l34                 = 268
  integer, parameter :: id_dR_l12p3               = 269
  integer, parameter :: id_min_dR_l_sf            = 270
  integer, parameter :: id_min_dR_l_df            = 271
  integer, parameter :: id_phi_star_eta           = 272
  integer, parameter :: id_costhetastar           = 273
  integer, parameter :: id_deltaphi_Vj1           = 274
  integer, parameter :: id_deltaphi_Vj12          = 275
  integer, parameter :: id_deltay_Vj1             = 276
  integer, parameter :: id_deltaR_Vj1             = 277
  integer, parameter :: id_deltaR_Vj2             = 278
  integer, parameter :: id_ydiff_Vj1              = 279
  integer, parameter :: id_ysum_Vj1               = 280
  !>----- dynamical scales for Z+jets
  integer, parameter :: id_ZJ_dscale1             = 281
  integer, parameter :: id_ZJ_dscale2             = 282
  integer, parameter :: id_ZJ_dscale3             = 283
  integer, parameter :: id_ZJ_HT                  = 284
  integer, parameter :: id_ZJ_HTpT                = 285
  integer, parameter :: id_ZJ_HTshape05           = 286
  integer, parameter :: id_ZJ_HTshape20           = 287
  !>----- dynamical scales for Hto4l+jets
  integer, parameter :: id_H4lJ_dscale1           = 288
  integer, parameter :: id_H4lJ_dscale2           = 289
  !>----- VFH_cuts observables
  integer, parameter :: id_VFH_deltay             = 290
  integer, parameter :: id_VFH_y1xy2              = 291
  !>----- dynamical scale  for VFH
  integer, parameter :: id_VFH_dscale             = 292
  !>----- observables for VFH
  integer, parameter :: id_VFH_z3                 = 293
  !>----- SF VFH observables
  integer, parameter :: id_VFH_Q2_1               = 294
  integer, parameter :: id_VFH_Q2_2               = 295
  integer, parameter :: id_VFH_Q1P1               = 296
  integer, parameter :: id_VFH_Q1P2               = 297
  integer, parameter :: id_VFH_Q2P1               = 298
  integer, parameter :: id_VFH_Q2P2               = 299
  integer, parameter :: id_VFH_P1P2               = 300
  integer, parameter :: id_VFH_Q1Q2               = 301

  !>----- H qt observables
  integer, parameter :: id_QT_qt                  = 302
  integer, parameter :: id_QT_minv                = 303

  !>----- observables for DIS
  !> global observables
  integer, parameter :: id_DIS_Q2                 = 304
  integer, parameter :: id_DIS_Ee                 = 305
  integer, parameter :: id_DIS_thetae             = 306
  integer, parameter :: id_DIS_x                  = 307
  integer, parameter :: id_DIS_y                  = 308
  integer, parameter :: id_DIS_cosgammah          = 309
  integer, parameter :: id_DIS_sqrtQ2             = 310
  integer, parameter :: id_DIS_W2                 = 311
  integer, parameter :: id_DIS_W                  = 312
  integer, parameter :: id_DIS_nu                 = 313

  !> DIS scale choices
  integer, parameter :: id_DIS_dscl               = 314
  integer, parameter :: id_DIS_dsclj1             = 315
  integer, parameter :: id_DIS_dsclj2             = 316
  integer, parameter :: id_DIS_dsclj3             = 317
  integer, parameter :: id_DIS_dsclj4             = 318
  integer, parameter :: id_DIS_dsclj1l            = 319
  integer, parameter :: id_DIS_dsclj2l            = 320
  integer, parameter :: id_DIS_dsclj3l            = 321
  integer, parameter :: id_DIS_dsclj4l            = 322
  integer, parameter :: id_DIS_dsclZEUS           = 323
  integer, parameter :: id_DIS_dsclZEUS2          = 324
  integer, parameter :: id_DIS_dscl3j             = 325

  !> observables in the Breit frame
  !> assume above observable ID's for Breit frame
  integer, parameter :: id_DIS_visbyW             = 326
  integer, parameter :: id_DIS_etas               = 327
  integer, parameter :: id_DIS_Lgxi2              = 328
  integer, parameter :: id_DIS_xi2                = 329
  integer, parameter :: id_DIS_xi3                = 330
  integer, parameter :: id_DIS_Thrust             = 331
  integer, parameter :: id_DIS_Thrust_c           = 332
  integer, parameter :: id_DIS_JB                 = 333
  integer, parameter :: id_DIS_JB_c               = 334
  integer, parameter :: id_DIS_JM2                = 335
  integer, parameter :: id_DIS_C                  = 336
  integer, parameter :: id_DIS_resrho             = 337
  !> Observables in proton gamma frame
  integer, parameter :: id_gammap_eta_j1          = 338
  integer, parameter :: id_gammap_eta_j2          = 339
  integer, parameter :: id_DIS_delta_phis         = 340
  !> Observables in the HERA frame
  integer, parameter :: id_DIS_hera_deltaeta_j12  = 341
  integer, parameter :: id_DIS_hera_etaavg_j12    = 342
  integer, parameter :: id_DIS_hera_etj1          = 343
  integer, parameter :: id_DIS_hera_etj2          = 344
  integer, parameter :: id_DIS_hera_etj3          = 345
  integer, parameter :: id_DIS_hera_etj4          = 346
  integer, parameter :: id_DIS_hera_etaj1         = 347
  integer, parameter :: id_DIS_hera_etaj2         = 348
  integer, parameter :: id_DIS_hera_etaj3         = 349
  integer, parameter :: id_DIS_hera_etaj4         = 350
  integer, parameter :: id_DIS_hera_et2j1         = 351
  integer, parameter :: id_DIS_hera_et2j2         = 352
  integer, parameter :: id_DIS_hera_et2j3         = 353
  integer, parameter :: id_DIS_hera_et2j4         = 354
  integer, parameter :: id_DIS_hera_et2byQ2j1     = 355
  integer, parameter :: id_DIS_hera_et2byQ2j2     = 356
  integer, parameter :: id_DIS_hera_et2byQ2j3     = 357
  integer, parameter :: id_DIS_hera_et2byQ2j4     = 358
  integer, parameter :: id_DIS_hera_deta1         = 359
  integer, parameter :: id_DIS_hera_deta2         = 360

  integer, parameter :: id_DIS_ptl                = 361

  !> some special observables
  integer, parameter :: id_DIS_hera_eta_j1_0      = 362
  integer, parameter :: id_DIS_hera_eta_j2_0      = 363
  integer, parameter :: id_DIS_hera_xgamma        = 364

  !>  DISG
  integer, parameter :: id_DISG_y                 = 365
  integer, parameter :: id_DISG_xgamma            = 366
  integer, parameter :: id_DISG_xproton           = 367
  integer, parameter :: id_DISG_cos               = 368
  !> DIS reweighting
  integer, parameter :: id_DIS_hera_FJ_reweight   = 369

  !> epem Observables
  integer, parameter :: id_epem_C                 = 370
  integer, parameter :: id_epem_D                 = 371
  integer, parameter :: id_epem_WJB               = 372
  integer, parameter :: id_epem_TJB               = 373
  integer, parameter :: id_epem_T                 = 374
  integer, parameter :: id_epem_1mT               = 375
  integer, parameter :: id_epem_cosT              = 376
  integer, parameter :: id_epem_angP              = 377
  integer, parameter :: id_epem_HJM               = 378
  integer, parameter :: id_epem_SHM               = 379
  integer, parameter :: id_epem_costh_ej1         = 380
  integer, parameter :: id_epem_costh_en3j        = 381
  integer, parameter :: id_epem_chi               = 382
  !> ycut transitions in the JADE/Durham algorithm (for DIS & epem)
  integer, parameter :: id_y45                    = 383
  integer, parameter :: id_y34                    = 384
  integer, parameter :: id_y23                    = 385
  integer, parameter :: id_y12                    = 386
  integer, parameter :: id_y01                    = 387

  !> momentum fractions in the PDFs
  integer, parameter :: id_x1_pdf                 = 388
  integer, parameter :: id_x2_pdf                 = 389

  !> Dijet scale choices
  integer, parameter :: id_pt_j1expYstar          = 390

  !> jettiness observables
  integer, parameter :: id_jettiness_tau0         = 391
  integer, parameter :: id_jettiness_tau1         = 392
  integer, parameter :: id_jettiness_tau2         = 393
  integer, parameter :: id_jettiness_tau3         = 394

  !>----- photon observables
  integer, parameter :: id_nphotons               = 395
  ! 1st photon (leading)
  integer, parameter :: id_pt_gam1                = 396
  integer, parameter :: id_e_gam1                 = 397
  integer, parameter :: id_y_gam1                 = 398
  integer, parameter :: id_abs_y_gam1             = 399
  integer, parameter :: id_sqrt_pt_gam1           = 400
  ! 2nd photon (sub-leading)
  integer, parameter :: id_pt_gam2                = 401
  integer, parameter :: id_e_gam2                 = 402
  integer, parameter :: id_y_gam2                 = 403
  integer, parameter :: id_abs_y_gam2             = 404
  ! 3nd photon (sub-sub-leading)
  integer, parameter :: id_pt_gam3                = 405
  integer, parameter :: id_e_gam3                 = 406
  integer, parameter :: id_y_gam3                 = 407
  integer, parameter :: id_abs_y_gam3             = 408
  ! di-photon invariant mass (gam1+gam2)
  integer, parameter :: id_minv_gam12             = 409
  integer, parameter :: id_pt_gam12               = 410
  integer, parameter :: id_ptavg_gam12            = 411
  integer, parameter :: id_ptavg_geom_gam12       = 412
  integer, parameter :: id_y_gam12                = 413
  integer, parameter :: id_abs_y_gam12            = 414
  integer, parameter :: id_minv_pt_gam12          = 415
  integer, parameter :: id_phi_star_gam12         = 416
  integer, parameter :: id_deltaphi_gam12         = 417
  integer, parameter :: id_pi_deltaphi_gam12      = 418
  integer, parameter :: id_deltay_gam12           = 419
  integer, parameter :: id_abs_deltay_gam12       = 420
  integer, parameter :: id_deltaR_gam12           = 421
  integer, parameter :: id_costhst_gam12          = 422
  integer, parameter :: id_abscosthst_gam12       = 423
  integer, parameter :: id_abscosthstCS_gam12     = 424
  integer, parameter :: id_ptt_gam12              = 425
  integer, parameter :: id_absptt_gam12           = 426
  integer, parameter :: id_absat_gam12            = 427
  ! photons & jets (both leading)
  integer, parameter :: id_deltaphi_gam1j1        = 428
  integer, parameter :: id_minv_gam1j1            = 429
  integer, parameter :: id_costhstar_gam1j1       = 430
  integer, parameter :: id_abs_costhstar_gam1j1   = 431
  integer, parameter :: id_yPlus_gam1j1           = 432
  integer, parameter :: id_abs_yPlus_gam1j1       = 433
  integer, parameter :: id_yMinus_gam1j1          = 434
  integer, parameter :: id_abs_yMinus_gam1j1      = 435
  ! more
  integer, parameter :: id_min_dR_gamj            = 436
  integer, parameter :: id_min_dR_exp_gam1j1      = 437
  integer, parameter :: id_htpart_photon          = 438
  integer, parameter :: id_imbalance_pt_gam1j1    = 439

  !>----- COMPOSITE observables
  !> these allow for multiple binnings for each event

  !> transverse energy-energy correlation
  integer, parameter :: id_TEEC_phi               = 440
  integer, parameter :: id_TEEC_tau               = 441
  integer, parameter :: id_TEEC_cos_phi           = 442
  integer, parameter :: id_TEEC_rwgt              = 443

  !> Spike plots
  integer, parameter :: id_s13                    = 444
  integer, parameter :: id_s14                    = 445
  integer, parameter :: id_s15                    = 446
  integer, parameter :: id_s16                    = 447
  integer, parameter :: id_s17                    = 448
  integer, parameter :: id_s18                    = 449
  integer, parameter :: id_s23                    = 450
  integer, parameter :: id_s24                    = 451
  integer, parameter :: id_s25                    = 452
  integer, parameter :: id_s26                    = 453
  integer, parameter :: id_s27                    = 454
  integer, parameter :: id_s28                    = 455
  integer, parameter :: id_s34                    = 456
  integer, parameter :: id_s35                    = 457
  integer, parameter :: id_s36                    = 458
  integer, parameter :: id_s37                    = 459
  integer, parameter :: id_s38                    = 460
  integer, parameter :: id_s45                    = 461
  integer, parameter :: id_s46                    = 462
  integer, parameter :: id_s47                    = 463
  integer, parameter :: id_s48                    = 464
  integer, parameter :: id_s56                    = 465
  integer, parameter :: id_s57                    = 466
  integer, parameter :: id_s58                    = 467
  integer, parameter :: id_s67                    = 468
  integer, parameter :: id_s68                    = 469
  integer, parameter :: id_s78                    = 470

  ! flavour-sensitive observables
  integer, parameter :: id_flav_njets             = 471
  integer, parameter :: id_flav_pt_j1             = 472
  integer, parameter :: id_flav_pt_j2             = 473
  integer, parameter :: id_flav_pt_j3             = 474
  !> few observables related to leading flav-jet
  integer, parameter :: id_flav_eta_j1            = 475
  integer, parameter :: id_flav_abs_eta_j1        = 476
  integer, parameter :: id_flav_y_j1              = 477
  integer, parameter :: id_flav_abs_y_j1          = 478
  !> Observables for V + flav-jet
  integer, parameter :: id_flav_deltay_Vj1        = 479
  integer, parameter :: id_flav_deltaphi_Vj1      = 480
  integer, parameter :: id_flav_deltaR_Vj1        = 481
  integer, parameter :: id_flav_yboost_Vj1        = 482
  integer, parameter :: id_flav_VJ_dscale2        = 483
  integer, parameter :: id_flav_VJ_dscale3        = 484
  integer, parameter :: id_flav_abseta_l1j1       = 485
  integer, parameter :: id_flav_minv_l1j1         = 486
  integer, parameter :: id_flav_deltaR_l1j1       = 487
  integer, parameter :: id_flav_deltaphi_l1j1     = 488
  integer, parameter :: id_flav_pt_l1j1           = 489
  integer, parameter :: id_flav_abseta_l2j1       = 490
  integer, parameter :: id_flav_minv_l2j1         = 491
  integer, parameter :: id_flav_deltaR_l2j1       = 492
  integer, parameter :: id_flav_deltaphi_l2j1     = 493
  integer, parameter :: id_flav_pt_l2j1           = 494

  !> VH related flavour-sensitive observables
  integer, parameter :: id_minv_bb                = 495
  integer, parameter :: id_pt_bb                  = 496
  integer, parameter :: id_dR_bb                  = 497

  !> VH observables
  integer, parameter :: id_pt_VH                  = 498
  integer, parameter :: id_minv_VH                = 499

  !> epemZH observables
  integer, parameter :: id_minv_Z_epemZH        = 500
  integer, parameter :: id_pt_Z_epemZH          = 501
  integer, parameter :: id_y_l1_epemZH          = 502
  integer, parameter :: id_abs_y_l1_epemZH      = 503
  integer, parameter :: id_y_l2_epemZH          = 504
  integer, parameter :: id_abs_y_l2_epemZH      = 505
  integer, parameter :: id_costh_l12_epemZH     = 506
  integer, parameter :: id_min_costh_l1j_epemZH = 507
  integer, parameter :: id_min_costh_l2j_epemZH = 508
  integer, parameter :: id_e_j1_epemZH          = 509
  integer, parameter :: id_e_j2_epemZH          = 510
  integer, parameter :: id_minv_j12_epemZH      = 511
  integer, parameter :: id_minv_alljets_epemZH  = 512
  integer, parameter :: id_costh_j12_epemZH     = 513
  integer, parameter :: id_y_j1_epemZH          = 514
  integer, parameter :: id_y_j2_epemZH          = 515
  integer, parameter :: id_dR_j12_epemZH        = 516
  integer, parameter :: id_E_Higgs_epemZH       = 517
  integer, parameter :: id_minv_H_recoil_epemZH = 518

  ! total number of observables
  integer, parameter :: n_obs = 519

  integer, parameter :: max_obs_name_length = 32
  integer, parameter :: max_obs_desc_length = 256

  !------------------------------!
  !  Jet-Observable identifiers  !
  !------------------------------!

  integer, parameter :: idj_pt               = 1
  integer, parameter :: idj_y                = 2
  integer, parameter :: idj_abs_y            = 3
  integer, parameter :: idj_eta              = 4
  integer, parameter :: idj_abs_eta          = 5
  integer, parameter :: idj_et               = 6
  integer, parameter :: idj_dR_l1            = 7
  integer, parameter :: idj_dR_l2            = 8
  integer, parameter :: idj_dR_l3            = 9
  integer, parameter :: idj_dR_l4            = 10
  integer, parameter :: idj_min_dR_l12       = 11
  integer, parameter :: idj_min_dR_l34       = 12
  integer, parameter :: idj_min_dR_l1234     = 13
  integer, parameter :: idj_dR_exp_l1        = 14
  integer, parameter :: idj_dR_exp_l2        = 15
  integer, parameter :: idj_dR_exp_l3        = 16
  integer, parameter :: idj_dR_exp_l4        = 17
  integer, parameter :: idj_min_dR_exp_l12   = 18
  integer, parameter :: idj_min_dR_exp_l34   = 19
  integer, parameter :: idj_min_dR_exp_l1234 = 20
  integer, parameter :: idj_min_dR_gam       = 21
  integer, parameter :: idj_min_dR_exp_gam   = 22
  !> DIS: Jet-Observable identifiers in HERA frame
  integer, parameter :: idj_hera_ptj         = 23
  integer, parameter :: idj_hera_yj          = 24
  integer, parameter :: idj_hera_abs_yj      = 25
  integer, parameter :: idj_hera_etaj        = 26
  integer, parameter :: idj_hera_abs_etaj    = 27
  integer, parameter :: idj_hera_etj         = 28
  integer, parameter :: idj_hera_xjets       = 29
  integer, parameter :: idj_hera_H1xjets     = 30
  !> TEEC: rapidity selector for partons
  integer, parameter :: idj_TEEC_y           = 31
  integer, parameter :: idj_TEEC_abs_y       = 32
  !> for democratic clustering: zgam = ET fraction of the photon
  integer, parameter :: idj_zgam             = 33
  !> flavoured jet observables
  integer, parameter :: idfj_pt              = 34
  integer, parameter :: idfj_y               = 35
  integer, parameter :: idfj_abs_y           = 36
  integer, parameter :: idfj_eta             = 37
  integer, parameter :: idfj_abs_eta         = 38
  integer, parameter :: idfj_et              = 39

  !> number of jet-observables
  integer, parameter :: n_obsj = 39


  !----------------------------------!
  !  Cache for computed observables  !
  !----------------------------------!

  type EvalCache_t
    logical :: qcached = .false.
    double precision :: value
  end type EvalCache_t

  type(EvalCache_t), dimension(n_obs) :: list_cache
!$OMP THREADPRIVATE(list_cache)


  !-------------------------!
  !  Composite Observables  !
  !-------------------------!

  !> type to collect information needed for composite observables
  type Composite_t
    logical :: valid
    double precision :: value
    double precision :: weight = 1d0
  end type Composite_t

  !> the TEEC observable
  type(Composite_t), allocatable, dimension(:) :: list_TEEC
!$OMP THREADPRIVATE(list_TEEC)


  !-------------------!
  !  Jet Observables  !
  !-------------------!

  public :: init_jet, algo_jet, setRcone_jet, getRcone_jet
  public :: setParam_jet
  public :: setSelector_jet, qpass_jet
  public :: digest_jet
  public :: min_shat_jet
  public :: initBuffer_jet, destroyBuffer_jet
#ifdef USEFASTJET
  public :: cluster_fastjet
#endif

  logical :: softdrop = .false.

  !> flag choosing the algorithm
  !>   0: none
  !>   1: anti-kt
  !>   2: C/A
  !>   3: kt
  !>   4: jade
  !>   5: flavour-kt
  !>   6: durham
  integer :: jetalg = -1
  integer :: ip_jet ! power of the generalized kt algorithm
  !> option for a soft-inclusive jet to test IR sensitive observables
  !>   power of the ratio (max/min)^p that widens the cone (<= 0 <-> off)
  double precision :: dyn_soft_jet = 0d0
  !> flavour-kT settings
  real(8) :: flavkt_alpha = 2d0
  !> include colourless particles in the beam distance
  logical :: flavkt_include_colourless = .true.
  !>  include them individually or sum them and use ET
  !>   0: sum them and then use ET
  !>   1: sum them and then use MT
  logical :: flavkt_sum_nonqcd = .true.
  !> include only projets in the beam distance
  logical :: flavkt_only_proto = .false.
  !> debug option, to be used in LO events: if true and flavour tagging active,
  !> then each jet is identified with one parton and tagged accordingly
  logical :: antikt_flav_debug = .false.
  !> R parameter of the algorithm set in the runcard
  double precision :: inputRcone = -1d0
  !> ycut in the jade/durham algorithm
  double precision :: jet_ycut = -1d0
  !> recombination scheme: ET?
  logical :: qEtrecomb =.false.
  !> threadlocal copies for R [& squared]
  !> typically will be set to inputRcone but multi-runs can
  !> have their own values
  double precision :: Rcone   = -1d0
  double precision :: RconeSq = -1d0
!$OMP THREADPRIVATE(Rcone, RconeSq)

  !> type to collect information needed in the recombination
  type Jet_t
    !> flag to identify status
    !>   < 0: ProtoJet (subject to further recombinations)
    !>   = 0: Nothing (merged into another Protojet)
    !>   > 0: Jet (identified as a hard jet)
    integer :: isJet
    double precision, dimension(4) :: p
    double precision :: pt2, y, phi
    !> properties only used when flavour-tagging is active
    logical :: isFlavoured
    integer :: nflav_q
    integer :: nflav_qb
  end type Jet_t

  type NonQCD_t
    real(8) :: p(4)
    real(8) :: pt2, y, m2
  end type NonQCD_t

  !> threadprivate buffer to minimize re-allocation.
  type(Jet_t), allocatable, dimension(:) :: jets, flavjets
  type(NonQCD_t) :: nonQCDsum
  type(NonQCD_t), allocatable, dimension(:) :: nonQCDvec
  integer :: nonQCDvecsize
  double precision, allocatable, dimension(:) :: diB  ! "B" = beams
  double precision, allocatable, dimension(:,:) :: dij
  !> information on currently stored data
  integer :: npar_jet, nproto_jet, njets_jet, njets_flavjet
  integer :: flav_njets_jet = -1, flav_njets_flavjet = -1
  logical :: qskip_init_jet = .false.
  !> store the clustering history
  !> if parton `i` is merged into `j`:
  !>  clusterHist_jet(i) = j
  !> final jet will have
  !>  clusterHist_jet(i) = i
  integer, allocatable, dimension(:) :: clusterHist_jet, clusterHist_flavjet
  !> ordering according to pt (descending)
  !>  leading jet: pt_sort_jet(1)
  !>  => ptj1 = jets(pt_sort_jet(1))%pt
  !>  etc...
  integer, allocatable, dimension(:) :: pt_sort_jet, energy_sort_jet
!$OMP THREADPRIVATE(jets, flavjets, nonQCDsum, nonQCDvec, nonQCDvecsize)
!$OMP THREADPRIVATE(dij, diB)
!$OMP THREADPRIVATE(npar_jet, nproto_jet, njets_jet, njets_flavjet)
!$OMP THREADPRIVATE(flav_njets_jet, flav_njets_flavjet)
!$OMP THREADPRIVATE(qskip_init_jet)
!$OMP THREADPRIVATE(clusterHist_jet, clusterHist_flavjet, pt_sort_jet, energy_sort_jet)

  type JetSelector_t
    logical :: qactive = .false.
    character(len=max_obs_name_length) :: name
    double precision :: lower = 0d0
    double precision :: upper = 0d0
    logical :: qlower = .false.
    logical :: qupper = .false.
    logical :: qinvert = .false.
    logical :: qflavobs = .false.
  end type JetSelector_t

  type(JetSelector_t), dimension(n_obsj) :: list_obsj


contains


  !-----------------------------------------------------------------------------
  !> @brief
  !> determine if the associated `eval_obs` call would be valid
  !> manual (+global) observables always return true
  !> the check if manual observables have been set is done in getManual_obs
  !
  !> @param[in] obsId unique identifier for the observabes
  !> @param[in] npar kinematics specified by the number of particles
  !-----------------------------------------------------------------------------
  logical function isValid_obs(obsId, npar)
    use DIS_mod
    use Flavour_mod, only: tagId_flav
    integer, intent(in) :: obsId, npar
    isValid_obs = .true.

    select case (obsId)
      ! 1st jet (leading)
      case ( id_pt_j1, id_e_j1, id_y_j1, id_abs_y_j1, id_eta_j1, id_abs_eta_j1,  &
           & id_dis_hera_etaj1,id_dis_hera_etj1,id_dis_hera_et2j1,  &
           & id_dis_hera_et2byQ2j1)
        if ( kin(npar)%njets < 1 ) isValid_obs = .false.
      case (id_pt_Vj, id_ptavg_Vj, id_minv_Vj, id_ystar_Vj, id_yboost_Vj)
        if ( kin(npar)%njets < 1 ) isValid_obs = .false.
      case (id_ptrat_Vclj, id_idx_Vclj)
        if ( kin(npar)%njets < 1 ) isValid_obs = .false.
      case (id_deltaphi_Vj1, id_deltay_Vj1, id_ydiff_Vj1, id_ysum_Vj1, id_deltaR_Vj1, id_ZJ_dscale2)
        if ( kin(npar)%njets < 1 ) isValid_obs = .false.
      ! 2nd jet (sub-leading)
      case ( id_pt_j2, id_e_j2, id_y_j2, id_abs_y_j2, id_eta_j2, id_abs_eta_j2,  &
           & id_dis_hera_etaj2,id_dis_hera_etj2,id_dis_hera_et2j2, id_deltaR_Vj2,  &
           & id_dis_hera_et2byQ2j2, id_deltaphi_Vj12, &
           & id_DISG_xgamma,id_DISG_xproton,id_DISG_cos)
        if ( kin(npar)%njets < 2 ) isValid_obs = .false.
      ! 3rd jet
      case ( id_pt_j3, id_e_j3, id_y_j3, id_abs_y_j3, id_eta_j3, id_abs_eta_j3,  &
           & id_dis_hera_etaj3,id_dis_hera_etj3,id_dis_hera_et2j3,  &
           & id_dis_hera_et2byQ2j3,id_dis_hera_deta1,id_dis_hera_deta2)
        if ( kin(npar)%njets < 3 ) isValid_obs = .false.
      ! 4th jet
      case ( id_pt_j4, id_e_j4, id_y_j4, id_abs_y_j4, id_eta_j4, id_abs_eta_j4,  &
           & id_dis_hera_etaj4,id_dis_hera_etj4,id_dis_hera_et2j4,  &
           & id_dis_hera_et2byQ2j4)
        if ( kin(npar)%njets < 4 ) isValid_obs = .false.
      ! 5th jet
      case ( id_pt_j5, id_e_j5, id_y_j5, id_abs_y_j5, id_eta_j5, id_abs_eta_j5)
        if ( kin(npar)%njets < 5 ) isValid_obs = .false.
      !> exclusive 3 jet oriented epem event shapes
      case(id_epem_costh_en3j,id_epem_chi)
        if (kin(npar)%njets .ne. 3) isValid_obs = .false.
      ! di-jet observables
      case ( id_minv_j12, id_deltapt_j12, id_deltaeta_j12, id_deltay_j12,  &
           & id_deltaphi_j12, id_chi_j12, id_ystar_j12, id_yboost_j12, id_max_abs_y_j12, &
           & id_pt_j12, id_dR_j12, id_avgeta_j12, id_avgeta_j123)
        if ( kin(npar)%njets < 2 ) isValid_obs = .false.
      ! tri-jet observables & dijet observables requiring 3+ jets
      case ( id_ystar_j123, id_ymax_j123, id_abs_ymax_j123, id_deltay_j13, id_deltay_j23)
        if ( kin(npar)%njets < 3 ) isValid_obs = .false.
      ! dijet observables requiring 5+ jets
      case ( id_minv_j45)
        if ( kin(npar)%njets < 5 ) isValid_obs = .false.
      ! observables on most forward & backward jet
      case ( id_deltaeta_jfb, id_deltay_jfb, id_deltaphi_jfb )
        if ( kin(npar)%njets < 2 ) isValid_obs = .false.
      case (id_pt_Vjj)
        if ( kin(npar)%njets < 2 ) isValid_obs = .false.
      ! VFH
      case (id_VFH_deltay, id_VFH_y1xy2)
        if ( kin(npar)%njets < 2 ) isValid_obs = .false.
      case (id_VFH_z3)
        if ( kin(npar)%njets < 3) isValid_obs = .false.
      ! DIS
      case ( id_ptavg_jall, id_ptavg_geom_jall, id_etavg_jall,  &
           & id_etavg_geom_jall,id_gammap_eta_j1,  &
           & id_DIS_dsclj1, id_DIS_dsclj1l, id_DIS_dsclZEUS2 )
        if ( kin(npar)%njets < 1 ) isValid_obs = .false.
      case ( id_DIS_etas,id_DIS_xi2, id_ptavg_j12, id_ptavg_geom_j12, id_DIS_hera_deltaeta_j12,  &
           & id_DIS_Lgxi2,id_DIS_hera_etaavg_j12, id_etavg_j12, id_et2_j12,  &
           & id_gammap_eta_j2, id_DIS_delta_phis, id_DIS_hera_xgamma,  &
           & id_DIS_dscl, id_DIS_dsclj2, id_DIS_dsclj2l, id_DIS_dsclZEUS )
        if ( kin(npar)%njets < 2 ) isValid_obs = .false.
      case ( id_DIS_xi3, id_ptavg_j123, id_etavg_j123,  &
           & id_DIS_dsclj3, id_DIS_dsclj3l, id_DIS_dscl3j )
        if ( kin(npar)%njets < 3 ) isValid_obs = .false.
      case ( id_DIS_dsclj4, id_DIS_dsclj4l )
        if ( kin(npar)%njets < 4 ) isValid_obs = .false.
      case (id_DIS_hera_eta_j1_0)
        if ( dis%rawjets<1) isValid_obs = .false.
      case (id_DIS_hera_eta_j2_0)
        if ( dis%rawjets<2) isValid_obs = .false.
      ! (H->) VV -> 4l distances to leading jet
      case ( id_dR_j1_4l_1st, id_dR_j1_4l_2nd, id_dR_j1_4l_3rd, id_dR_j1_4l_4th)
         if ( kin(npar)%njets < 1 ) isValid_obs = .false.
      !> VJ lepton-jet observables
      case ( id_deltaphi_l1j1, id_deltaphi_l2j1, &
           & id_pt_jl1, id_pt_jl2, id_ht_jl1, id_ht_jl2 )
        if ( kin(npar)%njets < 1 ) isValid_obs = .false.
      case (id_deltaphi_l1j2,id_deltaphi_l2j2)
        if ( kin(npar)%njets < 2 ) isValid_obs = .false.
      case (id_deltaphi_l1j3,id_deltaphi_l2j3)
        if ( kin(npar)%njets < 3 ) isValid_obs = .false.
      case (id_TEEC_rwgt)
        if ( kin(npar)%njets < 2 ) isValid_obs = .false.
      !> photon observables
      ! 1st photon (leading)
      case ( id_pt_gam1, id_e_gam1, id_y_gam1, id_abs_y_gam1, id_sqrt_pt_gam1 )
        if ( kin(npar)%nphotons < 1 ) isValid_obs = .false.
      ! 2nd photon (sub-leading)
      case ( id_pt_gam2, id_e_gam2, id_y_gam2, id_abs_y_gam2 )
        if ( kin(npar)%nphotons < 2 ) isValid_obs = .false.
      case ( id_minv_gam12, id_pt_gam12, id_ptavg_gam12, id_ptavg_geom_gam12, id_y_gam12, id_abs_y_gam12, id_minv_pt_gam12, &
           & id_phi_star_gam12, id_deltaphi_gam12, id_pi_deltaphi_gam12,  &
           & id_deltay_gam12, id_abs_deltay_gam12, id_deltaR_gam12,  &
           & id_costhst_gam12, id_abscosthst_gam12, id_abscosthstCS_gam12,  &
           & id_ptt_gam12, id_absptt_gam12, id_absat_gam12 )
        if ( kin(npar)%nphotons < 2 ) isValid_obs = .false.
      ! 3nd photon (sub-sub-leading)
      case ( id_pt_gam3, id_e_gam3, id_y_gam3, id_abs_y_gam3 )
        if ( kin(npar)%nphotons < 3 ) isValid_obs = .false.
      ! leading photon & jet
      case ( id_deltaphi_gam1j1, id_minv_gam1j1,  &
           & id_costhstar_gam1j1, id_abs_costhstar_gam1j1,  &
           & id_yPlus_gam1j1, id_abs_yPlus_gam1j1,  &
           & id_yMinus_gam1j1, id_abs_yMinus_gam1j1,  &
           & id_min_dR_gamj, id_min_dR_exp_gam1j1,  &
           & id_imbalance_pt_gam1j1 )
        if ( (kin(npar)%nphotons < 1) .or. (kin(npar)%njets < 1) ) isValid_obs = .false.
      !> flavour tagging
     case ( id_flav_pt_j1, id_flav_eta_j1, id_flav_abs_eta_j1, id_flav_y_j1, id_flav_abs_y_j1,  id_flav_deltay_Vj1, &
           & id_flav_deltaphi_Vj1, id_flav_deltaR_Vj1, id_flav_yboost_Vj1, id_flav_VJ_dscale2, id_flav_VJ_dscale3, &
           & id_flav_abseta_l1j1, id_flav_minv_l1j1, id_flav_deltaR_l1j1, id_flav_deltaphi_l1j1, id_flav_pt_l1j1, &
           & id_flav_abseta_l2j1, id_flav_minv_l2j1, id_flav_deltaR_l2j1, id_flav_deltaphi_l2j1, id_flav_pt_l2j1)
        if ( kin(npar)%flav_njets < 1 ) isValid_obs = .false.
      case (id_flav_pt_j2)
        if ( kin(npar)%flav_njets < 2 ) isValid_obs = .false.
      case (id_flav_pt_j3)
        if ( kin(npar)%flav_njets < 3 ) isValid_obs = .false.
      case (id_minv_bb, id_pt_bb, id_dR_bb)
        if ( kin(npar)%flav_njets < 2 .or. tagId_flav()/=5 ) then
          isValid_obs = .false.
        end if
     !> epemZH
     case ( id_e_j1_epemZH, id_y_j1_epemZH, id_minv_alljets_epemZH, id_min_costh_l1j_epemZH, &
            id_min_costh_l2j_epemZH, id_E_Higgs_epemZH)
       if ( kin(npar)%njets < 1 ) isValid_obs = .false.
     case ( id_e_j2_epemZH, id_y_j2_epemZH, id_minv_j12_epemZH, id_dR_j12_epemZH, id_costh_j12_epemZH )
       if ( kin(npar)%njets < 2 ) isValid_obs = .false.
     end select

  end function isValid_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> determine if the associated observable is a global one
  !> global variables are the same for the whole event, i.e. also for the
  !> counter-events and should be set manually by the user
  !> and we therefore use the invalid flag to check if the varibale has been set
  !> already.
  !
  !> @param[in] obsId unique identifier for the observabes
  !-----------------------------------------------------------------------------
  pure logical function isGlobal_obs(obsId)
    integer, intent(in) :: obsId
    isGlobal_obs = .false.
    select case (obsId)
    ! DIS
    case ( id_DIS_sqrtQ2, id_DIS_Q2, id_DIS_Ee, id_DIS_thetae, id_DIS_x, id_DIS_y,  &
         & id_DIS_W2, id_DIS_W, id_DIS_cosgammah, id_DIS_nu, id_DIS_resrho, &
         & id_DISG_y)
      isGlobal_obs = .true.
    ! QT
    case ( id_QT_qt, id_QT_minv )
      isGlobal_obs = .true.
    end select
  end function isGlobal_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> determine if the associated observable is a manual one
  !> manual variables have to be set by the user but, in contrast to a
  !> global observable, will change for each event.
  !> isCached_obs is used to test for validity
  !
  !> @param[in] obsId unique identifier for the observabes
  !-----------------------------------------------------------------------------
  pure logical function isManual_obs(obsId)
    integer, intent(in) :: obsId
    isManual_obs = .false.
    !> all global observables are "manual": have to be set manually (at least once)
    if ( isGlobal_obs(obsId) ) then
      isManual_obs = .true.
      return
    end if
    ! !> actually Manual
    ! select case (obsId)
    ! end select
  end function isManual_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> determine if the associated observable is a composite one
  !> composite variables allow for multiple binnings in one event
  !
  !> @param[in] obsId unique identifier for the observabes
  !-----------------------------------------------------------------------------
  pure logical function isComposite_obs(obsId)
    integer, intent(in) :: obsId
    isComposite_obs = .false.
    select case (obsId)
      !> TEEC
      case(id_TEEC_phi, id_TEEC_tau, id_TEEC_cos_phi)
        isComposite_obs = .true.
    end select
  end function isComposite_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> determine if the associated jet observable is of `extra` type
  !> extra variables are only used to facilitate the infrastructure of
  !> registering new observables / selectors... evaluation of these observables
  !> is left to the user
  !
  !> @param[in] obsId unique identifier for the jet observabes
  !-----------------------------------------------------------------------------
  pure logical function isExtraj_obs(obsId)
    integer, intent(in) :: obsId
    isExtraj_obs = .false.
    select case (obsId)
      !> DIS
      case( idj_hera_abs_etaj, idj_hera_etj, idj_hera_ptj, idj_hera_yj,  &
          & idj_hera_abs_yj, idj_hera_etaj, idj_hera_xjets, idj_hera_H1xjets)
        isExtraj_obs = .true.
      !> TEEC observable in jets
      case( idj_TEEC_y, idj_TEEC_abs_y )
        isExtraj_obs = .true.
      !> photon ET fraction
      case( idj_zgam )
        isExtraj_obs = .true.
    end select
  end function isExtraj_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> determine if the associated observable is flavour-sensitive
  !
  !> @param[in] obsId unique identifier for the observabes
  !-----------------------------------------------------------------------------
  pure logical function needsFlav_obs(obsId)
    integer, intent(in) :: obsId
    needsFlav_obs = .false.
    select case (obsId)
      ! flav-tagging (jet observables store this info in `JetSelector_t`)
      ! not needed: -idfj_pt, -idfj_y, -idfj_abs_y, -idfj_eta, -idfj_abs_eta, -idfj_et
      case( id_minv_bb, id_pt_bb, id_dR_bb, &
           & id_flav_njets, id_flav_pt_j1, id_flav_pt_j2, id_flav_pt_j3, id_flav_eta_j1, id_flav_abs_eta_j1, &
           & id_flav_y_j1, id_flav_abs_y_j1, id_flav_deltay_Vj1, id_flav_deltaphi_Vj1, id_flav_deltaR_Vj1, &
           & id_flav_yboost_Vj1, id_flav_VJ_dscale2, id_flav_VJ_dscale3, &
           & id_flav_abseta_l1j1, id_flav_minv_l1j1, id_flav_deltaR_l1j1, id_flav_deltaphi_l1j1, id_flav_pt_l1j1, &
           & id_flav_abseta_l2j1, id_flav_minv_l2j1, id_flav_deltaR_l2j1, id_flav_deltaphi_l2j1, id_flav_pt_l2j1)
        needsFlav_obs = .true.
    end select
  end function needsFlav_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> set the value for a manual observable
  !
  !> @param[in] obsId unique identifier for the observabe
  !> @param[in] value value of the global observable
  !-----------------------------------------------------------------------------
  subroutine setManual_obs(obsId, value)
    integer, intent(in) :: obsId
    double precision, intent(in) :: value
    if ( .not. isManual_obs(obsId) ) then
      print*, "setManual_obs: tried to set a non-manual observable: ", obsId
      stop
    end if
    list_cache(obsId)%value   = value
    list_cache(obsId)%qcached = .true.
  end subroutine setManual_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> get the value for a manual observable
  !
  !> @param[in] obsId unique identifier for the observabe
  !> @return value of the observable
  !-----------------------------------------------------------------------------
  double precision function getManual_obs(obsId)
    integer, intent(in) :: obsId
    if ( .not. isManual_obs(obsId) ) then
      print*, "getManual_obs: tried to access a non-manual observable!"
      stop
    end if
    if (.not.list_cache(obsId)%qcached) then
      print*, "getManual_obs: manual observale not set:", obsId
      stop
    end if
    getManual_obs = list_cache(obsId)%value
  end function getManual_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> see whether an observables was cached already from outside
  !>
  !> @param[in] obsId unique identifier for the observable
  !-----------------------------------------------------------------------------
  pure logical function isCached_obs(obsID)
    integer, intent(in) :: obsId
    isCached_obs = list_cache(obsId)%qcached
    return
  end function isCached_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> determine if the observable is an integer type
  !
  !> @param[in] obsId unique identifier for the observabes
  !-----------------------------------------------------------------------------
  pure logical function isInteger_obs(obsId)
    integer, intent(in) :: obsId
    isInteger_obs = .false.
    select case (obsId)
      ! number of reconstructed jets
      case (id_njets, id_npartons)
        isInteger_obs = .true.
      ! index of leading / sub-leading gamma(leptons)
      case (id_idx_2l_1st, id_idx_2l_2nd)
        isInteger_obs = .true.
      ! index of 1st, 2nd, 3rd, 4th leton in (H->) VV
      case (id_idx_4l_1st, id_idx_4l_2nd, id_idx_4l_3rd, id_idx_4l_4th)
        isInteger_obs = .true.
      ! index of leading / sub-leading leptons in (H-> Z/gamma* gamma) 2l gamma
      case (id_idx_2l1p_1stl, id_idx_2l1p_2ndl)
        isInteger_obs = .true.
      ! index of jet closest (in dR) to "V"
      case (id_idx_Vclj)
        isInteger_obs = .true.
      ! number of isolated photons
      case (id_nphotons)
        isInteger_obs = .true.
      ! flavour tagging
      case (id_flav_njets)
        isInteger_obs = .true.
    end select
  end function isInteger_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> reset the cache (do it before calling the eval_obs routines)
  !
  !> @param[in] onlyFlav optional flag to only clear flavour-sensitive obs
  !-----------------------------------------------------------------------------
  subroutine clearCache_obs(onlyFlav)
    logical, intent(in), optional :: onlyFlav
    integer :: i
    logical :: qonlyF

    qonlyF = .false.
    if ( present(onlyFlav) ) qonlyF = onlyFlav
    if (qonlyF) then
      do i=1,n_obs
        !> global observables should persist beyond different phase-space points
        !> or between real ME & subtraction terms
        !> manual observables are re-set for each kinematics
        if (.not.isGlobal_obs(i) .and. needsFlav_obs(i))  &
          & list_cache(i)%qcached = .false.
      end do
      return
    end if

    do i=1,n_obs
      !> global observables should persist beyond different phase-space points
      !> or between real ME & subtraction terms
      !> manual observables are re-set for each kinematics
      if (.not.isGlobal_obs(i)) list_cache(i)%qcached = .false.
    end do

  end subroutine clearCache_obs


  !-----------------------------------------------------------------------------/home/simone/Downloads/MG5_aMC_v3.6.2.tar.gz
  !> @brief
  !> Wrapper function for observables
  !
  !> @param[in] obsId unique identifier for the observabes
  !> @param[in] npar kinematics specified by the number of particles
  !-----------------------------------------------------------------------------
  double precision function eval_obs(obsId, npar)
    use Constants_mod
    ! use Parameters_mod, only : MH_param  ! <-- circular dependence via SetUp
    integer, intent(in) :: obsId, npar
    !> IM: I'm sorry :(
    real(8) :: emh, ehwidth
    common /Hmass/ emh, ehwidth

    !> already computed this observable: pull from the cache
    if ( list_cache(obsId)%qcached ) then
      eval_obs = list_cache(obsId)%value
      return
    end if
    !> actually compute the observable
    select case (obsId)
      ! number of reconstructed jets (integer)
      case (id_njets)
        eval_obs = DBLE( kin(npar)%njets ) ! back-conversion to INT is exact
      case (id_npartons)
        eval_obs = DBLE( kin(npar)%nproto )  ! # of FS partons
      ! 1st lepton
      case (id_pt_l1)
        eval_obs = eval_pt_lep(npar,1)
      case (id_E_l1)
        eval_obs = eval_E_lep(npar,1)
      case (id_y_l1)
        eval_obs = eval_y_lep(npar,1)
      case (id_abs_y_l1)
        eval_obs = abs(eval_y_lep(npar,1))
      ! 2nd lepton
      case (id_pt_l2)
        eval_obs = eval_pt_lep(npar,2)
      case (id_E_l2)
        eval_obs = eval_E_lep(npar,2)
      case (id_y_l2)
        eval_obs = eval_y_lep(npar,2)
      case (id_abs_y_l2)
        eval_obs = abs(eval_y_lep(npar,2))
      ! 3rd lepton
      case (id_pt_l3)
        eval_obs = eval_pt_lep(npar,3)
      case (id_E_l3)
        eval_obs = eval_E_lep(npar,3)
      case (id_y_l3)
        eval_obs = eval_y_lep(npar,3)
      case (id_abs_y_l3)
        eval_obs = abs(eval_y_lep(npar,3))
      ! 4th lepton
      case (id_pt_l4)
        eval_obs = eval_pt_lep(npar,4)
      case (id_E_l4)
        eval_obs = eval_E_lep(npar,4)
      case (id_y_l4)
        eval_obs = eval_y_lep(npar,4)
      case (id_abs_y_l4)
        eval_obs = abs(eval_y_lep(npar,4))
      !>----- V --> 2 l decay (or H->gg)
      case (id_idx_2l_1st, id_idx_2l_2nd)
        call set_idx_2l(npar)
        eval_obs = list_cache(obsId)%value
        return
      ! leading gamma / lepton in Z
      case (id_pt_2l_1st)
        eval_obs = eval_pt_2l_nth(npar,1)
      case (id_y_2l_1st)
        eval_obs = eval_y_2l_nth(npar,1)
      case (id_abs_y_2l_1st)
        eval_obs = abs(eval_y_2l_nth(npar,1))
      ! sub-leading gamma / lepton in Z
      case (id_pt_2l_2nd)
        eval_obs = eval_pt_2l_nth(npar,2)
      case (id_y_2l_2nd)
        eval_obs = eval_y_2l_nth(npar,2)
      case (id_abs_y_2l_2nd)
        eval_obs = abs(eval_y_2l_nth(npar,2))
      ! gamma-gamma/lepton-lepton separation
      case (id_deltaphi_l1l2)
        eval_obs = eval_deltaphi_l1l2(npar)
      case (id_deltay_l1l2)
        eval_obs = eval_deltay_l1l2(npar)
      case (id_abs_deltay_l1l2)
        eval_obs = abs(eval_deltay_l1l2(npar))
      case (id_abscosthetastar_eta)
        eval_obs = eval_abscosthetastar_eta(npar)
      case (id_ptt_l1l2)
        eval_obs = eval_ptt_l1l2(npar)
      case (id_absptt_l1l2)
        eval_obs = eval_absptt_l1l2(npar)
      case (id_absat_l1l2)
        eval_obs = eval_absat_l1l2(npar)
      case (id_deltaR_l1l2)
        eval_obs = eval_deltaR_l1l2(npar)
      case (id_pt_l1l2)
        eval_obs = eval_pt_l1l2(npar)
      case (id_ptavg_l1l2)
        eval_obs = eval_ptavg_l1l2(npar)
      case (id_ptavg_geom_l1l2)
        eval_obs = eval_ptavg_geom_l1l2(npar)
      ! boson - leading jet
      case (id_deltaphi_Vj1)
        eval_obs = eval_deltaphi_Vj1(npar)
      case (id_deltaphi_Vj12)
        eval_obs = eval_deltaphi_Vj12(npar)
      case (id_deltay_Vj1)
        eval_obs = eval_deltay_Vj1(npar)
      case (id_deltaR_Vj1)
        eval_obs = eval_dR_Vj1(npar)
      case (id_deltaR_Vj2)
        eval_obs = eval_dR_Vj2(npar)
      case (id_ydiff_Vj1)
        eval_obs = eval_ydiff_Vj1(npar)
      case (id_ysum_Vj1)
        eval_obs = eval_ysum_Vj1(npar)
      !>----- H -> Z/gamma* + gamma --> 2l + gamma decay
      case ( id_idx_2l1p_1stl, id_idx_2l1p_2ndl )
        call set_idx_2l1p(npar)
        eval_obs = list_cache(obsId)%value
        return
      ! gauge boson = l1+l2+p3
      case (id_pt_V2l1p)
        eval_obs = eval_pt_V2l1p(npar)
      case (id_pt_2l1p_V)
        eval_obs = eval_pt_2l1p_V(npar)
      case (id_y_V2l1p)
        eval_obs = eval_y_V2l1p(npar)
      case (id_abs_y_V2l1p)
        eval_obs = abs(eval_y_V2l1p(npar))
      case (id_eta_V2l1p)
        eval_obs = eval_eta_V2l1p(npar)
      case (id_abs_eta_V2l1p)
        eval_obs = abs(eval_eta_V2l1p(npar))
      ! leading lepton
      case (id_pt_2l1p_1stl)
        eval_obs = eval_pt_2l1p_nthl(npar,1)
      case (id_y_2l1p_1stl)
        eval_obs = eval_y_2l1p_nthl(npar,1)
      case (id_abs_y_2l1p_1stl)
        eval_obs = abs(eval_y_2l1p_nthl(npar,1))
      ! sub-leading lepton
      case (id_pt_2l1p_2ndl)
        eval_obs = eval_pt_2l1p_nthl(npar,2)
      case (id_y_2l1p_2ndl)
        eval_obs = eval_y_2l1p_nthl(npar,2)
      case (id_abs_y_2l1p_2ndl)
        eval_obs = abs(eval_y_2l1p_nthl(npar,2))
      !>----- H -> ZZ --> 4 l decay
      case ( id_idx_4l_1st, id_idx_4l_2nd,  &
           & id_idx_4l_3rd, id_idx_4l_4th )
        call set_idx_4l(npar)
        eval_obs = list_cache(obsId)%value
        return
      ! leading lepton
      case (id_pt_4l_1st)
        eval_obs = eval_pt_4l_nth(npar,1)
      case (id_y_4l_1st)
        eval_obs = eval_y_4l_nth(npar,1)
      case (id_abs_y_4l_1st)
        eval_obs = abs(eval_y_4l_nth(npar,1))
      case (id_dR_j1_4l_1st)
        eval_obs = eval_dR_j1_4l_nth(npar,1)
      ! sub-leading lepton
      case (id_pt_4l_2nd)
        eval_obs = eval_pt_4l_nth(npar,2)
      case (id_y_4l_2nd)
        eval_obs = eval_y_4l_nth(npar,2)
      case (id_abs_y_4l_2nd)
        eval_obs = abs(eval_y_4l_nth(npar,2))
      case (id_dR_j1_4l_2nd)
        eval_obs = eval_dR_j1_4l_nth(npar,2)
      ! third-leading lepton
      case (id_pt_4l_3rd)
        eval_obs = eval_pt_4l_nth(npar,3)
      case (id_y_4l_3rd)
        eval_obs = eval_y_4l_nth(npar,3)
      case (id_abs_y_4l_3rd)
        eval_obs = abs(eval_y_4l_nth(npar,3))
      case (id_dR_j1_4l_3rd)
        eval_obs = eval_dR_j1_4l_nth(npar,3)
      ! least-leading lepton
      case (id_pt_4l_4th)
        eval_obs = eval_pt_4l_nth(npar,4)
      case (id_y_4l_4th)
        eval_obs = eval_y_4l_nth(npar,4)
      case (id_abs_y_4l_4th)
        eval_obs = abs(eval_y_4l_nth(npar,4))
      case (id_dR_j1_4l_4th)
        eval_obs = eval_dR_j1_4l_nth(npar,4)
      ! gauge boson = l1+l2
      case (id_pt_V)
        eval_obs = eval_pt_V(npar)
      case (id_minv_V)
        eval_obs = eval_minv_V(npar)
      case (id_y_V)
        eval_obs = eval_y_V(npar)
      case (id_abs_y_V)
        eval_obs = abs(eval_y_V(npar))
      case (id_eta_V)
        eval_obs = eval_eta_V(npar)
      case (id_abs_eta_V)
        eval_obs = abs(eval_eta_V(npar))
      case (id_mt_V)
        eval_obs = eval_mt_V(npar)
      case (id_et_V)
        eval_obs = eval_et_V(npar)
      case (id_xF_V)
        eval_obs = eval_xF_V(npar)
      case (id_E_V)
        eval_obs = eval_E_V(npar)
      case (id_ptsq_V)
        eval_obs = eval_ptsq_V(npar)

      ! gauge boson = l3+l4
      case (id_pt_V2)
        eval_obs = eval_pt_V2(npar)
      case (id_minv_V2)
        eval_obs = eval_minv_V2(npar)
      case (id_y_V2)
        eval_obs = eval_y_V2(npar)
      case (id_abs_y_V2)
        eval_obs = abs(eval_y_V2(npar))
      case (id_eta_V2)
        eval_obs = eval_eta_V2(npar)
      case (id_abs_eta_V2)
        eval_obs = abs(eval_eta_V2(npar))
      case (id_mt_V2)
        eval_obs = eval_mt_V2(npar)
      case (id_et_V2)
        eval_obs = eval_et_V2(npar)
      ! gauge boson = l1+l2+l3+l4
      case (id_pt_V4l)
        eval_obs = eval_pt_V4l(npar)
      case (id_minv_V4l)
        eval_obs = eval_minv_V4l(npar)
      case (id_minv_V23)
        eval_obs = eval_minv_V23(npar)
      case (id_minv_V14)
        eval_obs = eval_minv_V14(npar)
      case (id_y_V4l)
        eval_obs = eval_y_V4l(npar)
      case (id_abs_y_V4l)
        eval_obs = abs(eval_y_V4l(npar))
      case (id_eta_V4l)
        eval_obs = eval_eta_V4l(npar)
      case (id_abs_eta_V4l)
        eval_obs = abs(eval_eta_V4l(npar))
      case (id_minv_mZ1)
        eval_obs = eval_minv_mZ1(npar)
      case (id_minvSFOS_vs_mZ)
        eval_obs = eval_minvSFOS_vs_mZ(npar)
      case (id_minv_mZ2)
        eval_obs = eval_minv_mZ2(npar)
      case ( id_minv_mZSFOS1st, id_minv_mZSFOS2nd,  &
           & id_minv_mZSFOS3rd, id_minv_mZSFOS4th,  &
           & id_minv_mZ2SFOS )
        call set_minv_mZSFOS(npar)
        eval_obs = list_cache(obsId)%value
        return
      case (id_et_3l)
        eval_obs = eval_et_3l(npar)
      case (id_et_4l)
        eval_obs = eval_et_4l(npar)
      ! thrust dependend variables
      case ( id_epem_T, id_epem_1mT, id_epem_cosT,  &
           & id_epem_WJB, id_epem_TJB, id_epem_HJM, id_epem_SHM, &
           & id_epem_angP)
         call set_Taxis(npar)
         eval_obs = list_cache(obsId)%value
         return
      !> Theta depende
      case (id_epem_costh_ej1)
         eval_obs = eval_epem_costh_ej1(npar)
      case (id_epem_costh_en3j)
         eval_obs = eval_epem_costh_en3j(npar)
      case (id_epem_chi)
         eval_obs = eval_epem_chi(npar)
      case (id_epem_C)
         eval_obs = eval_epem_C(npar)
      case (id_epem_D)
         eval_obs = eval_epem_D(npar)

      ! JADE/Durham ycut transitions
      case (id_y45, id_y34, id_y23, id_y12, id_y01)
        call set_jet_ytrans(npar)
        eval_obs = list_cache(obsId)%value
        return

      ! PDF momentum fractions
      case (id_x1_pdf, id_x2_pdf)
        call set_x_pdf(npar)
        eval_obs = list_cache(obsId)%value
        return

      ! Collins-Soper frame (angles wrt l1 = lm)
      case(id_cos_theta_CS, id_theta_CS, id_phi_CS)
        call set_Collins_Soper(npar)
        eval_obs = list_cache(obsId)%value
        return

      ! Helicity frame (angles wrt l1 = lm)
      case(id_cos_theta_HF, id_theta_HF, id_phi_HF)
        call set_Helicity_Frame_lm(npar)
        eval_obs = list_cache(obsId)%value
        return

      ! Helicity frame (angles wrt l2 = lp)
      case(id_cos_theta_HF_lp, id_theta_HF_lp, id_phi_HF_lp)
        call set_Helicity_Frame_lp(npar)
        eval_obs = list_cache(obsId)%value
        return

     ! Lepton projection variables
      case(id_lp_l1)
        eval_obs = eval_lp_l1(npar)
        return

     case(id_lp_l2)
        eval_obs = eval_lp_l2(npar)
        return

     case(id_cos_theta_CS_0PT)
        eval_obs = eval_cos_theta_CS_0PT(npar)
        return

      ! projectors for the angular coefficients A_i [1606.00689]
      case ( id_proj_A0, id_proj_A1, id_proj_A2,  &
           & id_proj_A3, id_proj_A4, id_proj_A5,  &
           & id_proj_A6, id_proj_A7, id_proj_A0mA2, id_proj_A0mA2alt)
        call set_proj_Ai(npar)
        eval_obs = list_cache(obsId)%value
        return

      ! projectors for the angular coefficients A_i in the helicity frame [1606.00689]
      case ( id_proj_A0_HF, id_proj_A1_HF, id_proj_A2_HF,  &
           & id_proj_A3_HF, id_proj_A4_HF, id_proj_A5_HF,  &
           & id_proj_A6_HF, id_proj_A7_HF, id_proj_A0mA2_HF, &
           & id_proj_f0, id_proj_f1, id_proj_f2, id_cos_theta_2D)
        call set_proj_Ai_HF(npar)
        eval_obs = list_cache(obsId)%value
        return

        ! VJ... observables
      case(id_deltaphi_l1j1)
        eval_obs = eval_deltaphi_lepton_jet(npar, 1, 1)
      case(id_deltaphi_l1j2)
        eval_obs = eval_deltaphi_lepton_jet(npar, 1, 2)
      case(id_deltaphi_l1j3)
        eval_obs = eval_deltaphi_lepton_jet(npar, 1, 3)
      case(id_deltaphi_l2j1)
        eval_obs = eval_deltaphi_lepton_jet(npar, 2, 1)
      case(id_deltaphi_l2j2)
        eval_obs = eval_deltaphi_lepton_jet(npar, 2, 2)
      case(id_deltaphi_l2j3)
        eval_obs = eval_deltaphi_lepton_jet(npar, 2, 3)

      case (id_pt_Vj)
        eval_obs = eval_pt_Vj(npar)
      case (id_ptavg_Vj)
        eval_obs = eval_ptavg_Vj(npar)
      case (id_minv_Vj)
        eval_obs = eval_minv_Vj(npar)
      case (id_ystar_Vj)
        eval_obs = eval_ystar_Vj(npar)
      case (id_yboost_Vj)
        eval_obs = eval_yboost_Vj(npar)

      case (id_ptrat_Vclj)
        eval_obs = eval_ptrat_Vclj(npar)

      case (id_pt_Vjj)
        eval_obs = eval_pt_Vjj(npar)

      case (id_pt_jl1)
         eval_obs = eval_pt_jl1(npar)
      case (id_pt_jl2)
         eval_obs = eval_pt_jl2(npar)
      case (id_ht_jl1)
         eval_obs = eval_ht_jl1(npar)
      case (id_ht_jl2)
         eval_obs = eval_ht_jl2(npar)
      ! 1st jet (leading)
      case (id_pt_j1)
        eval_obs = eval_pt_jet(npar,1)
      case (id_e_j1)
        eval_obs = eval_e_jet(npar,1)
      case (id_y_j1)
        eval_obs = eval_y_jet(npar,1)
      case (id_abs_y_j1)
        eval_obs = abs(eval_y_jet(npar,1))
      case (id_eta_j1)
        eval_obs = eval_eta_jet(npar,1)
      case (id_abs_eta_j1)
        eval_obs = abs(eval_eta_jet(npar,1))
      ! 2nd jet (sub-leading)
      case (id_pt_j2)
        eval_obs = eval_pt_jet(npar,2)
      case (id_e_j2)
        eval_obs = eval_e_jet(npar,2)
      case (id_y_j2)
        eval_obs = eval_y_jet(npar,2)
      case (id_abs_y_j2)
        eval_obs = abs(eval_y_jet(npar,2))
      case (id_eta_j2)
        eval_obs = eval_eta_jet(npar,2)
      case (id_abs_eta_j2)
        eval_obs = abs(eval_eta_jet(npar,2))
      ! 3rd jet
      case (id_pt_j3)
        eval_obs = eval_pt_jet(npar,3)
      case (id_e_j3)
        eval_obs = eval_e_jet(npar,3)
      case (id_y_j3)
        eval_obs = eval_y_jet(npar,3)
      case (id_abs_y_j3)
        eval_obs = abs(eval_y_jet(npar,3))
      case (id_eta_j3)
        eval_obs = eval_eta_jet(npar,3)
      case (id_abs_eta_j3)
        eval_obs = abs(eval_eta_jet(npar,3))
      ! 4th jet
      case (id_pt_j4)
        eval_obs = eval_pt_jet(npar,4)
      case (id_e_j4)
        eval_obs = eval_e_jet(npar,4)
      case (id_y_j4)
        eval_obs = eval_y_jet(npar,4)
      case (id_abs_y_j4)
        eval_obs = abs(eval_y_jet(npar,4))
      case (id_eta_j4)
        eval_obs = eval_eta_jet(npar,4)
      case (id_abs_eta_j4)
        eval_obs = abs(eval_eta_jet(npar,4))
      ! 5th jet
      case (id_pt_j5)
        eval_obs = eval_pt_jet(npar,5)
      case (id_e_j5)
        eval_obs = eval_e_jet(npar,5)
      case (id_y_j5)
        eval_obs = eval_y_jet(npar,5)
      case (id_abs_y_j5)
        eval_obs = abs(eval_y_jet(npar,5))
      case (id_eta_j5)
        eval_obs = eval_eta_jet(npar,5)
      case (id_abs_eta_j5)
        eval_obs = abs(eval_eta_jet(npar,5))
      !
      case (id_sum_pt_jets)
        eval_obs = eval_sum_pt_jets(npar)
      ! di-jet invariant mass (j1+j2)
      case (id_minv_j12)
        eval_obs = eval_minv_j12(npar)
      ! di-jet invariant mass (j4+j5)
      case (id_minv_j45)
        eval_obs = eval_minv_j45(npar)
      ! more di-jet observables
      case(id_deltapt_j12)
        eval_obs = eval_deltapt_j12(npar)
      case(id_pt_j12)
        eval_obs = eval_pt_j12(npar)
      case(id_dR_j12)
        eval_obs = eval_dR_j12(npar)
      case(id_deltaeta_j12)
        eval_obs = eval_deltaeta_j12(npar)
      case(id_avgeta_j12)
        eval_obs = eval_avgeta_j12(npar)
      case(id_avgeta_j123)
        eval_obs = eval_avgeta_j123(npar)
      case(id_deltay_j12)
        eval_obs = eval_deltay_j12(npar)
      case(id_deltay_j13)
        eval_obs = eval_deltay_j13(npar)
      case(id_deltay_j23)
        eval_obs = eval_deltay_j23(npar)
      case(id_deltaphi_j12)
        eval_obs = eval_deltaphi_j12(npar)

      case ( id_deltaeta_jfb, id_deltay_jfb, id_deltaphi_jfb )
        call set_jet_fb(npar)
        eval_obs = list_cache(obsId)%value
        return


      case(id_chi_j12)
        eval_obs = eval_chi_j12(npar)
      case(id_ystar_j12)
        eval_obs = eval_ystar_j12(npar)
      case(id_yboost_j12)
        eval_obs = eval_yboost_j12(npar)
      case(id_max_abs_y_j12)
        eval_obs = eval_max_abs_y_j12(npar)
      case (id_pt_j1expYstar)
        eval_obs = eval_pt_j1expYstar(npar)

      case(id_ystar_j123)
        eval_obs = eval_ystar_j123(npar)
      case(id_ymax_j123)
        eval_obs = eval_ymax_j123(npar)
      case(id_abs_ymax_j123)
        eval_obs = abs(eval_ymax_j123(npar))
      case(id_deltaphi_j13)
        eval_obs = eval_deltaphi_j13(npar)
      case(id_deltaphi_j23)
        eval_obs = eval_deltaphi_j23(npar)

      ! jettiness
      case (id_jettiness_tau0)
        call set_jettiness(npar, 0)
        eval_obs = list_cache(obsId)%value
        return
      case (id_jettiness_tau1)
        call set_jettiness(npar, 1)
        eval_obs = list_cache(obsId)%value
        return
      case (id_jettiness_tau2)
        call set_jettiness(npar, 2)
        eval_obs = list_cache(obsId)%value
        return
      case (id_jettiness_tau3)
        call set_jettiness(npar, 3)
        eval_obs = list_cache(obsId)%value
        return

      ! tau-jet observables (used in H+J)
      case (id_tau_j1)
        eval_obs = eval_tau_j1(npar)
      case (id_sum_tau_jets)
        eval_obs = eval_sum_tau_jets(npar)
      case (id_max_tau_jet)
        eval_obs = eval_max_tau_jet(npar)

      ! tri-jet invariant mass (j1+j2+j3)
      case (id_minv_j123)
        eval_obs = eval_minv_j123(npar)
      ! avergae of pt's
      case (id_ptavg_j12)
        eval_obs = eval_ptavg_j12(npar)
      case (id_ptavg_j123)
        eval_obs = eval_ptavg_j123(npar)
      case (id_ptavg_jall)
        eval_obs = eval_ptavg_jall(npar)
      case (id_ptavg_geom_j12)
        eval_obs = eval_ptavg_geom_j12(npar)
      case (id_ptavg_geom_jall)
        eval_obs = eval_ptavg_geom_jall(npar)
      ! avergae of et's
      case (id_etavg_j12)
        eval_obs = eval_etavg_j12(npar)
      case (id_etavg_j123)
        eval_obs = eval_etavg_j123(npar)
      case (id_etavg_jall)
        eval_obs = eval_etavg_jall(npar)
      case (id_etavg_geom_jall)
        eval_obs = eval_etavg_geom_jall(npar)
      case (id_et2_j12)
        eval_obs = eval_et2_j12(npar)

      !> "perfect" jet observables
      case ( id_pt_j1_nocut, id_pt_j2_nocut, id_ht_jall_nocut,  &
           & id_ptavg_j12_nocut, id_ptavg_jall_nocut,  &
           & id_ptavg_geom_j12_nocut, id_ptavg_geom_jall_nocut)
        call set_jets_nocut(npar)
        eval_obs = list_cache(obsId)%value
        return

      !> jet observables using R=1
      case ( id_pt_j1_R1, id_pt_j2_R1, id_ht_jall_R1,  &
           & id_ptavg_j12_R1, id_ptavg_jall_R1,  &
           & id_ptavg_geom_j12_R1, id_ptavg_geom_jall_R1)
        call set_jets_R1(npar)
        eval_obs = list_cache(obsId)%value
        return

      !> photon observables
      case (id_nphotons)
        eval_obs = DBLE( kin(npar)%nphotons )
      ! 1st photon (leading)
      case (id_pt_gam1)
        eval_obs = eval_pt_gam(npar, 1)
      case (id_e_gam1)
        eval_obs = eval_e_gam(npar, 1)
      case (id_y_gam1)
        eval_obs = eval_y_gam(npar, 1)
      case (id_abs_y_gam1)
        eval_obs = abs( eval_y_gam(npar, 1) )
      case (id_sqrt_pt_gam1)
        eval_obs = sqrt( abs( eval_pt_gam(npar, 1) ) )
      ! 2nd photon (sub-leading)
      case (id_pt_gam2)
        eval_obs = eval_pt_gam(npar, 2)
      case (id_e_gam2)
        eval_obs = eval_e_gam(npar, 2)
      case (id_y_gam2)
        eval_obs = eval_y_gam(npar, 2)
      case (id_abs_y_gam2)
        eval_obs = abs( eval_y_gam(npar, 2) )
      ! 3nd photon (sub-sub-leading)
      case (id_pt_gam3)
        eval_obs = eval_pt_gam(npar, 3)
      case (id_e_gam3)
        eval_obs = eval_e_gam(npar, 3)
      case (id_y_gam3)
        eval_obs = eval_y_gam(npar, 3)
      case (id_abs_y_gam3)
        eval_obs = abs( eval_y_gam(npar, 2) )
      ! di-photon invariant mass (j1+j2)
      case (id_minv_gam12)
        eval_obs = eval_minv_gam12(npar)
      case (id_pt_gam12)
        eval_obs = eval_pt_gam12(npar)
      case (id_ptavg_gam12)
        eval_obs = eval_ptavg_gam12(npar)
      case (id_ptavg_geom_gam12)
        eval_obs = eval_ptavg_geom_gam12(npar)
      case (id_y_gam12)
        eval_obs = eval_y_gam12(npar)
      case (id_abs_y_gam12)
        eval_obs = abs( eval_y_gam12(npar) )
      case (id_minv_pt_gam12)
        eval_obs = eval_minv_pt_gam12(npar)
      case (id_phi_star_gam12)
        eval_obs = eval_phi_star_gam12(npar)
      case (id_deltaphi_gam12)
        eval_obs = eval_deltaphi_gam12(npar)
      case (id_pi_deltaphi_gam12)
        eval_obs = pi - eval_deltaphi_gam12(npar)
      case (id_deltay_gam12)
        eval_obs = eval_deltay_gam12(npar)
      case (id_abs_deltay_gam12)
        eval_obs = eval_abs_deltay_gam12(npar)
      case (id_deltaR_gam12)
        eval_obs = eval_deltaR_gam12(npar)
      case (id_costhst_gam12)
        eval_obs = eval_costhst_gam12(npar)
      case (id_abscosthst_gam12)
        eval_obs = eval_abscosthst_gam12(npar)
      case (id_abscosthstCS_gam12)
        eval_obs = eval_abscosthstCS_gam12(npar)
      case (id_ptt_gam12)
        eval_obs = eval_ptt_gam12(npar)
      case (id_absptt_gam12)
        eval_obs = eval_absptt_gam12(npar)
      case (id_absat_gam12)
        eval_obs = eval_absat_gam12(npar)
      ! photons & jets
      case (id_deltaphi_gam1j1)
        eval_obs = eval_deltaphi_gam1j1(npar)
      case (id_minv_gam1j1)
        eval_obs = eval_minv_gam1j1(npar)
      case (id_costhstar_gam1j1)
        eval_obs = eval_costhstar_gam1j1(npar)
      case (id_abs_costhstar_gam1j1)
        eval_obs = abs( eval_costhstar_gam1j1(npar) )
      case (id_yPlus_gam1j1)
        eval_obs = eval_yPlus_gam1j1(npar)
      case (id_abs_yPlus_gam1j1)
        eval_obs = abs( eval_yPlus_gam1j1(npar) )
      case (id_yMinus_gam1j1)
        eval_obs = eval_yMinus_gam1j1(npar)
      case (id_abs_yMinus_gam1j1)
        eval_obs = abs( eval_yMinus_gam1j1(npar) )
      case (id_min_dR_gamj)
         eval_obs = eval_min_dR_gamj(npar)
      case (id_min_dR_exp_gam1j1)
        eval_obs = eval_min_dR_exp_gam1j1(npar)
      case (id_htpart_photon)
        eval_obs = eval_htpart_photon(npar)
      case (id_imbalance_pt_gam1j1)
        eval_obs = eval_imbalance_pt_gam1j1(npar)

      ! DIS observables
      case (id_DIS_Lgxi2)
         eval_obs = eval_dis_Lgxi2(npar)
      case (id_DIS_visbyW)
         eval_obs = eval_dis_visbyW(npar)
      case (id_DIS_etas)
         eval_obs = eval_dis_etas(npar)
      case (id_DIS_xi2)
         eval_obs = eval_dis_xi2(npar)
      case (id_DIS_Thrust)
         eval_obs = eval_dis_thrust(npar)
      !> Thrust axis dependent variables
      case (id_DIS_Thrust_c, id_DIS_JB_c)
         call set_DIS_Taxis(npar)
         eval_obs = list_cache(obsID)%value
         return
      case (id_DIS_JB)
         eval_obs = eval_dis_JB(npar)
      case (id_DIS_JM2)
         eval_obs = eval_dis_JM2(npar)
      case (id_DIS_C)
         eval_obs = eval_dis_C(npar)
      case (id_dis_hera_xgamma)
         eval_obs = eval_dis_hera_xgamma(npar)
      case (id_gammap_eta_j1)
         eval_obs = eval_gammap_eta_j1()
      case (id_gammap_eta_j2)
         eval_obs = eval_gammap_eta_j2()
      case (id_DIS_delta_phis)
         eval_obs = eval_dis_delta_phis()
      case (id_DIS_hera_etaj1)
         eval_obs=eval_dis_hera_etaj1(npar)
      case (id_DIS_hera_etaj2)
         eval_obs=eval_dis_hera_etaj2(npar)
      case (id_DIS_hera_etaj3)
         eval_obs=eval_dis_hera_etaj3(npar)
      case (id_DIS_hera_etaj4)
         eval_obs=eval_dis_hera_etaj4(npar)
      case (id_DIS_hera_etj1)
         eval_obs=eval_dis_hera_etj1(npar)
      case (id_DIS_hera_etj2)
         eval_obs=eval_dis_hera_etj2(npar)
      case (id_DIS_hera_etj3)
         eval_obs=eval_dis_hera_etj3(npar)
      case (id_DIS_hera_etj4)
         eval_obs=eval_dis_hera_etj4(npar)
      case (id_DIS_hera_et2j1)
         eval_obs=eval_dis_hera_et2j1(npar)
      case (id_DIS_hera_et2j2)
         eval_obs=eval_dis_hera_et2j2(npar)
      case (id_DIS_hera_et2j3)
         eval_obs=eval_dis_hera_et2j3(npar)
      case (id_DIS_hera_et2j4)
         eval_obs=eval_dis_hera_et2j4(npar)
      case (id_DIS_hera_et2byq2j1)
         eval_obs=eval_dis_hera_et2byq2j1(npar)
      case (id_DIS_hera_et2byq2j2)
         eval_obs=eval_dis_hera_et2byq2j2(npar)
      case (id_DIS_hera_et2byq2j3)
         eval_obs=eval_dis_hera_et2byq2j3(npar)
      case (id_DIS_hera_et2byq2j4)
         eval_obs=eval_dis_hera_et2byq2j4(npar)
      case (id_DIS_hera_eta_j1_0)
         eval_obs = eval_dis_hera_eta_j1_0()
      case (id_DIS_hera_eta_j2_0)
         eval_obs = eval_dis_hera_eta_j2_0()
      case (id_DIS_hera_deta1)
         eval_obs = eval_dis_hera_deta1(npar)
      case (id_DIS_hera_deta2)
         eval_obs = eval_dis_hera_deta2(npar)
      case(id_DIS_hera_FJ_reweight)
         eval_obs = eval_DIS_hera_FJ_reweight(npar)
      case (id_DIS_hera_deltaeta_j12)
         eval_obs = eval_dis_hera_deltaeta_j12()
      case (id_DIS_hera_etaavg_j12)
         eval_obs = eval_dis_hera_etaavg_j12()
      case (id_DIS_xi3)
         eval_obs = eval_dis_xi3(npar)
      case (id_DIS_dscl)
         eval_obs = eval_dis_dscl(npar)
      case (id_DIS_dscl3j)
         eval_obs = eval_dis_dscl3j(npar)
      case (id_DIS_dsclj1)
         eval_obs = eval_dis_dsclj1(npar)
      case (id_DIS_dsclj2)
         eval_obs = eval_dis_dsclj2(npar)
      case (id_DIS_dsclj3)
         eval_obs = eval_dis_dsclj3(npar)
      case (id_DIS_dsclj4)
         eval_obs = eval_dis_dsclj4(npar)
      case (id_DIS_dsclZEUS)
         eval_obs = eval_dis_dsclZEUS(npar)
      case (id_DIS_dsclj1l)
         eval_obs = eval_dis_dsclj1l(npar)
      case (id_DIS_dsclj2l)
         eval_obs = eval_dis_dsclj2l(npar)
      case (id_DIS_dsclj3l)
         eval_obs = eval_dis_dsclj3l(npar)
      case (id_DIS_dsclj4l)
         eval_obs = eval_dis_dsclj4l(npar)
      case (id_DIS_dsclZEUS2)
         eval_obs = eval_dis_dsclZEUS2(npar)
      case (id_DIS_ptl)
         eval_obs = eval_dis_ptl(npar)
      !> DISG
      case (id_DISG_xgamma)
         eval_obs = eval_disg_xgamma(npar)
      case (id_DISG_xproton)
         eval_obs = eval_disg_xproton(npar)
      case (id_DISG_cos)
         eval_obs = eval_disg_cos(npar)
      ! more
      case (id_ht_jets)
        eval_obs = eval_ht_jets(npar)
      case (id_ht_part)
        eval_obs = eval_ht_part(npar)
      case (id_yb_part)
        eval_obs = eval_yb_part(npar)
      case (id_ys_part)
        eval_obs = eval_ys_part(npar)
      case (id_ht_full)
        eval_obs = eval_ht_full(npar)
      case (id_min_dR_l1j)
        eval_obs = eval_min_dR_l1j(npar)
      case (id_min_dR_l2j)
        eval_obs = eval_min_dR_l2j(npar)
      case (id_min_dR_l3j)
        eval_obs = eval_min_dR_l3j(npar)
      case (id_min_dR_l4j)
        eval_obs = eval_min_dR_l4j(npar)
      case (id_min_dR_l1234j)
        eval_obs = eval_min_dR_l1234j(npar)
      case (id_min_dR_l12j)
        eval_obs = eval_min_dR_l12j(npar)
      case (id_min_dR_l34j)
        eval_obs = eval_min_dR_l34j(npar)
      case (id_min_dR_Vj)
        eval_obs = eval_min_dR_Vj(npar)
      case (id_dR_l12)
        eval_obs = eval_dR_l12(npar)
      case (id_dR_l34)
        eval_obs = eval_dR_l34(npar)
      case (id_dR_l12p3)
        eval_obs = eval_min_dR_l12p3(npar)
      case (id_min_dR_l_sf)
        eval_obs = eval_min_dR_l_sf(npar)
      case (id_min_dR_l_df)
        eval_obs = eval_min_dR_l_df(npar)
      case (id_phi_star_eta)
        eval_obs = eval_phi_star_eta(npar)
      case (id_ZJ_dscale1)
        eval_obs = eval_ZJ_dscale1(npar)
      case (id_ZJ_dscale2)
        eval_obs = eval_ZJ_dscale2(npar)
      case (id_ZJ_dscale3)
        eval_obs = eval_ZJ_dscale3(npar)
      case (id_ZJ_HT)
        eval_obs = eval_ZJ_HT(npar)
      case (id_ZJ_HTpT)
        eval_obs = eval_ZJ_HTpT(npar)
      case (id_ZJ_HTshape05)
        eval_obs = eval_ZJ_HT_shape(npar, 0.5d0)
      case (id_ZJ_HTshape20)
        eval_obs = eval_ZJ_HT_shape(npar, 2d0)
      case (id_H4lJ_dscale1)
        eval_obs = eval_H4lJ_dscale1(npar)
      case (id_H4lJ_dscale2)
        eval_obs = eval_H4lJ_dscale2(npar)
      ! photon decay angles in the Collins-Soper reference frame
      case (id_costhetastar)
        eval_obs = eval_costhetastar(npar)
      ! VFH
      case (id_VFH_deltay)
        eval_obs = eval_VFH_deltay(npar)
      case (id_VFH_y1xy2)
        eval_obs = eval_VFH_y1xy2(npar)
      case (id_VFH_dscale)
        eval_obs = eval_VFH_dscale(npar)
      case (id_VFH_z3)
        eval_obs = eval_VFH_z3(npar)
      !> SF VFH
      case(id_VFH_Q2_1)
         eval_obs = eval_VFH_Q2_1(npar)
      case(id_VFH_Q2_2)
         eval_obs = eval_VFH_Q2_2(npar)
      case(id_VFH_Q1P1)
         eval_obs = eval_VFH_Q1P1(npar)
      case(id_VFH_Q1P2)
         eval_obs = eval_VFH_Q1P2(npar)
      case(id_VFH_Q2P1)
         eval_obs = eval_VFH_Q2P1(npar)
      case(id_VFH_Q2P2)
         eval_obs = eval_VFH_Q2P2(npar)
      case(id_VFH_P1P2)
         eval_obs = eval_VFH_P1P2(npar)
      case(id_VFH_Q1Q2)
         eval_obs = eval_VFH_Q1Q2(npar)
      ! Spikes
      case (id_s13)
        eval_obs = eval_sij(npar, 1, 3)
      case (id_s14)
        eval_obs = eval_sij(npar, 1, 4)
      case (id_s15)
        eval_obs = eval_sij(npar, 1, 5)
      case (id_s16)
        eval_obs = eval_sij(npar, 1, 6)
      case (id_s17)
        eval_obs = eval_sij(npar, 1, 7)
      case (id_s18)
        eval_obs = eval_sij(npar, 1, 8)
      case (id_s23)
        eval_obs = eval_sij(npar, 2, 3)
      case (id_s24)
        eval_obs = eval_sij(npar, 2, 4)
      case (id_s25)
        eval_obs = eval_sij(npar, 2, 5)
      case (id_s26)
        eval_obs = eval_sij(npar, 2, 6)
      case (id_s27)
        eval_obs = eval_sij(npar, 2, 7)
      case (id_s28)
        eval_obs = eval_sij(npar, 2, 8)
      case (id_s34)
        eval_obs = eval_sij(npar, 3, 4)
      case (id_s35)
        eval_obs = eval_sij(npar, 3, 5)
      case (id_s36)
        eval_obs = eval_sij(npar, 3, 6)
      case (id_s37)
        eval_obs = eval_sij(npar, 3, 7)
      case (id_s38)
        eval_obs = eval_sij(npar, 3, 8)
      case (id_s45)
        eval_obs = eval_sij(npar, 4, 5)
      case (id_s46)
        eval_obs = eval_sij(npar, 4, 6)
      case (id_s47)
        eval_obs = eval_sij(npar, 4, 7)
      case (id_s48)
        eval_obs = eval_sij(npar, 4, 8)
      case (id_s56)
        eval_obs = eval_sij(npar, 5, 6)
      case (id_s57)
        eval_obs = eval_sij(npar, 5, 7)
      case (id_s58)
        eval_obs = eval_sij(npar, 5, 8)
      case (id_s67)
        eval_obs = eval_sij(npar, 6, 7)
      case (id_s68)
        eval_obs = eval_sij(npar, 6, 8)
      case (id_s78)
        eval_obs = eval_sij(npar, 7, 8)

      !> TEEC
      case (id_TEEC_phi, id_TEEC_tau, id_TEEC_cos_phi)
        call set_TEEC(npar)
        eval_obs = list_cache(obsId)%value
        return
      case (id_TEEC_rwgt)
        eval_obs = eval_TEEC_rwgt(npar)

      ! flavour-tagging
      case (id_flav_njets)
        eval_obs = dble( kin(npar)%flav_njets )
      case (id_flav_pt_j1)
        eval_obs = eval_flav_pt_ji(npar, 1)
      case (id_flav_pt_j2)
        eval_obs = eval_flav_pt_ji(npar, 2)
      case (id_flav_pt_j3)
        eval_obs = eval_flav_pt_ji(npar, 3)
      ! leading flavour jet observables
      ! eta jflav
      case (id_flav_eta_j1)
        eval_obs = eval_flav_eta_ji(npar, 1)
      case (id_flav_abs_eta_j1)
        eval_obs = abs(eval_flav_eta_ji(npar, 1))
      ! y jflav
      case (id_flav_y_j1)
        eval_obs = eval_flav_y_ji(npar, 1)
      case (id_flav_abs_y_j1)
        eval_obs = abs(eval_flav_y_ji(npar, 1))
      ! |dy(Z,jflav)|
      case (id_flav_deltay_Vj1)
        eval_obs = abs( eval_flav_deltay_Vji(npar, 1) )
      ! |dPhi(Z,jflav)|
      case (id_flav_deltaphi_Vj1)
        eval_obs = abs( eval_flav_deltaphi_Vji(npar, 1) )
      ! dR(Z,jflav)
      case (id_flav_deltaR_Vj1)
        eval_obs = eval_flav_deltaR_Vji(npar, 1)
      ! |yv+yjflav1|/2
      case (id_flav_yboost_Vj1)
         eval_obs = eval_flav_yboost_Vji(npar, 1)
      ! etV + ptj1_flav
      case (id_flav_VJ_dscale2)
         eval_obs = eval_flav_VJ_dscale2(npar)
      ! etV + flav_ptj1 (using MV parameter instead of mll)
      case (id_flav_VJ_dscale3)
         eval_obs = eval_flav_VJ_dscale3(npar)
      case (id_flav_abseta_l1j1)
         eval_obs = abs(eval_flav_eta_lep_jet(npar, 1, 1))
      case (id_flav_minv_l1j1)
         eval_obs = eval_flav_minv_lep_jet(npar, 1, 1)
      case (id_flav_deltaR_l1j1)
         eval_obs = abs(eval_flav_deltaR_lep_jet(npar, 1, 1))
      case (id_flav_deltaphi_l1j1)
         eval_obs = abs(eval_flav_deltaphi_lep_jet(npar, 1, 1))
      case (id_flav_pt_l1j1)
         eval_obs = eval_flav_pt_lep_jet(npar, 1, 1)
      case (id_flav_abseta_l2j1)
         eval_obs = abs(eval_flav_eta_lep_jet(npar, 2, 1))
      case (id_flav_minv_l2j1)
         eval_obs = eval_flav_minv_lep_jet(npar, 2, 1)
      case (id_flav_deltaR_l2j1)
         eval_obs = abs(eval_flav_deltaR_lep_jet(npar, 2, 1))
      case (id_flav_deltaphi_l2j1)
         eval_obs = abs(eval_flav_deltaphi_lep_jet(npar, 2, 1))
      case (id_flav_pt_l2j1)
         eval_obs = eval_flav_pt_lep_jet(npar, 2, 1)

      ! flavour-sensitive VH observables
      case (id_minv_bb)
        eval_obs = eval_flav_minv_jj(npar, emh)
      case (id_pt_bb)
        eval_obs = eval_flav_pt_jj(npar, emh)
      case (id_dR_bb)
        eval_obs = eval_flav_dR_jj(npar, emh)

      ! other VH observables
      case (id_pt_VH)
        eval_obs = eval_pt_VH(npar)
      case (id_minv_VH)
        eval_obs = eval_minv_VH(npar)
      ! epemZH observables
      case (id_pt_Z_epemZH)
        eval_obs = eval_pt_Z_epemZH(npar)
      case (id_minv_Z_epemZH)
        eval_obs = eval_minv_Z_epemZH(npar)
      case (id_y_l1_epemZH)
        eval_obs = eval_y_lep_epemZH(npar,1)
      case (id_abs_y_l1_epemZH)
        eval_obs = abs(eval_y_lep_epemZH(npar,1))
      case (id_y_l2_epemZH)
        eval_obs = eval_y_lep_epemZH(npar,2)
      case (id_abs_y_l2_epemZH)
        eval_obs = abs(eval_y_lep_epemZH(npar,2))
      case (id_costh_l12_epemZH)
        eval_obs = eval_costh_l12_epemZH(npar)
      case (id_min_costh_l1j_epemZH)
        eval_obs = eval_min_costh_lj_epemZH(npar, 1)
      case (id_min_costh_l2j_epemZH)
        eval_obs = eval_min_costh_lj_epemZH(npar, 2)
      case (id_minv_H_recoil_epemZH)
        eval_obs = eval_minv_H_recoil_epemZH(npar)
      case (id_e_j1_epemZH, id_e_j2_epemZH, id_minv_j12_epemZH, &
            id_minv_alljets_epemZH, id_costh_j12_epemZH, &
            id_dR_j12_epemZH, id_E_Higgs_epemZH)
        call set_jets_epemZH(npar)
        eval_obs = list_cache(obsId)%value
      ! escape
      case default
        eval_obs = 0d0
        print*, "eval_obs: unknown obsId or unset manual obs: ", obsId
        stop
    end select
    !> save into cache
    list_cache(obsId)%value   = eval_obs
    list_cache(obsId)%qcached = .true.
  end function eval_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> Wrapper function for jet observables.
  !> These are evaluated during the recombination algorithm in order to
  !> evaluate jet-veto conditions and cannot be used for histograms!
  !
  !> @param[in] obsIdj unique identifier for the jet observabes
  !> @param[in] npar kinematics specified by the number of particles
  !> @param[in] v four-vector of the jet
  !> @param[in] qflav is the jet flavoured or not?
  !-----------------------------------------------------------------------------
  pure double precision function eval_obsj(obsIdj, npar, v)
    integer, intent(in) :: obsIdj, npar
    double precision, intent(in), dimension(4) :: v
    integer :: i
    double precision :: dummy
    select case (obsIdj)
      !> jet properties
      case (idj_pt)
        eval_obsj = v1_pt(v)
      case (idj_y)
        eval_obsj = v1_y(v)
      case (idj_abs_y)
        eval_obsj = abs(v1_y(v))
      case (idj_eta)
        eval_obsj = v1_eta(v)
      case (idj_abs_eta)
        eval_obsj = abs(v1_eta(v))
      case (idj_et)
        eval_obsj = v1_et(v)
      !> properties dependent on npar kinematics
      case(idj_dR_l1)
        eval_obsj = v2_delta_R(kin(npar)%p(:,npar-1), v)
      case(idj_dR_l2)
        eval_obsj = v2_delta_R(kin(npar)%p(:,npar),   v)
      case(idj_dR_l3)
        eval_obsj = v2_delta_R(kin(npar)%p(:,npar-3), v)
      case(idj_dR_l4)
        eval_obsj = v2_delta_R(kin(npar)%p(:,npar-2), v)
      case(idj_min_dR_l12)
        eval_obsj = min( v2_delta_R(kin(npar)%p(:,npar-1), v),  &
                       & v2_delta_R(kin(npar)%p(:,npar),   v) )
      case(idj_min_dR_l34)
        eval_obsj = min( v2_delta_R(kin(npar)%p(:,npar-3), v),  &
                       & v2_delta_R(kin(npar)%p(:,npar-2), v) )
      case(idj_min_dR_l1234)
        eval_obsj = min( v2_delta_R(kin(npar)%p(:,npar-1), v),  &
                       & v2_delta_R(kin(npar)%p(:,npar),   v),  &
                       & v2_delta_R(kin(npar)%p(:,npar-3), v),  &
                       & v2_delta_R(kin(npar)%p(:,npar-2), v) )
      case(idj_dR_exp_l1)
        eval_obsj = v2_delta_R_exp(kin(npar)%p(:,npar-1), v)
      case(idj_dR_exp_l2)
        eval_obsj = v2_delta_R_exp(kin(npar)%p(:,npar),   v)
      case(idj_dR_exp_l3)
        eval_obsj = v2_delta_R_exp(kin(npar)%p(:,npar-3), v)
      case(idj_dR_exp_l4)
        eval_obsj = v2_delta_R_exp(kin(npar)%p(:,npar-2), v)
      case(idj_min_dR_exp_l12)
        eval_obsj = min( v2_delta_R_exp(kin(npar)%p(:,npar-1), v),  &
                       & v2_delta_R_exp(kin(npar)%p(:,npar),   v) )
      case(idj_min_dR_exp_l34)
        eval_obsj = min( v2_delta_R_exp(kin(npar)%p(:,npar-3), v),  &
                       & v2_delta_R_exp(kin(npar)%p(:,npar-2), v) )
      case(idj_min_dR_exp_l1234)
        eval_obsj = min( v2_delta_R_exp(kin(npar)%p(:,npar-1), v),  &
                       & v2_delta_R_exp(kin(npar)%p(:,npar),   v),  &
                       & v2_delta_R_exp(kin(npar)%p(:,npar-3), v),  &
                       & v2_delta_R_exp(kin(npar)%p(:,npar-2), v) )
      !> photon separation
      case(idj_min_dR_gam)
        eval_obsj = -1d0  ! some invalid state: assume there's at least one photon
        do i=1,kin(npar)%nphotons
          dummy = v2_delta_R( kin(npar)%pphotons(:,i) , v )
          if ( (eval_obsj<0d0) .or. (dummy<eval_obsj) ) eval_obsj = dummy
        end do
      case(idj_min_dR_exp_gam)
        eval_obsj = -1d0  ! some invalid state: assume there's at least one photon
        do i=1,kin(npar)%nphotons
          dummy = v2_delta_R_exp( kin(npar)%pphotons(:,i) , v )
          if ( (eval_obsj<0d0) .or. (dummy<eval_obsj) ) eval_obsj = dummy
        end do
      !> flavoured jet properties
      case (idfj_pt)
        eval_obsj = v1_pt(v)
      case (idfj_y)
        eval_obsj = v1_y(v)
      case (idfj_abs_y)
        eval_obsj = abs(v1_y(v))
      case (idfj_eta)
        eval_obsj = v1_eta(v)
      case (idfj_abs_eta)
        eval_obsj = abs(v1_eta(v))
      case (idfj_et)
        eval_obsj = v1_et(v)
      !> escape
      case default
        eval_obsj = 0d0
        ! stop "eval_obsj: unknown obsIdj"
      end select
  end function eval_obsj


  !-----------------------------------------------------------------------------
  !> @brief
  !> set the algorithm and cone size
  !
  !> @param[in] algorithm string identifying the algorithm
  !> @param[in] param parameter of the jet algorithm
  !>              * ycut for JADE/Durham
  !>              * R else
  !> @param[in] recomb string identifying the recombination scheme
  !-----------------------------------------------------------------------------
  subroutine init_jet(algorithm, param, recomb)
    use Flavour_mod, only : isActive_flav
    use StrHelper_mod
    use Process_mod
    character(len=*), intent(in) :: algorithm, recomb
    double precision, intent(in) :: param

    !> global setting for the algorithm
    select case (to_lower_str(algorithm))
      case ("none")
        jetalg = 0
        ip_jet = 0
      case ("antikt","akt")
        jetalg = 1
        ip_jet = -1
      case ("ca","cam")
        jetalg = 2
        ip_jet = 0
      case ("kt")
        jetalg = 3
        ip_jet = +1
      case ("jade")
        jetalg = 4
        ip_jet = 0
        jet_ycut = param
      case ("flavkt")
        jetalg = 5
      case ("durham")
        jetalg = 6
        ip_jet = 0
        jet_ycut = param
      case default
        print*, "unknown jet algorithm: ", algorithm
        stop
    end select

    inputRcone = param
    call setRcone_jet()

    !> recomb scheme
    select case (to_upper_str(recomb))
      case ("ET")
        qEtrecomb = .true.
      case ("V4")
        qEtrecomb = .false.
      case default
        print*, "unknown jet recomb: ", recomb
        stop
    end select

    !> compatibility checks
    if ( (beam1_proc==pid_ep.and.beam2_proc==pid_em) .and.  &
       & (jetalg/=4 .and. jetalg/=6) ) then
      print*, "init_jet: epem processes better use the JADE/Durham algorithm"
      stop
    end if

    !> register observables
    list_obsj(idj_pt)       = JetSelector_t(.true., "jets_pt")
    list_obsj(idj_y)        = JetSelector_t(.true., "jets_y")
    list_obsj(idj_abs_y)    = JetSelector_t(.true., "jets_abs_y")
    list_obsj(idj_eta)      = JetSelector_t(.true., "jets_eta")
    list_obsj(idj_abs_eta)  = JetSelector_t(.true., "jets_abs_eta")
    list_obsj(idj_et)       = JetSelector_t(.true., "jets_et")
    !> register flavoured jet observables
    list_obsj(idfj_pt)      = JetSelector_t(.true., "flav_jets_pt",      qflavobs=.true.)
    list_obsj(idfj_y)       = JetSelector_t(.true., "flav_jets_y",       qflavobs=.true.)
    list_obsj(idfj_abs_y)   = JetSelector_t(.true., "flav_jets_abs_y",   qflavobs=.true.)
    list_obsj(idfj_eta)     = JetSelector_t(.true., "flav_jets_eta",     qflavobs=.true.)
    list_obsj(idfj_abs_eta) = JetSelector_t(.true., "flav_jets_abs_eta", qflavobs=.true.)
    list_obsj(idfj_et)      = JetSelector_t(.true., "flav_jets_et",      qflavobs=.true.)

    !> process-specific jet-observables (default init is qactive=.false.)
    select case (name_proc)

      case ("Z","ZJ","ZJJ","ZJJJ")
        list_obsj(idj_min_dR_l12)     = JetSelector_t(.true., "jets_min_dr_lj")

      case ("WM","WMJ","WMJJ","WMJJJ")
        list_obsj(idj_dR_l1)          = JetSelector_t(.true., "jets_min_dr_lj")

      case ("WP","WPJ","WPJJ","WPJJJ")
        list_obsj(idj_dR_l2)          = JetSelector_t(.true., "jets_min_dr_lj")

      case ("HTO2PM","HTO2PJM","HTO2P","HTO2PJ","HTO2PJJ","HTO2PJJJ","HTO2PINC","HTO2PQT")
        list_obsj(idj_min_dR_l12)     = JetSelector_t(.true., "jets_min_dr_gj")

      case ("HTO2TAUM","HTO2TAUJM","HTO2TAU","HTO2TAUJ","HTO2TAUJJ","HTO2TAUJJJ")
        list_obsj(idj_min_dR_l12)     = JetSelector_t(.true., "jets_min_dr_tauj")

      case ("HTO4EM","HTO4EJM","HTO4E","HTO4EJ","HTO4EJJ","HTO4EJJJ","HTO4EINC","HTO4EQT")
        list_obsj(idj_min_dR_l1234)   = JetSelector_t(.true., "jets_min_dr_lj")

      case ("HTO2E2MUM","HTO2E2MUJM","HTO2E2MU","HTO2E2MUJ","HTO2E2MUJJ","HTO2E2MUJJJ","HTO2E2MUINC","HTO2E2MUQT")
        list_obsj(idj_min_dR_l12)     = JetSelector_t(.true., "jets_min_dr_muj")
        list_obsj(idj_min_dR_l34)     = JetSelector_t(.true., "jets_min_dr_ej")
        list_obsj(idj_min_dR_l1234)   = JetSelector_t(.true., "jets_min_dr_lj")

      case ("GJ","GJJ","GJJJ","G_EW","GG","GGJ","GGJFC","GGJJ","GG_EW","GGG")
        list_obsj(idj_min_dR_gam)     = JetSelector_t(.true., "jets_min_dr_gamj")
        list_obsj(idj_min_dR_exp_gam) = JetSelector_t(.true., "jets_min_dr_exp_gamj")
        list_obsj(idj_zgam)           = JetSelector_t(.true., "jets_zgam")

      case ("DIS","DISWM","DISWP")
        list_obsj(idj_hera_ptj)       = JetSelector_t(.true., "hera_jets_pt")
        list_obsj(idj_hera_yj)        = JetSelector_t(.true., "hera_jets_y")
        list_obsj(idj_hera_abs_yj)    = JetSelector_t(.true., "hera_jets_abs_y")
        list_obsj(idj_hera_etaj)      = JetSelector_t(.true., "hera_jets_eta")
        list_obsj(idj_hera_abs_etaj)  = JetSelector_t(.true., "hera_jets_abs_eta")
        list_obsj(idj_hera_etj)       = JetSelector_t(.true., "hera_jets_et")
        list_obsj(idj_hera_xjets)     = JetSelector_t(.true., "hera_xjets")
        list_obsj(idj_hera_H1xjets)   = JetSelector_t(.true., "hera_H1xjets")

      case ("1JET","2JET","1JETFC","2JETFC","3JET","4JET")
        list_obsj(idj_TEEC_y)         = JetSelector_t(.true., "teec_y")
        list_obsj(idj_TEEC_abs_y)     = JetSelector_t(.true., "teec_abs_y")

    end select

  end subroutine init_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> set the width for a particle
  !
  !> @param[in] name string identifying parameter
  !> @param[in] valueINT optional integer value of the parameter
  !> @param[in] valueDBLE optional double value of the parameter
  !> @param[in] valueBOOL optional bool value of the parameter
  !-----------------------------------------------------------------------------
  subroutine setParam_jet( name,  &
                         & valueINT,  &
                         & valueDBLE,  &
                         & valueBOOL )
    use StrHelper_mod, only : to_upper_str
    character(len=*), intent(in) :: name
    integer, intent(in), optional :: valueINT
    double precision, intent(in), optional :: valueDBLE
    logical, intent(in), optional :: valueBOOL

    select case(to_upper_str( trim(adjustl( name )) ))
      case('DYN_SOFT')
        if ( .not. present(valueDBLE) ) then
          stop "setParam_jet: setting dyn_soft requires valueDBLE!"
        end if
        if ( valueDBLE < 0d0 ) stop "setParam_jet: dyn_soft must be positive!"
        dyn_soft_jet = valueDBLE
        print*, "setParam_jet: ", name, " = ", valueDBLE
      case('ANTIKT_FLAV_DEBUG')
        if ( .not. present(valueBOOL) ) then
          stop "setParam_jet: setting antikt_flav_debug requires valueBOOL!"
        end if
        antikt_flav_debug = valueBOOL
        print*, "setParam_jet: ", name, " = ", valueBOOL
      case('FLAVKT_ALPHA')
        if ( .not. present(valueDBLE) ) then
          stop "setParam_jet: setting flavkt_alpha requires valueDBLE!"
        end if
        flavkt_alpha = valueDBLE
        print*, "setParam_jet: ", name, " = ", valueDBLE
      case('FLAVKT_INCLUDE_COLOURLESS')
        if ( .not. present(valueBOOL) ) then
          stop "setParam_jet: setting flavkt_include_colourless requires valueBOOL!"
        end if
        flavkt_include_colourless = valueBOOL
        print*, "setParam_jet: ", name, " = ", valueBOOL
      case('FLAVKT_ONLY_PROTO')
        if ( .not. present(valueBOOL) ) then
          stop "setParam_jet: setting flavkt_only_proto requires valueBOOL!"
        end if
        flavkt_only_proto = valueBOOL
        print*, "setParam_jet: ", name, " = ", valueBOOL
      case('FLAVKT_SUM_NONQCD')
        if ( .not. present(valueBOOL) ) then
          stop "setParam_jet: setting flavkt_sum_nonqcd requires valueBOOL!"
        end if
        flavkt_sum_nonqcd = valueBOOL
        print*, "setParam_jet: ", name, " = ", valueBOOL
      case default
        print*, "setParam_jet: no parameter by the name: ", name
        stop
    end select

  end subroutine setParam_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> get the algorithm id
  !-----------------------------------------------------------------------------
  integer function algo_jet()
    algo_jet = jetalg
  end function algo_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> set the cone size
  !
  !> @param[in] R optional argument for the R-parameter in the jet algorithm
  !-----------------------------------------------------------------------------
  subroutine setRcone_jet(R)
    double precision, optional, intent(in) :: R
    double precision :: Rcone_val
    if (present(R)) then
      !> used in multi-runs to set different thread-local values
      Rcone_val = R
    else
      !> default to using the input Rcone value
      Rcone_val = inputRcone
    end if
    Rcone   = Rcone_val
    RconeSq = Rcone_val**2
  end subroutine setRcone_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> get the algorithm cone size
  !-----------------------------------------------------------------------------
  double precision function getRcone_jet()
    getRcone_jet = Rcone
  end function getRcone_jet


  subroutine setSoftdrop_jet(R0, zcut, beta, ip)
    double precision, intent(in) :: R0, zcut, beta
    integer, intent(in) :: ip
    softdrop = .true.
  end subroutine setSoftdrop_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> set the selector for obsId: lower < obs < upper
  !> @note omit both `lower` and `upper` to disable the selector
  !
  !> @param[in] obsId unique identifyer of the jet observable
  !> @param[in] lower optional lower cut
  !> @param[in] upper optional upper cut
  !> @param[in] invert optional flag controlling whether we "accept" or "reject"
  !-----------------------------------------------------------------------------
  subroutine setSelector_jet(obsId, lower, upper, invert)
    use Flavour_mod, only: setActive_flav
    integer, intent(in) :: obsId
    double precision, optional, intent(in) :: lower, upper
    logical, optional, intent(in) :: invert

    if (.not.list_obsj(-obsId)%qactive) then
      print*, "setSelector_jet: inactive jet observable:", obsId
      stop
    end if

    if (present(lower)) list_obsj(-obsId)%lower = lower
    if (present(upper)) list_obsj(-obsId)%upper = upper
    list_obsj(-obsId)%qlower = present(lower)
    list_obsj(-obsId)%qupper = present(upper)
    if (present(invert)) then
      list_obsj(-obsId)%qinvert = invert
    end if ! default init is .false. (see above)

    !> turn on flavour-tagging if jet selector is flavour-sensitive
    if (list_obsj(-obsId)%qflavobs) call setActive_flav(.true.)

  end subroutine setSelector_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> test for an jet cut if the value passes the selector
  !
  !> @param[in] obsId integer identifyer for the extra jet observable
  !> @param[in] val value of the observable associated with `obsId`
  !-----------------------------------------------------------------------------
  function qpass_jet(obsId, val)
    logical :: qpass_jet
    integer, intent(in) :: obsId
    double precision, intent(in) :: val

    qpass_jet = .true.
    if (.not.list_obsj(obsId)%qactive) return
    if ( (.not.list_obsj(obsId)%qlower) .and.  &
       & (.not.list_obsj(obsId)%qupper) ) return  ! no cut registered

    if ( .not. list_obsj(obsId)%qinvert .and.  &
       & (  &
       &   (list_obsj(obsId)%qlower .and. val<list_obsj(obsId)%lower) .or.  &
       &   (list_obsj(obsId)%qupper .and. val>list_obsj(obsId)%upper)  &
       & )  &
       & .or.  &
       & list_obsj(obsId)%qinvert .and.  &
       & (  &
       &   (list_obsj(obsId)%qlower .and. val>=list_obsj(obsId)%lower .and.  &
       &    list_obsj(obsId)%qupper .and. val<=list_obsj(obsId)%upper) .or.  &
       &   (list_obsj(obsId)%qlower .and. val>=list_obsj(obsId)%lower .and.  &
       &    .not. list_obsj(obsId)%qupper ) .or.  &
       &   (list_obsj(obsId)%qupper .and. val<=list_obsj(obsId)%upper .and.  &
       &    .not. list_obsj(obsId)%qlower )  &
       & ) ) then
      qpass_jet = .false.
    end if

    ! if (isExtraj_obs(obsId)) then
    !   print*, "qpass_jet: extra obs:", obsId, val, ">", qpass_jet
    ! end if

  end function qpass_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> digest information on the registered selectors
  !
  !> @param[in] unit optional logical unit connected for formatted output (file, screen)
  !-----------------------------------------------------------------------------
  subroutine digest_jet(unit)
    integer, optional, intent(in) :: unit
    integer :: i, iout
    character(len=*), parameter :: fmt_algo    = '(1x,"*",3x,"jet algorithm:",A10,4x,"R = ",1f4.2,61x,"*")'
    character(len=*), parameter :: fmt_jade    = '(1x,"*",3x,"jet algorithm:",A10,4x,"ycut = ",1f4.2,61x,"*")'
    character(len=*), parameter :: fmt_valDBLE = '(1x,"*",7x,A20," = ",1f12.2,T103,"*")'
    character(len=*), parameter :: fmt_valINT  = '(1x,"*",7x,A20," = ",I0,T103,"*")'
    character(len=*), parameter :: fmt_valBOOL = '(1x,"*",7x,A20," = ",L,T103,"*")'
    character(len=*), parameter :: fmt_min_max = '(1x,"*",3x,A6,":",1f12.2," <= ",A15," <= ",1f12.2,43x,"*")'
    character(len=*), parameter :: fmt_min     = '(1x,"*",3x,A6,":",1f12.2," <= ",A15,59x,"*")'
    character(len=*), parameter :: fmt_max     = '(1x,"*",3x,A6,":",16x,A15," <= ",1f12.2,43x,"*")'
    character(len=6) :: seltype

    if (present(unit)) then
      iout = unit
    else
      iout = 6 ! output to screen
    endif

    select case (jetalg)
    case (0)
      write (iout,fmt_algo) "none", Rcone
    case (1)
      write (iout,fmt_algo) "anti-kt", Rcone
      write(iout,fmt_valBOOL) "flav_debug", antikt_flav_debug
    case (2)
      write(iout,fmt_algo) "C/A", Rcone
    case (3)
      write(iout,fmt_algo) "kT", Rcone
    case (4)
      write(iout,fmt_jade) "JADE", jet_ycut
    case (5)
      write(iout,fmt_algo) "flavour-kt", Rcone
      write(iout,fmt_valDBLE) "alpha", flavkt_alpha
      write(iout,fmt_valBOOL) "include_colourless", flavkt_include_colourless
      write(iout,fmt_valBOOL) "only_proto", flavkt_only_proto
      write(iout,fmt_valBOOL) "sum_nonqcd", flavkt_sum_nonqcd
    case (6)
      write(iout,fmt_jade) "Durham", jet_ycut
    end select

    do i = 1,n_obsj
        if (.not.list_obsj(i)%qactive) cycle
        seltype = ''
        if ( list_obsj(i)%qinvert ) then
          seltype = 'reject'
        else
          seltype = 'accept'
        endif
        if (list_obsj(i)%qlower .and. list_obsj(i)%qupper) then
          write(iout,fmt_min_max) seltype, list_obsj(i)%lower, list_obsj(i)%name, list_obsj(i)%upper
        else if (list_obsj(i)%qlower .and. .not.list_obsj(i)%qupper) then
          write(iout,fmt_min) seltype, list_obsj(i)%lower, list_obsj(i)%name
        else if (.not.list_obsj(i)%qlower .and. list_obsj(i)%qupper) then
          write(iout,fmt_max) seltype, list_obsj(i)%name, list_obsj(i)%upper
        endif
    end do

  end subroutine digest_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> determine from the jet selectors the minimal partonic
  !> centre-of-mass energy (squared)
  !
  !> @return minimal value for shat [GeV^2]
  !-----------------------------------------------------------------------------
  double precision function min_shat_jet()
    double precision :: min_val
    min_shat_jet = 0d0
    !> only pt and et of the jets are dimensionful variables I have
    !> note: if minnjets = 0 this does not impose a shat_min cut!!!
    if ( list_obsj(idj_pt)%qactive .and.  &
       & .not.list_obsj(idj_pt)%qinvert .and.  &
       & list_obsj(idj_pt)%qlower ) then
      min_val      = list_obsj(idj_pt)%lower
      min_shat_jet = max(min_shat_jet, (2d0*min_val)**2)
    end if
    if ( list_obsj(idj_et)%qactive .and.  &
       & .not.list_obsj(idj_et)%qinvert .and.  &
       & list_obsj(idj_et)%qlower ) then
      min_val      = list_obsj(idj_et)%lower
      min_shat_jet = max(min_shat_jet, (2d0*min_val)**2)
    end if
    if ( list_obsj(idj_hera_ptj)%qactive .and.  &
       & .not.list_obsj(idj_hera_ptj)%qinvert .and.  &
       & list_obsj(idj_hera_ptj)%qlower ) then
      min_val      = list_obsj(idj_hera_ptj)%lower
      min_shat_jet = max(min_shat_jet, (2d0*min_val)**2)
    end if
    !>---------------------------------------------------
    !> !!! this is WRONG !!!
    !> never uncomment! Left in so noone get's the idea of implementing such a line
    !> see comments in min_shat_sel
    ! if (      list_obsj(idj_pt)%qinvert .and. list_obsj(idj_pt)%qupper ) then
    !   min_valpt = list_obsj(idj_pt)%upper
    ! end if
    !>---------------------------------------------------
    return
  end function min_shat_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> routine to initialize the (threadprivate) buffer for the jet-algorithm
  !
  !> @param[in] maxnproto largest array size needed for the jet-algorithm
  !-----------------------------------------------------------------------------
  subroutine initBuffer_jet(maxnproto)
    use Process_mod, only : nPDFs_proc, n_fs_spectators_proc, n_fs_photons_proc
    use Flavour_mod, only : isActive_flav
    integer, intent(in) :: maxnproto
    integer :: maxnonqcd
    !> DIS using JADE/Durham needs another pseudo-particle
    integer :: size

    !> no jet algo
    if (jetalg == 0) return

    size = maxnproto
    if (nPDFs_proc == 1) then
!      size = maxnproto + 1
    end if

    allocate( jets(size) )
    allocate( diB(size) )
    allocate( dij(size,size) )
    allocate( clusterHist_jet(size) )
    allocate( pt_sort_jet(size) )
    allocate( energy_sort_jet(size) )

    !> allocate flavour-tagging arrays
    if ( isActive_flav() ) then
      allocate( flavjets(size) )
      allocate( clusterHist_flavjet(size) )
      !> TODO: dealing with photons
      maxnonqcd = n_fs_spectators_proc
      allocate( nonQCDvec(maxnonqcd) )
    end if

  end subroutine initBuffer_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> routine to deallocate the (threadprivate) buffer for the jet-algorithm
  !-----------------------------------------------------------------------------
  subroutine destroyBuffer_jet()
    use Flavour_mod, only : isActive_flav

    !> no jet algo
    if (jetalg == 0) return

    deallocate(jets)
    deallocate(diB)
    deallocate(dij)
    deallocate(clusterHist_jet)
    deallocate(pt_sort_jet)
    deallocate(energy_sort_jet)

    !> de-allocate flavour-tagging arrays
    if ( isActive_flav() ) then
      deallocate(flavjets)
      deallocate(clusterHist_flavjet)
      deallocate(nonQCDvec)
    end if

  end subroutine destroyBuffer_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> Initialise & prepare the local arrays for the jet recombination algorithm
  !
  !> @param[in] npar kinematics specified by the number of particles
  !-----------------------------------------------------------------------------
  subroutine initRecomb_jet(npar)
    use Flavour_mod, only : isActive_flav, tagId_flav, getId_flav
    integer, intent(in) :: npar
    type(Kin_t), pointer :: kd
    integer :: i,k,nonQCDdim
    double precision, dimension(4) :: p_dummy

    !> prettify code
    kd => kin(npar)

    !> copy over the momenta and initialize
    npar_jet        = npar
    nproto_jet      = 0
    njets_jet       = -1
    flav_njets_jet  = -1
    do i = kd%ijets_lower, kd%ijets_upper
      nproto_jet = nproto_jet + 1
      jets(nproto_jet)%isJet = -1 ! all proto-jets
      if ( i == kd%ifrag ) then
        !> can only happen when `ifrag` set
        p_dummy(:) = (1d0-kd%zfrag) * kd%p(:,i)  ! parton carries (1-z_gamma)
        jets(nproto_jet)%p(:)  =         p_dummy
        jets(nproto_jet)%pt2   = v1_pt2( p_dummy )
        jets(nproto_jet)%y     = v1_y  ( p_dummy )
        jets(nproto_jet)%phi   = v1_phi( p_dummy )
        ! print*, "initRecomb_jet: fragmentation", kd%ifrag, kd%zfrag
        ! print*, "> orig", kd%p(:,i)
        ! print*, "> frag", p_dummy(:)
        ! read*,
      else
        jets(nproto_jet)%p(:)  =         kd%p(:,i)
        jets(nproto_jet)%pt2   = v1_pt2( kd%p(:,i) )
        jets(nproto_jet)%y     = v1_y  ( kd%p(:,i) )
        jets(nproto_jet)%phi   = v1_phi( kd%p(:,i) )
      end if
    end do
    jets(:)%nflav_q       = 0
    jets(:)%nflav_qb      = 0
    jets(:)%isFlavoured   = .false.

    !> flavour-tagging (working on flavjets)
    flav_njets_flavjet  = -1
    if ( isActive_flav() ) then
      !> create singlet from all the non-QCD spectator particles
      nonQCDsum%p(:) = 0d0
      nonQCDdim = 0
      do k = 3, npar
        !> loop over all non-QCD particles in the final state
        if ( (k>=kd%ijets_lower) .and. (k<=kd%ijets_upper) ) cycle
        nonQCDsum%p(:) = nonQCDsum%p(:) + kd%p(:,k)
        nonQCDdim = nonQCDdim + 1
        nonQCDvec(nonQCDdim)%p(:) = kd%p(:,k)
        nonQCDvec(nonQCDdim)%pt2 = v1_pt2  ( nonQCDvec(nonQCDdim)%p )
        nonQCDvec(nonQCDdim)%y   = v1_y    ( nonQCDvec(nonQCDdim)%p )
        nonQCDvec(nonQCDdim)%m2  = v1_minv2( nonQCDvec(nonQCDdim)%p )
      end do
      if ( kd%ifrag > 0 ) then
         nonQCDsum%p(:) = nonQCDsum%p(:) + kd%zfrag*kd%p(:,kd%ifrag)  ! photon carries (z_gamma)
         nonQCDdim = nonQCDdim + 1
         nonQCDvec(nonQCDdim)%p(:) = kd%zfrag*kd%p(:,kd%ifrag)
      end if
      nonQCDvecsize = nonQCDdim
      nonQCDsum%pt2 = v1_pt2  ( nonQCDsum%p )
      nonQCDsum%y   = v1_y    ( nonQCDsum%p )
      nonQCDsum%m2  = v1_minv2( nonQCDsum%p )
      flavjets = jets
      do i = 1, nproto_jet
        !> find initial partonic flavours
        if ( getId_flav(npar, kd%ijets_lower+i-1) == +tagId_flav() ) then
          flavjets(i)%nflav_q      = 1
          flavjets(i)%nflav_qb     = 0
          flavjets(i)%isFlavoured  = .true.
        else if ( getId_flav(npar, kd%ijets_lower+i-1) == -tagId_flav() ) then
          flavjets(i)%nflav_q      = 0
          flavjets(i)%nflav_qb     = 1
          flavjets(i)%isFlavoured  = .true.
        else
          flavjets(i)%nflav_q      = 0
          flavjets(i)%nflav_qb     = 0
          flavjets(i)%isFlavoured  = .false.
        end if
      end do
    end if

    if (nproto_jet .ne. kd%nproto) then
      print*, "initRecomb_jet: nproto don't match"
      stop
    end if

  end subroutine initRecomb_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> Append another "protojet" to the list
  !> has to be called *after* `initRecomb_jet` and *before* `cluster_jet`
  !
  !> @param[in] o the four-momentum of the new parton
  !-----------------------------------------------------------------------------
  integer function pushProto_jet(p)
    double precision, dimension(1:4), intent(in) :: p

    nproto_jet = nproto_jet + 1

    jets(nproto_jet)%isJet = -1
    jets(nproto_jet)%p(:)  =         p(:)
    jets(nproto_jet)%pt2   = v1_pt2( p(:) )
    jets(nproto_jet)%y     = v1_y  ( p(:) )
    jets(nproto_jet)%phi   = v1_phi( p(:) )

    pushProto_jet = nproto_jet

  end function pushProto_jet

  !-----------------------------------------------------------------------------
  !> @brief
  !> merge two proto-jets
  !
  !> @param[inout] j1 first proto-jet (will absorb j2)
  !> @param[inout] j2 second proto-jet (will be set inactive)
  !-----------------------------------------------------------------------------
  pure subroutine merge_jet(j1, j2)
    use Constants_mod
    type(Jet_t), intent(inout) :: j1, j2
    !> for Et-weighted recombination
    double precision :: Et1,Et2,Etsum,eta,phi1,phi2,phi

    !> only for debugging: in order to keep this routine `pure`,
    !> we can't have print or stop statements
    ! !> are we really dealing with proto-jets?
    ! if ( j1%isJet>=0 .or. j2%isJet>=0 ) then
    !   print*, "merge_jet: not proto-jets"
    !   stop
    ! end if

    if ( .not. qEtrecomb ) then
      !>----- add four momenta
      j1%p   = j1%p + j2%p
      j1%pt2 = v1_pt2(j1%p)
      j1%y   = v1_y  (j1%p)
      j1%phi = v1_phi(j1%p)

    else
      !>----- ET weighted recombination
      !> all proto-jets are *massless*: ET = pt, eta = y
      Et1 = sqrt(j1%pt2)
      Et2 = sqrt(j2%pt2)
      Etsum = Et1 + Et2
      eta = ( Et1*j1%y + Et2*j2%y ) / Etsum
      phi1 = j1%phi
      phi2 = j2%phi
      if ( abs(phi1-phi2) > pi ) then
        if ( phi1 < phi2 ) then
          phi1 = twopi + phi1
        else
          phi2 = twopi + phi2
        endif
      endif
      phi = ( Et1*phi1 + Et2*phi2 ) / Etsum
      if ( phi > twopi ) phi = phi - twopi
      !> new massless proto-jet
      j1%p(1) = Etsum * cos(phi)
      j1%p(2) = Etsum * sin(phi)
      j1%p(3) = Etsum * sinh(eta)
      j1%p(4) = Etsum * cosh(eta)
      j1%pt2  = Etsum**2
      j1%y    = eta
      j1%phi  = phi
    endif

    !> second jet eliminated
    j2%isJet = 0

  end subroutine merge_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> Apply the jet recombination
  !
  !> @param[in] RSq optional argument to override the Rcone value (squared!)
  !-----------------------------------------------------------------------------
  subroutine cluster_jet(RSq)
    double precision, optional, intent(in) :: RSq
    double precision :: RSq_val
    !>-----
    double precision :: diB_min, dij_min
    integer :: iB_min, ij_min(2)
    integer :: i,j,k

    if (present(RSq)) then
      RSq_val = RSq
    else
      RSq_val = RconeSq
    end if

    if ( softdrop ) then
       ! if cluster_jet is being called for the first time (from apply_softdrop),
       ! then clusterHist_jet = -1; if not in this state, skip clustering.
       if (.not. ( all(clusterHist_jet .eq. -1) ) ) then
          return
       end if
    end if

    !> a valid value for `njets_jet` indicates that clustering has already been done
    !> this is reset in `initRecomb_jet`
    if ( njets_jet >= 0 ) return

    !> init distance measures & clustering history
    do i=1,nproto_jet
      clusterHist_jet(i) = i
      diB(i) = del_iB(jets(i))
      do j=i+1,nproto_jet
        dij(i,j) = del_ij(jets(i),jets(j))
      end do
    end do

    !> perform the recombination algorithm
    njets_jet = 0
    do k=1,nproto_jet
      ! find the minimum
      diB_min = -1d0
      iB_min  = -1
      dij_min = -1d0
      ij_min  = -1
      do i=1,nproto_jet
        if ( .not. jets(i)%isJet < 0 ) cycle ! not a proto-jet
        if ( (diB(i) < diB_min) .or. (diB_min < 0d0) ) then
          diB_min = diB(i)
          iB_min  = i
        endif
        do j=i+1,nproto_jet
          if ( .not. jets(j)%isJet < 0 ) cycle ! not a proto-jet
          if ( (dij(i,j) < dij_min) .or. (dij_min < 0d0) ) then
            dij_min = dij(i,j)
            ij_min  = (/i,j/)
          endif
        end do
      end do
      ! merge with beam or two proto-jets
      if ( (dij_min >= 0d0) .and. (dij_min < diB_min) ) then
        ! dij smallest -> merge the two jets (`j` into `i`)
        i = ij_min(1)
        j = ij_min(2)
        call merge_jet(jets(i),jets(j))
        ! store clustering
        clusterHist_jet(j) = i  ! 2nd argument merged into 1st
        ! update distance measures
        diB(i) = del_iB(jets(i))
        do j=1,nproto_jet
          if ( .not. jets(j)%isJet < 0 ) cycle ! not a proto-jet
          if (j==i) cycle
          if (i<j) dij(i,j) = del_ij(jets(i),jets(j))
          if (i>j) dij(j,i) = del_ij(jets(i),jets(j))
        end do
      else
        ! diB smallest -> make it a jet
        jets(iB_min)%isJet = 1
        njets_jet = njets_jet + 1
      end if
    end do

    return

  contains  ! distance measures for antikt, cam, kt

    pure double precision function del_iB(j)
      type(Jet_t), intent(in) :: j
      del_iB = j%pt2**(ip_jet)
    end function del_iB

    pure double precision function del_ij(j1,j2)
      use Constants_mod
      type(Jet_t), intent(in) :: j1,j2
      double precision :: del_y, del_phi, deltaRSq
      double precision :: RSq_dyn
      del_y = j1%y - j2%y
      del_phi = abs(j1%phi - j2%phi)
      if(del_phi.gt.pi) del_phi = twopi-del_phi
      deltaRSq = del_y**2 + del_phi**2
      RSq_dyn = RSq_val
      if ( dyn_soft_jet > 0d0 ) then
        RSq_dyn = RSq_dyn  &
          & * ( max(j1%pt2,j2%pt2) / min(j1%pt2,j2%pt2) )**dyn_soft_jet
      end if
      del_ij = min(j1%pt2**(ip_jet),j2%pt2**(ip_jet))*deltaRSq/RSq_dyn
    end function del_ij

  end subroutine cluster_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> reclustering geared towards soft drop implementation (grooming mode)
  !-----------------------------------------------------------------------------
  subroutine recluster_jet()
    use Softdrop_mod
    implicit none
    integer, dimension(:), allocatable :: pinjet
    integer, dimension(:), allocatable :: jet_list
    integer, dimension(:,:), allocatable :: j_pass
    integer, dimension(:,:), allocatable :: merge_list
    double precision :: RSq_val
    integer :: np, i, j, k, l, n
    double precision :: dij_min, Rij
    integer :: ij_min(2)

    if (.not. allocated(clusterHist_orig)) then
       error stop "recluster_jet uses clusterHist_orig, which must have been allocated."
    end if


    RSq_val = R0_sdrop**2

    allocate(merge_list(2,nproto_jet))
    allocate(jet_list(njets_orig))
    merge_list = 0
    ! populate jet_list
    j = 0
    do i = 1,nproto_jet
       if (jets(i)%isJet .eq. 1) then
          j = j + 1
          jet_list(j) = i
       else
          cycle
       end if
    end do

    ! reset jets; calculate distances using second distance measure
    call initRecomb_jet(npar_jet)
    dij = 0d0
    njets_jet = 0
    do i=1,nproto_jet
       clusterHist_jet(i) = i
       do j=i+1,nproto_jet
          dij(i,j) = del_ij(jets(i),jets(j),ip_jet2_sdrop)
       end do
    end do
    ! recluster particles within each jet
    n = 0
    do l=1,njets_orig
       pinjet = partons_in_jet(clusterHist_orig,jet_list(l),nproto_jet)
       np = size(pinjet)
       allocate(j_pass(3,np))
       j_pass = 0
       ! just one parton in jet - reclustering is trivial
       if (np .eq. 1) then
          ! promote immediately to jet
          jets(jet_list(l))%isJet = 1
          njets_jet = njets_jet + 1
          merge_list(1,n+1) = jet_list(l)
          merge_list(2,n+1) = jet_list(l)
          n = n + 1
       else
          ! tweaked version of cluster_jet code
          ! np particles need (np-1) pairwise merges to result in 1 jet
          do k=1,np-1
             ! find the minimum distance
             dij_min = -1d0
             ij_min  = -1
             ! loop over constituent non-jet partons to find closest pair i,j
             do i=1,np
                if ( jets(pinjet(i))%isJet >= 0 ) then
                   cycle ! not a proto-jet
                end if
                do j=i+1,np
                   if ( jets(pinjet(j))%isJet >= 0 ) cycle ! not a proto-jet
                   if ( (dij(pinjet(i),pinjet(j)) < dij_min) .or. (dij_min < 0d0) ) then
                      dij_min = dij(pinjet(i),pinjet(j))
                      ij_min  = (/ pinjet(i), pinjet(j) /)
                   endif
                end do
             end do
                ! dij smallest -> merge the two jets (`j` into `i`)
                ! here we depart from cluster_jet and always merge softer (j) into harder (i)
             if ( jets(ij_min(1))%pt2 .ge. jets(ij_min(2))%pt2 ) then
                i = ij_min(1)
                j = ij_min(2)
             else
                i = ij_min(2)
                j = ij_min(1)
             end if
             j_pass(1,k) = i
             j_pass(2,k) = j
             ! test soft-drop criterion (can substitute any other test function)
             if ( sdtest ) then
                ! can replace this with any other function returning 1 or 0
                ! this is just the usual distance; independent of jet algorithm (consider using the usual function instead of del_ij)
                Rij = sqrt(del_ij(jets(i),jets(j),0) * RSq_val)
                j_pass(3,k) = softdrop_test(sqrt(jets(i)%pt2), sqrt(jets(j)%pt2), zcut_sdrop, Rij, R0_sdrop, beta_sdrop)
!                write(*,*) "jets + pass:", i, j, j_pass(3,k)
             else
                j_pass(3,k) = 1
             end if
             call merge_jet(jets(i),jets(j))
             ! store clustering
             clusterHist_jet(j) = i  ! 2nd argument merged into 1st - i.e. j into i
             ! update distance measures
             do j=1,nproto_jet
                if ( .not. jets(j)%isJet < 0 ) cycle ! not a proto-jet
                if (j==i) cycle
                if (i<j) dij(i,j) = del_ij(jets(i),jets(j),ip_jet2_sdrop)
                if (i>j) dij(j,i) = del_ij(jets(i),jets(j),ip_jet2_sdrop)
             end do

          end do ! k loop (from 1 to np-1)

          ! remaining particle is a jet: promote
          j_pass(1,np) = j_pass(1,np-1)
          j_pass(2,np) = j_pass(1,np-1)
          j_pass(3,np) = 2
          jets(j_pass(1,np))%isJet = 1
          njets_jet = njets_jet + 1

          ! have completed soft-drop test table, now reconstruct desired merges
          merge_list(:,n+1:n+np) = return_merges(j_pass,np)
          n = n + np
       end if
       deallocate(pinjet)
       deallocate(j_pass)
    end do ! l loop (over jets from 1 to nj)

    ! final reset
    call initRecomb_jet(npar_jet)
    njets_jet = 0
    do i=1,nproto_jet
       clusterHist_jet(i) = i
    end do

    do i = 1, nproto_jet
       if (merge_list(2,i) .ne. merge_list(1,i)) then
          call merge_jet(jets(merge_list(1,i)),jets(merge_list(2,i)))
          clusterHist_jet(merge_list(2,i)) = merge_list(1,i)
       else if (merge_list(2,i) .ne. 0) then
          jets(merge_list(2,i))%isJet = 1
          njets_jet = njets_jet + 1
       end if
    end do

    ! clean up
    do i = 1, nproto_jet
       if ( (clusterHist_jet(i) .eq. i) .and. (jets(i)%isJet .ne. 1) ) then
          jets(i)%isJet = 0
          clusterHist_jet(i) = 0
       end if
    end do


    return

  contains

    ! distance measures etc.
    pure double precision function del_ij(j1,j2,ip)
      use Constants_mod
      type(Jet_t), intent(in) :: j1,j2
      double precision :: del_y, del_phi, deltaRSq
      integer, intent(in) :: ip
      del_y = j1%y - j2%y
      del_phi = abs(j1%phi - j2%phi)
      if(del_phi.gt.pi) del_phi = twopi-del_phi
      deltaRSq = del_y**2 + del_phi**2
      del_ij = min(j1%pt2**(ip),j2%pt2**(ip))*deltaRSq/RSq_val
    end function del_ij

    ! returns 1 if the softdrop condition (arXiv: 1402.2657, eq. 1.1) is satisfied, else 0.
    pure integer function softdrop_test(pt1, pt2, zcut, R12, R0, beta)
      double precision, intent(in) :: pt1, pt2, zcut, R12, R0, beta
      double precision :: LH, RH

      LH = min(pt1,pt2)/(pt1+pt2)
      RH = zcut*((R12/R0)**beta)

      if (LH .gt. RH) then
         softdrop_test = 1
      else
         softdrop_test = 0
      end if

    end function softdrop_test

    pure function return_merges(jet_pass,np)
      implicit none
      integer, dimension(:,:), intent(in) :: jet_pass
      integer, intent(in) :: np
      integer, dimension(:,:), allocatable :: return_merges
      integer, dimension(:), allocatable :: jet_p_ind_func
      integer :: jet
      integer :: i, j, k, l, m

      allocate(return_merges(2,np))
      return_merges = 0

      jet = jet_pass(1,np)
      allocate(jet_p_ind_func(nproto_jet))
      jet_p_ind_func = 0
      jet_p_ind_func(jet) = 1
      m = np-1
      ! find last valid (ie passing) merge in merge tree:
      ! search backward through list of merges until we find a merge that
      ! (i) produces the desired jet, and
      ! (ii) passes the soft-drop condition.
      ! The choice to always merge softer into harder means that we choose the correct
      ! subjet in the clustering history by testing only column 1.
      do while ((jet_pass(1,m) .ne. jet) .or. (jet_pass(3,m) .ne. 1))
         m = m - 1
         if (m .eq. 0) exit
      end do
      ! reconstruct prior merges up to last valid merge
      if (m .eq. 0) then
         ! jet returned is a singleton (grooming mode)
         ! note: for tagging mode, this would be vetoed.
         return_merges(:,1) = (/ jet, jet /)
         return
      else
         do i = m,1,-1
            ! go through previous merges and keep only those which contribute to clustered jet
            if (jet_p_ind_func(jet_pass(1,i)) .eq. 1) then
               jet_p_ind_func(jet_pass(2,i)) = 1
            else if (jet_p_ind_func(jet_pass(2,i)) .eq. 1) then
               jet_p_ind_func(jet_pass(1,i)) = 1
            end if
         end do
      end if
      j = 0
      do i = 1,np
         if ( (jet_p_ind_func(jet_pass(1,i)) .eq. 1) .and. (jet_p_ind_func(jet_pass(2,i)) .eq. 1) ) then
            j = j+1
            return_merges(1,j) = jet_pass(1,i)
            return_merges(2,j) = jet_pass(2,i)
         end if
      end do

    end function return_merges

    ! returns index of jet into which parton i is clustered, using cluster_Hist array
    pure integer function parent_jet(cluster_Hist,i)
      integer, dimension(:), intent(in) :: cluster_Hist
      integer, intent(in) :: i
      integer :: j, k, n

      n = size(cluster_Hist)

!      if ((i .lt. 1) .or. (i .gt. n)) then
!       ! 'error stop' in pure subroutine apparently only valid in Fortran 2015 or later; removed for compatibility
!         error stop "parent_jet: invalid particle index"
!      end if

      j = i
      k = cluster_Hist(i)

      do while (k .ne. j)
         j = k
         k = cluster_Hist(j)
      end do

      parent_jet = k

    end function parent_jet

    ! returns array containing indices of partons clustered into jet i
    pure function partons_in_jet(cluster_Hist,i,nproto)
      integer, dimension(:), intent(in) :: cluster_Hist
      integer, intent(in) :: i, nproto
      integer :: j, k, np_in_jet
      integer, dimension(:), allocatable :: pij_indicator_func
      integer, dimension(:), allocatable :: partons_in_jet

      allocate(pij_indicator_func(nproto))
      pij_indicator_func = 0
      np_in_jet = 0
      do j = 1,nproto
         if (parent_jet(cluster_Hist,j) .eq. i) then
            pij_indicator_func(j) = 1
            np_in_jet = np_in_jet + 1
         end if
      end do
      allocate(partons_in_jet(np_in_jet))
      partons_in_jet = 0
      k = 0

      do j=1,nproto
         if (pij_indicator_func(j) == 1) then
            k = k + 1
            partons_in_jet(k) = j
         end if
      end do
    end function partons_in_jet

  end subroutine recluster_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> Apply the JADE/Durham recombination
  !
  !> @param[in] ycut optional argument to override the ycut value
  !> @param[in] compute_ytrans optional argument to switch to the computation
  !>            of the ycut transition values y_{n n+1}
  !>            the reconstructed jet momenta correspond to ycut --> infty
  !-----------------------------------------------------------------------------
  subroutine cluster_jade_jet(ycut, compute_ytrans)
    use Process_mod, only : nPDFs_proc
    use DIS_mod
    double precision, optional, intent(in) :: ycut
    logical, optional, intent(in) :: compute_ytrans
    double precision :: ycut_val
    logical :: qytrans, qdone
    !>-----
    double precision :: dij_min, dij_last
    integer :: ij_min(2)
    integer :: i,j,k
    !> sum up all 4-momenta of particles involved in the clustering to
    !> determine the normalisation in the distance measure ( = minv)
    double precision, dimension(4) :: psum
    double precision :: M2_norm
    !> DIS using JADE/Durham needs another pseudo-particle
    type(Kin_t), pointer :: kd
    double precision :: pL_miss
    double precision, dimension(4) :: prem
    !> in DIS JADE/Durham we want to ignore "+1" (remnant) in the counting
    integer :: count_offset

    if (present(ycut)) then
      ycut_val = ycut
    else
      ycut_val = jet_ycut
    end if

    if (present(compute_ytrans)) then
      qytrans = compute_ytrans
    else
      qytrans = .false.  ! default: normal clustering till ycut_val
    end if

    count_offset = 0
    !> DIS with the JADE/Durham algorithm registers a pseudo-particle
    !> which goes along the beam direction (proton remnant)
    if (nPDFs_proc == 1) then
      !> don't count the remnant in the observables (y45,...)
      count_offset = 1
      !> prettify code
      kd => kin(npar_jet)
      !> determine missing long. momentum of the event
      pL_miss = getEp() - getEe()  ! incoming proton & electrom
      do i = 3,npar_jet
        pL_miss = pL_miss - kd%p(3,i)  ! all outgoing particles
      end do
      !> set up the momentum
      prem(:) = 0d0
      prem(3) = pL_miss       ! z direction
      prem(4) = abs(pL_miss)  ! energy
      !> register as a proto-jet
      nproto_jet = nproto_jet + 1
      jets(nproto_jet)%isJet = -1 ! init as proto-jet
      jets(nproto_jet)%p(:)  =         prem(:)
      jets(nproto_jet)%pt2   = v1_pt2( prem(:) )
      jets(nproto_jet)%y     = v1_y  ( prem(:) )
      jets(nproto_jet)%phi   = v1_phi( prem(:) )

      ! print*, "check momentum"
      ! call print_momenta(npar_jet)
      ! print*, "x1_kin   ", x1_kin
      ! print*, "parton   ", kd%p(:,1)
      ! print*, "proton   ", 0d0, 0d0,  getEp(), getEp()
      ! print*, "         ", kd%p(:,1) / x1_kin
      ! print*, "electron ", 0d0, 0d0, -getEe(), getEe()
      ! print*, "         ", kd%p(:,2)
      ! print*, "remnant  ", prem
      ! print*, '# partons', nproto_jet
      ! do k=1,nproto_jet
      !   print*, ">", k, jets(k)%isJet, jets(k)%p(:)
      ! end do
    end if

    !> get the invariant mass of the particles involved in the clustering
    psum = 0d0
    do i=1,nproto_jet
      psum(:) = psum(:) + jets(i)%p(:)
    end do
    M2_norm = v1_minv2(psum)
    ! !> for DIS, this is the same as W^2
    ! !> for epem, this is the same as roots^2
    ! print*, "M2_norm", M2_norm
    ! print*, "DIS_W2 ", getManual_obs(id_DIS_W2)
    ! read*,

    !> init the ycut transitions
    !> everything must be valid all the time... default transition = 0
    !> better solution requires some major rewrite in how Observables are treated
    if (qytrans) then
      ! print*,
      ! print*, "------------------------ cluster_jade_jet", M2_norm
      list_cache(id_y45)%value   = 0d0
      list_cache(id_y45)%qcached = .true.
      list_cache(id_y34)%value   = 0d0
      list_cache(id_y34)%qcached = .true.
      list_cache(id_y23)%value   = 0d0
      list_cache(id_y23)%qcached = .true.
      list_cache(id_y12)%value   = 0d0
      list_cache(id_y12)%qcached = .true.
      list_cache(id_y01)%value   = 0d0
      list_cache(id_y01)%qcached = .true.
    end if

    !> init distance measures & clustering history
    do i=1,nproto_jet
      clusterHist_jet(i) = i
      !print*, "|", i, jets(i)%isJet
      !print*, "|", jets(i)%p(:)
      do j=i+1,nproto_jet
        dij(i,j) = del_ij(jets(i),jets(j))
        ! print*, "# dij", i, j, dij(i,j)
      end do
    end do

    !> perform the recombination algorithm
    dij_last = -1d0
    qdone = .false.
    do k=1,nproto_jet

      !> find the minimum distance
      dij_min = -1d0
      ij_min  = -1
      do i=1,nproto_jet
        if ( .not. jets(i)%isJet < 0 ) cycle ! not a proto-jet
        do j=i+1,nproto_jet
          if ( .not. jets(j)%isJet < 0 ) cycle ! not a proto-jet
          if ( (dij(i,j) < dij_min) .or. (dij_min < 0d0) ) then
            dij_min = dij(i,j)
            ij_min  = (/i,j/)
          endif
        end do
      end do

      !> we're done: nothing left to recombine
      !> for the transitions, we cannot exit yet
      if (dij_min < 0d0) qdone = .true.

      !> set the ycut transitions
      if (qytrans) then
        !> dij_min cannot become smaller than the value of the last clustering
        if (dij_min > dij_last) then
          dij_last = dij_min
        else
          dij_min = dij_last
        end if
        select case (nproto_jet - k - count_offset)
          case(4)
            list_cache(id_y45)%value   = dij_min
            list_cache(id_y45)%qcached = .true.
            !!! print*, "y45", dij_min, "[",k,"/",nproto_jet,"(",count_offset,")]"
          case(3)
            list_cache(id_y34)%value   = dij_min
            list_cache(id_y34)%qcached = .true.
            !!! print*, "y34", dij_min, "[",k,"/",nproto_jet,"(",count_offset,")]"
          case(2)
            list_cache(id_y23)%value   = dij_min
            list_cache(id_y23)%qcached = .true.
            !!! print*, "y23", dij_min, "[",k,"/",nproto_jet,"(",count_offset,")]"
          case(1)
            list_cache(id_y12)%value   = dij_min
            list_cache(id_y12)%qcached = .true.
            !!! print*, "y12", dij_min, "[",k,"/",nproto_jet,"(",count_offset,")]"
          case(0)
            list_cache(id_y01)%value   = dij_min
            list_cache(id_y01)%qcached = .true.
            !!! print*, "y01", dij_min, "[",k,"/",nproto_jet,"(",count_offset,")]"
        end select
        if (qdone) cycle
      end if

      !> if we're doing a "normal" clustering, check for termination
      if (qdone) exit
      if ( .not.qytrans .and. (dij_min > ycut_val) ) then
        exit  ! the recombination do-loop
      end if

      !> merge smallest dij
      i = ij_min(1)
      j = ij_min(2)
      call merge_jet(jets(i),jets(j))
      ! print*, "merge", j, "into", i
      ! print*, ">", i, jets(i)%isJet, jets(i)%p(:)
      !> store clustering
      clusterHist_jet(j) = i  ! `j` merged into `i`
      do j=1,nproto_jet
        if ( .not. jets(j)%isJet < 0 ) cycle ! not a proto-jet
        if (j==i) cycle
        if (i<j) dij(i,j) = del_ij(jets(i),jets(j))
        if (i>j) dij(j,i) = del_ij(jets(i),jets(j))
        ! print*, "$ dij", min(i,j), max(i,j), dij(min(i,j),max(i,j))
      end do
    end do  ! k=1,nproto_jet

    !> the clustering is complete => all proto-jets are jets
    njets_jet = 0
    do i=1,nproto_jet
      if ( .not. jets(i)%isJet < 0 ) cycle  ! not a proto-jet
      jets(i)%isJet = 1
      njets_jet = njets_jet + 1
    end do

    ! !> DEBUG consistency check
    ! if ( qytrans ) then
    !   if ( (list_cache(id_y01)%value < list_cache(id_y12)%value) .or.  &
    !      & (list_cache(id_y12)%value < list_cache(id_y23)%value) .or.  &
    !      & (list_cache(id_y23)%value < list_cache(id_y34)%value) .or.  &
    !      & (list_cache(id_y34)%value < list_cache(id_y45)%value) ) then
    !     print*, "cluster_jade_jet: hierarchy wrong:"
    !     print*, "> y01", list_cache(id_y01)%value
    !     print*, "> y12", list_cache(id_y12)%value
    !     print*, "> y23", list_cache(id_y23)%value
    !     print*, "> y34", list_cache(id_y34)%value
    !     print*, "> y45", list_cache(id_y45)%value
    !     stop
    !   end if
    ! end if

    !> DIS with JADE/Durham algorithm:
    !> we should remove the jet associated with the proton remnant
    !> this is the "+1" in the DIS "(n+1) jet" event which we don't count
    if (nPDFs_proc == 1) then
      ! find out where the entry `nproto_jet` (slot for the remnant) was clustered
      j = nproto_jet
      do while ( jets(j)%isJet == 0 )
        j = clusterHist_jet(j)
      end do
      ! eliminate the beam jet
      jets(j)%isJet = 0
      njets_jet = njets_jet -1
    end if

    return

  contains  ! distance measures for jade/durham

    pure double precision function del_ij(j1,j2)
      use Constants_mod
      type(Jet_t), intent(in) :: j1,j2
      double precision :: Ei,Ej,cos_ij
      Ei = j1%p(4)
      Ej = j2%p(4)
      cos_ij = dot_eucl(j1%p(1:3), j2%p(1:3))  &
      &        / sqrt( dot_eucl(j1%p(1:3), j1%p(1:3)) )  &
      &        / sqrt( dot_eucl(j2%p(1:3), j2%p(1:3)) )
      if (jetalg == 4) then
        del_ij = 2d0*Ei*Ej*(1d0-cos_ij) / M2_norm
      elseif (jetalg == 6) then
        del_ij = 2d0*min(Ei,Ej)**2*(1d0-cos_ij) / M2_norm
      else
        del_ij = 0d0
      end if
      if ( del_ij < 0d0 ) del_ij = 0d0  ! numerical stability guard
    end function del_ij

  end subroutine cluster_jade_jet


#ifdef USEFASTJET

  !-----------------------------------------------------------------------------
  !> @brief
  !> Apply the jet recombination and store the jets in descending order of
  !> transverse momentum in kin%pjets. Wrapper using FastJet as the backend
  !
  !> @param[in] npar kinematics specified by the number of particles
  !-----------------------------------------------------------------------------
  subroutine cluster_fastjet(npar)
    integer, intent(in) :: npar
    type(Kin_t), pointer :: kd
    double precision :: pproto(4,nproto_jet), pfjets(4,nproto_jet)
    integer :: i, nfjets
    double precision :: obs_val
    ! !>----- DEBUG vs. NNLOJET implementation
    ! logical :: qmismatch
    ! integer :: njets_nnlojet
    ! double precision, parameter :: sum_abs_threshold = 1d-11
    ! double precision :: sum_abs_delta, p_tmp(4)
    ! double precision :: pjets_nnlojet(4,nproto_jet), delta(4,nproto_jet)
    ! !>----- /DEBUG

    ! !>----- DEBUG: first run the NNLOJET clustering and store results
    ! call cluster_jet()
    ! call sort_jet()
    ! njets_nnlojet = njets_jet
    ! do i=1,njets_jet
    !   pjets_nnlojet(:,i) = jets(pt_sort_jet(i))%p(:)
    ! end do
    ! !>----- /DEBUG

    !> prettify code
    kd => kin(npar)

    !----- copy over the momenta
    nproto_jet = 0
    do i = kd%ijets_lower, kd%ijets_upper
      nproto_jet = nproto_jet + 1
      pproto(:,nproto_jet) = kd%p(:,i)
    end do

    if (nproto_jet .ne. kd%nproto) then
      print*, "cluster_fastjet: nproto don't match"
      stop
    end if

    !----- run the algorithm --> sorted in descending order wrt pt(jet)
    call fastjetppgenkt(pproto,nproto_jet,Rcone,DBLE(ip_jet),pfjets,nfjets)
    !call fastjetppgenkt(pproto,nproto,Rcone,-DBLE(ip_jet),pfjets,nfjets)

    !> copy over result into local bufer and set up information arrays
    npar_jet   = npar
    njets_jet  = nfjets
    do i=1,nfjets
      jets(i)%isJet = 1
      jets(i)%p(:)  =         pfjets(:,i)
      jets(i)%pt2   = v1_pt2( pfjets(:,i) )
      jets(i)%y     = v1_y  ( pfjets(:,i) )
      jets(i)%phi   = v1_phi( pfjets(:,i) )
      !> already sorted (note: jet cuts can still kill entries!)
      pt_sort_jet(i) = i
    end do
    !> no clustering history available
    clusterHist_jet = -1

    ! !>----- DEBUG: now check fastjet vs NNLOJET clustering results
    ! qmismatch = .false.
    ! ! test # jets
    ! if ( nfjets /= njets_nnlojet ) then
    !   print*, "DEBUG: mismatch in number of reconstructed jets:", nfjets, njets_nnlojet
    !   qmismatch = .true.
    ! end if
    ! ! test momenta of jets
    ! delta = 0d0
    ! do i=1,njets_jet
    !   delta(:,i) = pjets_nnlojet(:,i) - pfjets(:,i)
    ! end do
    ! sum_abs_delta = sum( abs(delta) )
    ! if ( .not. qmismatch .and. sum_abs_delta > sum_abs_threshold ) then
    !   !print*, "DEBUG: mismatch in momenta of jets:", sum_abs_delta
    !   qmismatch = .true.
    !   ! try fixing it by swapping j1 & j2
    !   if (njets_jet == 2) then
    !     ! swap
    !     p_tmp(:) = pjets_nnlojet(:,1)
    !     pjets_nnlojet(:,1) = pjets_nnlojet(:,2)
    !     pjets_nnlojet(:,2) = p_tmp(:)
    !     ! recompute delta
    !     delta = 0d0
    !     do i=1,njets_jet
    !       delta(:,i) = pjets_nnlojet(:,i) - pfjets(:,i)
    !     end do
    !     sum_abs_delta = sum( abs(delta) )
    !     if (sum_abs_delta < sum_abs_threshold) then
    !       !print*, "DEBUG: fixed by a swap j1 <-> j2"
    !       qmismatch = .false.
    !     end if
    !   end if
    ! end if
    ! ! output is there is a mismatch
    ! if (qmismatch) then
    !   print*, "njets", nfjets, njets_nnlojet
    !   do i=1,max(nfjets, njets_nnlojet)
    !     if (i<=njets_nnlojet) print*, i, "NNLOJET:", pjets_nnlojet(:,i)
    !     if (i<=nfjets)        print*, i, "fastjet:", pfjets(:,i)
    !   end do
    !   read*,
    ! end if
    ! !>----- /DEBUG

  end subroutine cluster_fastjet


  !-----------------------------------------------------------------------------
  !> @brief
  !> Cluster with softdrop and store the returned jets in descending order of
  !> transverse momentum in kin%pjets. Wrapper using FastJet as the backend.
  !>
  !> Intended for validation only; no care has been given to performance.
  !> To avoid validating only for the configurations that pass soft-drop isolation,
  !> it's necessary to comment out the 'ipass=0; return' sections of apply_softdrop.
  !
  !> @param[in] npar kinematics specified by the number of particles
  !-----------------------------------------------------------------------------
  subroutine cluster_softdrop_fj(npar)
    use Softdrop_mod
    integer, intent(in) :: npar
    type(Kin_t), pointer :: kd
    double precision :: pproto(4,nproto_jet), pfjets(4,nproto_jet)
    integer :: i, nfjets
    double precision :: obs_val
    !>----- DEBUG vs. NNLOJET implementation
    ! logical :: qmismatch
    ! integer :: njets_nnlojet
    ! double precision, parameter :: sum_abs_threshold = 1d-11
    ! double precision :: sum_abs_delta, p_tmp(4)
    ! double precision :: pjets_nnlojet(4,nproto_jet), delta(4,nproto_jet)
    !>----- /DEBUG

    !>----- DEBUG: first run the NNLOJET clustering and store results
    ! clusterHist_jet = -1
    ! call cluster_jet()
    ! clusterHist_orig = clusterHist_jet
    ! njets_orig = njets_jet
    ! call recluster_jet()
    ! deallocate(clusterHist_orig)
    ! call sort_jet()
    ! njets_nnlojet = njets_jet
    ! do i=1,njets_jet
    !    pjets_nnlojet(:,i) = jets(pt_sort_jet(i))%p(:)
    ! end do
    !>----- /DEBUG

    !> prettify code
    kd => kin(npar)

    !----- copy over the momenta
    nproto_jet = 0
    do i = kd%ijets_lower, kd%ijets_upper
       nproto_jet = nproto_jet + 1
       if (size(pproto,2) .lt. nproto_jet) then
          write(*,*) "problem?"
       end if
       pproto(:,nproto_jet) = kd%p(:,i)
    end do
    if (nproto_jet .ne. kd%nproto) then
       print*, "cluster_fastjet: nproto don't match"
       stop
    end if
    ! call fastjet to run the algorithm
    ! returns jets sorted by pt, in descending order
    call fastjetsoftdrop(pproto,nproto_jet,R0_sdrop,DBLE(ip_jet),DBLE(ip_jet2_sdrop),beta_sdrop,zcut_sdrop,pfjets,nfjets)

    !> copy over result into local bufer and set up information arrays
    npar_jet   = npar
    njets_jet  = nfjets
    do i=1,nfjets
       jets(i)%isJet = 1
       jets(i)%p(:)  =         pfjets(:,i)
       jets(i)%pt2   = v1_pt2( pfjets(:,i) )
       jets(i)%y     = v1_y  ( pfjets(:,i) )
       jets(i)%phi   = v1_phi( pfjets(:,i) )
       !> already sorted (note: jet cuts can still kill entries!)
       pt_sort_jet(i) = i
    end do
    !> no clustering history available
    clusterHist_jet = -1

    !>----- DEBUG: now check fastjet vs NNLOJET clustering results
    ! qmismatch = .false.
    ! ! test # jets
    ! if ( nfjets /= njets_nnlojet ) then
    !    print*, "DEBUG: mismatch in number of reconstructed jets:", nfjets, njets_nnlojet
    !    qmismatch = .true.
    ! end if
    ! ! test momenta of jets
    ! delta = 0d0
    ! do i=1,njets_jet
    !    delta(:,i) = pjets_nnlojet(:,i) - pfjets(:,i)
    ! end do
    ! sum_abs_delta = sum( abs(delta) )
    ! if ( .not. qmismatch .and. sum_abs_delta > sum_abs_threshold ) then
    !    !print*, "DEBUG: mismatch in momenta of jets:", sum_abs_delta
    !    qmismatch = .true.
    !    ! try fixing it by swapping j1 & j2
    !    if (njets_jet == 2) then
    !       ! swap
    !       p_tmp(:) = pjets_nnlojet(:,1)
    !       pjets_nnlojet(:,1) = pjets_nnlojet(:,2)
    !       pjets_nnlojet(:,2) = p_tmp(:)
    !       ! recompute delta
    !       delta = 0d0
    !       do i=1,njets_jet
    !          delta(:,i) = pjets_nnlojet(:,i) - pfjets(:,i)
    !       end do
    !       sum_abs_delta = sum( abs(delta) )
    !       if (sum_abs_delta < sum_abs_threshold) then
    !          !print*, "DEBUG: fixed by a swap j1 <-> j2"
    !          qmismatch = .false.
    !       end if
    !    end if
    ! end if
    ! ! output is there is a mismatch
    ! if (qmismatch) then
    !    print*, "njets", nfjets, njets_nnlojet
    !    do i=1,max(nfjets, njets_nnlojet)
    !       if (i<=njets_nnlojet) print*, i, "NNLOJET:", pjets_nnlojet(:,i)
    !       if (i<=nfjets)        print*, i, "fastjet:", pfjets(:,i)
    !    end do
    !    read*,
    ! end if
    !>----- /DEBUG

  end subroutine cluster_softdrop_fj

#endif


  subroutine cluster_flavjet(Rsq, a)
    real(8), optional, intent(in) :: RSq, a
    real(8) :: RSq_val, diB_min, dij_min, alpha
    integer :: iB_min, ij_min(2)
    integer :: i,j,k

    !> Optional input for jet cone size
    if (present(Rsq)) then
      RSq_val = RSq
    else
      RSq_val = RconeSq
    end if

    !> Flavour-kt parameter
    if (present(a)) then
      alpha = a
    else
      alpha = flavkt_alpha   ! default value
    end if

    !> Initiate distance measures & clustering history
    do i=1,nproto_jet
      clusterHist_flavjet(i) = i
      diB(i) = del_iB(flavjets(i),alpha)
      do j=i+1,nproto_jet
        dij(i,j) = del_ij(flavjets(i),flavjets(j),alpha)
      end do
    end do

    !> perform the recombination algorithm
    njets_flavjet      = 0
    flav_njets_flavjet = 0

    do k=1,nproto_jet ! loop: maximum possible recombinations
      !> find minimum
      dij_min  = -1d0
      diB_min  = -1d0
      ij_min   = -1
      iB_min   = -1

      do i=1,nproto_jet
        if ( .not. flavjets(i)%isJet < 0 ) cycle ! not a proto-jet, next one!

        !> Find minimal beam distance
        if ( diB(i) < diB_min .or. diB_min < 0d0 ) then
          iB_min  = i
          diB_min = diB(i)
        end if

        !> Find minimal distance between proto-jets
        do j=i+1,nproto_jet
          if ( .not. flavjets(j)%isJet < 0 ) cycle ! not a proto-jet, next one!
          if ( dij(i,j) < dij_min .or. dij_min < 0d0 ) then
            dij_min = dij(i,j)
            ij_min = (/i,j/)
          end if
        end do
      end do

      !> Merge proto-jets with each other, or declare proto-jet as jet!
      if ( dij_min > 0d0  .and. dij_min < diB_min ) then
        !> dij is the smallest -> merge the two jets ('ij_min(2)' into 'ij_min(1)')
        call merge_flav(ij_min(1),ij_min(2))
        ! store clustering
        clusterHist_flavjet(ij_min(2)) = ij_min(1)
        ! update distance measures
        ! all beam distance measures changed -> put them in the loop too
        do i=1,nproto_jet
          if (.not. flavjets(i)%isJet < 0) cycle
          diB(i) = del_iB(flavjets(i),alpha)
          do j=i+1,nproto_jet
            dij(i,j) = del_ij(flavjets(i),flavjets(j),alpha)
          end do
        end do

      else
        !> beam distance is the smallest -> declare as jet
        flavjets(iB_min)%isJet = 1
        njets_flavjet = njets_flavjet + 1
        if (flavjets(iB_min)%isFlavoured) flav_njets_flavjet = flav_njets_flavjet + 1
        !> if final-state jets not included in beam distance, we need to update distances
        !> and this has to be done after iB_min has been declared as jet
        if ( flavkt_only_proto ) then
           do i=1,nproto_jet
              if (.not. flavjets(i)%isJet < 0) cycle
              diB(i) = del_iB(flavjets(i),alpha)
           end do
        end if
      end if

    end do

    contains


      !> Flavour-kt beam measure
      real(8) function del_iB(fj, alpha)
        type(Jet_t), intent(in) :: fj
        real(8), intent(in) :: alpha

        if (fj%isFlavoured) then
          !> fj is flavoured
          if (alpha /= 2d0) then
            del_iB = min(ptB(fj),ptBb(fj))**alpha * fj%pt2**(1d0-alpha/2d0)
          else
            del_iB = min(ptB(fj),ptBb(fj))**2
          end if
        else
          !> fj is not flavoured
          del_iB = fj%pt2
        end if

      end function del_iB


      !> beam scale for flavour-kt
      double precision function ptB(fj)
        type(Jet_t), intent(in) :: fj
        integer :: i
        real(8) :: boost_fac

        ptB = 0d0

        !> first the QCD partons
        do i=1,nproto_jet
          if ( flavkt_only_proto ) then
            if ( flavjets(i)%isJet >= 0 ) cycle  ! proto-jets (<0) only
          else
            if ( flavjets(i)%isJet == 0 ) cycle  ! both jets & proto-jets
          end if
          if ( fj%y > flavjets(i)%y ) then
            boost_fac = exp(flavjets(i)%y - fj%y)
          else
            boost_fac = 1d0
          end if
          ptB = ptB + sqrt(flavjets(i)%pt2)*boost_fac
        end do

        !> do not include non-QCD particles
        if ( .not. flavkt_include_colourless ) return

        if ( flavkt_sum_nonqcd ) then
           !> sum nonQCD particles
           if ( fj%y > nonQCDsum%y ) then
              boost_fac = exp(nonQCDsum%y - fj%y)
           else
              boost_fac = 1d0
           end if
           !> use ET
           ptB = ptB + sqrt(nonQCDsum%pt2 + nonQCDsum%m2)*boost_fac
        else
           !> include them individually
           do i=1,nonQCDvecsize
              if ( fj%y > nonQCDvec(i)%y ) then
                 boost_fac = exp(nonQCDvec(i)%y - fj%y)
              else
                 boost_fac = 1d0
              end if
              ptB = ptB + sqrt(nonQCDvec(i)%pt2)*boost_fac
           end do
        end if


      end function ptB


      double precision function ptBb(fj)
        type(Jet_t), intent(in) :: fj
        integer :: i
        real(8) :: boost_fac

        ptBb = 0d0

        !> first the QCD partons
        do i=1,nproto_jet
          if ( flavkt_only_proto ) then
            if ( flavjets(i)%isJet >= 0 ) cycle  ! proto-jets (<0) only
          else
            if ( flavjets(i)%isJet == 0 ) cycle  ! both jets & proto-jets
          end if
          if ( flavjets(i)%y > fj%y ) then
            boost_fac = exp(fj%y - flavjets(i)%y)
          else
            boost_fac = 1d0
          end if
          ptBb = ptBb + sqrt(flavjets(i)%pt2)*boost_fac
        end do

        !> do not include non-QCD particles if alt distance
        if ( .not. flavkt_include_colourless ) return


        if ( flavkt_sum_nonqcd ) then
           !> sum nonQCD particles
           if ( nonQCDsum%y > fj%y  ) then
              boost_fac = exp(fj%y - nonQCDsum%y)
           else
              boost_fac = 1d0
           end if
           !> use ET
           ptBb = ptBb + sqrt(nonQCDsum%pt2 + nonQCDsum%m2)*boost_fac
        else
           !> include them individually
           do i=1,nonQCDvecsize
              if ( nonQCDvec(i)%y > fj%y ) then
                 boost_fac = exp(fj%y - nonQCDvec(i)%y)
              else
                 boost_fac = 1d0
              end if
              ptBb = ptBb + sqrt(nonQCDvec(i)%pt2)*boost_fac
           end do
        end if

      end function ptBb

      !> Flavour-kt distance measure
      real(8) function del_ij(fj1, fj2, alpha)
        use Constants_mod, only: pi
        type(Jet_t), intent(in) :: fj1, fj2
        real(8), intent(in) :: alpha
        real(8) :: del_phi, del_y, deltaRSq

        del_y   = fj1%y - fj2%y
        del_phi = abs(fj1%phi - fj2%phi)
        if ( del_phi > pi ) del_phi = 2d0*pi - del_phi
        deltaRSq = del_y**2 + del_phi**2

        if ( (fj1%pt2 < fj2%pt2 .and. fj1%isFlavoured) .or.  &
           & (fj2%pt2 < fj1%pt2 .and. fj2%isFlavoured)) then
          !> Softer of fj1 and fj2 is flavoured
          if (alpha /= 2d0) then
            del_ij = max(fj1%pt2, fj2%pt2)**(alpha/2d0) * &
                   & min(fj1%pt2, fj2%pt2)**(1d0-alpha/2d0)
          else ! alpha = 2
            del_ij = max(fj1%pt2, fj2%pt2)
          end if
        else
          !> Softer of fj1 and fj2 is flavourless
          del_ij = min(fj1%pt2, fj2%pt2)
        end if
        del_ij = del_ij*(deltaRSq/Rsq_val)

      end function del_ij

      !> Proto-jet merger routine
      subroutine merge_flav(i,j)
        use Flavour_mod, only: qKeepEvenTagged_flav
        integer, intent(in) :: i,j
        integer :: k

        !> update kinematics
        flavjets(i)%p   = flavjets(i)%p + flavjets(j)%p
        flavjets(i)%pt2 = v1_pt2( flavjets(i)%p )
        flavjets(i)%y   = v1_y(   flavjets(i)%p )
        flavjets(i)%phi = v1_phi( flavjets(i)%p )

        !> Add flavour-tagged quark numbers
        flavjets(i)%nflav_q  = flavjets(i)%nflav_q  + flavjets(j)%nflav_q
        flavjets(i)%nflav_qb = flavjets(i)%nflav_qb + flavjets(j)%nflav_qb

        !> Is the resulting jet tagged?
        !> isFlavoured = .true.  <--> odd number of flavoured quarks
        !> isFlavoured = .false. <--> even number of flavoured quarks
        if ( modulo(flavjets(i)%nflav_q + flavjets(i)%nflav_qb, 2) == 0 ) then
          flavjets(i)%isFlavoured = .false.
        else
          flavjets(i)%isFlavoured = .true.
        end if

        !> Or use regular flavour-kt instead of even-tag exclusion?
        if ( qKeepEvenTagged_flav() ) then
          if (flavjets(i)%nflav_q /= flavjets(i)%nflav_qb) then
            flavjets(i)%isFlavoured = .true.
          else
            flavjets(i)%isFlavoured = .false.
          end if
        end if

        !> Eliminate jet 'j' that has been merged into 'i'
        flavjets(j)%isJet = 0

      end subroutine merge_flav

  end subroutine cluster_flavjet


  !-----------------------------------------------------------------------------
  !> @brief
  !> Apply jet cuts (rejecting jets not the event!)
  !
  !> @param[in] RSq optional argument to override the Rcone value (squared!)
  !> @param[out] njets optional argument to get the # of reconstructed jets
  !> @param[out] ptjets optional argument to get the pt's of the jets
  !-----------------------------------------------------------------------------
  subroutine applyCuts_jet()
    use Flavour_mod, only: isActive_flav
    integer :: i, k
    double precision :: obs_val

    do i=1,nproto_jet
      if ( .not. jets(i)%isJet > 0 ) cycle ! not a jet
      do k=1,n_obsj
        if ( .not. list_obsj(k)%qactive ) cycle
        if ( list_obsj(k)%qflavobs .and. .not.jets(i)%isFlavoured) cycle
        if ( isExtraj_obs(k) ) cycle  ! extra cuts are applied *manually*
        ! if ( .not. list_obsj(k)%qactive ) then
        !   print*, "applyCuts_jet: inactive [",k,"]", njets_jet
        !   cycle
        ! end if
        ! if ( isExtraj_obs(k) ) then
        !   print*, "applyCuts_jet: extra [",k,"]", njets_jet
        !   cycle
        ! end if
        obs_val = eval_obsj(k, npar_jet, jets(i)%p)
        ! print*, "applyCuts_jet: obs_val [",k,"]", obs_val
        if ( .not. qpass_jet(k,obs_val) ) then
          ! print*, "applyCuts_jet: kill", i, "[",k,"]", njets_jet, "->", (njets_jet - 1)
          jets(i)%isJet = 0
          clusterHist_jet(i) = 0
          njets_jet = njets_jet - 1
          if ( isActive_flav() ) then
            if ( jets(i)%isFlavoured )  flav_njets_jet = flav_njets_jet - 1
          end if

          exit
        end if
      end do
    end do

  end subroutine applyCuts_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> Sort the jets in descending order of pt
  !> result of the sorting is stored in the "pt_sort_jet" array:
  !> jets( pt_sort_jet(1) ) = leading jet, ...
  !-----------------------------------------------------------------------------
  subroutine sort_jet()
    integer :: i,k
    double precision :: pt2_max
    integer :: i_max

    pt_sort_jet = 0
    do k=1,njets_jet
      ! find highest pt
      pt2_max = -1d0
      i_max  = -1
      do i=1,nproto_jet
        ! not a jet or already written out
        if ( .not. jets(i)%isJet > 0 .or. jets(i)%isJet == 2 ) cycle
        if ( jets(i)%pt2 > pt2_max ) then
          pt2_max = jets(i)%pt2
          i_max   = i
        end if
      end do
      ! write out
      !print*, "pt sort:", k, i_max, pt2_max
      jets(i_max)%isJet = 2  ! flag with "2" for sorted jets
      pt_sort_jet(k) = i_max
    end do
    !print*, repeat('=',80)

  end subroutine sort_jet

  !-----------------------------------------------------------------------------
  !> @brief
  !> Sort the jets in descending order of energy (to use in epem processes only)
  !> result of the sorting is stored in the "energy_sort_jet" array:
  !> jets( energy_sort_jet(1) ) = leading jet, ...
  !-----------------------------------------------------------------------------
  subroutine sort_jet_energy()
    integer :: i,k
    double precision :: e_max
    integer :: i_max

    energy_sort_jet = 0
    do k=1,njets_jet
      ! find highest energy
      e_max = -1d0
      i_max  = -1
      do i=1,nproto_jet
        ! not a jet or already written out
        if ( .not. jets(i)%isJet > 0 .or. jets(i)%isJet == 2 ) cycle
        if ( jets(i)%p(4) > e_max ) then
          e_max = jets(i)%p(4) !SC: 4 should be energy
          i_max   = i
        end if
      end do
      ! write out
      !print*, "energy sort:", k, i_max, e_max
      jets(i_max)%isJet = 2  ! flag with "2" for sorted jets
      energy_sort_jet(k) = i_max
    end do
    !print*, repeat('=',80)

  end subroutine sort_jet_energy

  !--------------------------!
  !----- leptons (1-4)  -----!
  !--------------------------!
  !> ordering:
  !>   l1: npar-1  (next-to-last entry)
  !>   l2: npar    (last entry)
  !>   l3: npar-3  (next-to-next-to-next-to-last entry)
  !>   l4: npar-2  (next-to-next-to-last entry)
  !
  double precision function eval_pt_lep(npar, i)
    integer, intent(in) :: npar, i
    select case(i)
    case(1)
      eval_pt_lep = v1_pt(kin(npar)%p(:,npar-1))
    case(2)
      eval_pt_lep = v1_pt(kin(npar)%p(:,npar))
    case(3)
      eval_pt_lep = v1_pt(kin(npar)%p(:,npar-3))
    case(4)
      eval_pt_lep = v1_pt(kin(npar)%p(:,npar-2))
    case default
      print*, "eval_pt_lep: invalid index: ", i
      stop
    end select
  end function eval_pt_lep
  !
  double precision function eval_E_lep(npar, i)
    integer, intent(in) :: npar, i
    select case(i)
    case(1)
      eval_E_lep = kin(npar)%p(4,npar-1)
    case(2)
      eval_E_lep = kin(npar)%p(4,npar)
    case(3)
      eval_E_lep = kin(npar)%p(4,npar-3)
    case(4)
      eval_E_lep = kin(npar)%p(4,npar-2)
    case default
      print*, "eval_E_lep: invalid index: ", i
      stop
    end select
  end function eval_E_lep
  !
  double precision function eval_y_lep(npar, i) ! same as eta
    integer, intent(in) :: npar, i
    select case(i)
    case(1)
      eval_y_lep = v1_y(kin(npar)%p(:,npar-1))
    case(2)
      eval_y_lep = v1_y(kin(npar)%p(:,npar))
    case(3)
      eval_y_lep = v1_y(kin(npar)%p(:,npar-3))
    case(4)
      eval_y_lep = v1_y(kin(npar)%p(:,npar-2))
    case default
      print*, "eval_y_lep: invalid index: ", i
      stop
    end select
  end function eval_y_lep
  !
  double precision function eval_dR_j1_lep(npar, i)
    integer, intent(in) :: npar, i
    select case(i)
    case(1)
      eval_dR_j1_lep = v2_delta_R( kin(npar)%pjets(:,1),  &
                                 & kin(npar)%p(:,npar-1) )
    case(2)
      eval_dR_j1_lep = v2_delta_R( kin(npar)%pjets(:,1),  &
                                 & kin(npar)%p(:,npar) )
    case(3)
      eval_dR_j1_lep = v2_delta_R( kin(npar)%pjets(:,1),  &
                                 & kin(npar)%p(:,npar-3) )
    case(4)
      eval_dR_j1_lep = v2_delta_R( kin(npar)%pjets(:,1),  &
                                 & kin(npar)%p(:,npar-2) )
    case default
      print*, "eval_dR_j1_lep: invalid index: ", i
      stop
    end select
  end function eval_dR_j1_lep

  !----- lepton 1 (next-to-last entry)
  double precision function eval_lp_l1(npar)
    ! Lepton projection variable Eq. 3 [1104.3829]
    integer, intent(in) :: npar
    double precision, dimension(2) :: pt_V,pt_l
    integer :: i
    do i=1,2
      pt_V(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
      pt_l(i) = kin(npar)%p(i,npar-1)
    end do
    eval_lp_l1 = (pt_V(1)*pt_l(1)+pt_V(2)*pt_l(2))/(pt_V(1)**2+pt_V(2)**2)
  end function eval_lp_l1
  !----- lepton 2 (last entry)
  double precision function eval_lp_l2(npar)
    ! Lepton projection variable Eq. 3 [1104.3829]
    integer, intent(in) :: npar
    double precision, dimension(2) :: pt_V,pt_l
    integer :: i
    do i=1,2
      pt_V(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
      pt_l(i) = kin(npar)%p(i,npar)
    end do
    eval_lp_l2 = (pt_V(1)*pt_l(1)+pt_V(2)*pt_l(2))/(pt_V(1)**2+pt_V(2)**2)
  end function eval_lp_l2


  double precision function eval_epem_costh_ej1(npar)
    integer, intent(in) :: npar
    double precision :: pi(1:4),pj(1:4),cos_ij,Emax,E
    integer i,imax

    !> Find the highest energy jet
    Emax=-1d0
    do i=1,kin(npar)%njets
       E=kin(npar)%pjets(4,i)
       if(E.gt.Emax) then
          Emax = E
          imax = i
       endif
    enddo

    !> leading jet
    pi = kin(npar)%pjets(:,imax)
    !> electron momentum
    pj = kin(npar)%p(:,2)
    !> the angle
    cos_ij = dot_eucl(pi(1: 3), pj(1: 3))  &
         &        / sqrt( dot_eucl(pi(1: 3), pi(1: 3)) )  &
         &        / sqrt( dot_eucl(pj(1: 3), pj(1: 3)) )
    !> only positive values
    eval_epem_costh_ej1 = abs(cos_ij)
  end function eval_epem_costh_ej1

  double precision function eval_epem_costh_en3j(npar)
    integer, intent(in) :: npar
    double precision :: pj1(1:4),pj2(1:4),pi(1:3),pj(1:4),cos_ij
    !> leading jet
    pj1 = kin(npar)%pjets(:,1)
    !> subleading jet
    pj2 = kin(npar)%pjets(:,2)
    !> cross product j1xj2
    pi(1)=pj1(2)*pj2(3)-pj1(3)*pj2(2)
    pi(2)=pj1(3)*pj2(1)-pj1(1)*pj2(3)
    pi(3)=pj1(1)*pj2(2)-pj1(2)*pj2(1)
    !> electron momentum
    pj = kin(npar)%p(:,2)
    !> the angle
    cos_ij = dot_eucl(pi(1: 3), pj(1: 3))  &
         &        / sqrt( dot_eucl(pi(1: 3), pi(1: 3)) )  &
         &        / sqrt( dot_eucl(pj(1: 3), pj(1: 3)) )
    eval_epem_costh_en3j = abs(cos_ij)
  end function eval_epem_costh_en3j


  double precision function eval_epem_chi(npar)
    use Constants_mod
    integer, intent(in) :: npar
    double precision :: pj1(1:4),pj2(1:4),pe(1:4),pin1(1:3),pj(1:3),cos_ij
    double precision :: val,Emax,E
    integer i,imax,j

    !> Find the highest energy jet
    Emax=-1d0
    do i=1,kin(npar)%njets
       E=kin(npar)%pjets(4,i)
       if(E.gt.Emax) then
          Emax = E
          imax = i
       endif
    enddo

    if(imax.eq.1) then
       j=2
    else
       j=1
    endif

    !> leading jet
    pj1 = kin(npar)%pjets(:,imax)
    !> subleading jet
    pj2 = kin(npar)%pjets(:,j)
    !> cross product j1xj2
    pin1(1)=pj1(2)*pj2(3)-pj1(3)*pj2(2)
    pin1(2)=pj1(3)*pj2(1)-pj1(1)*pj2(3)
    pin1(3)=pj1(1)*pj2(2)-pj1(2)*pj2(1)
    !> electron momentum
    pe = kin(npar)%p(:,2)
    !> cross product j1xe
    pj(1)=pj1(2)*pe(3)-pj1(3)*pe(2)
    pj(2)=pj1(3)*pe(1)-pj1(1)*pe(3)
    pj(3)=pj1(1)*pe(2)-pj1(2)*pe(1)

    !> the angle
    cos_ij = dot_eucl(pin1(1: 3), pj(1: 3))  &
         &        / sqrt( dot_eucl(pin1(1: 3), pin1(1: 3)) )  &
         &        / sqrt( dot_eucl(pj(1: 3), pj(1: 3)) )

    val = acos(cos_ij)
    !> range 0<val<pi/2
    if(val.gt.pi/2d0) val = pi - val
    if (val.gt.pi/2d0 .or. val.lt.0d0) then
       write(*,*) val
       stop
    endif
    eval_epem_chi = val
  end function eval_epem_chi


  !----- C parameter in ep em
  double precision function eval_epem_C(npar)
    integer, intent(in) :: npar
    double precision :: t11,t12,t13,t22,t23,t33
    double precision :: Cpar
    t11=theta(1,1,npar)
    t12=theta(1,2,npar)
    t13=theta(1,3,npar)
    t22=theta(2,2,npar)
    t23=theta(2,3,npar)
    t33=theta(3,3,npar)
    Cpar=-t12**2-t13**2-t23**2+t11*t22+t11*t33+t22*t33
    eval_epem_C = 3d0*Cpar
  end function eval_epem_C

  !----- D parameter in ep em
  double precision function eval_epem_D(npar)
    integer, intent(in) :: npar
    double precision :: t11,t12,t13,t22,t23,t33
    double precision :: Dpar
    t11=theta(1,1,npar)
    t12=theta(1,2,npar)
    t13=theta(1,3,npar)
    t22=theta(2,2,npar)
    t23=theta(2,3,npar)
    t33=theta(3,3,npar)
    Dpar=t11*t22*t33-t11*t23**2-t22*t13**2-t33*t12**2+2d0*t12*t13*t23
    Dpar=27d0*Dpar
  end function eval_epem_D



  !----- ordering the four lepton system in H --> 4l according to pt of leptons

  !> this routine sets the indices of 1st, 2nd, 3rd, 4th lepton
  subroutine set_idx_4l(npar)
    integer, intent(in) :: npar
    double precision :: pt_lep(1:4), pt_max
    integer :: i,j, order(1:4)
    !> get pt's
    pt_lep(1) = eval_obs(id_pt_l1, npar)
    pt_lep(2) = eval_obs(id_pt_l2, npar)
    pt_lep(3) = eval_obs(id_pt_l3, npar)
    pt_lep(4) = eval_obs(id_pt_l4, npar)
    !> sort
    do i=1,4
      pt_max   = -1d0
      order(i) = -1
      do j=1,4
        if ( any(order(1:i)==j) ) cycle
        if ( pt_lep(j) > pt_max ) then
          pt_max = pt_lep(j)
          order(i) = j
        end if
      end do
    end do
    !> copy & store
    list_cache(id_idx_4l_1st)%value = order(1)
    list_cache(id_idx_4l_2nd)%value = order(2)
    list_cache(id_idx_4l_3rd)%value = order(3)
    list_cache(id_idx_4l_4th)%value = order(4)

    list_cache(id_idx_4l_1st)%qcached = .true.
    list_cache(id_idx_4l_2nd)%qcached = .true.
    list_cache(id_idx_4l_3rd)%qcached = .true.
    list_cache(id_idx_4l_4th)%qcached = .true.
  end subroutine set_idx_4l

  double precision function eval_pt_4l_nth(npar, i)
    integer, intent(in) :: npar, i
    integer :: idx
    !> get index
    select case (i)
    case (1)
      idx = INT( eval_obs(id_idx_4l_1st, npar) )
    case (2)
      idx = INT( eval_obs(id_idx_4l_2nd, npar) )
    case (3)
      idx = INT( eval_obs(id_idx_4l_3rd, npar) )
    case (4)
      idx = INT( eval_obs(id_idx_4l_4th, npar) )
    end select
    !> get pt
    select case (idx)
    case (1)
      eval_pt_4l_nth = eval_obs(id_pt_l1, npar)
    case (2)
      eval_pt_4l_nth = eval_obs(id_pt_l2, npar)
    case (3)
      eval_pt_4l_nth = eval_obs(id_pt_l3, npar)
    case (4)
      eval_pt_4l_nth = eval_obs(id_pt_l4, npar)
    end select
  end function eval_pt_4l_nth

  double precision function eval_y_4l_nth(npar, i) ! same as eta
    integer, intent(in) :: npar, i
    integer :: idx
    !> get index
    select case (i)
    case (1)
      idx = INT( eval_obs(id_idx_4l_1st, npar) )
    case (2)
      idx = INT( eval_obs(id_idx_4l_2nd, npar) )
    case (3)
      idx = INT( eval_obs(id_idx_4l_3rd, npar) )
    case (4)
      idx = INT( eval_obs(id_idx_4l_4th, npar) )
    end select
    !> get rapidity
    select case (idx)
    case (1)
      eval_y_4l_nth = eval_obs(id_y_l1, npar)
    case (2)
      eval_y_4l_nth = eval_obs(id_y_l2, npar)
    case (3)
      eval_y_4l_nth = eval_obs(id_y_l3, npar)
    case (4)
      eval_y_4l_nth = eval_obs(id_y_l4, npar)
    end select
  end function eval_y_4l_nth

  ! angular separation between j1 and the i_th lepton ordered by their pT
  double precision function eval_dR_j1_4l_nth(npar, i)
    integer, intent(in) :: npar, i
    integer :: idx
    !> get index
    select case (i)
    case (1)
      idx = INT( eval_obs(id_idx_4l_1st, npar) )
    case (2)
      idx = INT( eval_obs(id_idx_4l_2nd, npar) )
    case (3)
      idx = INT( eval_obs(id_idx_4l_3rd, npar) )
    case (4)
      idx = INT( eval_obs(id_idx_4l_4th, npar) )
    end select
    !> get dR
    eval_dR_j1_4l_nth = eval_dR_j1_lep(npar, idx)
  end function eval_dR_j1_4l_nth


  !----- ordering the two lepton system in H --> Z/gamma* gamma --> 2l gamma according to pt of leptons

  !> this routine sets the indices of 1st, 2nd lepton
  subroutine set_idx_2l1p(npar)
    integer, intent(in) :: npar
    double precision :: pt_lep(1:2), pt_max
    integer :: i,j, order(1:2)
    !> get pt's
    pt_lep(1) = eval_obs(id_pt_l4, npar)
    pt_lep(2) = eval_obs(id_pt_l1, npar)
    !> sort
    do i=1,2
      pt_max   = -1d0
      order(i) = -1
      do j=1,2
        if ( any(order(1:i)==j) ) cycle
        if ( pt_lep(j) > pt_max ) then
          pt_max = pt_lep(j)
          order(i) = j
        end if
      end do
    end do
    !> copy & store
    list_cache(id_idx_2l1p_1stl)%value = order(1)
    list_cache(id_idx_2l1p_2ndl)%value = order(2)

    list_cache(id_idx_2l1p_1stl)%qcached = .true.
    list_cache(id_idx_2l1p_2ndl)%qcached = .true.
  end subroutine set_idx_2l1p

  double precision function eval_pt_2l1p_nthl(npar, i)
    integer, intent(in) :: npar, i
    integer :: idx
    !> get index
    select case (i)
    case (1)
      idx = INT( eval_obs(id_idx_2l1p_1stl, npar) )
    case (2)
      idx = INT( eval_obs(id_idx_2l1p_2ndl, npar) )
    end select
    !> get pt
    select case (idx)
    case (1)
      eval_pt_2l1p_nthl = eval_obs(id_pt_l4, npar)
    case (2)
      eval_pt_2l1p_nthl = eval_obs(id_pt_l1, npar)
    end select
  end function eval_pt_2l1p_nthl

  double precision function eval_y_2l1p_nthl(npar, i) ! same as eta

    integer, intent(in) :: npar, i
    integer :: idx
    !> get index
    select case (i)
    case (1)
      idx = INT( eval_obs(id_idx_2l1p_1stl, npar) )
    case (2)
      idx = INT( eval_obs(id_idx_2l1p_2ndl, npar) )
    end select
    !> get rapidity
    select case (idx)
    case (1)
      eval_y_2l1p_nthl = eval_obs(id_y_l4, npar)
    case (2)
      eval_y_2l1p_nthl = eval_obs(id_y_l1, npar)
    end select
  end function eval_y_2l1p_nthl


  !----- leading & sub-leading photon / leptons in Z (last two entries)

  !> this routine sets the indices of which is the leading/sub-leading one
  recursive subroutine set_idx_2l(npar)
    integer, intent(in) :: npar
    double precision :: pt_l1, pt_l2
    double precision :: rnd
    !> threshold = 1d-X -> require at least ~ X digit agreement before rand
    double precision, parameter :: threshold = 1d-7
    integer :: npar_from
    !integer :: idx1_old, idx2_old, idx1_new, idx2_new
    !> get pt's
    pt_l1 = eval_obs(id_pt_l1, npar)
    pt_l2 = eval_obs(id_pt_l2, npar)
    !> get mapping situation
    npar_from = kin(npar)%npar_from

    ! print*, ">>>>> set_idx_2l", npar, ",", npar_from
    ! print*, "pt_l1", pt_l1
    ! print*, "pt_l2", pt_l2
    ! print*, "y_l1 ", eval_obs(id_y_l1, npar)
    ! print*, "y_l2 ", eval_obs(id_y_l2, npar)

    if ( abs((pt_l1-pt_l2)/(pt_l1+pt_l2)) > threshold .or. npar > 4 ) then
      !> if they differ by more than the threshold we use the normal ordering
      !> if I'm in a 2->n configuration with n>2 we never randomise
      if (pt_l1 > pt_l2) then
        list_cache(id_idx_2l_1st)%value = DBLE(1)
        list_cache(id_idx_2l_2nd)%value = DBLE(2)
      else
        list_cache(id_idx_2l_1st)%value = DBLE(2)
        list_cache(id_idx_2l_2nd)%value = DBLE(1)
      end if
    else
      !> if the pt's are the "same" the assignment becomes ambiguous
      if ( npar < npar_from ) then
        !> we're in a subtraction term
        !>  => determine assignment from real-emission kinemtics
        ! print*, "JUMP UP", npar_from
        call clearCache_obs()
        call set_idx_2l(npar_from)
        call clearCache_obs()
      else
        !> out of options
        !>  => randomly choose an assignemnt
        call random_number(rnd)
        ! print*, "rnd", rnd
        if (rnd < 0.5d0) then
          list_cache(id_idx_2l_1st)%value = DBLE(1)
          list_cache(id_idx_2l_2nd)%value = DBLE(2)
        else
          list_cache(id_idx_2l_1st)%value = DBLE(2)
          list_cache(id_idx_2l_2nd)%value = DBLE(1)
        end if
      end if
    end if
    list_cache(id_idx_2l_1st)%qcached = .true.
    list_cache(id_idx_2l_2nd)%qcached = .true.
    ! print*, "idx1", INT( list_cache(id_idx_2l_1st)%value )
    ! print*, "idx2", INT( list_cache(id_idx_2l_2nd)%value )
    ! read*,

    !> debugging
    ! if (npar_max-npar .eq. 1) then
    !   idx1_old = INT( list_cache(id_idx_2l_1st)%value )
    !   idx2_old = INT( list_cache(id_idx_2l_2nd)%value )
    !   call clearCache_obs()
    !   call set_idx_2l(npar_max)
    !   call clearCache_obs()
    !   idx1_new = INT( list_cache(id_idx_2l_1st)%value )
    !   idx2_new = INT( list_cache(id_idx_2l_2nd)%value )
    !   if (idx1_new /= idx1_old) then
    !     print*, "-----------------------------------------"
    !     print*, "old", idx1_old, idx2_old
    !     print*, "new", idx1_new, idx2_new
    !     print*, "-----------------------------------------"
    !     call print_momenta(npar_max)
    !     call print_momenta(npar)
    !     read*,
    !   end if
    ! end if

  end subroutine set_idx_2l

  double precision function eval_pt_2l_nth(npar, i)
    integer, intent(in) :: npar, i
    integer :: idx
    !> get index
    select case (i)
    case (1)
      idx = INT( eval_obs(id_idx_2l_1st, npar) )
    case (2)
      idx = INT( eval_obs(id_idx_2l_2nd, npar) )
    end select
    !> get pt
    select case (idx)
    case (1)
      eval_pt_2l_nth = eval_obs(id_pt_l1, npar)
    case (2)
      eval_pt_2l_nth = eval_obs(id_pt_l2, npar)
    end select
  end function eval_pt_2l_nth

  double precision function eval_y_2l_nth(npar, i) ! same as eta
    integer, intent(in) :: npar, i
    integer :: idx
    !> get index
    select case (i)
    case (1)
      idx = INT( eval_obs(id_idx_2l_1st, npar) )
    case (2)
      idx = INT( eval_obs(id_idx_2l_2nd, npar) )
    end select
    !> get rapidity
    select case (idx)
    case (1)
      eval_y_2l_nth = eval_obs(id_y_l1, npar)
    case (2)
      eval_y_2l_nth = eval_obs(id_y_l2, npar)
    end select
  end function eval_y_2l_nth


  double precision function eval_deltaphi_l1l2(npar)
    integer, intent(in) :: npar
    eval_deltaphi_l1l2 = v2_delta_phi( kin(npar)%p(:,npar) , &
                                     & kin(npar)%p(:,npar-1) )
  end function eval_deltaphi_l1l2

  double precision function eval_deltay_l1l2(npar)
    integer, intent(in) :: npar
    double precision :: y_g1, y_g2
    y_g1 = eval_obs(id_y_2l_1st, npar)  ! leading
    y_g2 = eval_obs(id_y_2l_2nd, npar)  ! sub-leading
    eval_deltay_l1l2 = y_g1 - y_g2  ! no abs(...) !
  end function eval_deltay_l1l2

  double precision function eval_abscosthetastar_eta(npar)
    integer, intent(in) :: npar
    double precision :: y_g1, y_g2
    y_g1 = eval_obs(id_y_gam1, npar)  ! leading
    y_g2 = eval_obs(id_y_gam2, npar)  ! sub-leading
    eval_abscosthetastar_eta = dtanh(abs((y_g1-y_g2))/2d0)
  end function eval_abscosthetastar_eta

  double precision function eval_ptt_l1l2(npar)
    integer, intent(in) :: npar
    !> in the ATLAS paper, it sounds like taking the 3-momenta but that's wrong.
    !> only the transverse component (x,y)
    double precision :: pP(2), pM(2), vpPM, vpMM
    integer :: i
    pP = kin(npar)%p(1:2,npar-1) + kin(npar)%p(1:2,npar)
    pM = kin(npar)%p(1:2,npar-1) - kin(npar)%p(1:2,npar)
    vpPM = 0d0
    vpMM = 0d0
    do i=1,2
      vpPM = vpPM + pP(i)*pM(i)
      vpMM = vpMM + pM(i)**2
    end do
    pP = pP - (vpPM/vpMM) * pM  ! orthogonal component w.r.t. pM axis
    eval_ptt_l1l2 = 0d0
    do i=1,2
      eval_ptt_l1l2 = eval_ptt_l1l2 + pP(i)**2
    end do
    eval_ptt_l1l2 = sqrt(eval_ptt_l1l2)
  end function eval_ptt_l1l2

  ! transverse component of p_Tgg wrt thrust axis of diphoton system - this is what ATLAS calls a_T
  double precision function eval_absptt_l1l2(npar)
    integer, intent(in) :: npar
    integer :: i
    type(Kin_t), pointer :: kd
    double precision :: abs_t
    kd => kin(npar)
    ! i = id of first photon (ordering gives relative minus sign; taking absolute value at end)
    i = npar - 1
    abs_t = sqrt((kd%p(1,i)-kd%p(1,i+1))**2 + (kd%p(2,i)-kd%p(2,i+1))**2)
    eval_absptt_l1l2 = 2d0*(kd%p(1,i) * kd%p(2,i+1) - kd%p(2,i) * kd%p(1,i+1))
    eval_absptt_l1l2 = abs(eval_absptt_l1l2)
    eval_absptt_l1l2 = eval_absptt_l1l2 / abs_t

  end function eval_absptt_l1l2

  ! absolute value of a_T variable defined in arXiv:0807.4956 - i.e. |ptt| (above) for dphigg > pi/2, and |pt_gg| for dphigg < pi/2
  double precision function eval_absat_l1l2(npar)
    use Constants_mod
    integer, intent(in) :: npar
    double precision :: dphi
    dphi = eval_deltaphi_l1l2(npar)
    if ( dphi .gt. pi/2d0) then
       eval_absat_l1l2 = eval_absptt_l1l2(npar)
    else
       eval_absat_l1l2 = eval_pt_l1l2(npar)
    end if
  end function eval_absat_l1l2

  double precision function eval_deltaR_l1l2(npar)
    integer, intent(in) :: npar
    eval_deltaR_l1l2 = v2_delta_R( kin(npar)%p(:,npar) , kin(npar)%p(:,npar-1) )
  end function eval_deltaR_l1l2

  double precision function eval_pt_l1l2(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_pt_l1l2 = v1_pt(pV)
  end function eval_pt_l1l2

  double precision function eval_ptavg_l1l2(npar)
    integer, intent(in) :: npar
    double precision :: pt1, pt2
    pt1 = eval_obs(id_pt_2l_1st, npar)
    pt2 = eval_obs(id_pt_2l_2nd, npar)
    eval_ptavg_l1l2 = (pt1+pt2)/2d0
  end function eval_ptavg_l1l2

  double precision function eval_ptavg_geom_l1l2(npar)
    integer, intent(in) :: npar
    double precision :: pt1, pt2
    pt1 = eval_obs(id_pt_2l_1st, npar)
    pt2 = eval_obs(id_pt_2l_2nd, npar)
    eval_ptavg_geom_l1l2 = sqrt(pt1*pt2)
  end function eval_ptavg_geom_l1l2

  double precision function eval_deltaphi_lepton_jet(npar, lep, jet)
    integer, intent(in) :: npar, lep, jet
    integer :: plep
    select case(lep)
    case(1)
      plep = npar-1
    case(2)
      plep = npar
    case(3)
      plep = npar-3
    case(4)
      plep = npar-2
    case default
      print*, "eval_pt_lep: invalid index: ", lep
      stop
   end select
   eval_deltaphi_lepton_jet = v2_delta_phi(kin(npar)%p(:,plep) , kin(npar)%pjets(:,jet))

 end function eval_deltaphi_lepton_jet
  double precision function eval_deltaphi_photon_j1(npar)

    integer, intent(in) :: npar
    eval_deltaphi_photon_j1 = v2_delta_phi(kin(npar)%p(:,npar), kin(npar)%pjets(:,1) )
  end function eval_deltaphi_photon_j1

  double precision function eval_deltaphi_Vj1(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_deltaphi_Vj1 = v2_delta_phi(pV , kin(npar)%pjets(:,1) )
  end function eval_deltaphi_Vj1

  double precision function eval_deltaphi_Vj12(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    double precision, dimension(4) :: pj12
    integer :: i
    do i=1,4
      pV(i)   = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
      pj12(i) = kin(npar)%pjets(i,1) + kin(npar)%pjets(i,2)
    end do
    eval_deltaphi_Vj12 = v2_delta_phi(pV , pj12)
  end function eval_deltaphi_Vj12

  double precision function eval_deltay_Vj1(npar)
    integer, intent(in) :: npar
    double precision :: yV, yj1
    yV  = eval_obs(id_y_V, npar)
    yj1 = eval_obs(id_y_j1, npar)
    eval_deltay_Vj1 = abs(yV-yj1)
  end function eval_deltay_Vj1

  double precision function eval_dR_Vj1(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_dR_Vj1 = v2_delta_R(pV , kin(npar)%pjets(:,1) )
  end function eval_dR_Vj1

  double precision function eval_dR_Vj2(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_dR_Vj2 = v2_delta_R(pV , kin(npar)%pjets(:,2) )
  end function eval_dR_Vj2

  double precision function eval_ydiff_Vj1(npar)
    integer, intent(in) :: npar
    double precision :: deltay
    deltay = eval_obs(id_deltay_Vj1, npar)
    eval_ydiff_Vj1 = deltay / 2d0
  end function eval_ydiff_Vj1

  double precision function eval_ysum_Vj1(npar)
    integer, intent(in) :: npar
    double precision :: yV, yj1
    yV  = eval_obs(id_y_V, npar)
    yj1 = eval_obs(id_y_j1, npar)
    eval_ysum_Vj1 = abs(yV+yj1) / 2d0
  end function eval_ysum_Vj1

  subroutine set_Collins_Soper(npar)
    use Constants_mod
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    double precision :: QV,QV2, PTV,PTV2, XTV
    double precision :: pl_x,pl_y,pl_z
    integer :: i
    ! !> naive implementation for cross checks
    ! double precision, dimension(4) :: bp,bm,pl
    ! double precision, dimension(3) :: ep,em, ex,ey,ez
    ! double precision :: pl_x_alt,pl_y_alt,pl_z_alt, dummy

    !> momentum of intermediate gauge boson
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do

    !> Eq.(23) of hep-ph/9406381
    !> with corrected signs and generalised to pV(2) /= 0
    !> 'n-1':  l1 = lm (for Z)
    QV2  = dot(pV,pV)
    PTV2 = pV(1)**2 + pV(2)**2
    QV   = sqrt(QV2)
    PTV  = sqrt(PTV2)
    XTV  = sqrt(QV2 + PTV2)
    pl_x = +PTV/QV/XTV * (  &
         &    -pV(4)*kin(npar)%p(4,npar-1)  &
         &    +pV(3)*kin(npar)%p(3,npar-1) )  &
         & +XTV/QV/PTV * (  &
         &    +pV(1)*kin(npar)%p(1,npar-1)  &
         &    +pV(2)*kin(npar)%p(2,npar-1) )
    pl_y = sign(1d0,pV(3))/PTV * (  &
         &    -pV(2)*kin(npar)%p(1,npar-1)  &
         &    +pV(1)*kin(npar)%p(2,npar-1) )
    pl_z = sign(1d0,pV(3))/XTV * ( &
         &    -pV(3)*kin(npar)%p(4,npar-1)  &
         &    +pV(4)*kin(npar)%p(3,npar-1) )

    ! !----- BEGIN: naive implementation
    ! !> beam directions
    ! ! plus (+)
    ! bp(1) =  0d0
    ! bp(2) =  0d0
    ! bp(3) =  1d0
    ! bp(4) =  1d0
    ! ! minus (-)
    ! bm(1) =  0d0
    ! bm(2) =  0d0
    ! bm(3) = -1d0
    ! bm(4) =  1d0
    ! !> lepton momentum
    ! pl(1:4) = kin(npar)%p(1:4,npar-1)  ! = l1 = lm (for Z)
    ! !> boost into the gauge-boson rest frame
    ! call boost_rest(bp,pV)
    ! call boost_rest(bm,pV)
    ! call boost_rest(pl,pV)
    ! !> only interested in directions
    ! ep(1:3) = bp(1:3)
    ! em(1:3) = bm(1:3)
    ! ! normalise
    ! ep = ep / sqrt( dot_eucl(ep,ep) )
    ! em = em / sqrt( dot_eucl(em,em) )
    ! !> set up the Collins-Spoer coordinate system
    ! ! the z-axis is the bisector of (bp,-bm) (direction of pV in lab frame)
    ! if (pV(3) > 0d0) then
    !   ez = ep-em
    ! else
    !   ez = em-ep
    ! end if
    ! ez = ez / sqrt( dot_eucl(ez,ez) )
    ! ! orthogonal to z & in the ep-em-plane (opposite direction to bp+bm)
    ! ex = -ep-em
    ! ex = ex / sqrt( dot_eucl(ex,ex) )
    ! ! y-axis to get a right-handed coordinate system: ey = ez x ex
    ! ey(1) = ez(2)*ex(3) - ez(3)*ex(2)
    ! ey(2) = ez(3)*ex(1) - ez(1)*ex(3)
    ! ey(3) = ez(1)*ex(2) - ez(2)*ex(1)
    ! !> project the lepton momentum onto the axes
    ! pl_x_alt = dot_eucl(pl(1:3),ex)
    ! pl_y_alt = dot_eucl(pl(1:3),ey)
    ! pl_z_alt = dot_eucl(pl(1:3),ez)
    ! dummy = atan2(pl_y_alt, pl_x_alt)
    ! if (dummy < 0d0) dummy = dummy + 2d0*pi
    ! !read*,
    ! if ( abs(pl_x/pl_x_alt-1d0)>1d-6 .or. &
    !    & abs(pl_y/pl_y_alt-1d0)>1d-6 .or. &
    !    & abs(pl_z/pl_z_alt-1d0)>1d-6 ) then
    !   print*, "pl_x", pl_x, pl_x_alt, pl_x/pl_x_alt
    !   print*, "pl_y", pl_y, pl_y_alt, pl_y/pl_y_alt
    !   print*, "pl_z", pl_z, pl_z_alt, pl_z/pl_z_alt
    !   read*,
    ! end if
    ! !----- END: naive implementation

    list_cache(id_cos_theta_CS)%value = pl_z / sqrt(pl_x**2 + pl_y**2 + pl_z**2)

    list_cache(id_theta_CS)%value = atan2( sqrt(pl_x**2+pl_y**2) , pl_z )

    list_cache(id_phi_CS)%value = atan2(pl_y, pl_x)
    if (list_cache(id_phi_CS)%value < 0d0) then
      list_cache(id_phi_CS)%value = list_cache(id_phi_CS)%value+2d0*pi
    end if

    list_cache(id_cos_theta_CS)%qcached = .true.
    list_cache(id_theta_CS)%qcached     = .true.
    list_cache(id_phi_CS)%qcached       = .true.
  end subroutine set_Collins_Soper

  subroutine set_Helicity_Frame_lm(npar)
    ! Wrapper function to set lepton position = npar-1 and then set up Helicity frame observables
    integer, intent(in) :: npar
    integer :: lep_pos

    lep_pos = npar-1
    call set_Helicity_Frame_generic(npar, lep_pos)

  end subroutine set_Helicity_Frame_lm

  subroutine set_Helicity_Frame_lp(npar)
    ! Wrapper function to set lepton position = npar and then set up Helicity frame observables
    integer, intent(in) :: npar
    integer :: lep_pos

    lep_pos = npar
    call set_Helicity_Frame_generic(npar, lep_pos)

  end subroutine set_Helicity_Frame_lp

  subroutine set_Helicity_Frame_generic(npar, lepton_position)
    ! Generic subroutine to set up Helicity frame observables, independent(ish) of lepton position
    use Constants_mod
    integer, intent(in) :: npar, lepton_position
    double precision, dimension(4) :: pV, recoil_system
    double precision :: QV,QV2, PTV,PTV2, XTV
    double precision :: pl_x,pl_y,pl_z
    double precision :: cos_theta_2D
    integer :: i
    double precision, dimension(4) :: bp,bm,pl
    double precision, dimension(3) :: ep,em, ex,ey,ez

    !> momentum of intermediate gauge boson
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do

    !----- BEGIN: naive implementation
    !> beam directions
    ! plus (+)
    bp(1) =  0d0
    bp(2) =  0d0
    bp(3) =  1d0
    bp(4) =  1d0
    ! minus (-)
    bm(1) =  0d0
    bm(2) =  0d0
    bm(3) = -1d0
    bm(4) =  1d0
    !> lepton momentum
    pl(1:4) = kin(npar)%p(1:4,lepton_position)
    !> boost into the gauge-boson rest frame
    call boost_rest(bp,pV)
    call boost_rest(bm,pV)
    call boost_rest(pl,pV)
    !> only interested in directions
    ep(1:3) = bp(1:3)
    em(1:3) = bm(1:3)
    ! normalise
    ep = ep / sqrt( dot_eucl(ep,ep) )
    em = em / sqrt( dot_eucl(em,em) )
    !> set up the Collins-Soper coordinate system

    ! z axis = direction of W boson in the lab frame
    ez = pV(1:3)/sqrt(dot_eucl(pV(1:3),pV(1:3)))
    ! ex = orthogonal to event plane in hemisphere opposite to recoil system
    ex(1) = ep(2)*em(3) - ep(3)*em(2)
    ex(2) = ep(3)*em(1) - ep(1)*em(3)
    ex(3) = ep(1)*em(2) - ep(2)*em(1)
    ex = ex/sqrt(dot_eucl(ex,ex))

    recoil_system = 0d0
    do i=1,kin(npar)%njets
      recoil_system = recoil_system + kin(npar)%pjets(:,i)
    end do

    call boost_rest(recoil_system, pV)

    ! Same hemisphere?
    if (dot_eucl(recoil_system(1:3),ex).gt.0d0) then
       ex = -1d0*ex
    endif
    ! y-axis to get a right-handed coordinate system: ey = ez x ex
    ey(1) = ez(2)*ex(3) - ez(3)*ex(2)
    ey(2) = ez(3)*ex(1) - ez(1)*ex(3)
    ey(3) = ez(1)*ex(2) - ez(2)*ex(1)

    !> project the lepton momentum onto the axes
    pl_x = dot_eucl(pl(1:3),ex)
    pl_y = dot_eucl(pl(1:3),ey)
    pl_z = dot_eucl(pl(1:3),ez)

    ! !>----- END: naive implementation

    ! print *, "Orthogonality checks"
    ! print *, dot_eucl(ex,ey)
    ! print *, dot_eucl(ex,ez)
    ! print *, dot_eucl(ez,ey) ! Check
    ! print *, "Unit vector checks"
    ! print *, dot_eucl(ex,ex)
    ! print *, dot_eucl(ey,ey)
    ! print *, dot_eucl(ez,ez) ! Check
    ! print *, "ez check"
    ! print *, pV(1:3)
    ! print *, ez
    ! print *, pv(1:3)/ez
    ! read *,

    ! Set up apprporiate observables
    if (lepton_position.eq.npar) then ! l+ case
       list_cache(id_cos_theta_HF_lp)%value = pl_z / sqrt(pl_x**2 + pl_y**2 + pl_z**2)
       list_cache(id_theta_HF_lp)%value = atan2( sqrt(pl_x**2+pl_y**2) , pl_z )
       list_cache(id_phi_HF_lp)%value = atan2(pl_y, pl_x)
       if (list_cache(id_phi_HF_lp)%value < 0d0) then
          list_cache(id_phi_HF_lp)%value = list_cache(id_phi_HF_lp)%value+2d0*pi
       end if
       list_cache(id_cos_theta_HF_lp)%qcached = .true.
       list_cache(id_theta_HF_lp)%qcached     = .true.
       list_cache(id_phi_HF_lp)%qcached       = .true.
    else if (lepton_position.eq.(npar-1)) then ! l+ case
       list_cache(id_cos_theta_HF)%value = pl_z / sqrt(pl_x**2 + pl_y**2 + pl_z**2)
       list_cache(id_theta_HF)%value = atan2( sqrt(pl_x**2+pl_y**2) , pl_z )
       list_cache(id_phi_HF)%value = atan2(pl_y, pl_x)
       if (list_cache(id_phi_HF)%value < 0d0) then
          list_cache(id_phi_HF)%value = list_cache(id_phi_HF)%value+2d0*pi
       end if

       list_cache(id_cos_theta_HF)%qcached = .true.
       list_cache(id_theta_HF)%qcached     = .true.
       list_cache(id_phi_HF)%qcached       = .true.
    else
       print *, "Given lepton position isn't in final two momenta. Shouldn't be here(!)"
       print *, "Lepton position: ",lepton_position
       print *, "NPAR: ", npar
       stop
    endif

    ! COS THETA 2D = ptl.ptW/(|ptl||ptw|) [Eqn 6. 1203.2165]
    list_cache(id_cos_theta_2D)%value = (pl_x*pV(1)+pl_y*pV(2)) &
         &                              /(sqrt(pl_x**2+pl_y**2)*sqrt(pV(1)**2+pV(2)**2))
    list_cache(id_cos_theta_2D)%qcached     = .true.


  end subroutine set_Helicity_Frame_generic


  !> routine to find the thrust axis for ep em collisions

  subroutine set_Taxis(npar)
    integer, intent(in) :: npar
    integer :: i,j,k,n,ithrust
    double precision, dimension(4) :: Taxis
    double precision :: pp(5,15),Energy,smoms
    double precision :: bplus,bminus,bot,bsum,bmax,bmin
    double precision :: em2h,em2l,t,tmp,tmp1,tmp2,Tpar,absp,cosT

    !> vector of possible thrust directions
    pp=0d0
    n=0
    !> sum of final state energy
    Energy=0d0
    !> sum of final state scalar momenta
    smoms=0d0

    do j=3,npar
       n=n+1
       Energy = Energy+kin(npar)%p(4,j)
       smoms  = smoms+sqrt(kin(npar)%p(1,j)**2+kin(npar)%p(2,j)**2+kin(npar)%p(3,j)**2)
       do i=1,4
          pp(i,n)=kin(npar)%p(i,j)
       enddo
       pp(5,n)=pp(4,n)
    end do

    if(npar.eq.6)then
       do k=4,npar
          n=n+1
          do i=1,4
             pp(i,n)=kin(npar)%p(i,3)+kin(npar)%p(i,k)
          enddo
          pp(5,n)=sqrt(pp(1,n)**2+pp(2,n)**2+pp(3,n)**2)
       enddo
    elseif(npar.eq.7)then
       do j=3,npar-1
          do k=j+1,npar
             n=n+1
             do i=1,4
                pp(i,n)=kin(npar)%p(i,j)+kin(npar)%p(i,k)
             enddo
             pp(5,n)=sqrt(pp(1,n)**2+pp(2,n)**2+pp(3,n)**2)
          enddo
       enddo
    endif

    !>
    !> Find thrust axis and calculate thrust
    !> ithrust gives index for thrust axis
    ithrust=0
    Tpar=0d0
    do i=1,15
       t=2d0*pp(5,i)
       if(t.gt.Tpar) then
          Tpar=t
          ithrust=i
       endif
    enddo
    !> thrust axis (unit vector)
    Taxis(4) = Tpar/smoms
    do j=1,3
       Taxis(j) = 2d0*pp(j,ithrust)/Tpar
    enddo

    !> angle of thrust axis
    cosT=Taxis(3)
    list_cache(id_epem_cosT)%value=cosT
    list_cache(id_epem_angP)%value=3d0/8d0*(2d0-5d0*cosT**2)
    !> writing results to cache
    list_cache(id_epem_T)%value   = Taxis(4)
    list_cache(id_epem_1mT)%value = 1d0-Taxis(4)

    list_cache(id_epem_T)%qcached    = .true.
    list_cache(id_epem_1mT)%qcached  = .true.
    list_cache(id_epem_cosT)%qcached = .true.
    list_cache(id_epem_angP)%qcached = .true.

    !> evaluate all related results
    !> HJM (heavy jet mass)
    em2h=pp(4,ithrust)**2-pp(5,ithrust)**2
    em2l=(Energy-pp(4,ithrust))**2-pp(5,ithrust)**2
    if(em2l.gt.em2h) then
       tmp=em2l
       em2l=em2h
       em2h=tmp
    endif
    list_cache(id_epem_HJM)%value   = em2h/energy**2
    list_cache(id_epem_HJM)%qcached = .true.
    list_cache(id_epem_SHM)%value   = (em2h+em2l)/energy**2
    list_cache(id_epem_SHM)%qcached = .true.

    !>
    !> Hemisphere broadening
    !>
    bplus=0d0
    bminus=0d0
    bot=0d0
    absp = 0d0
    !> 1 to npar-2 are the normal momenta
    do i=1,npar-2
       absp = sqrt(pp(1,i)**2 + pp(2,i)**2 + pp(3,i)**2)
       bot=bot+absp
       if(i.ne.ithrust)then
          !> |p|cos(theta_(iT))
          tmp1 = pp(1,i)*Taxis(1)+pp(2,i)*Taxis(2)+pp(3,i)*Taxis(3)
          !> |p|sin(theta_(iT))
          tmp2 = sqrt(absp**2-tmp1**2)
          if(tmp1.gt.0d0)then
             bplus=bplus+tmp2
          elseif(tmp1.lt.0d0)then
             bminus=bminus+tmp2
          endif
       endif
    enddo
    bplus=bplus/bot/2d0
    bminus=bminus/bot/2d0
    bmax=max(bplus,bminus)
    bmin=min(bplus,bminus)
    bsum =bmax+bmin

    list_cache(id_epem_TJB)%value = bsum
    list_cache(id_epem_WJB)%value = bmax

    list_cache(id_epem_TJB)%qcached = .true.
    list_cache(id_epem_WJB)%qcached = .true.

  end subroutine set_Taxis


  subroutine set_DIS_Taxis(npar)
    integer, intent(in) :: npar
    double precision :: Tpar,Tn,Bpar,Bn,top,bot
    double precision, dimension(3,npar-3) :: pp
    double precision, dimension(3,2**(npar-4)) :: pos_Taxes
    double precision, dimension(3) :: dis_Taxis,p_cross_Taxis
    integer :: i,j,ncount,n,iTaxis

    !> vector of thrust axis candidates
    pos_Taxes = 0d0
    dis_Taxis = 0d0
    !> vector of particles in current hemisphere
    pp = 0d0
    ncount = 0

    do j=4,npar
    ! Select only particles in the current hemisphere (pz > 0)
      if (kin(npar)%p(3,j) > 0d0) then
        ncount = ncount + 1
        do i=1,3
          pp(i,ncount) = kin(npar)%p(i,j)
        enddo
      endif
    enddo

    if(ncount.eq.0) then
      list_cache(id_DIS_Thrust_c)%value = -1d0
      list_cache(id_DIS_JB_c)%value = -1d0
      list_cache(id_DIS_Thrust_c)%qcached = .true.
      list_cache(id_DIS_JB_c)%qcached = .true.
      return
    elseif(ncount.eq.1) then
      list_cache(id_DIS_Thrust_c)%value = 0d0
      list_cache(id_DIS_JB_c)%value = 0d0
      list_cache(id_DIS_Thrust_c)%qcached = .true.
      list_cache(id_DIS_JB_c)%qcached = .true.
      return
    !> only from here does the Taxis start to have nontrivial importance for T and B
    elseif(ncount.eq.2) then
      do i=1,3
        pos_Taxes(i,1) = pp(i,1) + pp(i,2)
        pos_Taxes(i,2) = pp(i,1) - pp(i,2)
      enddo
    elseif(ncount.eq.3) then
      do i=1,3
        pos_Taxes(i,1) = pp(i,1) + pp(i,2) + pp(i,3)
        pos_Taxes(i,2) = pp(i,1) + pp(i,2) - pp(i,3)
        pos_Taxes(i,3) = pp(i,1) - pp(i,2) + pp(i,3)
        pos_Taxes(i,4) = pp(i,1) - pp(i,2) - pp(i,3)
      enddo
    elseif(ncount.eq.4) then
      do i=1,3
        pos_Taxes(i,1) = pp(i,1) + pp(i,2) + pp(i,3) + pp(i,4)
        pos_Taxes(i,2) = pp(i,1) + pp(i,2) + pp(i,3) - pp(i,4)
        pos_Taxes(i,3) = pp(i,1) + pp(i,2) - pp(i,3) + pp(i,4)
        pos_Taxes(i,4) = pp(i,1) - pp(i,2) + pp(i,3) + pp(i,4)
        pos_Taxes(i,5) = pp(i,1) + pp(i,2) - pp(i,3) - pp(i,4)
        pos_Taxes(i,6) = pp(i,1) - pp(i,2) + pp(i,3) - pp(i,4)
        pos_Taxes(i,7) = pp(i,1) - pp(i,2) - pp(i,3) + pp(i,4)
        pos_Taxes(i,8) = pp(i,1) - pp(i,2) - pp(i,3) - pp(i,4)
      enddo
    else
      write(*,*) "Not supported for ncount = ",ncount
      return
    endif

    do n=1,2**(ncount-1)
      pos_Taxes(:,n) = pos_Taxes(:,n)/sqrt(pos_Taxes(1,n)**2+pos_Taxes(2,n)**2+pos_Taxes(3,n)**2)
    enddo

    !> Identify thrust axis and calculate thrust
    Tpar = 0d0
    Tn = 0d0
    iTaxis = 0

    do n=1,2**(ncount-1)
    top = 0d0
    bot = 0d0
      do i=1,ncount
        top = top + sqrt(dot_eucl(pp(:,i),pos_Taxes(:,n))**2)
        bot = bot + sqrt(pp(1,i)**2+pp(2,i)**2+pp(3,i)**2)
      enddo
      Tn = top/bot
      if(Tn >= Tpar) then
        Tpar = Tn
        iTaxis = n
      endif
    enddo

    dis_Taxis = pos_Taxes(:,iTaxis)

    list_cache(id_DIS_Thrust_c)%value = 1d0-Tpar
    list_cache(id_DIS_Thrust_c)%qcached = .true.

    !> Calculate jet broadening now
    Bpar = 0d0
    p_cross_Taxis = 0d0
    top = 0d0
    bot = 0d0
    do i=1,ncount
      p_cross_Taxis(1) = pp(2,i)*dis_Taxis(3) - pp(3,i)*dis_Taxis(2)
      p_cross_Taxis(2) = pp(3,i)*dis_Taxis(1) - pp(1,i)*dis_Taxis(3)
      p_cross_Taxis(3) = pp(1,i)*dis_Taxis(2) - pp(2,i)*dis_Taxis(1)
      top = top + sqrt(p_cross_Taxis(1)**2 + p_cross_Taxis(2)**2 + p_cross_Taxis(3)**2)
      bot = bot + sqrt(pp(1,i)**2 + pp(2,i)**2 + pp(3,i)**2)
    enddo
    Bpar = top/bot

    list_cache(id_DIS_JB_c)%value = Bpar
    list_cache(id_DIS_JB_c)%qcached = .true.
  end subroutine set_DIS_Taxis


  !> Calculate entries in theta matrix to determine C parameter
  pure double precision function theta(ii,ij,npar)
    integer, intent(in) :: ii,ij,npar
    double precision :: top,bot,absp
    integer :: i

    top  = 0d0
    bot  = 0d0
    !> magnitude of impulse
    absp = 0d0

    do i=3,npar
       absp = sqrt(kin(npar)%p(1,i)**2 + &
            & kin(npar)%p(2,i)**2 + kin(npar)%p(3,i)**2 )

       top=top+kin(npar)%p(ii,i)*kin(npar)%p(ij,i)/absp
       bot=bot+absp
    enddo
    theta=top/bot
    return
  end function theta

  !> Calculate entries in theta matrix to determine C parameter for DIS
  pure double precision function thetadis(ii,ij,npar)
    integer, intent(in) :: ii,ij,npar
    double precision :: top,bot,absp,ehtot
    integer :: i,ncount

    top  = 0d0
    bot  = 0d0
    !> magnitude of impulse
    absp = 0d0
    ehtot = 0d0
    ncount=0

    do i=4,npar
        ! Select only particles in the current hemisphere (pz > 0)
        if (kin(npar)%p(3,i) > 0d0) then
           ncount=ncount+1
           absp = sqrt(kin(npar)%p(1,i)**2 + &
                 & kin(npar)%p(2,i)**2 + kin(npar)%p(3,i)**2 )
            top=top+kin(npar)%p(ii,i)*kin(npar)%p(ij,i)/absp
            bot=bot+absp
        end if
    enddo
    if(ncount.eq.0) then
       thetadis=-1d0
    else
       thetadis=top/bot
    endif
    return
  end function thetadis

  !> projectors from [1606.00689]
  subroutine set_proj_Ai(npar)
    integer, intent(in) :: npar
    !> read in cached observables
    double precision :: cos_th_cs, th_cs, phi_cs
    !> locally cache more
    double precision :: cos2_th_cs, sin2_th_cs, sin_th_cs, sin_2th_cs
    double precision :: cos_phi_cs, sin_phi_cs, cos_2phi_cs, sin_2phi_cs

    cos_th_cs   = eval_obs(id_cos_theta_CS, npar)
    th_cs       = eval_obs(id_theta_CS, npar)
    phi_cs      = eval_obs(id_phi_CS, npar)

    cos2_th_cs  = cos_th_cs**2
    sin2_th_cs  = (1d0-cos_th_cs)*(1d0+cos_th_cs)
    sin_th_cs   = sqrt(sin2_th_cs)
    sin_2th_cs  = 2d0*cos_th_cs*sin_th_cs
    cos_phi_cs  = cos(phi_cs)
    sin_phi_cs  = sin(phi_cs)
    cos_2phi_cs = (cos_phi_cs-sin_phi_cs)*(cos_phi_cs+sin_phi_cs)
    sin_2phi_cs = 2d0*cos_phi_cs*sin_phi_cs

    ! !> sanity checks:
    ! print*, "cos_th_cs ", cos_th_cs     / cos(th_cs)
    ! print*, "cos2_th_cs", cos2_th_cs    / cos(th_cs)**2
    ! print*, "sin2_th_cs", sin2_th_cs    / sin(th_cs)**2
    ! print*, "sin_th_cs ", sin_th_cs     / sin(th_cs)
    ! print*, "sin_2th_cs", sin_2th_cs    / sin(2d0*th_cs)
    ! print*, "sin_2phi_cs", sin_2phi_cs  / sin(2d0*phi_cs)
    ! print*, "cos_2phi_cs", cos_2phi_cs  / cos(2d0*phi_cs)
    ! read*,

    list_cache(id_proj_A0)%value       = 4d0-10d0*cos2_th_cs
    list_cache(id_proj_A1)%value       = 5d0*sin_2th_cs*cos_phi_cs
    list_cache(id_proj_A2)%value       = 10d0*sin2_th_cs*cos_2phi_cs
    list_cache(id_proj_A3)%value       = 4d0*sin_th_cs*cos_phi_cs
    list_cache(id_proj_A4)%value       = 4d0*cos_th_cs
    list_cache(id_proj_A5)%value       = 5d0*sin2_th_cs*sin_2phi_cs
    list_cache(id_proj_A6)%value       = 5d0*sin_2th_cs*sin_phi_cs
    list_cache(id_proj_A7)%value       = 4d0*sin_th_cs*sin_phi_cs
    list_cache(id_proj_A0mA2)%value    =  list_cache(id_proj_A0)%value  &
                                       & -list_cache(id_proj_A2)%value
    list_cache(id_proj_A0mA2alt)%value =  -6d0 +20d0*sin2_th_cs*sin_phi_cs**2

    list_cache(id_proj_A0)%qcached       = .true.
    list_cache(id_proj_A1)%qcached       = .true.
    list_cache(id_proj_A2)%qcached       = .true.
    list_cache(id_proj_A3)%qcached       = .true.
    list_cache(id_proj_A4)%qcached       = .true.
    list_cache(id_proj_A5)%qcached       = .true.
    list_cache(id_proj_A6)%qcached       = .true.
    list_cache(id_proj_A7)%qcached       = .true.
    list_cache(id_proj_A0mA2)%qcached    = .true.
    list_cache(id_proj_A0mA2alt)%qcached = .true.

  end subroutine set_proj_Ai

  !> projectors from [1606.00689]
  subroutine set_proj_Ai_HF(npar)
    integer, intent(in) :: npar
    !> read in cached observables
    double precision :: cos_th_hf, th_hf, phi_hf
    !> locally cache more
    double precision :: cos2_th_hf, sin2_th_hf, sin_th_hf, sin_2th_hf
    double precision :: cos_phi_hf, sin_phi_hf, cos_2phi_hf, sin_2phi_hf

    cos_th_hf   = eval_obs(id_cos_theta_HF, npar)
    th_hf       = eval_obs(id_theta_HF, npar)
    phi_hf      = eval_obs(id_phi_HF, npar)

    cos2_th_hf  = cos_th_hf**2
    sin2_th_hf  = (1d0-cos_th_hf)*(1d0+cos_th_hf)
    sin_th_hf   = sqrt(sin2_th_hf)
    sin_2th_hf  = 2d0*cos_th_hf*sin_th_hf
    cos_phi_hf  = cos(phi_hf)
    sin_phi_hf  = sin(phi_hf)
    cos_2phi_hf = (cos_phi_hf-sin_phi_hf)*(cos_phi_hf+sin_phi_hf)
    sin_2phi_hf = 2d0*cos_phi_hf*sin_phi_hf

    ! !> sanity checks:
    ! print*, "cos_th_hf ", cos_th_hf     / cos(th_hf)
    ! print*, "cos2_th_hf", cos2_th_hf    / cos(th_hf)**2
    ! print*, "sin2_th_hf", sin2_th_hf    / sin(th_hf)**2
    ! print*, "sin_th_hf ", sin_th_hf     / sin(th_hf)
    ! print*, "sin_2th_hf", sin_2th_hf    / sin(2d0*th_hf)
    ! print*, "sin_2phi_hf", sin_2phi_hf  / sin(2d0*phi_hf)
    ! print*, "cos_2phi_hf", cos_2phi_hf  / cos(2d0*phi_hf)
    ! read*,

    list_cache(id_proj_A0_HF)%value       = 4d0-10d0*cos2_th_hf
    list_cache(id_proj_A1_HF)%value       = 5d0*sin_2th_hf*cos_phi_hf
    list_cache(id_proj_A2_HF)%value       = 10d0*sin2_th_hf*cos_2phi_hf
    list_cache(id_proj_A3_HF)%value       = 4d0*sin_th_hf*cos_phi_hf
    list_cache(id_proj_A4_HF)%value       = 4d0*cos_th_hf
    list_cache(id_proj_A5_HF)%value       = 5d0*sin2_th_hf*sin_2phi_hf
    list_cache(id_proj_A6_HF)%value       = 5d0*sin_2th_hf*sin_phi_hf
    list_cache(id_proj_A7_HF)%value       = 4d0*sin_th_hf*sin_phi_hf
    list_cache(id_proj_A0mA2_HF)%value    =  list_cache(id_proj_A0_HF)%value  &
                                             &     -list_cache(id_proj_A2_HF)%value

    !> Helicity projections [Eqn 4. 1203.2165]
    list_cache(id_proj_f0)%value          = 0.5d0 * list_cache(id_proj_A0_HF)%value
    !> f1 = fl (W+) = fr (W-)
    list_cache(id_proj_f1)%value          = 0.25d0 * (2d0 - list_cache(id_proj_A0_HF)%value &
                                                      & - list_cache(id_proj_A4_HF)%value)
    !> f2 = fr (W+) = fl (W-)
    list_cache(id_proj_f2)%value          = 0.25d0 * (2d0 - list_cache(id_proj_A0_HF)%value &
                                                      & + list_cache(id_proj_A4_HF)%value)

    list_cache(id_proj_A0_HF)%qcached       = .true.
    list_cache(id_proj_A1_HF)%qcached       = .true.
    list_cache(id_proj_A2_HF)%qcached       = .true.
    list_cache(id_proj_A3_HF)%qcached       = .true.
    list_cache(id_proj_A4_HF)%qcached       = .true.
    list_cache(id_proj_A5_HF)%qcached       = .true.
    list_cache(id_proj_A6_HF)%qcached       = .true.
    list_cache(id_proj_A7_HF)%qcached       = .true.
    list_cache(id_proj_A0mA2_HF)%qcached    = .true.
    list_cache(id_proj_f0)%qcached       = .true.
    list_cache(id_proj_f1)%qcached       = .true.
    list_cache(id_proj_f2)%qcached       = .true.
  end subroutine set_proj_Ai_HF

  double precision function eval_cos_theta_CS_0PT(npar)
    !> Definition of cos(theta*) that is also valid at ptZ = 0
    !> so can be used for Z+0j production/ cases where ptZ = 0
    !> Tested for ZJ(J)LO against eval_cos_theta_CS and agrees perfectly
    integer, intent(in) :: npar
    integer :: i
    double precision, dimension(4) :: pV
    double precision :: mll, pzll, ptll, p1p, p1m, p2p, p2m
    !> 'n-1':  l1 = lm (for Z)
    !> 3 = z component
    !> 4 = E component
    do i=1,4 ! Only need first 3 components
      pV(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    mll = v1_minv(pV)
    pzll = pV(3)
    ptll = sqrt(pV(1)**2+pV(2)**2)
    p1p = kin(npar)%p(4,npar-1)+kin(npar)%p(3,npar-1)
    p1m = kin(npar)%p(4,npar-1)-kin(npar)%p(3,npar-1)
    p2p = kin(npar)%p(4,npar)+kin(npar)%p(3,npar)
    p2m = kin(npar)%p(4,npar)-kin(npar)%p(3,npar)
    eval_cos_theta_CS_0PT = sign(1d0,pzll)*((p1p*p2m)-(p1m*p2p))/mll/sqrt(mll**2+ptll**2)
  end function eval_cos_theta_CS_0PT


  double precision function eval_costhetastar(npar)
    integer, intent(in) :: npar
    double precision :: y_g1, y_g2
    y_g1 = eval_obs(id_y_gam1, npar)  ! leading
    y_g2 = eval_obs(id_y_gam2, npar)  ! sub-leading
    eval_costhetastar = abs( tanh( (y_g1-y_g2)/2d0 ) )
  end function eval_costhetastar

  ! !which one???
  ! double precision function eval_costhetastar(npar)
  !   integer, intent(in) :: npar
  !   double precision, dimension(4) :: pg1,pg2,pH
  !   double precision :: ptg1,ptg2,ptH
  !   integer :: i
  !   do i=1,4
  !     pg1(i) = kin(npar)%p(i,npar)
  !     pg2(i) = kin(npar)%p(i,npar-1)
  !     pH(i)  = kin(npar)%p(i,npar)+kin(npar)%p(i,npar-1)
  !   end do
  !     ptg1=v1_pt(pg1)
  !     ptg2=v1_pt(pg2)
  !     ptH =v1_pt(pH)
  !     eval_costhetastar= abs(dsinh(v1_y(pg1)-v1_y(pg2)))*2d0*ptg1*ptg2 &
  !                      & /v1_minv2(pH)/dsqrt(1d0+(ptH/v1_minv(pH))**2d0)
  ! end function eval_costhetastar


  !----- gauge boson (sum of the related leptons)

  double precision function eval_pt_V(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    pV(:) = kin(npar)%p(:,npar-1) + kin(npar)%p(:,npar)
    eval_pt_V = v1_pt(pV)
  end function eval_pt_V

  double precision function eval_pt_V2(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    pV(:) = kin(npar)%p(:,npar-2) + kin(npar)%p(:,npar-3)
    eval_pt_V2 = v1_pt(pV)
  end function eval_pt_V2

  double precision function eval_pt_Z_epemZH(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    pV(:) = kin(npar)%p(:,3) + kin(npar)%p(:,4)
    eval_pt_Z_epemZH = v1_pt(pV)
  end function eval_pt_Z_epemZH

! smallest angular separation between reconstructed jets and lepton i
! Note that in epemZH leptons are particles 3 and 4 (then i = 1, 2)
 double precision function eval_min_costh_lj_epemZH(npar, i)
    integer, intent(in) :: npar, i
    integer :: ijet
    double precision :: costh_lj
    eval_min_costh_lj_epemZH = -2d0
    do ijet=1,kin(npar)%njets
      costh_lj = dot_eucl(kin(npar)%p(1:3,i+2), kin(npar)%pjets(1:3,ijet))/v1_p(kin(npar)%p(:,i+2))/v1_p(kin(npar)%pjets(:,ijet))
      if ( eval_min_costh_lj_epemZH < costh_lj ) then
        eval_min_costh_lj_epemZH = costh_lj
      end if
    end do
 end function eval_min_costh_lj_epemZH

 ! angular separation between the two leptons
 double precision function eval_costh_l12_epemZH(npar)
    integer, intent(in) :: npar
    integer :: ijet
    eval_costh_l12_epemZH = dot_eucl(kin(npar)%p(1:3,3), kin(npar)%p(1:3,4))/v1_p(kin(npar)%p(:,3))/v1_p(kin(npar)%p(:,4))
 end function eval_costh_l12_epemZH

  double precision function eval_pt_V4l(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) =   kin(npar)%p(i,npar-3) + kin(npar)%p(i,npar-2) &
            & + kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_pt_V4l = v1_pt(pV)
  end function eval_pt_V4l

  double precision function eval_pt_V2l1p(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) =   kin(npar)%p(i,npar-2) &
            & + kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_pt_V2l1p = v1_pt(pV)
  end function eval_pt_V2l1p

  double precision function eval_pt_2l1p_V(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-2) + kin(npar)%p(i,npar-1)
    end do
    eval_pt_2l1p_V = v1_pt(pV)
  end function eval_pt_2l1p_V

  double precision function eval_minv_V(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    pV(:) = kin(npar)%p(:,npar-1) + kin(npar)%p(:,npar)
    eval_minv_V = v1_minv(pV)
  end function eval_minv_V

  double precision function eval_minv_V2(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    pV(:) = kin(npar)%p(:,npar-2) + kin(npar)%p(:,npar-3)
    eval_minv_V2 = v1_minv(pV)
  end function eval_minv_V2

  double precision function eval_minv_V4l(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) =   kin(npar)%p(i,npar-3) + kin(npar)%p(i,npar-2) &
            & + kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_minv_V4l = v1_minv(pV)
  end function eval_minv_V4l

  double precision function eval_minv_V23(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-2) + kin(npar)%p(i,npar-1)
    end do
    eval_minv_V23 = v1_minv(pV)
  end function eval_minv_V23

  double precision function eval_minv_V14(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar) + kin(npar)%p(i,npar-3)
    end do
    eval_minv_V14 = v1_minv(pV)
  end function eval_minv_V14

  double precision function eval_minv_Z_epemZH(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    pV(:) = kin(npar)%p(:,3) + kin(npar)%p(:,4)
    eval_minv_Z_epemZH = v1_minv(pV)
  end function eval_minv_Z_epemZH

  double precision function eval_minv_H_recoil_epemZH(npar)
      use Process_mod, only: sqrts_proc
      integer, intent(in) :: npar
      double precision :: mll, Elp, Elm, mrec2
      mll = eval_minv_Z_epemZH(npar)
      Elp = kin(npar)%p(4,3) !not sure which is +/-, but not relevant here
      Elm = kin(npar)%p(4,4)
      mrec2 = sqrts_proc**2 + mll**2 - 2*sqrts_proc*(Elp + Elm)
      eval_minv_H_recoil_epemZH = sqrt(mrec2)
  end function eval_minv_H_recoil_epemZH

  double precision function eval_minv_mZ1(npar)
    integer, intent(in) :: npar
    double precision :: mV1, mV2
    double precision emz, ezwidth
    common /Zmass/ emz, ezwidth
    mV1 = eval_obs(id_minv_V,  npar)
    mV2 = eval_obs(id_minv_V2, npar)
    if ( abs(mV1-emz) < abs(mV2-emz) ) then
      eval_minv_mZ1 = mV1
    else
      eval_minv_mZ1 = mV2
    end if
  end function eval_minv_mZ1

  double precision function eval_minv_mZ2(npar)
    integer, intent(in) :: npar
    double precision :: mV1, mV2
    double precision emz, ezwidth
    common /Zmass/ emz, ezwidth
    mV1 = eval_obs(id_minv_V,  npar)
    mV2 = eval_obs(id_minv_V2, npar)
    if ( abs(mV1-emz) > abs(mV2-emz) ) then
      eval_minv_mZ2 = mV1
    else
      eval_minv_mZ2 = mV2
    end if
  end function eval_minv_mZ2

  double precision function eval_minvSFOS_vs_mZ(npar)
    integer, intent(in) :: npar
    double precision :: m2e, m2mu
    double precision emz, ezwidth
    common /Zmass/ emz, ezwidth
    m2mu = eval_obs(id_minv_V,  npar)
    m2e = eval_obs(id_minv_V2, npar)
    if ( abs(m2mu-emz) < abs(m2e-emz) ) then
      eval_minvSFOS_vs_mZ = 2d0
    else
      eval_minvSFOS_vs_mZ = 1d0
    end if
  end function eval_minvSFOS_vs_mZ

  subroutine set_minv_mZSFOS(npar)
    integer, intent(in) :: npar
    integer :: i, j, order(1:4)
    double precision :: input_minv_4l(1:4), diff, diff_max
    double precision emz, ezwidth
    common /Zmass/ emz, ezwidth
    !> get all inv. masses
    input_minv_4l(1) = eval_obs(id_minv_V,   npar)
    input_minv_4l(2) = eval_obs(id_minv_V2,  npar)
    input_minv_4l(3) = eval_obs(id_minv_V23, npar)
    input_minv_4l(4) = eval_obs(id_minv_V14, npar)
    !> sort
    do i=1,4
      diff_max = -1d0
      order(i) = -1
      do j=1,4
        if ( any(order(1:i)==j) ) cycle
        diff = abs(input_minv_4l(j)-emz)
        if ( diff > diff_max ) then
          diff_max = diff
          order(i) = j
        end if
      end do
    end do
    !> copy & store
    list_cache(id_minv_mZSFOS1st)%value = input_minv_4l(order(1))
    list_cache(id_minv_mZSFOS2nd)%value = input_minv_4l(order(2))
    list_cache(id_minv_mZSFOS3rd)%value = input_minv_4l(order(3))
    list_cache(id_minv_mZSFOS4th)%value = input_minv_4l(order(4))
    list_cache(id_minv_mZSFOS1st)%qcached = .true.
    list_cache(id_minv_mZSFOS2nd)%qcached = .true.
    list_cache(id_minv_mZSFOS3rd)%qcached = .true.
    list_cache(id_minv_mZSFOS4th)%qcached = .true.
    !> get the complement pair to "4th"
    select case(order(4))
      case(1)
        list_cache(id_minv_mZ2SFOS)%value = input_minv_4l(2)
      case(2)
        list_cache(id_minv_mZ2SFOS)%value = input_minv_4l(1)
      case(3)
        list_cache(id_minv_mZ2SFOS)%value = input_minv_4l(4)
      case(4)
        list_cache(id_minv_mZ2SFOS)%value = input_minv_4l(3)
    end select
    list_cache(id_minv_mZ2SFOS)%qcached   = .true.
  end subroutine set_minv_mZSFOS


  double precision function eval_y_V(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    pV(:) = kin(npar)%p(:,npar-1) + kin(npar)%p(:,npar)
    eval_y_V = v1_y(pV)
  end function eval_y_V

  double precision function eval_y_V2(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    pV(:) = kin(npar)%p(:,npar-3) + kin(npar)%p(:,npar-2)
    eval_y_V2 = v1_y(pV)
  end function eval_y_V2

  double precision function eval_y_V4l(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) =   kin(npar)%p(i,npar-3) + kin(npar)%p(i,npar-2) &
            & + kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_y_V4l = v1_y(pV)
  end function eval_y_V4l

  double precision function eval_y_V2l1p(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) =   kin(npar)%p(i,npar-2) &
            & + kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_y_V2l1p = v1_y(pV)
  end function eval_y_V2l1p

  double precision function eval_y_lep_epemZH(npar,i) !in epemZH leptons are always 3 and 4
    integer, intent(in) :: npar,i
    select case(i)
    case(1)
        eval_y_lep_epemZH = v1_y(kin(npar)%p(:,3))
    case(2)
        eval_y_lep_epemZH = v1_y(kin(npar)%p(:,4))
    end select
  end function eval_y_lep_epemZH

  double precision function eval_eta_V(npar) ! not same as y_eta
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    pV(:) = kin(npar)%p(:,npar-1) + kin(npar)%p(:,npar)
    eval_eta_V = v1_eta(pV)
  end function eval_eta_V

  double precision function eval_eta_V2(npar) ! not same as y_eta
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    pV(:) = kin(npar)%p(:,npar-3) + kin(npar)%p(:,npar-2)
    eval_eta_V2 = v1_eta(pV)
  end function eval_eta_V2

  double precision function eval_eta_V4l(npar) ! not same as y_eta
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) =   kin(npar)%p(i,npar-3) + kin(npar)%p(i,npar-2) &
            & + kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_eta_V4l = v1_eta(pV)
  end function eval_eta_V4l

  double precision function eval_eta_V2l1p(npar) ! not same as y_eta
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) =   kin(npar)%p(i,npar-2) &
            & + kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_eta_V2l1p = v1_eta(pV)
  end function eval_eta_V2l1p

  double precision function eval_mt_V(npar)
    integer, intent(in) :: npar
    !> we assume massless daugthers (lepton, neutrino) here
    eval_mt_V = sqrt( 2d0*v1_pt(kin(npar)%p(:,npar-1))*v1_pt(kin(npar)%p(:,npar)) &
              & *(1d0-cos(v2_delta_phi(kin(npar)%p(:,npar-1),kin(npar)%p(:,npar)))) )
  end function eval_mt_V

  double precision function eval_mt_V2(npar)
    integer, intent(in) :: npar
    !> we assume massless daugthers (lepton, neutrino) here
    eval_mt_V2 = sqrt( 2d0*v1_pt(kin(npar)%p(:,npar-3))*v1_pt(kin(npar)%p(:,npar-2)) &
              & *(1d0-cos(v2_delta_phi(kin(npar)%p(:,npar-3),kin(npar)%p(:,npar-2)))) )
  end function eval_mt_V2

  ! ET = sqrt(mll^2 + ptz^2)
  double precision function eval_et_V(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_et_V = sqrt( v1_minv2(pV) + v1_pt2(pV) )
  end function eval_et_V

  ! ET = sqrt(mll^2 + ptz^2)
  double precision function eval_et_V2(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-3) + kin(npar)%p(i,npar-2)
    end do
    eval_et_V2 = sqrt( v1_minv2(pV) + v1_pt2(pV) )
  end function eval_et_V2

  ! ET = sqrt(m3l^2 + pt3l^2)
  double precision function eval_et_3l(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-2) &
          & + kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_et_3l = sqrt( v1_minv2(pV) + v1_pt2(pV) )
  end function eval_et_3l

  ! ET = sqrt(m4l^2 + pt4l^2)
  double precision function eval_et_4l(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-3) + kin(npar)%p(i,npar-2) &
          & + kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_et_4l = sqrt( v1_minv2(pV) + v1_pt2(pV) )
  end function eval_et_4l

  ! xF = 2*pz/sqrt(s)
  double precision function eval_xF_V(npar)
    use Process_mod, only: sqrts_proc
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_xF_V = 2d0*pV(3)/sqrts_proc
  end function eval_xF_V

  ! E = pV(4)
  double precision function eval_E_V(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_E_V = pV(4)
  end function eval_E_V

  ! ptsq=ptz**2
  double precision function eval_ptsq_V(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_ptsq_V = v1_pt2(pV)
  end function eval_ptsq_V

  double precision function eval_pt_Vjj(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pVjj
    integer :: i
    do i=1,4
      pVjj(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar) &
            & + kin(npar)%pjets(i,1) + kin(npar)%pjets(i,2)
    end do
    eval_pt_Vjj = v1_pt(pVjj)
  end function eval_pt_Vjj

  double precision function eval_pt_jl1(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pjl1
    integer :: i, j
    pjl1 = 0d0
    do i=1,4
       do j = 1,kin(npar)%njets
          pjl1(i) = pjl1(i) + kin(npar)%pjets(i,j)
       enddo
       pjl1(i) = pjl1(i) + kin(npar)%p(i,npar-1)
    end do
    eval_pt_jl1 = v1_pt(pjl1)
  end function eval_pt_jl1

  double precision function eval_pt_jl2(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pjl2
    integer :: i, j
    pjl2 = 0d0
    do i=1,4
       do j = 1,kin(npar)%njets
          pjl2(i) = pjl2(i) + kin(npar)%pjets(i,j)
       enddo
       pjl2(i) = pjl2(i) + kin(npar)%p(i,npar)
    end do
    eval_pt_jl2 = v1_pt(pjl2)
  end function eval_pt_jl2

  double precision function eval_ht_jl1(npar)
    integer, intent(in) :: npar
    eval_ht_jl1 =   eval_obs(id_pt_j1, npar) &
                & + eval_obs(id_pt_l1, npar)
  end function eval_ht_jl1

  double precision function eval_ht_jl2(npar)
    integer, intent(in) :: npar
    eval_ht_jl2 =   eval_obs(id_pt_j1, npar) &
                & + eval_obs(id_pt_l2, npar)
  end function eval_ht_jl2

  double precision function eval_pt_Vj(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pVj
    integer :: i
    do i=1,4
      pVj(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar) &
            & + kin(npar)%pjets(i,1)
    end do
    eval_pt_Vj = v1_pt(pVj)
  end function eval_pt_Vj

  double precision function eval_ptavg_Vj(npar)
    integer, intent(in) :: npar
    double precision :: ptV, ptj1
    ptV  = eval_obs(id_pt_V,  npar)
    ptj1 = eval_obs(id_pt_j1, npar)
    eval_ptavg_Vj = (ptV + ptj1) / 2d0
  end function eval_ptavg_Vj

  double precision function eval_minv_Vj(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pVj
    integer :: i
    do i=1,4
      pVj(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar) &
            & + kin(npar)%pjets(i,1)
    end do
    eval_minv_Vj = v1_minv(pVj)
  end function eval_minv_Vj

  double precision function eval_ystar_Vj(npar)
    integer, intent(in) :: npar
    double precision :: yV, yj1
    yV  = eval_obs(id_y_V, npar)
    yj1 = eval_obs(id_y_j1, npar)
    eval_ystar_Vj = abs(yV - yj1) / 2d0
  end function eval_ystar_Vj

  double precision function eval_yboost_Vj(npar)
    integer, intent(in) :: npar
    double precision :: yV, yj1
    yV  = eval_obs(id_y_V, npar)
    yj1 = eval_obs(id_y_j1, npar)
    eval_yboost_Vj = abs(yV + yj1) / 2d0
  end function eval_yboost_Vj


  double precision function eval_ptrat_Vclj(npar)
    integer, intent(in) :: npar
    double precision :: dRmin, ptV, ptj
    integer :: idx
    eval_ptrat_Vclj = -1d0
    !> ensures that `id_idx_Vclj` is set
    dRmin  = eval_obs(id_min_dR_Vj, npar)
    if (dRmin < 0d0) return
    idx = INT( eval_obs(id_idx_Vclj, npar) )
    ptV = eval_obs(id_pt_V, npar)
    ptj = eval_pt_jet(npar, idx)
    eval_ptrat_Vclj = ptV / ptj
  end function eval_ptrat_Vclj


  !----- jets: 1,2,...  <-->  leading, sub-leading, ...

  double precision function eval_pt_jet(npar, ijet)
    integer, intent(in) :: npar, ijet
    eval_pt_jet = v1_pt(kin(npar)%pjets(:,ijet))
  end function eval_pt_jet

  double precision function eval_e_jet(npar, ijet)
    integer, intent(in) :: npar, ijet
    eval_e_jet = kin(npar)%pjets(4,ijet)
  end function eval_e_jet

  !double precision function eval_e_jet_epemZH(npar, ijet)
  !  integer, intent(in) :: npar, ijet
  !  eval_e_jet_epemZH = kin(npar)%pjets(4,ijet)
  !end function eval_e_jet_epemZH

  double precision function eval_y_jet(npar, ijet)
    integer, intent(in) :: npar, ijet
    eval_y_jet = v1_y(kin(npar)%pjets(:,ijet))
  end function eval_y_jet

  ! after recombination eta_j[i] in general not the same as y_j[i]
  double precision function eval_eta_jet(npar, ijet)
    integer, intent(in) :: npar, ijet
    eval_eta_jet = v1_eta(kin(npar)%pjets(:,ijet))
  end function eval_eta_jet


  double precision function eval_sum_pt_jets(npar)
    integer, intent(in) :: npar
    integer :: i
    eval_sum_pt_jets = 0d0
    do i=1,kin(npar)%njets
      eval_sum_pt_jets = eval_sum_pt_jets  &
                       & + v1_pt(kin(npar)%pjets(:,i))
    end do
  end function eval_sum_pt_jets

  double precision function eval_deltapt_j12(npar)
    integer, intent(in) :: npar
    double precision :: ptj1, ptj2
    ptj1 = eval_obs(id_pt_j1, npar)
    ptj2 = eval_obs(id_pt_j2, npar)
    eval_deltapt_j12 = abs(ptj1 - ptj2)
  end function eval_deltapt_j12

  double precision function eval_dR_j12(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pj12
    eval_dR_j12 = v2_delta_R(kin(npar)%pjets(1:4,1) , kin(npar)%pjets(1:4,2))
  end function eval_dR_j12

  double precision function eval_pt_j12(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pj12
    pj12(1:4) = kin(npar)%pjets(1:4,1) + kin(npar)%pjets(1:4,2)
    eval_pt_j12 = v1_pt(pj12)
  end function eval_pt_j12

  double precision function eval_deltaeta_j12(npar)
    integer, intent(in) :: npar
    double precision :: etaj1, etaj2
    etaj1 = eval_obs(id_eta_j1, npar)
    etaj2 = eval_obs(id_eta_j2, npar)
    eval_deltaeta_j12 = abs(etaj1 - etaj2)
  end function eval_deltaeta_j12

  double precision function eval_avgeta_j12(npar)
    integer, intent(in) :: npar
    double precision :: etaj1, etaj2
    etaj1 = eval_obs(id_eta_j1, npar)
    etaj2 = eval_obs(id_eta_j2, npar)
    eval_avgeta_j12 = (etaj1 + etaj2)/2d0
  end function eval_avgeta_j12

  double precision function eval_avgeta_j123(npar)
    integer, intent(in) :: npar
    double precision :: etaj1, etaj2, etaj3
    etaj1 = eval_obs(id_eta_j1, npar)
    etaj2 = eval_obs(id_eta_j2, npar)
    etaj3 = eval_obs(id_eta_j3, npar)
    eval_avgeta_j123 = (etaj1 + etaj2 + etaj3)/3d0
  end function eval_avgeta_j123

  double precision function eval_deltay_j12(npar)
    integer, intent(in) :: npar
    double precision :: yj1, yj2
    yj1 = eval_obs(id_y_j1, npar)
    yj2 = eval_obs(id_y_j2, npar)
    eval_deltay_j12 = abs(yj1 - yj2)
  end function eval_deltay_j12

  double precision function eval_deltay_j13(npar)
    integer, intent(in) :: npar
    double precision :: yj1, yj3
    yj1 = eval_obs(id_y_j1, npar)
    yj3 = eval_obs(id_y_j3, npar)
    eval_deltay_j13 = abs(yj1 - yj3)
  end function eval_deltay_j13

  double precision function eval_deltay_j23(npar)
    integer, intent(in) :: npar
    double precision :: yj2, yj3
    yj2 = eval_obs(id_y_j2, npar)
    yj3 = eval_obs(id_y_j3, npar)
    eval_deltay_j23 = abs(yj2 - yj3)
  end function eval_deltay_j23

  double precision function eval_deltaphi_j12(npar)
    integer, intent(in) :: npar
    eval_deltaphi_j12 = v2_delta_phi( kin(npar)%pjets(:,1),  &
    &                                 kin(npar)%pjets(:,2) )
  end function eval_deltaphi_j12

  double precision function eval_deltaphi_j13(npar)
    integer, intent(in) :: npar
    eval_deltaphi_j13 = v2_delta_phi( kin(npar)%pjets(:,1),  &
    &                                 kin(npar)%pjets(:,3) )
  end function eval_deltaphi_j13

  double precision function eval_deltaphi_j23(npar)
    integer, intent(in) :: npar
    eval_deltaphi_j23 = v2_delta_phi( kin(npar)%pjets(:,2),  &
    &                                 kin(npar)%pjets(:,3) )
  end function eval_deltaphi_j23

  double precision function eval_chi_j12(npar)
    integer, intent(in) :: npar
    double precision :: abs_del_y_j12
    abs_del_y_j12 = eval_obs(id_deltay_j12, npar)
    eval_chi_j12 = exp( abs_del_y_j12 )
  end function eval_chi_j12

  double precision function eval_ystar_j12(npar)
    integer, intent(in) :: npar
    double precision :: abs_del_y_j12
    abs_del_y_j12 = eval_obs(id_deltay_j12, npar)
    eval_ystar_j12 = abs_del_y_j12 / 2d0
  end function eval_ystar_j12

  double precision function eval_yboost_j12(npar)
    integer, intent(in) :: npar
    double precision :: yj1, yj2
    yj1 = eval_obs(id_y_j1, npar)
    yj2 = eval_obs(id_y_j2, npar)
    eval_yboost_j12 = abs(yj1 + yj2) / 2d0
  end function eval_yboost_j12

  double precision function eval_max_abs_y_j12(npar)
    integer, intent(in) :: npar
    double precision :: yj1, yj2
    yj1 = eval_obs(id_abs_y_j1, npar)
    yj2 = eval_obs(id_abs_y_j2, npar)
    eval_max_abs_y_j12 = max(yj1, yj2)
  end function eval_max_abs_y_j12

  double precision function eval_minv_j12(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pj12
    pj12(1:4) = kin(npar)%pjets(1:4,1) + kin(npar)%pjets(1:4,2)
    eval_minv_j12 = v1_minv(pj12)
  end function eval_minv_j12

  double precision function eval_minv_j45(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pj45
    pj45(1:4) = kin(npar)%pjets(1:4,4) + kin(npar)%pjets(1:4,5)
    eval_minv_j45 = v1_minv(pj45)
  end function eval_minv_j45

  subroutine set_jet_fb(npar)
    integer, intent(in) :: npar
    integer :: i, if, ib
    double precision :: y, yf, yb
    !> find the most forward (largest y) & backward (smallest y) jets
    if = -1
    ib = -1
    do i=1,kin(npar)%njets
      y = eval_y_jet(npar,i)
      if ( if < 0 .or. y > yf ) then
        if = i
        yf = y
      end if
      if ( ib < 0 .or. y < yb ) then
        ib = i
        yb = y
      end if
    end do
    !> copy & store
    list_cache(id_deltay_jfb)%value   = abs(yf-yb)
    list_cache(id_deltaeta_jfb)%value = abs( eval_eta_jet(npar,if) - eval_eta_jet(npar,ib) )
    list_cache(id_deltaphi_jfb)%value = v2_delta_phi( kin(npar)%pjets(:,if),  &
                                      &               kin(npar)%pjets(:,ib) )
    list_cache(id_deltay_jfb)%qcached   = .true.
    list_cache(id_deltaphi_jfb)%qcached = .true.
    list_cache(id_deltaeta_jfb)%qcached = .true.
  end subroutine set_jet_fb

  double precision function eval_pt_j1expYstar(npar)
    integer, intent(in) :: npar
    eval_pt_j1expYstar = v1_pt(kin(npar)%pjets(:,1))*exp(0.3d0*eval_ystar_j12(npar))
  end function eval_pt_j1expYstar

  double precision function eval_minv_j123(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pj123
    pj123(1:4) = kin(npar)%pjets(1:4,1)  &
    &          + kin(npar)%pjets(1:4,2)  &
    &          + kin(npar)%pjets(1:4,3)
    eval_minv_j123 = v1_minv(pj123)
  end function eval_minv_j123

  !> definition from 1411.1855
  double precision function eval_ystar_j123(npar)
    integer, intent(in) :: npar
    double precision :: abs_del_y_j12, abs_del_y_j23, abs_del_y_j13
    abs_del_y_j12 = eval_obs(id_deltay_j12, npar)
    abs_del_y_j23 = eval_obs(id_deltay_j23, npar)
    abs_del_y_j13 = eval_obs(id_deltay_j13, npar)
    eval_ystar_j123 = abs_del_y_j12 + abs_del_y_j23 + abs_del_y_j13
  end function eval_ystar_j123

  !> definition from 1412.1633
  double precision function eval_ymax_j123(npar)
    integer, intent(in) :: npar
    double precision :: y_j1, y_j2, y_j3
    double precision :: max_abs_y, max_y, min_y
    y_j1 = eval_obs(id_y_j1, npar)
    y_j2 = eval_obs(id_y_j2, npar)
    y_j3 = eval_obs(id_y_j3, npar)
    max_abs_y = max(abs(y_j1), abs(y_j2), abs(y_j3))
    max_y = max(y_j1, y_j2, y_j3)
    min_y = min(y_j1, y_j2, y_j3)
    eval_ymax_j123 = sign( max_abs_y , abs(max_y)-abs(min_y) )
  end function eval_ymax_j123

  double precision function eval_ptavg_j12(npar)
    integer, intent(in) :: npar
    eval_ptavg_j12 = ( v1_pt(kin(npar)%pjets(:,1)) &
                   & + v1_pt(kin(npar)%pjets(:,2)) ) / 2d0
  end function eval_ptavg_j12

  double precision function eval_ptavg_j123(npar)
    integer, intent(in) :: npar
    eval_ptavg_j123 = ( v1_pt(kin(npar)%pjets(:,1)) &
                    & + v1_pt(kin(npar)%pjets(:,2)) &
                    & + v1_pt(kin(npar)%pjets(:,3)) ) / 3d0
  end function eval_ptavg_j123

  double precision function eval_ptavg_jall(npar)
    integer, intent(in) :: npar
    integer :: i
    eval_ptavg_jall = 0d0
    do i=1,kin(npar)%njets
      eval_ptavg_jall = eval_ptavg_jall + v1_pt(kin(npar)%pjets(:,i))
    end do
    eval_ptavg_jall = eval_ptavg_jall / DBLE(kin(npar)%njets)
  end function eval_ptavg_jall

  double precision function eval_ptavg_geom_j12(npar)
    integer, intent(in) :: npar
    eval_ptavg_geom_j12 = sqrt( v1_pt(kin(npar)%pjets(:,1)) &
                        &     * v1_pt(kin(npar)%pjets(:,2)) )
  end function eval_ptavg_geom_j12

  double precision function eval_ptavg_geom_jall(npar)
    integer, intent(in) :: npar
    integer :: i
    eval_ptavg_geom_jall = 1d0
    do i=1,kin(npar)%njets
      eval_ptavg_geom_jall = eval_ptavg_geom_jall * v1_pt(kin(npar)%pjets(:,i))
    end do
    eval_ptavg_geom_jall = eval_ptavg_geom_jall ** (1d0/DBLE(kin(npar)%njets))
  end function eval_ptavg_geom_jall

  double precision function eval_etavg_j12(npar)
    integer, intent(in) :: npar
    eval_etavg_j12 = ( v1_et(kin(npar)%pjets(:,1)) &
                   & + v1_et(kin(npar)%pjets(:,2)) ) / 2d0
  end function eval_etavg_j12

  double precision function eval_etavg_j123(npar)
    integer, intent(in) :: npar
    eval_etavg_j123 = ( v1_et(kin(npar)%pjets(:,1)) &
                    & + v1_et(kin(npar)%pjets(:,2)) &
                    & + v1_et(kin(npar)%pjets(:,3)) ) / 3d0
  end function eval_etavg_j123

  double precision function eval_etavg_jall(npar)
    integer, intent(in) :: npar
    integer :: i
    eval_etavg_jall = 0d0
    do i=1,kin(npar)%njets
      eval_etavg_jall = eval_etavg_jall + v1_et(kin(npar)%pjets(:,i))
    end do
    eval_etavg_jall = eval_etavg_jall / DBLE(kin(npar)%njets)
  end function eval_etavg_jall

  double precision function eval_etavg_geom_jall(npar)
    integer, intent(in) :: npar
    integer :: i
    eval_etavg_geom_jall = 1d0
    do i=1,kin(npar)%njets
      eval_etavg_geom_jall = eval_etavg_geom_jall * v1_et(kin(npar)%pjets(:,i))
    end do
    eval_etavg_geom_jall = eval_etavg_geom_jall ** (1d0/DBLE(kin(npar)%njets))
  end function eval_etavg_geom_jall

  double precision function eval_et2_j12(npar)
    integer, intent(in) :: npar
    eval_et2_j12 = ( v1_et(kin(npar)%pjets(:,1))**2 &
                   & + v1_et(kin(npar)%pjets(:,2))**2 )
  end function eval_et2_j12

  !> photon observables

  !----- photons: 1,2,...  <-->  leading, sub-leading, ...

  double precision function eval_pt_gam(npar, ith)
    integer, intent(in) :: npar, ith
    eval_pt_gam = v1_pt(kin(npar)%pphotons(:,ith))
  end function eval_pt_gam

  double precision function eval_e_gam(npar, ith)
    integer, intent(in) :: npar, ith
    eval_e_gam = kin(npar)%pphotons(4,ith)
  end function eval_e_gam

  double precision function eval_y_gam(npar, ith)
    integer, intent(in) :: npar, ith
    eval_y_gam = v1_y(kin(npar)%pphotons(:,ith))
  end function eval_y_gam

  double precision function eval_minv_gam12(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: psum
    psum(:) =   kin(npar)%pphotons(:,1)  &
            & + kin(npar)%pphotons(:,2)
    eval_minv_gam12 = v1_minv(psum)
  end function eval_minv_gam12

  double precision function eval_pt_gam12(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: psum
    psum(:) =   kin(npar)%pphotons(:,1)  &
            & + kin(npar)%pphotons(:,2)
    eval_pt_gam12 = v1_pt(psum)
  end function eval_pt_gam12

  double precision function eval_ptavg_gam12(npar)
    integer, intent(in) :: npar
    double precision :: pt1, pt2
    pt1 = eval_obs(id_pt_gam1, npar)
    pt2 = eval_obs(id_pt_gam2, npar)
    eval_ptavg_gam12 = (pt1+pt2)/2d0
  end function eval_ptavg_gam12

  double precision function eval_ptavg_geom_gam12(npar)
    integer, intent(in) :: npar
    double precision :: pt1, pt2
    pt1 = eval_obs(id_pt_gam1, npar)
    pt2 = eval_obs(id_pt_gam2, npar)
    eval_ptavg_geom_gam12 = sqrt(pt1*pt2)
  end function eval_ptavg_geom_gam12

  double precision function eval_y_gam12(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: psum
    psum(:) =   kin(npar)%pphotons(:,1)  &
            & + kin(npar)%pphotons(:,2)
    eval_y_gam12 = v1_y(psum)
  end function eval_y_gam12

  ! Common mur and muf scale choice for di-photon
  double precision function eval_minv_pt_gam12(npar)
    integer, intent(in) :: npar
    double precision :: minv, pt
    minv = eval_obs(id_minv_gam12, npar)
    pt   = eval_obs(id_pt_gam12, npar)
    eval_minv_pt_gam12 = sqrt(minv**2+pt**2)/4d0
  end function eval_minv_pt_gam12

  ! \phi^*_\eta
  ! defined in Sect. 3 of arXiv:1009.1580 [hep-ex]
  double precision function eval_phi_star_gam12(npar)
    use Constants_mod
    integer, intent(in) :: npar
    double precision :: del_phi, del_eta, cos_th,sin_th
    del_phi = eval_obs(id_deltaphi_gam12, npar)
    del_eta = eval_obs(id_deltay_gam12, npar)  ! massless: eta = y
    cos_th = tanh(del_eta/2d0)
    sin_th = sqrt( (1d0+cos_th)*(1d0-cos_th) )
    eval_phi_star_gam12 = tan( (pi-del_phi)/2d0 ) * sin_th
  end function eval_phi_star_gam12

  double precision function eval_deltaphi_gam12(npar)
    integer, intent(in) :: npar
    eval_deltaphi_gam12 =  &
    &  v2_delta_phi( kin(npar)%pphotons(:,1),  &
                   & kin(npar)%pphotons(:,2) )
  end function eval_deltaphi_gam12

  double precision function eval_deltay_gam12(npar)
    integer, intent(in) :: npar
    eval_deltay_gam12 =  &
    &  v2_delta_y( kin(npar)%pphotons(:,1),  &
                 & kin(npar)%pphotons(:,2) )
  end function eval_deltay_gam12

  double precision function eval_abs_deltay_gam12(npar)
    integer, intent(in) :: npar
    double precision :: deltay_gam12
    deltay_gam12 = eval_obs(id_deltay_gam12, npar)
    eval_abs_deltay_gam12 = abs(deltay_gam12)
  end function eval_abs_deltay_gam12

  double precision function eval_deltaR_gam12(npar)
    integer, intent(in) :: npar
    eval_deltaR_gam12 =  &
    &  v2_delta_R( kin(npar)%pphotons(:,1),  &
                 & kin(npar)%pphotons(:,2) )
  end function eval_deltaR_gam12

  double precision function eval_costhst_gam12(npar)
    integer, intent(in) :: npar
    double precision :: y_g1, y_g2
    y_g1 = eval_obs(id_y_gam1, npar)  ! leading
    y_g2 = eval_obs(id_y_gam2, npar)  ! sub-leading
    eval_costhst_gam12 = abs( tanh( (y_g1-y_g2)/2d0 ) )
  end function eval_costhst_gam12

  double precision function eval_abscosthst_gam12(npar)
    integer, intent(in) :: npar
    double precision :: y_g1, y_g2
    y_g1 = eval_obs(id_y_gam1, npar)  ! leading
    y_g2 = eval_obs(id_y_gam2, npar)  ! sub-leading
    eval_abscosthst_gam12 = tanh(abs((y_g1-y_g2))/2d0)
  end function eval_abscosthst_gam12

  double precision function eval_abscosthstCS_gam12(npar)
    integer, intent(in) :: npar
    double precision :: pt12, m12
    double precision :: p1p,p1m, p2p,p2m
    pt12 = eval_obs(id_pt_gam12, npar)
    m12  = eval_obs(id_minv_gam12, npar)
    p1p = kin(npar)%pphotons(4,1)+kin(npar)%pphotons(3,1)
    p1m = kin(npar)%pphotons(4,1)-kin(npar)%pphotons(3,1)
    p2p = kin(npar)%pphotons(4,2)+kin(npar)%pphotons(3,2)
    p2m = kin(npar)%pphotons(4,2)-kin(npar)%pphotons(3,2)
    eval_abscosthstCS_gam12 = abs((p1p*p2m)-(p1m*p2p))/m12/sqrt(m12**2+pt12**2)
  end function eval_abscosthstCS_gam12

  double precision function eval_ptt_gam12(npar)
    integer, intent(in) :: npar
    !> in the ATLAS paper, it sounds like taking the 3-momenta but that's wrong.
    !> only the transverse component (x,y)
    double precision :: pP(2), pM(2), vpPM, vpMM
    integer :: i
    pP = kin(npar)%pphotons(1:2,1) + kin(npar)%pphotons(1:2,2)
    pM = kin(npar)%pphotons(1:2,1) - kin(npar)%pphotons(1:2,2)
    vpPM = 0d0
    vpMM = 0d0
    do i=1,2
      vpPM = vpPM + pP(i)*pM(i)
      vpMM = vpMM + pM(i)**2
    end do
    pP = pP - (vpPM/vpMM) * pM  ! orthogonal component w.r.t. pM axis
    eval_ptt_gam12 = 0d0
    do i=1,2
      eval_ptt_gam12 = eval_ptt_gam12 + pP(i)**2
    end do
    eval_ptt_gam12 = sqrt(eval_ptt_gam12)
  end function eval_ptt_gam12

  ! transverse component of p_Tgg wrt thrust axis of diphoton system - this is what ATLAS calls a_T
  double precision function eval_absptt_gam12(npar)
    integer, intent(in) :: npar
    type(Kin_t), pointer :: kd
    double precision :: abs_t
    kd => kin(npar)
    ! ordering gives relative minus sign; taking absolute value at end
    abs_t = sqrt((kd%pphotons(1,1)-kd%pphotons(1,2))**2 + (kd%pphotons(2,1)-kd%pphotons(2,2))**2)
    eval_absptt_gam12 = 2d0*(kd%pphotons(1,1) * kd%pphotons(2,2) - kd%pphotons(2,1) * kd%pphotons(1,2))
    eval_absptt_gam12 = abs(eval_absptt_gam12) / abs_t
  end function eval_absptt_gam12

  ! absolute value of a_T variable defined in arXiv:0807.4956 - i.e. |ptt| (above) for dphigg > pi/2, and |pt_gg| for dphigg < pi/2
  double precision function eval_absat_gam12(npar)
    use Constants_mod
    integer, intent(in) :: npar
    double precision :: dphi
    dphi = eval_deltaphi_gam12(npar)
    if ( dphi .gt. pi/2d0) then
       eval_absat_gam12 = eval_absptt_gam12(npar)
    else
       eval_absat_gam12 = eval_pt_gam12(npar)
    end if
  end function eval_absat_gam12

  double precision function eval_deltaphi_gam1j1(npar)
    integer, intent(in) :: npar
    eval_deltaphi_gam1j1 =  &
      & v2_delta_phi( kin(npar)%pphotons(:,1), kin(npar)%pjets(:,1) )
  end function eval_deltaphi_gam1j1

  double precision function eval_minv_gam1j1(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: psum
    psum(:) =   kin(npar)%pphotons(:,1) &
            & + kin(npar)%pjets(:,1)
    eval_minv_gam1j1 = v1_minv(psum)
  end function eval_minv_gam1j1

  double precision function eval_costhstar_gam1j1(npar)
    integer, intent(in) :: npar
    double precision :: y_gam1, y_j1
    y_gam1 = eval_obs(id_y_gam1, npar)
    y_j1   = eval_obs(id_y_j1, npar)
    eval_costhstar_gam1j1 = tanh( (y_j1-y_gam1)/2d0 )
  end function eval_costhstar_gam1j1

  double precision function eval_yPlus_gam1j1(npar)
    integer, intent(in) :: npar
    double precision :: y_gam1, y_j1
    y_gam1 = eval_obs(id_y_gam1, npar)
    y_j1   = eval_obs(id_y_j1, npar)
    eval_yPlus_gam1j1 = y_gam1 + y_j1
  end function eval_yPlus_gam1j1

  double precision function eval_yMinus_gam1j1(npar)
    integer, intent(in) :: npar
    double precision :: y_gam1, y_j1
    y_gam1 = eval_obs(id_y_gam1, npar)
    y_j1   = eval_obs(id_y_j1, npar)
    eval_yMinus_gam1j1 = y_gam1 - y_j1
  end function eval_yMinus_gam1j1

  double precision function eval_min_dR_gamj(npar)
    integer, intent(in) :: npar
    integer :: igam, ijet
    double precision :: dR
    eval_min_dR_gamj = -1d0
    do igam=1,kin(npar)%nphotons
    do ijet=1,kin(npar)%njets
      dR = v2_delta_R( kin(npar)%pphotons(:,igam),  &
                     & kin(npar)%pjets(:,ijet) )
      if ( (eval_min_dR_gamj < 0d0) .or. (dR < eval_min_dR_gamj) ) eval_min_dR_gamj = dR
    end do
    end do
  end function eval_min_dR_gamj

  double precision function eval_min_dR_exp_gam1j1(npar)
    integer, intent(in) :: npar
    eval_min_dR_exp_gam1j1 = &
         & v2_delta_R_exp( kin(npar)%pphotons(:,1), kin(npar)%pjets(:,1) )
  end function eval_min_dR_exp_gam1j1

  ! scalar pt sum over photon and all final state particles
  double precision function eval_htpart_photon(npar)
    integer, intent(in) :: npar
    integer :: i
    eval_htpart_photon = 0d0
    do i=3,npar
       eval_htpart_photon = eval_htpart_photon + v1_pt(kin(npar)%p(:,i))
    end do
  end function eval_htpart_photon

  double precision function eval_imbalance_pt_gam1j1(npar)
    integer, intent(in) :: npar
    double precision :: ptj, ptgam
    eval_imbalance_pt_gam1j1 = 0d0
    ptj = eval_pt_jet(npar, 1)
    ptgam = eval_pt_gam(npar, 1)
    eval_imbalance_pt_gam1j1 = ptgam/ptj
  end function eval_imbalance_pt_gam1j1

  double precision function eval_tau_j1(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pj1
    double precision, dimension(4) :: ph
    pj1(1:4) = kin(npar)%pjets(1:4,1)
    ph(1:4)  = kin(npar)%p(1:4,npar-1)+kin(npar)%p(1:4,npar)
    eval_tau_j1 = sqrt(v1_pt2(pj1)+v1_minv2(pj1))/2/dcosh(v1_y(pj1)-v1_y(ph))
  end function eval_tau_j1

  double precision function eval_sum_tau_jets(npar)
    integer, intent(in) :: npar
    integer :: i
    double precision, dimension(4) :: pjet
    double precision, dimension(4) :: ph
    ph(1:4) = kin(npar)%p(1:4,npar-1) + kin(npar)%p(1:4,npar)
    eval_sum_tau_jets = 0d0
    do i=1,kin(npar)%njets
       pjet(1:4) = kin(npar)%pjets(1:4,i)
       eval_sum_tau_jets = eval_sum_tau_jets &
         &   + sqrt(v1_pt2(pjet)+v1_minv2(pjet))/2/dcosh(v1_y(pjet)-v1_y(ph))
    end do
  end function eval_sum_tau_jets

  double precision function eval_max_tau_jet(npar)
    integer, intent(in) :: npar
    integer :: i
    double precision :: eval_tau_jet
    double precision, dimension(4) :: pjet
    double precision, dimension(4) :: ph
    ph(1:4)  = kin(npar)%p(1:4,npar-1)+kin(npar)%p(1:4,npar)
    eval_max_tau_jet = 0d0
    eval_tau_jet = 0d0
    do i=1,kin(npar)%njets
       pjet(1:4) = kin(npar)%pjets(1:4,kin(npar)%njets)
       eval_tau_jet = sqrt(v1_pt2(pjet)+v1_minv2(pjet))/2/dcosh(v1_y(pjet)-v1_y(ph))
       if (eval_max_tau_jet.le.eval_tau_jet) then
           eval_max_tau_jet=eval_tau_jet
       endif
    end do
  end function eval_max_tau_jet

  !----- "perfect" jet observables
  subroutine set_jets_nocut(npar)
    integer, intent(in) :: npar
    integer :: i
    double precision :: pt_1,pt_2,pt_i, sum_pt, prod_pt

    !> initialise the recombination algorithm
    call initRecomb_jet(npar)
    !> cluster the jets
    call cluster_jet()
    !> sort in pt
    call sort_jet()

    !> if njets < 2 throw exception
    if (njets_jet < 2) then
      print*, "set_jets_nocut: less than two reconstructed jets: ", njets_jet
      stop
    end if

    !> compute sums and products
    sum_pt  = 0d0
    prod_pt = 1d0
    do i=1,njets_jet
      pt_i = sqrt( jets(pt_sort_jet(i))%pt2 )
      if (i==1) pt_1 = pt_i
      if (i==2) pt_2 = pt_i
      sum_pt  = sum_pt  + pt_i
      prod_pt = prod_pt * pt_i
    end do

    !> compute the obs & cache
    list_cache(id_pt_j1_nocut)%value             = pt_1
    list_cache(id_pt_j2_nocut)%value             = pt_2
    list_cache(id_ht_jall_nocut)%value           = sum_pt
    list_cache(id_ptavg_j12_nocut)%value         = (pt_1+pt_2)/2d0
    list_cache(id_ptavg_jall_nocut)%value        = sum_pt / DBLE(njets_jet)
    list_cache(id_ptavg_geom_j12_nocut)%value    = sqrt(pt_1*pt_2)
    list_cache(id_ptavg_geom_jall_nocut)%value   = prod_pt**(1d0/DBLE(njets_jet))

    list_cache(id_pt_j1_nocut)%qcached           = .true.
    list_cache(id_pt_j2_nocut)%qcached           = .true.
    list_cache(id_ht_jall_nocut)%qcached         = .true.
    list_cache(id_ptavg_j12_nocut)%qcached       = .true.
    list_cache(id_ptavg_jall_nocut)%qcached      = .true.
    list_cache(id_ptavg_geom_j12_nocut)%qcached  = .true.
    list_cache(id_ptavg_geom_jall_nocut)%qcached = .true.

  end subroutine set_jets_nocut


  !----- R=1 jet observables (automatically "perfect" = nocuts)
  subroutine set_jets_R1(npar)
    integer, intent(in) :: npar
    double precision, parameter :: fixedRSq = 1d0**2
    integer :: i
    double precision :: pt_1,pt_2,pt_i, sum_pt, prod_pt

    !> initialise the recombination algorithm
    call initRecomb_jet(npar)
    !> cluster the jets
    call cluster_jet(RSq = fixedRSq)
    !> sort in pt
    call sort_jet()

    !> if njets < 2 throw exception
    if (njets_jet < 2) then
      print*, "set_jets_R1: less than two reconstructed jets: ", njets_jet
      stop
    end if

    !> compute sums and products
    sum_pt  = 0d0
    prod_pt = 1d0
    do i=1,njets_jet
      pt_i = sqrt( jets(pt_sort_jet(i))%pt2 )
      if (i==1) pt_1 = pt_i
      if (i==2) pt_2 = pt_i
      sum_pt  = sum_pt  + pt_i
      prod_pt = prod_pt * pt_i
    end do

    !> compute the obs & cache
    list_cache(id_pt_j1_R1)%value             = pt_1
    list_cache(id_pt_j2_R1)%value             = pt_2
    list_cache(id_ht_jall_R1)%value           = sum_pt
    list_cache(id_ptavg_j12_R1)%value         = (pt_1+pt_2)/2d0
    list_cache(id_ptavg_jall_R1)%value        = sum_pt / DBLE(njets_jet)
    list_cache(id_ptavg_geom_j12_R1)%value    = sqrt(pt_1*pt_2)
    list_cache(id_ptavg_geom_jall_R1)%value   = prod_pt**(1d0/DBLE(njets_jet))

    list_cache(id_pt_j1_R1)%qcached           = .true.
    list_cache(id_pt_j2_R1)%qcached           = .true.
    list_cache(id_ht_jall_R1)%qcached         = .true.
    list_cache(id_ptavg_j12_R1)%qcached       = .true.
    list_cache(id_ptavg_jall_R1)%qcached      = .true.
    list_cache(id_ptavg_geom_j12_R1)%qcached  = .true.
    list_cache(id_ptavg_geom_jall_R1)%qcached = .true.

  end subroutine set_jets_R1

  !----- "perfect" jet observables for epemZH
  subroutine set_jets_epemZH(npar)
    integer, intent(in) :: npar
    double precision :: ej(npar), yj(npar), pj12(4), palljets(4)
    double precision :: p1(4), p2(4), cos12, dR12, E_H
    integer :: i

    !> initialise the recombination algorithm
    call initRecomb_jet(npar)
    !> cluster the jets
    call cluster_jade_jet()
    !> sort in energy
    call sort_jet_energy()
    !call sort_jet() !SC: not working anymore, because I call energy_sort_jet in eval_e_jet_energy, correct as it is

    !> if njets < 1 throw exception
    if (njets_jet < 1) then
      print*, "set_jets_epemZH: less than one reconstructed jets: ", njets_jet
      stop
    end if

    !> compute sums & products
    do i=1, njets_jet
        ej(i) =  jets(energy_sort_jet(i))%p(4)
        yj(i) =  v1_y(jets(energy_sort_jet(i))%p(1:4))
    end do
    !> start computing Higgs jets invariant mass and Energy
    palljets(1:4) = jets(energy_sort_jet(1))%p(1:4)
    E_H = jets(energy_sort_jet(1))%p(4)

    !> single jet quantities
    if (njets_jet == 1) then

      !> compute the obs & cache
      list_cache(id_e_j1_epemZH)%value             = ej(1)
      list_cache(id_y_j1_epemZH)%value             = yj(1)
      list_cache(id_minv_alljets_epemZH)%value     = v1_minv(palljets(1:4))
      list_cache(id_E_Higgs_epemZH)%value          = E_H

      list_cache(id_e_j1_epemZH)%qcached           = .true.
      list_cache(id_y_j1_epemZH)%qcached           = .true.
      list_cache(id_minv_alljets_epemZH)%qcached   = .true.
      list_cache(id_E_Higgs_epemZH)%qcached        = .true.

    end if

    !> multi jet quantities
    if (njets_jet > 1) then

      !invariant mass of the 2 leading jets
      pj12(1:4) = jets(energy_sort_jet(1))%p(1:4) + jets(energy_sort_jet(2))%p(1:4)
      ! continue computing invariant mass of all the clustered jets
      palljets(1:4) = palljets(1:4) + jets(energy_sort_jet(2))%p(1:4)
      if(njets_jet > 2) palljets(1:4) = palljets(1:4) + jets(energy_sort_jet(3))%p(1:4)
      if(njets_jet > 3) palljets(1:4) = palljets(1:4) + jets(energy_sort_jet(4))%p(1:4)
      ! continue computing energy of the reconstructed Higgs boson
      E_H = E_H + jets(energy_sort_jet(2))%p(4)
      if(njets_jet > 2) E_H = E_H + jets(energy_sort_jet(3))%p(4)
      if(njets_jet > 3) E_H = E_H + jets(energy_sort_jet(4))%p(4)
      !angle between the 2 leading jets
      p1 = jets(energy_sort_jet(1))%p(1:4)
      p2 = jets(energy_sort_jet(2))%p(1:4)
      cos12 = dot_eucl(p1(1:3), p2(1:3))/v1_p(p1(1:4))/v1_p(p2(1:4))
      dR12 = v2_delta_R(jets(energy_sort_jet(1))%p(1:4), jets(energy_sort_jet(2))%p(1:4))

      !> compute the obs & cache
      list_cache(id_e_j1_epemZH)%value             = ej(1)
      list_cache(id_e_j2_epemZH)%value             = ej(2)
      list_cache(id_y_j1_epemZH)%value             = yj(1)
      list_cache(id_y_j2_epemZH)%value             = yj(2)
      list_cache(id_minv_j12_epemZH)%value         = v1_minv(pj12(1:4))
      list_cache(id_minv_alljets_epemZH)%value     = v1_minv(palljets(1:4))
      list_cache(id_costh_j12_epemZH)%value        = cos12
      list_cache(id_dR_j12_epemZH)%value           = dR12
      list_cache(id_E_Higgs_epemZH)%value          = E_H
      !print*, "ej1: ", ej(1), "ej2: ", ej(2)
      !print*, repeat("=", 80)

      list_cache(id_e_j1_epemZH)%qcached           = .true.
      list_cache(id_e_j2_epemZH)%qcached           = .true.
      list_cache(id_y_j1_epemZH)%qcached           = .true.
      list_cache(id_y_j2_epemZH)%qcached           = .true.
      list_cache(id_minv_j12_epemZH)%qcached       = .true.
      list_cache(id_minv_alljets_epemZH)%qcached   = .true.
      list_cache(id_costh_j12_epemZH)%qcached      = .true.
      list_cache(id_dR_j12_epemZH)%qcached         = .true.
      list_cache(id_E_Higgs_epemZH)%qcached        = .true.

    end if

  end subroutine set_jets_epemZH

  !-----------------------------------------------------------------------------
  !> @brief
  !> compute N-jettiness (dimensionless)
  !> arXiv:1004.2489 [hep-ph]
  !> our normalisation follows arXiv:1711.09984 [hep-ph]
  !
  !> @param[in] npar momentum set
  !> @param[in] N number of jets in the Born process: "N"-jettiness (tau_N)
  !-----------------------------------------------------------------------------
  subroutine set_jettiness(npar, N)
    integer, intent(in) :: npar, N
    integer :: i, j
    type(Kin_t), pointer :: kd
    double precision :: tauN, pnorm, di_min
    double precision :: qref_in(4,2), qref_out(4,3)  ! up to 3-jettiness

    if (jetalg==0) then
      print*, "set_jettiness: need to have a jet algorithm active for this observable"
      stop
    end if

    if ( (N < 0) .or. (N > 3) ) then
      print*, "set_jettiness: only N = 0,1,2,3 supported:", N
      stop
    end if

    !# (1) perform a jet clustering
    call initRecomb_jet(npar)
    if ( nproto_jet < N ) then
      print*, "set_jettiness: not enough partons:", nproto_jet, "<", N
      stop
    end if
    !> cluster the jets
    call cluster_jet()
    if (njets_jet < N) stop "set_jettiness: clustered too much?!"
    !> sort in pt
    call sort_jet()

    !# (2) compute (light-like) reference axes (normalised -> dimensionless)
    !> prettify code
    kd => kin(npar)
    !> initial-state axes
    !  (normalisation removes dependence on initial-state collinear splittings)
    qref_in  = 0d0
    do i=1,2
      qref_in(:,i) = kd%p(:,i) / kd%p(4,i)
    end do
    !> take the N leading jets to determine final-state axes
    qref_out = 0d0
    do i=1,N
      pnorm = sqrt( dot_eucl(jets(pt_sort_jet(i))%p(1:3), jets(pt_sort_jet(i))%p(1:3)) )
      qref_out(1:3,i) = jets(pt_sort_jet(i))%p(1:3) / pnorm
      qref_out(4,i)   = 1d0
      ! print*, pt_sort_jet(i), "pjet:", jets(pt_sort_jet(i))%p(:)
      ! print*, "> norm", pnorm, "pt", sqrt(jets(pt_sort_jet(i))%pt2), "y", jets(pt_sort_jet(i))%y
      ! print*, i, "qref_out:", qref_out(:,i), ", norm:", dot(qref_out(:,i),qref_out(:,i))
    end do

    !# (3) compute jettiness observable
    !> accumulate smallest scalar products
    tauN = 0d0
    do i = kd%ijets_lower, kd%ijets_upper
      ! print*, "i = ", i
      ! first deal with the initial-state reference axes
      di_min = min( dot(qref_in(:,1),kd%p(:,i)),  &
                  & dot(qref_in(:,2),kd%p(:,i)) )
      ! print*, "j = ", -1, ":", dot(qref_in(:,1),kd%p(:,i))
      ! print*, "j = ", -2, ":", dot(qref_in(:,2),kd%p(:,i))
      do j = 1, N
        di_min = min( di_min, dot(qref_out(:,j),kd%p(:,i)) )
        ! print*, "j = ", j, ":", dot(qref_out(:,j),kd%p(:,i))
      end do  ! j
      ! print*, "min:", di_min
      !> force positive in case numerical cancellation give "-epsilon"
      if ( di_min < 0d0 ) then
        if ( abs(di_min)/kd%p(4,i) < 1d-6 ) then
          di_min = abs(di_min)
        else
          print*, "set_jettiness: encountered large negative scalar product", di_min
          print*, "final-state parton", i, kd%p(:,i)
          print*, "qref", -2, qref_in(:,2), dot(qref_in(:,2),kd%p(:,i))
          print*, "qref", -1, qref_in(:,1), dot(qref_in(:,1),kd%p(:,i))
          do j = 1, N
            print*, "qref", j, qref_out(:,j), dot(qref_out(:,j),kd%p(:,i))
          end do
          stop
        end if
      end if
      tauN = tauN + di_min
    end do  ! i
    !> so far, definition of arXiv:1711.09984 [hep-ph]
    !  => [tauN] = GeV
    !> make dimensionless using shat
    tauN = tauN  / sqrt(kd%s(1,2))

    !# (4) store and return
    select case(N)
    case(0)
      list_cache(id_jettiness_tau0)%value   = tauN
      list_cache(id_jettiness_tau0)%qcached = .true.
    case(1)
      list_cache(id_jettiness_tau1)%value   = tauN
      list_cache(id_jettiness_tau1)%qcached = .true.
    case(2)
      list_cache(id_jettiness_tau2)%value   = tauN
      list_cache(id_jettiness_tau2)%qcached = .true.
    case(3)
      list_cache(id_jettiness_tau3)%value   = tauN
      list_cache(id_jettiness_tau3)%qcached = .true.
    case default
      print*, 'set_jettiness: invalid value', N
      stop
    end select

    ! ! !> check the unresolved limits
    ! ! if (kd%njets <= N .and. nproto_jet > N) then
    ! ! !> check single-unresolved limits
    ! ! if (kd%njets == N .and. nproto_jet == N+1) then
    ! ! !> check double-unresolved limits
    ! ! if (kd%njets == N .and. nproto_jet == N+2) then
    ! !> after clustering
    ! if (njets_jet < nproto_jet) then
    !   call print_momenta(npar)
    !   print*, "KinData:  ", kd%njets
    !   print*, "RefClust: ", njets_jet, "[",nproto_jet,"]"
    !   print*, "tau", N, " = ", tauN
    !   read*,
    ! end if

  end subroutine set_jettiness


  !> y_{n n+1} ycut transitions in the JADE algorithm
  !> this is *before* any jet cuts are applied!!!
  subroutine set_jet_ytrans(npar)
    integer, intent(in) :: npar

    !> initialise the recombination algorithm
    call initRecomb_jet(npar)
    !> run clustering till the end & compute y_{n n+1}
    call cluster_jade_jet(compute_ytrans = .true.)

  end subroutine set_jet_ytrans


  !> determine the momentum fractions entering the PDFs
  subroutine set_x_pdf(npar)
    use Process_mod, only : nPDFs_proc
    integer, intent(in) :: npar
    integer :: imethod
    common /method/ imethod
    integer :: igx
    common /gridix/ igx
!$omp threadprivate(/gridix/)
    !> some default init because I'm lazy to adjust init_obs...
    !> will do this more properly in init_obs, so x2 only active
    !> for LHC but not for DIS etc...
    list_cache(id_x1_pdf)%value = 0d0
    list_cache(id_x2_pdf)%value = 0d0
    list_cache(id_x1_pdf)%qcached = .true.
    list_cache(id_x2_pdf)%qcached = .true.
    !> x1
    if (nPDFs_proc > 0) then
      if (imethod==2) then
        select case (igx)
        case(1,2)
          list_cache(id_x1_pdf)%value = x1_kin
        case(3,4)
          list_cache(id_x1_pdf)%value = x1_kin / xreg1_kin
        end select
      else
        ! list_cache(id_x1_pdf)%value = x1_kin
      end if
    end if
    !> x2
    if (nPDFs_proc > 1) then
      if (imethod==2) then
        select case (igx)
        case(1,3)
          list_cache(id_x2_pdf)%value = x2_kin
        case(2,4)
          list_cache(id_x2_pdf)%value = x2_kin / xreg2_kin
        end select
      else
        list_cache(id_x2_pdf)%value = x2_kin
      end if
      ! list_cache(id_x2_pdf)%qcached = .true.
    end if
  end subroutine set_x_pdf


  !----- DIS observables

  double precision function eval_dis_dscl(npar)
    integer, intent(in) :: npar
    double precision :: ptavg_j12, q2
    ptavg_j12 = eval_obs(id_ptavg_j12, npar)
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_dscl = sqrt((q2+ptavg_j12**2)/2d0)
  end function eval_dis_dscl

  double precision function eval_dis_dscl3j(npar)
    integer, intent(in) :: npar
    double precision :: ptavg_j123, q2
    ptavg_j123 = eval_obs(id_ptavg_j123, npar)
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_dscl3j = sqrt((q2+ptavg_j123**2)/2d0)
  end function eval_dis_dscl3j

  double precision function eval_dis_dsclj1(npar)
    integer, intent(in) :: npar
    double precision :: pt_jet, q2
    pt_jet = eval_obs(id_pt_j1,npar)
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_dsclj1 = sqrt((q2+pt_jet**2)/2d0)
  end function eval_dis_dsclj1

  double precision function eval_dis_dsclj2(npar)
    integer, intent(in) :: npar
    double precision :: pt_jet, q2
    pt_jet = eval_obs(id_pt_j2,npar)
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_dsclj2 = sqrt((q2+pt_jet**2)/2d0)
  end function eval_dis_dsclj2

  double precision function eval_dis_dsclj3(npar)
    integer, intent(in) :: npar
    double precision :: pt_jet, q2
    pt_jet = eval_obs(id_pt_j3,npar)
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_dsclj3 = sqrt((q2+pt_jet**2)/2d0)
  end function eval_dis_dsclj3

  double precision function eval_dis_dsclj4(npar)
    integer, intent(in) :: npar
    double precision :: pt_jet, q2
    pt_jet = eval_obs(id_pt_j4,npar)
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_dsclj4 = sqrt((q2+pt_jet**2)/2d0)
  end function eval_dis_dsclj4


  double precision function eval_dis_dsclj1l(npar)
    integer, intent(in) :: npar
    double precision :: pt_jet, q2
    pt_jet = eval_dis_hera_etj1(npar)
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_dsclj1l = sqrt((q2+pt_jet**2)/2d0)
  end function eval_dis_dsclj1l

  double precision function eval_dis_dsclj2l(npar)
    integer, intent(in) :: npar
    double precision :: pt_jet, q2
    pt_jet = eval_dis_hera_etj2(npar)
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_dsclj2l = sqrt((q2+pt_jet**2)/2d0)
  end function eval_dis_dsclj2l

  double precision function eval_dis_dsclj3l(npar)
    integer, intent(in) :: npar
    double precision :: pt_jet, q2
    pt_jet = eval_dis_hera_etj3(npar)
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_dsclj3l = sqrt((q2+pt_jet**2)/2d0)
  end function eval_dis_dsclj3l

  double precision function eval_dis_dsclj4l(npar)
    integer, intent(in) :: npar
    double precision :: pt_jet, q2
    pt_jet = eval_dis_hera_etj4(npar)
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_dsclj4l = sqrt((q2+pt_jet**2)/2d0)
  end function eval_dis_dsclj4l



  double precision function eval_dis_dsclZEUS(npar)
    integer, intent(in) :: npar
    double precision :: etavg_j12, q2
    etavg_j12 = eval_obs(id_etavg_j12,npar)
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_dsclZEUS = sqrt(q2+etavg_j12**2)
  end function eval_dis_dsclZEUS

  double precision function eval_dis_dsclZEUS2(npar)
    integer, intent(in) :: npar
    double precision :: etavg_jall, q2
    etavg_jall = eval_obs(id_etavg_jall,npar)
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_dsclZEUS2 = sqrt(q2+etavg_jall**2)
  end function eval_dis_dsclZEUS2

  double precision function eval_dis_hera_deltaeta_j12()
    use DIS_mod
    double precision :: eta1,eta2
    eta1=v1_eta(dis%HERAjets(:,1))
    eta2=v1_eta(dis%HERAjets(:,2))
    eval_dis_hera_deltaeta_j12=abs(eta1-eta2)
  end function eval_dis_hera_deltaeta_j12

  double precision function eval_dis_hera_etaavg_j12()
    use DIS_mod, only : dis
    double precision :: eta1,eta2
    eta1=v1_eta(dis%HERAjets(:,1))
    eta2=v1_eta(dis%HERAjets(:,2))
    eval_dis_hera_etaavg_j12=0.5d0*(eta1+eta2)
  end function eval_dis_hera_etaavg_j12

  double precision function eval_dis_hera_etaj1(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    eval_dis_hera_etaj1=v1_eta(dis%HERAjets(1:4,1))
  end function eval_dis_hera_etaj1

  double precision function eval_dis_hera_etaj2(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    eval_dis_hera_etaj2=v1_eta(dis%HERAjets(1:4,2))
  end function eval_dis_hera_etaj2

  double precision function eval_dis_hera_etaj3(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    eval_dis_hera_etaj3=v1_eta(dis%HERAjets(1:4,3))
  end function eval_dis_hera_etaj3

  double precision function eval_dis_hera_etaj4(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    eval_dis_hera_etaj4=v1_eta(dis%HERAjets(1:4,4))
  end function eval_dis_hera_etaj4

  double precision function eval_dis_hera_etj1(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    eval_dis_hera_etj1=v1_et(dis%HERAjets(1:4,1))
  end function eval_dis_hera_etj1

  double precision function eval_dis_hera_etj2(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    eval_dis_hera_etj2=v1_et(dis%HERAjets(1:4,2))
  end function eval_dis_hera_etj2

  double precision function eval_dis_hera_etj3(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    eval_dis_hera_etj3=v1_et(dis%HERAjets(1:4,3))
  end function eval_dis_hera_etj3

  double precision function eval_dis_hera_etj4(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    eval_dis_hera_etj4=v1_et(dis%HERAjets(1:4,4))
  end function eval_dis_hera_etj4

  double precision function eval_dis_hera_et2j1(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    eval_dis_hera_et2j1=v1_et2(dis%HERAjets(1:4,1))
  end function eval_dis_hera_et2j1

  double precision function eval_dis_hera_et2j2(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    eval_dis_hera_et2j2=v1_et2(dis%HERAjets(1:4,2))
  end function eval_dis_hera_et2j2

  double precision function eval_dis_hera_et2j3(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    eval_dis_hera_et2j3=v1_et2(dis%HERAjets(1:4,3))
  end function eval_dis_hera_et2j3

  double precision function eval_dis_hera_et2j4(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    eval_dis_hera_et2j4=v1_et2(dis%HERAjets(1:4,4))
  end function eval_dis_hera_et2j4

  double precision function eval_dis_hera_ET2byQ2j1(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    double precision q2
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_hera_ET2byQ2j1=v1_et2(dis%HERAjets(1:4,1))/q2
  end function eval_dis_hera_ET2byQ2j1

  double precision function eval_dis_hera_ET2byQ2j2(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    double precision q2
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_hera_ET2byQ2j2=v1_et2(dis%HERAjets(1:4,2))/q2
  end function eval_dis_hera_ET2byQ2j2

  double precision function eval_dis_hera_ET2byQ2j3(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    double precision q2
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_hera_ET2byQ2j3=v1_et2(dis%HERAjets(1:4,3))/q2
  end function eval_dis_hera_ET2byQ2j3

  double precision function eval_dis_hera_ET2byQ2j4(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    double precision q2
    q2  = eval_obs(id_DIS_Q2, npar)
    eval_dis_hera_ET2byQ2j4=v1_et2(dis%HERAjets(1:4,4))/q2
  end function eval_dis_hera_ET2byQ2j4

  double precision function eval_dis_hera_eta_j1_0()
    use DIS_mod, only : dis
    eval_dis_hera_eta_j1_0=v1_eta(dis%raw_HERAjets(:,1))
  end function eval_dis_hera_eta_j1_0

  double precision function eval_dis_hera_xgamma(npar)
  use DIS_mod
  integer, intent(in) :: npar
  double precision :: Ej1,Ej2,Pzj1,Pzj2,y,Ee
  Ej1=dis%HERAjets(4,1)
  Ej2=dis%HERAjets(4,2)
  Pzj1=dis%HERAjets(3,1)
  Pzj2=dis%HERAjets(3,2)
  y=eval_obs(id_DIS_y,npar)
  Ee=getEe()
  eval_dis_hera_xgamma=(Ej1-Pzj1+Ej2-Pzj2)/(2d0*Ee*y)
  end function eval_dis_hera_xgamma

  double precision function eval_dis_hera_eta_j2_0()
    use DIS_mod, only : dis
    eval_dis_hera_eta_j2_0=v1_eta(dis%raw_HERAjets(:,2))
  end function eval_dis_hera_eta_j2_0

  double precision function eval_gammap_eta_j1()
    use DIS_mod, only : dis
    eval_gammap_eta_j1=v1_eta(dis%HERApgammajets(:,1))
  end function eval_gammap_eta_j1

  double precision function eval_gammap_eta_j2()
    use DIS_mod, only : dis
    eval_gammap_eta_j2=v1_eta(dis%HERApgammajets(:,2))
  end function eval_gammap_eta_j2

  double precision function eval_DIS_hera_FJ_reweight(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    double precision :: et2sum,q2
    integer :: i
    et2sum=0d0
    q2  = eval_obs(id_DIS_Q2, npar)
    if(kin(npar)%njets.ge.1) then
       do i=1,kin(npar)%njets
          et2sum=et2sum+v1_et(dis%HERAjets(1:4,i))**2
       enddo
    endif
    eval_DIS_hera_FJ_reweight=q2+et2sum
  end function eval_DIS_hera_FJ_reweight

  double precision function eval_dis_hera_deta1(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    eval_dis_hera_deta1=v1_eta(dis%HERAplus2jets(1:4,1))&
         & -v1_eta(dis%HERAplus2jets(1:4,2))
  end function eval_dis_hera_deta1

  double precision function eval_dis_hera_deta2(npar)
    use DIS_mod, only : dis
    integer, intent(in) :: npar
    eval_dis_hera_deta2=v1_eta(dis%HERAjets(1:4,1))&
         & -v1_eta(dis%HERAplus2jets(1:4,1))
  end function eval_dis_hera_deta2

  double precision function eval_dis_delta_phis()
    use DIS_mod, only : dis
    use Constants_mod
    double precision :: phi1,phi2,phi
    phi1 = v1_phi(dis%HERApgammajets(:,1))
    phi2 = v1_phi(dis%HERApgammajets(:,2))
    phi = abs(phi1-phi2)
    if(phi.gt.pi) phi = twopi-phi
    eval_dis_delta_phis= phi
  end function eval_dis_delta_phis

  double precision function eval_dis_xi2(npar)
    integer, intent(in) :: npar
    double precision :: m12, q2, x
    m12 = eval_obs(id_minv_j12, npar)
    q2  = eval_obs(id_DIS_Q2, npar)
    x   = eval_obs(id_DIS_x, npar)
    eval_dis_xi2 = x*(1d0+m12**2/q2)
  end function eval_dis_xi2

  double precision function eval_dis_thrust(npar)
    integer, intent(in) :: npar
    double precision :: top,bot,absp
    integer :: i,ncount

    top = 0d0
    bot = 0d0
    absp = 0d0
    ncount = 0
    do i=4, npar
      ! Select only particles in the current hemisphere (pz > 0)
      if (kin(npar)%p(3,i) > 0d0) then
        absp = sqrt(kin(npar)%p(1,i)**2 + kin(npar)%p(2,i)**2 + kin(npar)%p(3,i)**2)
        top = top + sqrt(kin(npar)%p(3,i)**2)
        bot = bot + absp
        ncount = ncount+1
      end if
    enddo
    if(ncount.eq.0) then
      eval_dis_thrust = -1d0
    else
      eval_dis_thrust = 1d0 - top / bot
    endif
  end function eval_dis_thrust

  double precision function eval_dis_JB(npar)
    integer, intent(in) :: npar
    double precision :: top,bot,absp
    integer :: i,ncount

    top = 0d0
    bot = 0d0
    absp = 0d0
    ncount = 0
    do i=4, npar
      ! Select only particles in the current hemisphere (pz > 0)
      if (kin(npar)%p(3,i) > 0d0) then
        ncount = ncount + 1
        absp = sqrt(kin(npar)%p(1,i)**2 + kin(npar)%p(2,i)**2 + kin(npar)%p(3,i)**2)
        top = top + sqrt(kin(npar)%p(1,i)**2 + kin(npar)%p(2,i)**2)
        bot = bot + absp
      end if
    enddo

    if(ncount.eq.0) then
      eval_dis_JB = -1d0
    else
      eval_dis_JB = top / (2d0*bot)
    endif
  end function eval_dis_JB

  double precision function eval_dis_JM2(npar)
    integer, intent(in) :: npar
    double precision :: absptot,absp!,ehtot
    double precision :: pxtot,pytot,pztot
    integer :: i,ncount

    pxtot = 0d0
    pytot = 0d0
    pztot = 0d0
    !ehtot = 0d0 !rho_0: replace eh with modulus of 3-momentum
    absp = 0d0
    absptot = 0d0
    ncount = 0

    do i=4, npar
      ! Select only particles in the current hemisphere (pz > 0)
      if (kin(npar)%p(3,i) > 0d0) then
        ncount=ncount+1
        pxtot = pxtot + kin(npar)%p(1,i)
        pytot = pytot + kin(npar)%p(2,i)
        pztot = pztot + kin(npar)%p(3,i)
        absp = sqrt(kin(npar)%p(1,i)**2 + kin(npar)%p(2,i)**2 + kin(npar)%p(3,i)**2)
        !ehtot = ehtot + kin(npar)%p(4,i)
        absptot = absptot + absp
      end if
    enddo
    if(ncount.eq.0) then
      eval_dis_JM2 = -1d0
    else
      eval_dis_JM2 = (absptot**2 - pxtot**2 - pytot**2 - pztot**2) / (2d0*absptot)**2
    endif
  end function eval_dis_JM2

  double precision function eval_dis_C(npar)
    integer, intent(in) :: npar
    double precision :: t11,t12,t13,t22,t23,t33
    double precision :: Cpar
    t11=thetadis(1,1,npar)
    t12=thetadis(1,2,npar)
    t13=thetadis(1,3,npar)
    t22=thetadis(2,2,npar)
    t23=thetadis(2,3,npar)
    t33=thetadis(3,3,npar)
    Cpar=-t12**2-t13**2-t23**2+t11*t22+t11*t33+t22*t33
    eval_dis_C = 3d0*Cpar
  end function eval_dis_C

  double precision function eval_dis_Lgxi2(npar)
    integer, intent(in) :: npar
    double precision :: m12, q2, x
    m12 = eval_obs(id_minv_j12, npar)
    q2  = eval_obs(id_DIS_Q2, npar)
    x   = eval_obs(id_DIS_x, npar)
    eval_dis_Lgxi2 = log10(x*(1d0+m12**2/q2))
  end function eval_dis_Lgxi2

  double precision function eval_dis_etas(npar)
    integer, intent(in) :: npar
    double precision :: deta
    deta=eval_obs(id_deltaeta_j12,npar)
    eval_dis_etas=abs(deta)/2d0
  end function eval_dis_etas

  double precision function eval_dis_visbyW(npar)
    integer, intent(in) :: npar
    double precision :: Esum,W
    integer i
    W    = eval_obs(id_dis_W,npar)
    Esum = 0d0
    do i=1,kin(npar)%njets
       Esum=Esum+kin(npar)%p(4,i)
    enddo
    eval_dis_visbyW=Esum/W
  end function eval_dis_visbyW

  double precision function eval_dis_xi3(npar)
    integer, intent(in) :: npar
    double precision :: m123, q2, x
    m123 = eval_obs(id_minv_j123, npar)
    q2   = eval_obs(id_DIS_Q2, npar)
    x    = eval_obs(id_DIS_x, npar)
    eval_dis_xi3 = x*(1d0+m123**2/q2)
  end function eval_dis_xi3

  double precision function eval_dis_ptl(npar)
    integer, intent(in) :: npar
    eval_dis_ptl = v1_pt(kin(npar)%p(:,3))
  end function eval_dis_ptl


  double precision function eval_disg_xgamma(npar)
    use DIS_mod
    integer, intent(in) :: npar
    double precision :: y,Ee,etaj1,etaj2,ptj1,ptj2,s1,s2
    y=eval_obs(id_DISG_y,npar)
    Ee=getEe()
    etaj1= eval_obs(id_eta_j1, npar)
    etaj2= eval_obs(id_eta_j1, npar)
    ptj1 = eval_obs(id_pt_j1, npar)
    ptj2 = eval_obs(id_pt_j2, npar)

    s1=ptj1*dexp(-etaj1)
    s2=ptj2*dexp(-etaj2)
    eval_disg_xgamma=(s1+s2)/2d0/y/Ee
  end function eval_disg_xgamma

  double precision function eval_disg_xproton(npar)
    use DIS_mod
    integer, intent(in) :: npar
    double precision :: Ep,etaj1,etaj2,ptj1,ptj2,s1,s2

    Ep=getEp()
    etaj1= eval_obs(id_eta_j1, npar)
    etaj2= eval_obs(id_eta_j1, npar)
    ptj1 = eval_obs(id_pt_j1, npar)
    ptj2 = eval_obs(id_pt_j2, npar)

    s1=ptj1*dexp(-etaj1)
    s2=ptj2*dexp(-etaj2)
    eval_disg_xproton=(s1+s2)/2d0/Ep
  end function eval_disg_xproton

  double precision function eval_disg_cos(npar)
    use DIS_mod
    integer, intent(in) :: npar
    double precision :: etaj1,etaj2

    etaj1= eval_obs(id_eta_j1, npar)
    etaj2= eval_obs(id_eta_j1, npar)
    eval_disg_cos=dabs(dtanh(etaj1-etaj2))/2d0
  end function eval_disg_cos


  !----- more complicated guys

  ! scalar pt sum over reconstructed jets
  double precision function eval_ht_jets(npar)
    integer, intent(in) :: npar
    integer :: i
    eval_ht_jets = 0d0
    do i=1,kin(npar)%njets
      eval_ht_jets = eval_ht_jets + v1_pt(kin(npar)%pjets(:,i))
    end do
  end function eval_ht_jets

  ! scalar pt sum over the partons
  double precision function eval_ht_part(npar)
    integer, intent(in) :: npar
    integer :: i
    eval_ht_part = 0d0
    do i=kin(npar)%ijets_lower,kin(npar)%ijets_upper
      eval_ht_part = eval_ht_part + v1_pt(kin(npar)%p(:,i))
    end do
  end function eval_ht_part

  ! pt-weighted parton rapidities
  double precision function eval_yb_part(npar)
    integer, intent(in) :: npar
    integer :: i
    double precision :: ht_part
    ht_part = eval_obs(id_ht_part, npar)
    eval_yb_part = 0d0
    do i=kin(npar)%ijets_lower,kin(npar)%ijets_upper
      eval_yb_part = eval_yb_part + v1_pt(kin(npar)%p(:,i)) * v1_y(kin(npar)%p(:,i))
    end do
    eval_yb_part = eval_yb_part / ht_part
  end function eval_yb_part

  ! pt-weighted parton rapidities in part CMS
  double precision function eval_ys_part(npar)
    integer, intent(in) :: npar
    integer :: i
    double precision :: ht_part, yb_part
    ht_part = eval_obs(id_ht_part, npar)
    yb_part = eval_obs(id_yb_part, npar)
    eval_ys_part = 0d0
    do i=kin(npar)%ijets_lower,kin(npar)%ijets_upper
      eval_ys_part = eval_ys_part  &
        &          + v1_pt(kin(npar)%p(:,i)) * abs( v1_y(kin(npar)%p(:,i)) - yb_part )
    end do
    eval_ys_part = eval_ys_part / ht_part
  end function eval_ys_part

  ! scalar pt sum over leptons and reconstructed jets
  double precision function eval_ht_full(npar)
    integer, intent(in) :: npar
    integer :: i
    eval_ht_full = v1_pt(kin(npar)%p(:,npar-1)) + v1_pt(kin(npar)%p(:,npar))
    do i=1,kin(npar)%njets
      eval_ht_full = eval_ht_full + v1_pt(kin(npar)%pjets(:,i))
    end do
  end function eval_ht_full

  ! smallest angular separation between lepton lm and photon p3
  double precision function eval_min_dR_l1p3(npar)
    integer, intent(in) :: npar
      eval_min_dR_l1p3 = v2_delta_R( kin(npar)%p(:,npar-2) , kin(npar)%p(:,npar) )
  end function eval_min_dR_l1p3

  ! smallest angular separation between lepton lp and photon p3
  double precision function eval_min_dR_l2p3(npar)
    integer, intent(in) :: npar
      eval_min_dR_l2p3 = v2_delta_R( kin(npar)%p(:,npar-1) , kin(npar)%p(:,npar) )
  end function eval_min_dR_l2p3

  ! smallest angular separation between reconstructed jets and l1
  double precision function eval_min_dR_l1j(npar)
    integer, intent(in) :: npar
    integer :: i
    double precision :: dR_l1i
    eval_min_dR_l1j = -1d0
    do i=1,kin(npar)%njets
      dR_l1i = v2_delta_R( kin(npar)%p(:,npar-1) , kin(npar)%pjets(:,i) )
      if ( (dR_l1i < eval_min_dR_l1j) .or. (eval_min_dR_l1j < 0d0) ) then
        eval_min_dR_l1j = dR_l1i
      end if
    end do
  end function eval_min_dR_l1j

  ! smallest angular separation between reconstructed jets and l2
  double precision function eval_min_dR_l2j(npar)
    integer, intent(in) :: npar
    integer :: i
    double precision :: dR_l2i
    eval_min_dR_l2j = -1d0
    do i=1,kin(npar)%njets
      dR_l2i = v2_delta_R( kin(npar)%p(:,npar) , kin(npar)%pjets(:,i) )
      if ( (dR_l2i < eval_min_dR_l2j) .or. (eval_min_dR_l2j < 0d0) ) then
        eval_min_dR_l2j = dR_l2i
      end if
    end do
  end function eval_min_dR_l2j

  ! smallest angular separation between reconstructed jets and l3
  double precision function eval_min_dR_l3j(npar)
    integer, intent(in) :: npar
    integer :: i
    double precision :: dR_l3i
    eval_min_dR_l3j = -1d0
    do i=1,kin(npar)%njets
      dR_l3i = v2_delta_R( kin(npar)%p(:,npar-3) , kin(npar)%pjets(:,i) )
      if ( (dR_l3i < eval_min_dR_l3j) .or. (eval_min_dR_l3j < 0d0) ) then
        eval_min_dR_l3j = dR_l3i
      end if
    end do
  end function eval_min_dR_l3j

  ! smallest angular separation between reconstructed jets and l4
  double precision function eval_min_dR_l4j(npar)
    integer, intent(in) :: npar
    integer :: i
    double precision :: dR_l4i
    eval_min_dR_l4j = -1d0
    do i=1,kin(npar)%njets
      dR_l4i = v2_delta_R( kin(npar)%p(:,npar-2) , kin(npar)%pjets(:,i) )
      if ( (dR_l4i < eval_min_dR_l4j) .or. (eval_min_dR_l4j < 0d0) ) then
        eval_min_dR_l4j = dR_l4i
      end if
    end do
  end function eval_min_dR_l4j

  ! smallest angular separation between leptons lm/lp and photon p3
  double precision function eval_min_dR_l12p3(npar)
    integer, intent(in) :: npar
    eval_min_dR_l12p3 = min( eval_min_dR_l1p3(npar) , eval_min_dR_l2p3(npar) )
  end function eval_min_dR_l12p3

  ! smallest angular separation between reconstructed jets and l1/l2
  double precision function eval_min_dR_l12j(npar)
    integer, intent(in) :: npar
    eval_min_dR_l12j = min( eval_min_dR_l1j(npar) , eval_min_dR_l2j(npar) )
  end function eval_min_dR_l12j

  ! smallest angular separation between reconstructed jets and l3/l4
  double precision function eval_min_dR_l34j(npar)
    integer, intent(in) :: npar
    eval_min_dR_l34j = min( eval_min_dR_l3j(npar) , eval_min_dR_l4j(npar) )
  end function eval_min_dR_l34j

  ! smallest angular separation between reconstructed jets and l1/l2/l3/l4
  double precision function eval_min_dR_l1234j(npar)
    integer, intent(in) :: npar
    eval_min_dR_l1234j = min( eval_min_dR_l1j(npar) , eval_min_dR_l2j(npar) &
                           &, eval_min_dR_l3j(npar) , eval_min_dR_l4j(npar) )
  end function eval_min_dR_l1234j

  !> smallest angular separation between reconstructed jets and V
  !> also sets the index of the jet that is closes to "the V"
  double precision function eval_min_dR_Vj(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i, idx
    double precision :: dR_Vi
    pV(:) = kin(npar)%p(:,npar-1) + kin(npar)%p(:,npar)
    eval_min_dR_Vj = -1d0
    idx = -1
    do i=1,kin(npar)%njets
      dR_Vi = v2_delta_R( pV , kin(npar)%pjets(:,i) )
      if ( (dR_Vi < eval_min_dR_Vj) .or. (eval_min_dR_Vj < 0d0) ) then
        eval_min_dR_Vj = dR_Vi
        idx = i
      end if
    end do
    list_cache(id_idx_Vclj)%value = DBLE(idx)
    list_cache(id_idx_Vclj)%qcached = .true.
  end function eval_min_dR_Vj

  ! angular separation between l1 & l2
  double precision function eval_dR_l12(npar)
    integer, intent(in) :: npar
    eval_dR_l12 = v2_delta_R( kin(npar)%p(:,npar) , kin(npar)%p(:,npar-1) )
  end function eval_dR_l12

  ! angular separation between l3 & l4
  double precision function eval_dR_l34(npar)
    integer, intent(in) :: npar
    eval_dR_l34 = v2_delta_R( kin(npar)%p(:,npar-2) , kin(npar)%p(:,npar-3) )
  end function eval_dR_l34

  ! smallest angular separation between same-flavour leptons (l1,l2), (l3,l4)
  double precision function eval_min_dR_l_sf(npar)
    integer, intent(in) :: npar
    double precision :: dR_l12, dR_l34
    dR_l12 = eval_obs(id_dR_l12, npar)
    dR_l34 = eval_obs(id_dR_l34, npar)
    eval_min_dR_l_sf = min(dR_l12, dR_l34)
  end function eval_min_dR_l_sf

  ! smallest angular separation between different-flavour leptons (l1,l3), (l1,l4), (l2,l3), (l2,l4)
  double precision function eval_min_dR_l_df(npar)
    integer, intent(in) :: npar
    integer :: i,j
    double precision :: dR_lij
    eval_min_dR_l_df = -1d0
    do i=0,1
    do j=2,3
      dR_lij = v2_delta_R( kin(npar)%p(:,npar-i) , kin(npar)%p(:,npar-j) )
      if ( (dR_lij < eval_min_dR_l_df) .or. (eval_min_dR_l_df < 0d0) ) then
        eval_min_dR_l_df = dR_lij
      end if
    end do
    end do
  end function eval_min_dR_l_df

  ! \phi^*_\eta
  ! defined in Sect. 3 of arXiv:1009.1580 [hep-ex]
  double precision function eval_phi_star_eta(npar)
    use Constants_mod
    integer, intent(in) :: npar
    double precision :: del_phi, del_eta, cos_th,sin_th
    del_phi = v2_delta_phi( kin(npar)%p(:,npar-1), kin(npar)%p(:,npar) )
    del_eta = v2_delta_y  ( kin(npar)%p(:,npar-1), kin(npar)%p(:,npar) ) ! massless: eta = y
    cos_th = tanh(del_eta/2d0)
    sin_th = sqrt( (1d0+cos_th)*(1d0-cos_th) )
    eval_phi_star_eta = tan( (pi-del_phi)/2d0 ) * sin_th
  end function eval_phi_star_eta

  ! dynamical scale for ZJ production
  ! sqrt(mll^2 + sum ptj{i}^2) [arXiv:1512.01291]
  double precision function eval_ZJ_dscale1(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_ZJ_dscale1 = v1_minv2(pV)
    do i=1,kin(npar)%njets
      eval_ZJ_dscale1 = eval_ZJ_dscale1 + v1_pt2(kin(npar)%pjets(:,i))
    end do
    eval_ZJ_dscale1 = sqrt(eval_ZJ_dscale1)
  end function eval_ZJ_dscale1

  ! dynamical scale for ZJ production
  ! sqrt(mV^2 + ptV^2) + sum pt{partons}
  double precision function eval_ZJ_HT(npar)
    integer, intent(in) :: npar
    integer :: i
    eval_ZJ_HT = eval_obs(id_et_V, npar)
    do i=kin(npar)%ijets_lower,kin(npar)%ijets_upper
      eval_ZJ_HT = eval_ZJ_HT + v1_pt(kin(npar)%p(:,i))
    end do
  end function eval_ZJ_HT

  ! dynamical scale for ZJ production
  ! ZpT + sum ptj{i} [Post LH19 study]
  double precision function eval_ZJ_HTpT(npar)
    integer, intent(in) :: npar
    double precision :: V_pt
    integer :: i
    eval_ZJ_HTpT = eval_obs(id_pt_V, npar)
    do i=1,kin(npar)%njets
      eval_ZJ_HTpT = eval_ZJ_HTpT + v1_pt(kin(npar)%pjets(:,i))
    end do
  end function eval_ZJ_HTpT

  ! dynamical scale for ZJ production & shape uncertainties
  ! eps * mV + 1/eps * sum pt{V,partons}
  double precision function eval_ZJ_HT_shape(npar, eps)
    integer, intent(in) :: npar
    double precision, intent(in) :: eps
    double precision :: sum_pt
    integer :: i
    sum_pt = eval_obs(id_pt_V, npar)
    do i=kin(npar)%ijets_lower,kin(npar)%ijets_upper
      sum_pt = sum_pt + v1_pt(kin(npar)%p(:,i))
    end do
    eval_ZJ_HT_shape = eps * eval_obs(id_minv_V, npar) + sum_pt / eps
  end function eval_ZJ_HT_shape


  ! dynamical scale for ZJ production
  ! sqrt(m4l^2 + sum ptj{i}^2) [arXiv:1512.01291]
  double precision function eval_H4lJ_dscale1(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) =   kin(npar)%p(i,npar-3) + kin(npar)%p(i,npar-2) &
            & + kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_H4lJ_dscale1 = v1_minv2(pV)
    do i=1,kin(npar)%njets
      eval_H4lJ_dscale1 = eval_H4lJ_dscale1 + v1_pt2(kin(npar)%pjets(:,i))
    end do
    eval_H4lJ_dscale1 = sqrt(eval_H4lJ_dscale1)
  end function eval_H4lJ_dscale1

  ! dynamical scale for inclusive Z production
  ! sqrt(m4l^2 + ptz^2)
  double precision function eval_H4lJ_dscale2(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) =   kin(npar)%p(i,npar-3) + kin(npar)%p(i,npar-2) &
            & + kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_H4lJ_dscale2 = sqrt( v1_minv2(pV) + v1_pt2(pV) )
  end function eval_H4lJ_dscale2

  ! dynamical scale for Z(H)J production
  ! etz + ptj1
  double precision function eval_ZJ_dscale2(npar)
    integer, intent(in) :: npar
    eval_ZJ_dscale2 = eval_obs(id_et_V, npar)  &
      &             + eval_obs(id_pt_j1, npar)
  end function eval_ZJ_dscale2

  ! dynamical scale for Z(H)J production
  ! sqrt(mll^2 + ptZ^2) + sum ptj{i} [for Les Houches 2017]
  double precision function eval_ZJ_dscale3(npar)
    integer, intent(in) :: npar
    double precision, dimension(4) :: pV
    integer :: i
    do i=1,4
      pV(i) = kin(npar)%p(i,npar-1) + kin(npar)%p(i,npar)
    end do
    eval_ZJ_dscale3 = sqrt( v1_minv2(pV) + v1_pt2(pV) )
    do i=1,kin(npar)%njets
      eval_ZJ_dscale3 = eval_ZJ_dscale3 + v1_pt(kin(npar)%pjets(:,i))
    end do
  end function eval_ZJ_dscale3

  ! VFH selectors for VBF cuts
  double precision function eval_VFH_deltay(npar)
    integer, intent(in) :: npar
    eval_VFH_deltay = abs(v2_delta_y( kin(npar)%pjets(:,1), kin(npar)%pjets(:,2) ))
  end function eval_VFH_deltay

  double precision function eval_VFH_y1xy2(npar)
    integer, intent(in) :: npar
    eval_VFH_y1xy2 = v1_y( kin(npar)%pjets(:,1) ) * v1_y( kin(npar)%pjets(:,2) )
  end function eval_VFH_y1xy2

  ! dynamical scale for VFH production
  ! mu0^2 = mH/2 * sqrt(mH^2/4 + ptH^2)
  double precision function eval_VFH_dscale(npar)
    integer, intent(in)             :: npar
    double precision                :: mHo2, ptH2
    double precision, dimension (4) :: pV
    pV   = kin(npar)%p(:,npar-1) + kin(npar)%p(:,npar)
    mHo2 = v1_minv(pV)/2d0
    ptH2 = v1_pt2(pV)
    eval_VFH_dscale = dsqrt(mHo2*dsqrt(mHo2**2 + ptH2))
  end function eval_VFH_dscale

  ! normalised central rapidity
  double precision function eval_VFH_z3(npar)
     integer, intent(in) :: npar
     double precision :: y1, y2, y3
     y1 = v1_y(kin(npar)%pjets(:,1))
     y2 = v1_y(kin(npar)%pjets(:,2))
     y3 = v1_y(kin(npar)%pjets(:,3))
     eval_VFH_z3 = (y3 - (y1+y2)/2d0)/(y1-y2)
  end function eval_VFH_z3

  double precision function eval_VFH_Q2_1(npar)
     integer, intent(in) :: npar
     double precision, dimension(4) :: q1
     q1(:) = kin(npar)%p(:,1) - kin(npar)%p(:,4)
     eval_VFH_Q2_1 = -dot(q1,q1)
   end function eval_VFH_Q2_1

   double precision function eval_VFH_Q2_2(npar)
     integer, intent(in) :: npar
     double precision, dimension(4) :: q2
     q2(:) = kin(npar)%p(:,2) - kin(npar)%p(:,3)
     eval_VFH_Q2_2 = -dot(q2,q2)
   end function eval_VFH_Q2_2

   double precision function eval_VFH_Q1P1(npar)
     integer, intent(in) :: npar
     double precision, dimension(4) :: q1,p1
     q1(:) = kin(npar)%p(:,1) - kin(npar)%p(:,4)
     p1(:) = kin(npar)%p(:,1)
     eval_VFH_Q1P1 = dot(q1,p1)
   end function eval_VFH_Q1P1

   double precision function eval_VFH_Q1P2(npar)
     integer, intent(in) :: npar
     double precision, dimension(4) :: q1,p2
     q1(:) = kin(npar)%p(:,1) - kin(npar)%p(:,4)
     p2(:) = kin(npar)%p(:,2)
     eval_VFH_Q1P2 = dot(q1,p2)
   end function eval_VFH_Q1P2

   double precision function eval_VFH_Q2P1(npar)
     integer, intent(in) :: npar
     double precision, dimension(4) :: q2,p1
     q2(:) = kin(npar)%p(:,2) - kin(npar)%p(:,3)
     p1(:) = kin(npar)%p(:,1)
     eval_VFH_Q2P1 = dot(q2,p1)
   end function eval_VFH_Q2P1

   double precision function eval_VFH_Q2P2(npar)
     integer, intent(in) :: npar
     double precision, dimension(4) :: q2,p2
     q2(:) = kin(npar)%p(:,2) - kin(npar)%p(:,3)
     p2(:) = kin(npar)%p(:,2)
     eval_VFH_Q2P2 = dot(q2,p2)
   end function eval_VFH_Q2P2

   double precision function eval_VFH_Q1Q2(npar)
     integer, intent(in) :: npar
     double precision, dimension(4) :: q1,q2
     q1(:) = kin(npar)%p(:,1) - kin(npar)%p(:,4)
     q2(:) = kin(npar)%p(:,2) - kin(npar)%p(:,3)
     eval_VFH_Q1Q2 = -dot(q1,q2)
   end function eval_VFH_Q1Q2

   double precision function eval_VFH_P1P2(npar)
     integer, intent(in) :: npar
     double precision, dimension(4) :: p1,p2
     p1(:) = kin(npar)%p(:,1)
     p2(:) = kin(npar)%p(:,2)
     eval_VFH_P1P2 = -dot(p1,p2)
   end function eval_VFH_P1P2

  !>----- Spike plots
  double precision function eval_sij(npar, i, j)
    integer, intent(in) :: npar, i, j
    integer             :: n
    double precision    :: shat
    !> get the highest momentum set by traversing npar_from
    n = kin(npar)%npar_from
    if (n /= kin(n)%npar_from) n = kin(npar)%npar_from
    shat = dabs(kin(n)%s(1,2))
    eval_sij = dabs(kin(n)%s(i,j)) / shat
  end function eval_sij

  !> VH
  double precision function eval_pt_VH(npar)
    ! use Channels_mod, only: currentSubContrib_chan  ! <-- causes cyclic dependence :(
    integer, intent(in) :: npar
    real(8) :: pVH(4)
    integer :: nR, npar_act, offset

    !call currentSubContrib_chan(nR=nR)
    offset = 3 + nR

    npar_act = npar
    do while (npar_act /= kin(npar_act)%npar_from)
      npar_act = kin(npar_act)%npar_from
    end do

    pVH = sum(kin(npar_act)%p(:,offset:npar_act),2)
    eval_pt_VH = v1_pt(pVH)
  end function eval_pt_VH

  double precision function eval_minv_VH(npar)
    !use Channels_mod, only: currentSubContrib_chan  ! <-- causes cyclic dependence :(
    integer, intent(in) :: npar
    real(8) :: pVH(4)
    integer :: nR, npar_act, offset

    !call currentSubContrib_chan(nR=nR)
    offset = 3 + nR

    npar_act = npar
    do while (npar_act /= kin(npar_act)%npar_from)
      npar_act = kin(npar_act)%npar_from
    end do

    pVH = sum(kin(npar_act)%p(:,offset:npar_act),2)
    eval_minv_VH = v1_minv(pVH)
  end function eval_minv_VH

  !> flavour tagging
  double precision function eval_flav_pt_ji(npar, i)
    integer, intent(in) :: npar, i
    integer :: j,k
    k = 0
    do j = 1, kin(npar)%njets
      if ( kin(npar)%qflavjet(j) ) k = k + 1
      if ( k == i ) then
        eval_flav_pt_ji = v1_pt( kin(npar)%pjets(:,j) )
        return
      end if
    end do

  end function eval_flav_pt_ji

  !> eta
  double precision function eval_flav_eta_ji(npar, i)
    integer, intent(in) :: npar, i
    integer :: j,k
    k = 0
    do j = 1, kin(npar)%njets
      if ( kin(npar)%qflavjet(j) ) k = k + 1
      if ( k == i ) then
        eval_flav_eta_ji = v1_eta( kin(npar)%pjets(:,j) )
        return
      end if
    end do
  end function eval_flav_eta_ji

  !> y
  double precision function eval_flav_y_ji(npar, i)
    integer, intent(in) :: npar, i
    integer :: j,k
    k = 0
    do j = 1, kin(npar)%njets
      if ( kin(npar)%qflavjet(j) ) k = k + 1
      if ( k == i ) then
        eval_flav_y_ji = v1_y( kin(npar)%pjets(:,j) )
        return
      end if
    end do
  end function eval_flav_y_ji

  !> deltay(V,jeti)
  double precision function eval_flav_deltay_Vji(npar, i)
    integer, intent(in) :: npar, i
    double precision, dimension(4) :: pV
    integer :: j,k
    do j=1,4
      pV(j) = kin(npar)%p(j,npar-1) + kin(npar)%p(j,npar)
    end do
    k = 0
    do j = 1, kin(npar)%njets
      if ( kin(npar)%qflavjet(j) ) k = k + 1
      if ( k == i ) then
        eval_flav_deltay_Vji = v2_delta_y(pV , kin(npar)%pjets(:,j) )
        return
      end if
    end do
  end function eval_flav_deltay_Vji

  !> deltaphi(V,jeti)
  double precision function eval_flav_deltaphi_Vji(npar, i)
    integer, intent(in) :: npar, i
    double precision, dimension(4) :: pV
    integer :: j,k
    do j=1,4
      pV(j) = kin(npar)%p(j,npar-1) + kin(npar)%p(j,npar)
    end do
    k = 0
    do j = 1, kin(npar)%njets
      if ( kin(npar)%qflavjet(j) ) k = k + 1
      if ( k == i ) then
        eval_flav_deltaphi_Vji = v2_delta_phi(pV , kin(npar)%pjets(:,j) )
        return
      end if
    end do
  end function eval_flav_deltaphi_Vji

 !> deltaR(V,jeti)
  double precision function eval_flav_deltaR_Vji(npar, i)
    integer, intent(in) :: npar, i
    double precision, dimension(4) :: pV
    integer :: j,k
    do j=1,4
      pV(j) = kin(npar)%p(j,npar-1) + kin(npar)%p(j,npar)
    end do
    k = 0
    do j = 1, kin(npar)%njets
      if ( kin(npar)%qflavjet(j) ) k = k + 1
      if ( k == i ) then
        eval_flav_deltaR_Vji = v2_delta_R(pV , kin(npar)%pjets(:,j) )
        return
      end if
    end do
  end function eval_flav_deltaR_Vji

 !> |yZ + yj_i|/2
  double precision function eval_flav_yboost_Vji(npar, i)
    integer, intent(in) :: npar, i
    double precision, dimension(4) :: pV
    double precision :: yV, yj1
    integer :: j,k
    do j=1,4
      pV(j) = kin(npar)%p(j,npar-1) + kin(npar)%p(j,npar)
    end do
    k = 0
    do j = 1, kin(npar)%njets
      if ( kin(npar)%qflavjet(j) ) k = k + 1
      if ( k == i ) then
        yV = v1_y( pV )
        yj1 = v1_y( kin(npar)%pjets(:,j) )
        eval_flav_yboost_Vji = abs(yV + yj1) / 2d0
        return
      end if
    end do
  end function eval_flav_yboost_Vji

  ! dynamical scale for V(H)J production
  ! etV + ptj1_flav
  double precision function eval_flav_VJ_dscale2(npar)
    integer, intent(in) :: npar
    eval_flav_VJ_dscale2 = eval_obs(id_et_V, npar)  &
      &                  + eval_obs(id_flav_pt_j1, npar)
  end function eval_flav_VJ_dscale2
  ! variant used in Czakon et al. [2011.01011] where ET is defined
  ! using MV instead of lepton-invariant mass mll?!
  double precision function eval_flav_VJ_dscale3(npar)
    integer, intent(in) :: npar
    double precision :: ptv
    !> common block to get mass parameter
    double precision :: rm12, rg12
    integer :: inwa
    common /nwa/ rm12, rg12, inwa
    eval_flav_VJ_dscale3 = sqrt( rm12**2 + eval_obs(id_pt_V, npar)**2 )  &
      &                  + eval_obs(id_flav_pt_j1, npar)
  end function eval_flav_VJ_dscale3

  !> invariant mass of a two flavoured jet system that best approximates a
  !> given mass
  double precision function eval_flav_minv_jj(npar, mass)
    integer, intent(in) :: npar
    real(8), intent(in) :: mass
    real(8)          :: pj_kl(4), inv_mass
    integer          :: k, l
    real(8), target  :: dmass
    real(8), pointer :: dmass_min

    dmass_min => null()

    do l = 1, kin(npar)%njets
      if ( .not.kin(npar)%qflavjet(l) ) cycle
      do k = 1, l-1
        if ( .not.kin(npar)%qflavjet(k) ) cycle
        pj_kl(:) = kin(npar)%pjets(:,k) + kin(npar)%pjets(:,l)
        inv_mass = v1_minv(pj_kl)
        dmass = abs( mass - inv_mass )
        if ( associated(dmass_min) ) then
          if ( dmass < dmass_min ) dmass_min => dmass
        else
          dmass_min => dmass
        end if
      end do
    end do

    if ( .not.(associated(dmass_min)) ) stop "eval_flav_minv_jj: this should not happen"

    eval_flav_minv_jj = inv_mass

  end function eval_flav_minv_jj

  !> transverse momentum of a two flavoured jet system whose invariant mass best
  !> approximates a given mass
  double precision function eval_flav_pt_jj(npar, mass)
    integer, intent(in) :: npar
    real(8), intent(in) :: mass
    integer          :: k, l
    real(8), target  :: pj_kl(4), dmass
    real(8), pointer :: pj_kl_best(:), dmass_min

    dmass_min  => null()
    pj_kl_best => null()

    do l = 1, kin(npar)%njets
      if ( .not.kin(npar)%qflavjet(l) ) cycle
      do k = 1, l-1
        if ( .not.kin(npar)%qflavjet(k) ) cycle
        pj_kl(:) = kin(npar)%pjets(:,k) + kin(npar)%pjets(:,l)
        dmass = abs( mass - v1_minv(pj_kl) )
        if ( associated(dmass_min) ) then
          if ( dmass < dmass_min ) then
            dmass_min  => dmass
            pj_kl_best => pj_kl
          end if
        else
          dmass_min  => dmass
          pj_kl_best => pj_kl
        end if
      end do
    end do
    if ( .not.(associated(dmass_min)) ) stop "eval_flav_pt_jj: this should not happen"
    eval_flav_pt_jj = v1_pt(pj_kl_best)

  end function eval_flav_pt_jj

  !> angular separation of a two flavoured jet system whose invariant mass best
  !> approximates a given mass
  double precision function eval_flav_dR_jj(npar, mass)
    integer, intent(in) :: npar
    real(8), intent(in) :: mass
    integer          :: k, l
    real(8)          :: pj_kl(4)
    real(8), target  :: pj_k(4), pj_l(4), dmass
    real(8), pointer :: pj_k_best(:), pj_l_best(:), dmass_min

    dmass_min => null()
    pj_k_best => null()
    pj_l_best => null()

    do l = 1, kin(npar)%njets
      if ( .not.kin(npar)%qflavjet(l) ) cycle
      do k = 1, l-1
        if ( .not.kin(npar)%qflavjet(k) ) cycle
        pj_k(:) = kin(npar)%pjets(:,k)
        pj_l(:) = kin(npar)%pjets(:,l)
        pj_kl = pj_k + pj_l
        dmass = abs( mass - v1_minv(pj_kl) )
        if ( associated(dmass_min) ) then
          if ( dmass < dmass_min ) then
            dmass_min  => dmass
            pj_k_best => pj_k
            pj_l_best => pj_l
          end if
        else
          dmass_min  => dmass
          pj_k_best => pj_k
          pj_l_best => pj_l
        end if
      end do
    end do
    if ( .not.(associated(dmass_min)) ) stop "eval_flav_dR_jj: this should not happen"
    eval_flav_dR_jj = v2_delta_R(pj_k_best, pj_l_best)

  end function eval_flav_dR_jj

  double precision function eval_flav_deltaphi_lep_jet(npar, lep, jet)
    integer, intent(in) :: npar, lep, jet
    integer :: plep, pjet, iflav
    select case(lep)
    case(1)
       plep = npar-1
    case(2)
      plep = npar
    case default
      print*, "eval_pt_lep: invalid index: ", lep
      stop
   end select
   iflav = 0
   do pjet = 1, kin(npar)%njets
      if ( kin(npar)%qflavjet(pjet) ) iflav = iflav + 1
      if ( iflav == jet ) then
         eval_flav_deltaphi_lep_jet = v2_delta_phi( kin(npar)%p(:,plep), kin(npar)%pjets(:,pjet) )
         return
      end if
   end do
 end function eval_flav_deltaphi_lep_jet

 double precision function eval_flav_deltaR_lep_jet(npar, lep, jet)
    integer, intent(in) :: npar, lep, jet
    integer :: plep, pjet, iflav
    select case(lep)
    case(1)
       plep = npar-1
    case(2)
       plep = npar
    case default
       print*, "eval_pt_lep: invalid index: ", lep
       stop
    end select
    iflav = 0
    do pjet = 1, kin(npar)%njets
       if ( kin(npar)%qflavjet(pjet) ) iflav = iflav + 1
       if ( iflav == jet ) then
          eval_flav_deltaR_lep_jet = v2_delta_R( kin(npar)%p(:,plep), kin(npar)%pjets(:,pjet) )
         return
      end if
   end do
 end function eval_flav_deltaR_lep_jet

 double precision function eval_flav_minv_lep_jet(npar, lep, jet)
    integer, intent(in) :: npar, lep, jet
    integer :: plep, pjet, iflav
    double precision, dimension(4) :: plj
    select case(lep)
    case(1)
       plep = npar-1
    case(2)
       plep = npar
    case default
       print*, "eval_pt_lep: invalid index: ", lep
       stop
    end select
    iflav = 0
    do pjet = 1, kin(npar)%njets
       if ( kin(npar)%qflavjet(pjet) ) iflav = iflav + 1
       if ( iflav == jet ) then
          plj(:) = kin(npar)%p(:,plep) + kin(npar)%pjets(:,pjet)
          eval_flav_minv_lep_jet = v1_minv(plj)
         return
      end if
   end do
 end function eval_flav_minv_lep_jet

 double precision function eval_flav_pt_lep_jet(npar, lep, jet)
    integer, intent(in) :: npar, lep, jet
    integer :: plep, pjet, iflav
    double precision, dimension(4) :: plj
    select case(lep)
    case(1)
       plep = npar-1
    case(2)
       plep = npar
    case default
       print*, "eval_pt_lep: invalid index: ", lep
       stop
    end select
    iflav = 0
    do pjet = 1, kin(npar)%njets
       if ( kin(npar)%qflavjet(pjet) ) iflav = iflav + 1
       if ( iflav == jet ) then
          plj(:) = kin(npar)%p(:,plep) + kin(npar)%pjets(:,pjet)
          eval_flav_pt_lep_jet = v1_pt(plj)
         return
      end if
   end do
 end function eval_flav_pt_lep_jet

 double precision function eval_flav_eta_lep_jet(npar, lep, jet)
    integer, intent(in) :: npar, lep, jet
    integer :: plep, pjet, iflav
    double precision, dimension(4) :: plj
    select case(lep)
    case(1)
       plep = npar-1
    case(2)
       plep = npar
    case default
       print*, "eval_pt_lep: invalid index: ", lep
       stop
    end select
    iflav = 0
    do pjet = 1, kin(npar)%njets
       if ( kin(npar)%qflavjet(pjet) ) iflav = iflav + 1
       if ( iflav == jet ) then
          plj(:) = kin(npar)%p(:,plep) + kin(npar)%pjets(:,pjet)
          eval_flav_eta_lep_jet = v1_eta(plj)
         return
      end if
   end do
 end function eval_flav_eta_lep_jet


  !-------------------------------------!
  !  setters for composite observables  !
  !-------------------------------------!

  subroutine set_TEEC(npar)
    integer, intent(in) :: npar
    integer :: a,b, isub
    double precision :: pt_sum, pt_a, pt_b, y_a, y_b
    !> reset valid state
    list_TEEC(:)%valid = .false.
    !> scalar sum over all parton pt's
    ! no more the same when we have a rapidity contraint:
    ! pt_sum = eval_obs(id_ht_part, npar)
    pt_sum = 0d0
    !> all *distinct* combinations
    isub = 0
    do a = kin(npar)%ijets_lower, kin(npar)%ijets_upper
      y_a = v1_y(kin(npar)%p(:,a))
      if ( .not. qpass_jet(idj_TEEC_y, y_a) ) cycle
      if ( .not. qpass_jet(idj_TEEC_abs_y, abs(y_a)) ) cycle
      pt_a = v1_pt(kin(npar)%p(:,a))

      pt_sum = pt_sum + pt_a

      ! isub = isub + 1
      ! list_TEEC(isub)%value  = 0d0
      ! list_TEEC(isub)%weight = pt_a**2 / pt_sum**2
      ! list_TEEC(isub)%valid  = .true.
      ! print*, ">>> TEEC", a,a, ">", isub, list_TEEC(isub)%value, list_TEEC(isub)%weight
      do b = a+1, kin(npar)%ijets_upper
        y_b = v1_y(kin(npar)%p(:,b))
        if ( .not. qpass_jet(idj_TEEC_y, y_b) ) cycle
        if ( .not. qpass_jet(idj_TEEC_abs_y, abs(y_b)) ) cycle
        isub = isub + 1
        pt_b = v1_pt(kin(npar)%p(:,b))
        list_TEEC(isub)%value  = v2_delta_phi(kin(npar)%p(:,a),kin(npar)%p(:,b))
        list_TEEC(isub)%weight = 2d0 * pt_a * pt_b  ! factor 2: reversed pair
        list_TEEC(isub)%valid  = .true.
        ! print*, ">>> TEEC", a,b, ">", isub, list_TEEC(isub)%value, list_TEEC(isub)%weight
      end do
    end do

    !> normalisation
    list_TEEC(1:isub)%weight = list_TEEC(1:isub)%weight / pt_sum**2

    !> TEEC observable (composite) holds the *number* of entries
    list_cache(id_TEEC_phi)%value       = dble(isub)
    list_cache(id_TEEC_phi)%qcached     = .true.
    list_cache(id_TEEC_tau)%value       = dble(isub)
    list_cache(id_TEEC_tau)%qcached     = .true.
    list_cache(id_TEEC_cos_phi)%value   = dble(isub)
    list_cache(id_TEEC_cos_phi)%qcached = .true.
    ! print*, "--------", isub
  end subroutine set_TEEC

  ! regulator reweighting for TEEC
  double precision function eval_TEEC_rwgt(npar)
    integer, intent(in) :: npar
    double precision :: pt12, ht
    ht   = eval_obs(id_ht_part, npar)
    pt12 = eval_obs(id_pt_j1, npar) + eval_obs(id_pt_j2, npar)
    eval_TEEC_rwgt = (ht - pt12) / ht
  end function eval_TEEC_rwgt


end module EvalObs_mod


!-------------------------------------------------------------------------------
module Observables_mod
!-------------------------------------------------------------------------------
  use EvalObs_mod
  use KinData_mod
  use Spikes_mod, only: initialiseSpike
  implicit none
  private


  !---------------!
  !  Observables  !
  !---------------!

  public :: init_obs, destroy_obs
  public :: digestActive_obs
  public :: initBuffer_obs, destroyBuffer_obs
  public :: nUsed_obs, setUsed_obs, purgeUsed_obs, isUsed_obs
  public :: getNameFromId_obs, getIdFromName_obs
  public :: evalAll_obs, getValue_obs, getValid_obs
  public :: getValueComposite_obs
  public :: evalFlav_obs, loadFlav_obs
  public :: printAll_obs, compCache_obs
  public :: recombine_jet, recombine_democratic_jet
  public :: npar_max, npar_current


  type Observable_t
    logical :: qactive = .false.
    logical :: qused   = .false.
    character(len=max_obs_name_length) :: name
    character(len=max_obs_desc_length) :: desc
  end type Observable_t

  type(Observable_t), dimension(n_obs)        :: list_obs
  integer,            dimension(n_obs)        :: mapAll2Used_obs
  integer                                     :: nUsed_obs = 0
  integer,          allocatable, dimension(:) :: mapUsed2All_obs
  double precision, allocatable, dimension(:) :: valueUsed_obs
  logical,          allocatable, dimension(:) :: validUsed_obs
!$OMP THREADPRIVATE(valueUsed_obs,validUsed_obs)


  !> store some information on the kinematics:
  !>  * npar_max: highest momentum set in the current calcualtion
  integer :: npar_max
  integer :: npar_current
  !>  * npar_current: currently active npar, can be different for the threads!
  !>    (i.e. associated with the cached obs)
!$OMP THREADPRIVATE(npar_current)


contains


  !-----------------------------------------------------------------------------
  !> @brief
  !> Initialization routine for Observables. Register all allowed Observables
  !> with their names and associate it to the corresponding evaluation
  !> function. Position in list_obs corresponds to the unique identifyer of the
  !> observable.
  !-----------------------------------------------------------------------------
  subroutine init_obs()
    use Process_mod
    !> note: depending on the process we can select the subset of allowed
    !> observables and change their respective string identifyer

    !> init to invalid states
    npar_max     = -1
    npar_current = -1

    !------------------------
    ! set boson observables !
    !------------------------
    !> `npar-1` : anti-lepton
    !> `npar`   : lepton
    !> @todo check that the lepton assignments are correct


    select case (name_proc)
      case ("Z","ZJ","ZJJ","ZJJJ","ZQT")
        ! leptons from the Z -> lp lm decay
        call set_active(id_pt_l1,       "ptlm", &
                       & "transverse momentum of l-")
        call set_active(id_E_l1,       "Elm", &
                       & "energy of l-")
        call set_active(id_y_l1,        "ylm", &
                       & "(pseudo-)rapidity of l-")
        call set_active(id_abs_y_l1,    "abs_ylm", &
                       & "|ylm|")
        call set_active(id_pt_l2,       "ptlp", &
                       & "transverse momentum of l+")
        call set_active(id_E_l2,       "Elp", &
                       & "energy of l+")
        call set_active(id_y_l2,        "ylp", &
                       & "(pseudo-)rapidity of l+")
        call set_active(id_abs_y_l2,    "abs_ylp", &
                       & "|ylp|")
        ! leading & sub-leading lepton
        call set_active(id_pt_2l_1st,       "ptl1", &
                       & "transverse momentum of leading lepton")
        call set_active(id_y_2l_1st,        "yl1", &
                       & "(pseudo-)rapidity of leading lepton")
        call set_active(id_abs_y_2l_1st,    "abs_yl1", &
                       & "|yl1|")
        call set_active(id_pt_2l_2nd,       "ptl2", &
                       & "transverse momentum of sub-leading lepton")
        call set_active(id_y_2l_2nd,        "yl2", &
                       & "(pseudo-)rapidity of sub-leading lepton")
        call set_active(id_abs_y_2l_2nd,    "abs_yl2", &
                       & "|yl2|")
        call set_active(id_deltaphi_l1l2,     "dphi_l1l2", &
                       & "Azimuthal angle difference of di-lepton")
        call set_active(id_ptavg_l1l2,       "ptavg_l1l2", &
                       & "(ptl1+ptl2)/2")
        call set_active(id_ptavg_geom_l1l2,   "ptavg_geom_l1l2", &
                       & "sqrt(ptl1*ptl2)")
        ! Z-boson = lp + lm
        call set_active(id_pt_V,        "ptz", &
                       & "transverse momentum of Z")
        call set_active(id_minv_V,      "mll", &
                       & "invariant mass of Z")
        call set_active(id_et_V,     "etz", &
                       & "transverse energy: sqrt(mll^2 + ptz^2)")
        call set_active(id_y_V,         "yz", &
                       & "rapidity of Z")
        call set_active(id_abs_y_V,     "abs_yz", &
                       & "|yz|")
        call set_active(id_eta_V,       "etaz", &
                       & "pseudo-rapidity of Z")
        call set_active(id_abs_eta_V,   "abs_etaz", &
                       & "|etaz|")
        call set_active(id_xF_V,   "xFz", &
                       & "xF = 2*pz/sqrt(s) Feynman-x variable of Z/γ")
        call set_active(id_E_V,        "Ez", &
                       & "E = pV(4); Energy component of Z")
        call set_active(id_ptsq_V,   "ptzsq", &
                       & "ptsq=ptz**2;  Square of vector boson's, Z/gamma, transverse momentum")
        call set_active(id_dR_l12, "dr_l12", &
                       & "Delta R (lp, lm)")
        ! Z : two charged leptons
        call set_active(id_min_dR_l12j, "min_dr_lj", &
                       & "minimum of Delta R (jets, leptons)")
        call set_active(id_min_dR_Vj, "min_dr_zj", &
                       & "minimum of Delta R (jets, Z-boson)")
        call set_active(id_ptrat_Vclj, "ptrat_zclj", &
                       & "ptz / ptj[closest]")

        ! including non-coloured final states
        call set_active(id_ht_full,     "ht_full", &
                       & "full HT")

        call set_active(id_ZJ_HT,     "z_ht", &
                       & "etz + sum pt{partons}")
        call set_active(id_ZJ_HTshape05,     "z_ht_shape05", &
                       & "mll/2 + sum pt{Z,partons} * 2")
        call set_active(id_ZJ_HTshape20,     "z_ht_shape20", &
                       & "mll*2 + sum pt{Z,partons} / 2")

        call set_active(id_phi_star_eta,     "phi_star", &
                       & "\phi^*_\eta [arXiv:1009.1580]")
        ! obs for Z + >=1 jet
        call set_active(id_pt_Vj, "pt_Zj", &
                       & " transverse momentum of the Z + j1 system")
        call set_active(id_ptavg_Vj, "ptavg_Zj", &
                       & " = (ptz + ptj1)/2")
        call set_active(id_ystar_Vj, "ystar_Zj", &
                       & "ystar = |yZ-yj1|/2")
        call set_active(id_yboost_Vj, "yboost_Zj", &
                       & "yboost = |yZ+yj1|/2")
        call set_active(id_deltaphi_Vj1,     "dphi_Zj1", &
                       & "Azimuthal angle difference of V and 1st jet")
        ! min(\sum deltaR(jet_i,lepton))
        ! call set_active(id_min_dR_l1j,  "min_dr_l1j", &
        !                & "minimum of Delta R (jets, lm)")
        ! call set_active(id_min_dR_l2j,  "min_dr_l2j", &
        !                & "minimum of Delta R (jets, lp)")

        ! Collins-Soper frame (angles wrt l1   = 47
        call set_active(id_cos_theta_CS, "cos_theta_CS", &
                      & "cos(theta) in Collins-Soper frame")
        call set_active(id_theta_CS,     "theta_CS", &
                      & "theta in Collins-Soper frame")
        call set_active(id_phi_CS,       "phi_CS", &
                      & "phi in Collins-Soper frame")
        ! projectors for the angular coefficients A_i [1606.00689]
        call set_active(id_proj_A0, "proj_A0", &
                      & "projector for the angular coefficient A0")
        call set_active(id_proj_A1, "proj_A1", &
                      & "projector for the angular coefficient A1")
        call set_active(id_proj_A2, "proj_A2", &
                      & "projector for the angular coefficient A2")
        call set_active(id_proj_A3, "proj_A3", &
                      & "projector for the angular coefficient A3")
        call set_active(id_proj_A4, "proj_A4", &
                      & "projector for the angular coefficient A4")
        call set_active(id_proj_A5, "proj_A5", &
                      & "projector for the angular coefficient A5")
        call set_active(id_proj_A6, "proj_A6", &
                      & "projector for the angular coefficient A6")
        call set_active(id_proj_A7, "proj_A7", &
                      & "projector for the angular coefficient A7")
        call set_active(id_proj_A0mA2, "proj_A0mA2", &
                      & "projector for the difference A0-A2")
        call set_active(id_cos_theta_CS_0PT, "cos_theta_CS_0PT", &
                      & "cos(theta) in Collins-Soper frame, usable at PTZ=0")
        ! dynamical scales
        call set_active(id_ZJ_dscale1,     "dscale1", &
                       & "sqrt(mll^2 + sum ptj{i}^2) [arXiv:1512.01291]")
        call set_active(id_ZJ_dscale2,     "dscale2", &
                       & "etz + ptj1")
        call set_active(id_ZJ_dscale3,     "dscale3", &
                       & "etz + sum ptj{i} [Les Houches 2017]")
        ! flavour-tagging
        call set_active(id_flav_njets,     "flav_njets", &
                       & "number of flavour-tagged jets")
        call set_active(id_flav_pt_j1,     "flav_ptj1", &
                       &"transverse momentum of leading flavour-tagged jet")
        call set_active(id_flav_pt_j2,     "flav_ptj2", &
                       &"transverse momentum of subleading flavour-tagged jet")
        call set_active(id_flav_pt_j3,     "flav_ptj3", &
                       &"transverse momentum of subsubleading flavour-tagged jet")
        call set_active(id_flav_eta_j1,     "flav_etaj1", &
                       &"pseudorapidity of leading flavour-tagged jet")
        call set_active(id_flav_abs_eta_j1,     "flav_abs_etaj1", &
                       &"absolute pseudorapidity of leading flavour-tagged jet")
        call set_active(id_flav_y_j1,     "flav_yj1", &
                       &"rapidity of leading flavour-tagged jet")
        call set_active(id_flav_abs_y_j1,     "flav_abs_yj1", &
                       &"absolute rapidity of leading flavour-tagged jet")
        call set_active(id_flav_deltay_Vj1,     "flav_dy_Zj1", &
                       &"deltay(abs) of leading flavour-tagged jet with Z")
        call set_active(id_flav_deltaphi_Vj1,     "flav_dphi_Zj1", &
                       &"deltaphi of leading flavour-tagged jet with Z")
        call set_active(id_flav_deltaR_Vj1,     "flav_dR_Zj1", &
                       &"deltaR of leading flavour-tagged jet with Z")
        call set_active(id_flav_yboost_Vj1,     "flav_yboost_Zj1", &
                       &"yboost of leading flavour-tagged jet with Z")
        call set_active(id_flav_VJ_dscale2,     "flav_dscale2", &
                       & "etz + ptj1_flav")

        ! ! debugging
        ! call set_active(id_idx_2l_1st,     "idx_g1", &
        !                & "idx_g1")
        ! call set_active(id_idx_2l_2nd,     "idx_g2", &
        !                & "idx_g2")


      case("WM","WMJ","WMJJ","WMJJJ","WMQT")
        ! leptons from the Wm -> nu-bar lm decay
        call set_active(id_pt_l1,       "ptlm", &
                       & "transverse momentum of l-")
        call set_active(id_E_l1,       "Elm", &
                       & "energy of l-")
        call set_active(id_y_l1,        "ylm", &
                       & "(pseudo-)rapidity of l-")
        call set_active(id_abs_y_l1,    "abs_ylm", &
                       & "|ylm|")
        call set_active(id_pt_l2,       "etmiss", &
                       & "missing transverse energy/momentum")
        call set_active(id_y_l2,        "ynu", &
                       & "(pseudo-)rapidity of nu-bar")
        call set_active(id_abs_y_l2,    "abs_ynu", &
             & "|ynu|")
        call set_active(id_deltaphi_l1j1,    "deltaphi_lj1", &
             & "Azimuthal angle difference between lepton and first jet")
        call set_active(id_deltaphi_l1j2,    "deltaphi_lj2", &
             & "Azimuthal angle difference between lepton and second jet")
        call set_active(id_deltaphi_l1j3,    "deltaphi_lj3", &
             & "Azimuthal angle difference between lepton and third jet")
        ! Wm-boson = nu-bar + lm
        call set_active(id_pt_V,        "ptw", &
                       & "transverse momentum of W")
        call set_active(id_mt_V,        "mt", &
                       & "transverse mass of W")
        ! Wm : only one charged lepton at `npar`
        !      note, same name as in Z but different eval function
        call set_active(id_min_dR_l1j,  "min_dr_lj", &
                       & "minimum of Delta R (jets, l-)")
        ! including non-coloured final states
        call set_active(id_ht_full,     "ht_full", &
                       & "full HT")
        call set_active(id_pt_jl1,       "ptjlm", &
                       & "Transverse component of vector sum of jet and l-")
        call set_active(id_ht_jl1,       "htjlm", &
                       & "Sclar sum of ptj1 and ptlm")
        call set_active(id_y_V,         "yw", &
                       & "rapidity of W")
        call set_active(id_abs_y_V,     "abs_yw", &
                       & "|yw|")
        call set_active(id_eta_V,       "etaw", &
                       & "pseudo-rapidity of W")
        call set_active(id_minv_V,      "mln", &
                       & "invariant mass of W")
        call set_active(id_et_V,     "etw", &
                       & "transverse energy: sqrt(mln^2 + ptw^2)")
        call set_active(id_ZJ_dscale1,     "dscale1", &
                       & "sqrt(mln^2 + sum ptj{i}^2) [arXiv:1512.01291]")
        call set_active(id_ZJ_dscale2,     "dscale2", &
                       & "etw + ptj1")
        call set_active(id_ZJ_dscale3,     "dscale3", &
                       & "etw + sum ptj{i} [Les Houches 2017]")
        ! Helicity frame (angles wrt l1   = 47
        call set_active(id_cos_theta_HF, "cos_theta_HF", &
                      & "cos(theta) in the helicity frame")
        call set_active(id_theta_HF,     "theta_HF", &
                      & "theta in the helicity frame")
        call set_active(id_phi_HF,       "phi_HF", &
                      & "phi in the helicity frame")
        ! projectors for the helicity frame angular coefficients A_i [1606.00689]
        call set_active(id_proj_A0_HF, "proj_A0_HF", &
                      & "projector for the angular coefficient A0 in the helicity frame")
        call set_active(id_proj_A1_HF, "proj_A1_HF", &
                      & "projector for the angular coefficient A1 in the helicity frame")
        call set_active(id_proj_A2_HF, "proj_A2_HF", &
                      & "projector for the angular coefficient A2 in the helicity frame")
        call set_active(id_proj_A3_HF, "proj_A3_HF", &
                      & "projector for the angular coefficient A3 in the helicity frame")
        call set_active(id_proj_A4_HF, "proj_A4_HF", &
                      & "projector for the angular coefficient A4 in the helicity frame")
        call set_active(id_proj_A5_HF, "proj_A5_HF", &
                      & "projector for the angular coefficient A5 in the helicity frame")
        call set_active(id_proj_A6_HF, "proj_A6_HF", &
                      & "projector for the angular coefficient A6 in the helicity frame")
        call set_active(id_proj_A7_HF, "proj_A7_HF", &
                      & "projector for the angular coefficient A7 in the helicity frame")
        call set_active(id_proj_A0mA2_HF, "proj_A0mA2_HF", &
                      & "projector for the difference A0-A2 in the helicity frame")
        call set_active(id_proj_f0, "f0", &
                      & "helicity fraction f0")
        call set_active(id_proj_f1, "fr", &
                      & "helicity fraction fR")
        call set_active(id_proj_f2, "fl", &
                      & "helicity fraction fL")
        call set_active(id_lp_l1,        "lp", &
                       & "Lepton projection variable using the lm")
        call set_active(id_cos_theta_2D,        "cos_theta_2D", &
                       & "2D prjection of cos theta* [1203.2165]")
        ! flavour-tagging
        call set_active(id_flav_njets,     "flav_njets", &
                       & "number of flavour-tagged jets")
        call set_active(id_flav_pt_j1,     "flav_ptj1", &
                       &"transverse momentum of leading flavour-tagged jet")
        call set_active(id_flav_pt_j2,     "flav_ptj2", &
                       &"transverse momentum of subleading flavour-tagged jet")
        call set_active(id_flav_pt_j3,     "flav_ptj3", &
                       &"transverse momentum of subsubleading flavour-tagged jet")
        call set_active(id_flav_eta_j1,     "flav_etaj1", &
                       &"pseudorapidity of leading flavour-tagged jet")
        call set_active(id_flav_abs_eta_j1,     "flav_abs_etaj1", &
                       &"absolute pseudorapidity of leading flavour-tagged jet")
        call set_active(id_flav_y_j1,     "flav_yj1", &
                       &"rapidity of leading flavour-tagged jet")
        call set_active(id_flav_abs_y_j1,     "flav_abs_yj1", &
                       &"absolute rapidity of leading flavour-tagged jet")
        call set_active(id_flav_deltay_Vj1,     "flav_dy_Wj1", &
                       &"deltay(abs) of leading flavour-tagged jet with W")
        call set_active(id_flav_deltaphi_Vj1,     "flav_dphi_Wj1", &
                       &"deltaphi of leading flavour-tagged jet with W")
        call set_active(id_flav_deltaR_Vj1,     "flav_dR_Wj1", &
                       &"deltaR of leading flavour-tagged jet with W")
        call set_active(id_flav_yboost_Vj1,     "flav_yboost_Wj1", &
                       &"yboost of leading flavour-tagged jet with W")
        call set_active(id_flav_VJ_dscale2,     "flav_dscale2", &
                       & "etw + ptj1_flav")
        call set_active(id_flav_VJ_dscale3, "flav_dscale3", &
                       & "etw + ptj1_flav [2011.01011]")
        call set_active(id_flav_abseta_l1j1, "flav_abseta_lmj1", &
                       & "pseudo-rapidity of the lepton lm and lead flav-jet system")
        call set_active(id_flav_minv_l1j1, "flav_minv_lmj1", &
                       & "invariant mass of the lepton lm and lead flav-jet system")
        call set_active(id_flav_deltaR_l1j1, "flav_dR_lmj1", &
                       &"deltaR of leading flavour-tagged jet with lm")
        call set_active(id_flav_deltaphi_l1j1, "flav_dphi_lmj1", &
                       &"deltaphi of leading flavour-tagged jet with lm")
        call set_active(id_flav_pt_l1j1, "flav_pt_lmj1", &
                       &"pt of leading flavour-tagged jet with lm")


      case ("WP","WPJ","WPJJ","WPJJJ","WPQT")
        ! leptons from the Wp -> lp nu decay
        call set_active(id_pt_l1,       "etmiss", &
                       & "missing transverse energy/momentum")
        call set_active(id_pt_l2,       "ptlp", &
                       & "transverse momentum of l+")
        call set_active(id_E_l2,       "Elp", &
                       & "energy of l+")
        call set_active(id_y_l2,        "ylp", &
                       & "(pseudo-)rapidity of l+")
        call set_active(id_abs_y_l2,    "abs_ylp", &
                       & "|ylp|")
        call set_active(id_y_l1,        "ynu", &
                       & "(pseudo-)rapidity of nu")
        call set_active(id_abs_y_l1,    "abs_ynu", &
                       & "|ynu|")
        call set_active(id_deltaphi_l2j1,    "deltaphi_lj1", &
             & "Azimuthal angle difference between lepton and first jet")
        call set_active(id_deltaphi_l2j2,    "deltaphi_lj2", &
             & "Azimuthal angle difference between lepton and second jet")
        call set_active(id_deltaphi_l2j3,    "deltaphi_lj3", &
             & "Azimuthal angle difference between lepton and third jet")
        ! Wp-boson = lp + nu
        call set_active(id_pt_V,        "ptw", &
                       & "transverse momentum of W")
        call set_active(id_mt_V,        "mt", &
                       & "transverse mass of W")
        ! Wm : only one charged lepton at `npar-1`
        !      note, same name as in Z but different eval function
        call set_active(id_min_dR_l2j,  "min_dr_lj", &
                       & "minimum of Delta R (jets, l+)")
        ! including non-coloured final states
        call set_active(id_ht_full,     "ht_full", &
                       & "full HT")
        call set_active(id_pt_jl2,       "ptjlp", &
                       & "Transverse component of vector sum of jet and l+")
        call set_active(id_ht_jl2,       "htjlp", &
                       & "Sclar sum of ptj1 and ptlp")
        call set_active(id_deltay_Vj1,     "deltay_zj1", &
                       & "|yz - yj1|")
        call set_active(id_y_V,         "yw", &
                       & "rapidity of W")
        call set_active(id_abs_y_V,     "abs_yw", &
                       & "|yw|")
        call set_active(id_eta_V,       "etaw", &
                       & "pseudo-rapidity of W")
        call set_active(id_minv_V,      "mln", &
                       & "invariant mass of W")
        call set_active(id_et_V,     "etw", &
                       & "transverse energy: sqrt(mln^2 + ptw^2)")
        call set_active(id_ZJ_dscale1,     "dscale1", &
                       & "sqrt(mln^2 + sum ptj{i}^2) [arXiv:1512.01291]")
        call set_active(id_ZJ_dscale2,     "dscale2", &
                       & "etw + ptj1")
        call set_active(id_ZJ_dscale3,     "dscale3", &
                       & "etw + sum ptj{i} [Les Houches 2017]")
        ! Helicity frame (angles wrt l2   = 47
        call set_active(id_cos_theta_HF_lp, "cos_theta_HF", &
                      & "cos(theta) in the helicity frame")
        call set_active(id_theta_HF_lp,     "theta_HF", &
                      & "theta in the helicity frame")
        call set_active(id_phi_HF_lp,       "phi_HF", &
                      & "phi in the helicity frame")
        ! projectors for the helicity frame angular coefficients A_i [1606.00689]
        call set_active(id_proj_A0_HF_lp, "proj_A0_HF", &
                      & "projector for the angular coefficient A0 in the helicity frame")
        call set_active(id_proj_A1_HF_lp, "proj_A1_HF", &
                      & "projector for the angular coefficient A1 in the helicity frame")
        call set_active(id_proj_A2_HF_lp, "proj_A2_HF", &
                      & "projector for the angular coefficient A2 in the helicity frame")
        call set_active(id_proj_A3_HF_lp, "proj_A3_HF", &
                      & "projector for the angular coefficient A3 in the helicity frame")
        call set_active(id_proj_A4_HF_lp, "proj_A4_HF", &
                      & "projector for the angular coefficient A4 in the helicity frame")
        call set_active(id_proj_A5_HF_lp, "proj_A5_HF", &
                      & "projector for the angular coefficient A5 in the helicity frame")
        call set_active(id_proj_A6_HF_lp, "proj_A6_HF", &
                      & "projector for the angular coefficient A6 in the helicity frame")
        call set_active(id_proj_A7_HF_lp, "proj_A7_HF", &
                      & "projector for the angular coefficient A7 in the helicity frame")
        call set_active(id_proj_A0mA2_HF_lp, "proj_A0mA2_HF", &
                      & "projector for the difference A0-A2 in the helicity frame")
        call set_active(id_lp_l2,        "lp", &
                       & "Lepton projection variable using the lp")
        call set_active(id_proj_f0, "f0", &
                      & "helicity fraction f0")
        call set_active(id_proj_f2, "fr", &
                      & "helicity fraction fR")
        call set_active(id_proj_f1, "fl", &
                      & "helicity fraction fL")
        call set_active(id_cos_theta_2D,        "cos_theta_2D", &
                       & "2D prjection of cos theta* [1203.2165]")
        ! flavour-tagging
        call set_active(id_flav_njets,     "flav_njets", &
                       & "number of flavour-tagged jets")
        call set_active(id_flav_pt_j1,     "flav_ptj1", &
                       &"transverse momentum of leading flavour-tagged jet")
        call set_active(id_flav_pt_j2,     "flav_ptj2", &
                       &"transverse momentum of subleading flavour-tagged jet")
        call set_active(id_flav_pt_j3,     "flav_ptj3", &
                       &"transverse momentum of subsubleading flavour-tagged jet")
        call set_active(id_flav_eta_j1,     "flav_etaj1", &
                       &"pseudorapidity of leading flavour-tagged jet")
        call set_active(id_flav_abs_eta_j1,     "flav_abs_etaj1", &
                       &"absolute pseudorapidity of leading flavour-tagged jet")
        call set_active(id_flav_y_j1,     "flav_yj1", &
                       &"rapidity of leading flavour-tagged jet")
        call set_active(id_flav_abs_y_j1,     "flav_abs_yj1", &
                       &"absolute rapidity of leading flavour-tagged jet")
        call set_active(id_flav_deltay_Vj1,     "flav_dy_Wj1", &
                       &"deltay(abs) of leading flavour-tagged jet with W")
        call set_active(id_flav_deltaphi_Vj1,     "flav_dphi_Wj1", &
                       &"deltaphi of leading flavour-tagged jet with W")
        call set_active(id_flav_deltaR_Vj1,     "flav_dR_Wj1", &
                       &"deltaR of leading flavour-tagged jet with W")
        call set_active(id_flav_yboost_Vj1,     "flav_yboost_Wj1", &
                       &"yboost of leading flavour-tagged jet with W")
        call set_active(id_flav_VJ_dscale2,     "flav_dscale2", &
                       & "etw + ptj1_flav")
        call set_active(id_flav_VJ_dscale3, "flav_dscale3", &
                       & "etw + ptj1_flav [2011.01011]")
        call set_active(id_flav_abseta_l2j1, "flav_abseta_lpj1", &
                       & "pseudo-rapidity of the lepton lp and lead flav-jet system")
        call set_active(id_flav_minv_l2j1, "flav_minv_lpj1", &
                       & "invariant mass of the lepton lp and lead flav-jet system")
        call set_active(id_flav_deltaR_l2j1, "flav_dR_lpj1", &
                       &"deltaR of leading flavour-tagged jet with lm")
        call set_active(id_flav_deltaphi_l2j1, "flav_dphi_lpj1", &
                       &"deltaphi of leading flavour-tagged jet with lm")
        call set_active(id_flav_pt_l2j1, "flav_pt_lpj1", &
                       &"pt of leading flavour-tagged jet with lm")


      case ( "H","HJ","HJJ","HJJJ",  &
           & "HM","HJMREW","HJJMREW","HJM","HJJM","HJJJM",  &
           & "HINC","HQT","HCSSQT")
        ! H-boson
        if ( name_proc == 'HCSSQT') then
          call set_active(id_QT_qt,        "pth", &
                         & "transverse momentum of H")
        else
          call set_active(id_pt_V,        "pth", &
                         & "transverse momentum of H")
        end if

        call set_active(id_y_V,         "yh", &
                       & "rapidity of H")
        call set_active(id_abs_y_V,     "abs_yh", &
                       & "|yh|")
        call set_active(id_eta_V,       "etah", &
                       & "pseudo-rapidity of H")
        call set_active(id_abs_eta_V,   "abs_etah", &
                       & "|etah|")
        ! including non-coloured final states
        call set_active(id_ht_full,     "ht_full", &
                       & "full HT")
        call set_active(id_pt_Vjj,     "pthjj", &
                       & "transverse momentum of H plus two leading jets")
        call set_active(id_pt_Vj,     "pthj", &
                       & "transverse momentum of H plus the leading jet")
        call set_active(id_minv_Vj,     "mhj", &
                       & "invariant mass of H plus the leading jet")
        call set_active(id_deltay_Vj1,     "deltay_hj1", &
                       & "|yh - yj1|")
        call set_active(id_deltaR_Vj1,     "deltaR_hj1", &
                       & "cone size between V and j1")
        call set_active(id_deltaR_Vj2,     "deltaR_hj2", &
                       & "cone size between V and j2")
        call set_active(id_deltaphi_Vj1,     "dphi_hj1", &
                       & "Azimuthal angle difference of H and 1st jet")
        call set_active(id_et_V,     "eth", &
                       & "sqrt(m[h]^2 + pt{h}^2)")
        call set_active(id_ZJ_dscale1,     "dscale1", &
                       & "sqrt(mgg(H)^2 + sum ptj{i}^2) [arXiv:1605.04692]")
        call set_active(id_ZJ_dscale2,     "dscale2", &
                       & "eth + ptj1")
        call set_active(id_ZJ_dscale3,     "dscale3", &
                       & "eth + sum pt{jets} [Les Houches 2017]")
        call set_active(id_phi_star_eta,     "phi_star", &
                       & "\phi^*_\eta [arXiv:1009.1580]")
        call set_active(id_ZJ_HT,     "H_HT", &
                       & "et_Higgs + sum pt{partons} [post Les Houches 2017]")
        call set_active(id_ZJ_HTpT,     "htpt_parton", &
                       & "ptz + sum pt{partons}")
        call set_active(id_deltaphi_Vj12,     "dphi_hj12", &
                       & "Azimuthal angle difference between the H and the di-jet system")

      case ("HTO2PM","HTO2PJM","HTO2P","HTO2PJ","HTO2PJJ","HTO2PJJJ","HTO2PINC","HTO2PQT")
        ! H-boson
        call set_active(id_pt_V,        "pth", &
                       & "transverse momentum of H")
        call set_active(id_y_V,         "yh", &
                       & "rapidity of H")
        call set_active(id_abs_y_V,     "abs_yh", &
                       & "|yh|")
        call set_active(id_eta_V,       "etah", &
                       & "pseudo-rapidity of H")
        call set_active(id_abs_eta_V,   "abs_etah", &
                       & "|etah|")
        ! photon from the H -> gamma gamma decay
         call set_active(id_nphotons,  "nphotons", &
                       & "number of (isolated) photon")
        call set_active(id_pt_gam1,       "ptg1", &
                       & "transverse momentum of leading photon")
        call set_active(id_y_gam1,        "yg1", &
                       & "(pseudo-)rapidity of leading photon")
        call set_active(id_abs_y_gam1,    "abs_yg1", &
                       & "|yg1|")
        call set_active(id_pt_gam2,       "ptg2", &
                       & "transverse momentum of sub-leading photon")
        call set_active(id_y_gam2,        "yg2", &
                       & "(pseudo-)rapidity of sub-leading photon")
        call set_active(id_abs_y_gam2,    "abs_yg2", &
                       & "|yg2|")
        call set_active(id_min_dR_gamj, "min_dr_gj", &
                       & "minimum of Delta R (jets, photons)")
        call set_active(id_deltaphi_gam12,     "dphi_g1g2", &
                       & "Azimuthal angle difference of di-photon")
        call set_active(id_deltay_gam12,     "dy_g1g2", &
                       & "(pseudo-)rapidity difference of di-photon")
        call set_active(id_abs_deltay_gam12,     "abs_dy_g1g2", &
                       & "|dy_g1g2|")
        call set_active(id_deltaR_gam12, "dr_g1g2", &
                       & "Delta R (g1, g2)")
        call set_active(id_costhst_gam12,      "abs_cos_theta", &
                       & "photon decay angles in the lab frame")
        call set_active(id_abscosthstCS_gam12,      "abs_cos_thetaCS", &
                       & "photon decay angles in the Collins-Soper frame")
        call set_active(id_phi_star_gam12,     "phi_star", &
                       & "\phi^*_\eta [arXiv:1009.1580]")
        call set_active(id_ptt_gam12,     "ptt_g1g2", &
                       & "pTt of di-photon: component of pTgg transverse to diphoton thrust axis. Normalisation &
                       & is 1/(pt_g1 - pt_g2) which disagrees with the standard definition of the thrust axis &
                       & and is potentially problematic.")
        call set_active(id_absptt_gam12,    "pTt_g1g2", &
                       & "Standard implementation of pTt (component of pTgg transverse to diphoton thrust axis) &
                       & - beware similarities/differences with ptt_g1g2.  Seemingly called a_T in ATLAS diphoton studies.")
        call set_active(id_absat_gam12,     "at_g1g2", &
                       & "a_T of diphoton: either pTt (component of p_Tgg transverse to diphoton thrust axis), &
                       & if dphi_gg > pi/2, or p_T of diphoton system if dphi_gg <= pi/2 [see arXiv:0807.4956]")
        call set_active(id_minv_gam12,      "Mg1g2", &
                       & "invariant mass of diphoton system")
        call set_active(id_pt_gam12,      "pt_g1g2", &
                       & "pt of diphoton system")
        call set_active(id_ptavg_gam12,       "ptavg_g1g2", &
                       & "(ptg1+ptg2)/2")
        call set_active(id_ptavg_geom_gam12,   "ptavg_geom_g1g2", &
                       & "sqrt(ptg1*ptg2)")
        ! including non-coloured final states
        call set_active(id_ht_full,     "ht_full", &
                       & "full HT")
        call set_active(id_pt_Vjj,     "pthjj", &
                       & "transverse momentum of H plus two leading jets")
        call set_active(id_pt_Vj,     "pthj", &
                       & "transverse momentum of H plus the leading jet")
        call set_active(id_deltay_Vj1,     "deltay_hj1", &
                       & "|yh - yj1|")
        call set_active(id_deltaphi_Vj1,     "dphi_hj1", &
                       & "Azimuthal angle difference of H and 1st jet")
        call set_active(id_et_V,     "eth", &
                       & "sqrt(mgg(H)^2 + pth^2)")
        call set_active(id_tau_j1,     "tau_j1", &
                       & "tau-jet of the leading jet")
        call set_active(id_max_tau_jet,     "max_tau_jet", &
                       & "the maximum of all tau-jet among all jets")
        call set_active(id_sum_tau_jets,     "sum_tau_jets", &
                       & "sum of all jet's tau-jet")
        call set_active(id_ZJ_dscale1,     "dscale1", &
                       & "sqrt(mgg(H)^2 + sum ptj{i}^2) [arXiv:1605.04692]")
        call set_active(id_ZJ_dscale2,     "dscale2", &
                       & "eth + ptj1")
        call set_active(id_ZJ_dscale3,     "dscale3", &
                       & "eth + sum pt{jets} [Les Houches 2017]")
        call set_active(id_ZJ_HT,     "h_ht", &
                       & "sqrt(m[h]^2 + pt{h}^2) + sum pt{partons}")

      case ("HTO2TAUM","HTO2TAUJM","HTO2TAU","HTO2TAUJ","HTO2TAUJJ","HTO2TAUJJJ","HTO2TAUINC","HTO2TAUQT")
        ! H-boson
        call set_active(id_pt_V,        "pth", &
                       & "transverse momentum of H")
        call set_active(id_y_V,         "yh", &
                       & "rapidity of H")
        call set_active(id_abs_y_V,     "abs_yh", &
                       & "|yh|")
        call set_active(id_eta_V,       "etah", &
                       & "pseudo-rapidity of H")
        call set_active(id_abs_eta_V,   "abs_etah", &
                       & "|etah|")
        ! tau from the H -> tau+ tau- decay
        call set_active(id_pt_2l_1st,       "pttau1", &
                       & "transverse momentum of leading tau")
        call set_active(id_y_2l_1st,        "ytau1", &
                       & "(pseudo-)rapidity of leading tau")
        call set_active(id_abs_y_2l_1st,    "abs_ytau1", &
                       & "|ytau1|")
        call set_active(id_pt_2l_2nd,       "pttau2", &
                       & "transverse momentum of sub-leading tau")
        call set_active(id_y_2l_2nd,        "ytau2", &
                       & "(pseudo-)rapidity of sub-leading tau")
        call set_active(id_abs_y_2l_2nd,    "abs_ytau2", &
                       & "|ytau2|")
        call set_active(id_min_dR_l12j, "min_dr_tauj", &
                       & "minimum of Delta R (jets, taus)")
        call set_active(id_deltaphi_l1l2,     "dphi_tau1tau2", &
                       & "Azimuthal angle difference of tau+ and tau-")
        call set_active(id_deltay_l1l2,     "dy_tau1tau2", &
                       & "(pseudo-)rapidity difference of tau+ and tau-")
        call set_active(id_abs_deltay_l1l2,     "abs_dy_tau1tau2", &
                       & "|dy_tau1tau2|")
        call set_active(id_costhetastar,      "costar_tautau", &
                       & "tau decay angles in the Collins-Soper frame")
        call set_active(id_phi_star_eta,     "phi_star", &
                       & "\phi^*_\eta [arXiv:1009.1580]")
        call set_active(id_ptt_l1l2,     "ptt_tau1tau2", &
                       & "pTt of tau+ and tau-")
        ! including non-coloured final states
        call set_active(id_ht_full,     "ht_full", &
                       & "full HT")
        call set_active(id_pt_Vjj,     "pthjj", &
                       & "transverse momentum of H plus two leading jets")
        call set_active(id_pt_Vj,     "pthj", &
                       & "transverse momentum of H plus the leading jet")
        call set_active(id_deltay_Vj1,     "deltay_hj1", &
                       & "|yh - yj1|")
        call set_active(id_deltaphi_Vj1,     "dphi_hj1", &
                       & "Azimuthal angle difference of H and 1st jet")
        call set_active(id_ZJ_dscale1,     "dscale1", &
                       & "sqrt(mgg(H)^2 + sum ptj{i}^2) [arXiv:1605.04692]")
        call set_active(id_et_V,     "eth", &
                       & "sqrt(mgg(H)^2 + ptz^2)")
        call set_active(id_tau_j1,     "tau_j1", &
                       & "tau-jet of the leading jet")
        call set_active(id_max_tau_jet,     "max_tau_jet", &
                       & "the maximum of all tau-jet among all jets")
        call set_active(id_sum_tau_jets,     "sum_tau_jets", &
                       & "sum of all jet's tau-jet")

      case ("HTO2L1PM","HTO2L1PJM","HTO2L1P","HTO2L1PJ","HTO2L1PJJ","HTO2L1PJJJ","HTO2L1PINC","HTO2L1PQT")
        ! H-boson
        call set_active(id_pt_V2l1p,        "pth", &
                       & "transverse momentum of H")
        call set_active(id_y_V2l1p,         "yh", &
                       & "rapidity of H")
        call set_active(id_abs_y_V2l1p,     "abs_yh", &
                       & "|yh|")
        call set_active(id_eta_V2l1p,       "etah", &
                       & "pseudo-rapidity of H")
        call set_active(id_abs_eta_V2l1p,   "abs_etah", &
                       & "|etah|")
        call set_active(id_et_3l,   "eth", &
                       & "Higgs transvere energy")
        ! Z-boson
        call set_active(id_pt_2l1p_V, "ptll", &
                       & "transverse momentum of chanrge letpon system")
        ! leptons and photon from the H -> lp lm gamma decay
        call set_active(id_minv_V23,      "m23", &
                       & "invariant mass of di-lepton system")
        call set_active(id_dR_l12p3,       "min_dr_lp", &
                       & "the minimum delta_R value between the phton and one of the leptons")
        call set_active(id_pt_l2,       "ptgamma", &
                       & "transverse momentum of photon")
        call set_active(id_y_l2,        "ygamma", &
                       & "rapidity of the photon")
        call set_active(id_abs_y_l2,        "abs_ygamma", &
                       & "|ygamma|")
        call set_active(id_pt_l4,       "ptlm", &
                       & "transverse momentum of negative charged lepton")
        call set_active(id_pt_l1,       "ptlp", &
                       & "transverse momentum of positive charged lepton")
        ! ordered leptons from the Z -> lp lm decay
        call set_active(id_pt_2l1p_1stl,       "ptl1st", &
                       & "transverse momentum of the leading lepton in the 2l system")
        call set_active(id_y_2l1p_1stl,        "yl1st", &
                       & "(pseudo-)rapidity of the leading lepton in the 2l system")
        call set_active(id_abs_y_2l1p_1stl,        "abs_yl1st", &
                       & "|yl1st|")
        call set_active(id_pt_2l1p_2ndl,       "ptl2nd", &
                       & "transverse momentum of the sub-leading lepton in the 2l system")
        call set_active(id_y_2l1p_2ndl,        "yl2nd", &
                       & "(pseudo-)rapidity of the sub-leading lepton in the 2l system")
        call set_active(id_abs_y_2l1p_2ndl,        "abs_yl2nd", &
                       & "|yl2nd|")

      case ("HTO4EM","HTO4EJM","HTO4E","HTO4EJ","HTO4EJJ","HTO4EJJJ","HTO4EINC","HTO4EQT")
        ! leptons from the Z -> lp lm decay
        call set_active(id_pt_l1,       "ptem1", &
                       & "transverse momentum of one e-")
        call set_active(id_y_l1,        "yem1", &
                       & "(pseudo-)rapidity of one e-")
        call set_active(id_abs_y_l1,    "abs_yem1", &
                       & "|ye1m|")
        call set_active(id_pt_l2,       "ptep1", &
                       & "transverse momentum of one e+")
        call set_active(id_y_l2,        "yep1", &
                       & "(pseudo-)rapidity of one e+")
        call set_active(id_abs_y_l2,    "abs_yep1", &
                       & "|ye1p|")
        call set_active(id_pt_l3,       "ptem2", &
                       & "transverse momentum of another e-")
        call set_active(id_y_l3,        "yem2", &
                       & "(pseudo-)rapidity of another e-")
        call set_active(id_abs_y_l3,    "abs_yem2", &
                       & "|ye2m|")
        call set_active(id_pt_l4,       "ptep2", &
                       & "transverse momentum of another e+")
        call set_active(id_y_l4,        "yep2", &
                       & "(pseudo-)rapidity of another e+")
        call set_active(id_abs_y_l4,    "abs_yep2", &
                       & "|ye2p|")
        ! ordered leptons from the two Z -> lp lm decay
        call set_active(id_pt_4l_1st,       "pte1st", &
                       & "transverse momentum of the leading lepton in the 4e system")
        call set_active(id_y_4l_1st,        "ye1st", &
                       & "(pseudo-)rapidity of the leading lepton in the 4e system")
        call set_active(id_abs_y_4l_1st,    "abs_ye1st", &
                       & "|ye1st|")
        call set_active(id_pt_4l_2nd,       "pte2nd", &
                       & "transverse momentum of  the sub-leading lepton in the 4e system")
        call set_active(id_y_4l_2nd,        "ye2nd", &
                       & "(pseudo-)rapidity of  the sub-leading lepton in the 4e system")
        call set_active(id_abs_y_4l_2nd,    "abs_ye2nd", &
                       & "|ye2nd|")
        call set_active(id_pt_4l_3rd,       "pte3rd", &
                       & "transverse momentum of the thrid-leading lepton in the 4e system")
        call set_active(id_y_4l_3rd,        "ye3rd", &
                       & "(pseudo-)rapidity of  the thrid-leading lepton in the 4e system")
        call set_active(id_abs_y_4l_3rd,    "abs_ye3rd", &
                       & "|ye3rd|")
        call set_active(id_pt_4l_4th,       "pte4th", &
                       & "transverse momentum of the least-leading lepton in the 4e system")
        call set_active(id_y_4l_4th,        "ye4th", &
                       & "(pseudo-)rapidity of the least-leading lepton in the 4e system")
        call set_active(id_abs_y_4l_4th,    "abs_ye4th", &
                       & "|ye4th|")
        ! Z-boson = one e+ + e- system
        call set_active(id_pt_V,        "ptepem1", &
                       & "transverse momentum of one Z-->e+e- ")
        call set_active(id_y_V,         "yepem1", &
                       & "rapidity of one Z-->e+e-")
        call set_active(id_abs_y_V,     "abs_yepem1", &
                       & "|yepem1|")
        call set_active(id_eta_V,       "etaepem1", &
                       & "pseudo-rapidity of one Z-->e+e-")
        call set_active(id_abs_eta_V,   "abs_etaepem1", &
                       & "|etaepem1|")
        call set_active(id_minv_V,      "mepem1", &
                       & "invariant mass of one Z-->e+e-")
        call set_active(id_et_V,     "etepem1", &
                       & "transverse energy of one e+e- pair: sqrt(mepem1^2 + ptz^2)")
        ! Z-boson = another e+ + e- system
        call set_active(id_pt_V2,        "ptepem2", &
                       & "transverse momentum of another Z-->e+e- ")
        call set_active(id_y_V2,         "yepem2", &
                       & "rapidity of another Z-->e+e-")
        call set_active(id_abs_y_V2,     "abs_yepem2", &
                       & "|ymupmum2|")
        call set_active(id_eta_V2,       "etaepem2", &
                       & "pseudo-rapidity of another Z-->e+e-")
        call set_active(id_abs_eta_V2,   "abs_etaepem2", &
                       & "|etamupmum2|")
        call set_active(id_minv_V2,      "mepem2", &
                       & "invariant mass of another Z-->e+e-")
        call set_active(id_et_V2,     "etmupmum2", &
                       & "transverse energy: sqrt(mepem2^2 + ptz^2)")
        ! angular separation
        call set_active(id_min_dR_l_sf,     "min_dr_epem", &
                       & "minimum Delta R_e+e- of the two e+e- systems")
        call set_active(id_min_dR_l_df,     "min_dr_e1e2", &
                       & "minimum Delta R of ep1_ep2, ep1_em2, em1_ep2, em1_em2")
        call set_active(id_min_dR_l1234j, "min_dr_lj", &
                       & "minimum of Delta R (jets, leptons)")
        call set_active(id_dR_j1_4l_1st, "dr_e1st_j1", &
                       & "Delta R distance between (leading jet, leading lepton)")
        ! Z-boson = 4e ordering system
        call set_active(id_minv_mZSFOS1st,      "m2lfarestmZ", &
                       & "invariant mass of SFOS e+e- pair farest to the Z-mass")
        call set_active(id_minv_mZSFOS2nd,      "m2lfarmZ", &
                       & "invariant mass of SFOS e+e- pair third close to the Z-mass")
        call set_active(id_minv_mZSFOS3rd,      "m2lclosemZ", &
                       & "invariant mass of SFOS e+e- pair second close to the Z-mass")
        call set_active(id_minv_mZSFOS4th,      "m2lZ1", &
                       & "invariant mass of SFOS e+e- pair closest to Z-mass (Z1 candidate)")
        call set_active(id_minv_mZ2SFOS,      "m2lZ2", &
                       & "invariant mass of SFOS e+e- pair which are not inside m2lZ1 (Z2)")
        ! H-boson = l1 + l2 +l3 +l4
        call set_active(id_pt_V4l,        "pth", &
                       & "transverse momentum of H")
        call set_active(id_minv_V4l,      "m4l", &
                       & "invariant mass of H")
        call set_active(id_y_V4l,         "yh", &
                       & "rapidity of H")
        call set_active(id_abs_y_V4l,     "abs_yh", &
                       & "|yh|")
        call set_active(id_eta_V4l,       "etah", &
                       & "pseudo-rapidity of H")
        call set_active(id_abs_eta_V4l,   "abs_etah", &
                       & "|etah|")
        ! dynamical scales
        call set_active(id_H4lJ_dscale1,     "dscale1", &
                       & "sqrt(m4l^2 + sum ptj{i}^2) [arXiv:1512.01291]")
        call set_active(id_H4lJ_dscale2,     "dscale2", &
                       & "sqrt(m4l^2 + ptz^2)")

      case ("HTO2E2MUM","HTO2E2MUJM","HTO2E2MU","HTO2E2MUJ","HTO2E2MUJJ","HTO2E2MUJJJ","HTO2E2MUINC")
        ! leptons from the Z -> lp lm decay
        call set_active(id_pt_l1,       "ptmum", &
                       & "transverse momentum of mu-")
        call set_active(id_y_l1,        "ymum", &
                       & "(pseudo-)rapidity of mu-")
        call set_active(id_abs_y_l1,    "abs_ymum", &
                       & "|ymum|")
        call set_active(id_pt_l2,       "ptmup", &
                       & "transverse momentum of mu+")
        call set_active(id_y_l2,        "ymup", &
                       & "(pseudo-)rapidity of mu+")
        call set_active(id_abs_y_l2,    "abs_ymup", &
                       & "|ymup|")
        call set_active(id_pt_l3,       "ptem", &
                       & "transverse momentum of e-")
        call set_active(id_y_l3,        "yem", &
                       & "(pseudo-)rapidity of e-")
        call set_active(id_abs_y_l3,    "abs_yem", &
                       & "|yem|")
        call set_active(id_pt_l4,       "ptep", &
                       & "transverse momentum of e+")
        call set_active(id_y_l4,        "yep", &
                       & "(pseudo-)rapidity of e+")
        call set_active(id_abs_y_l4,    "abs_yep", &
                       & "|yep|")
        ! ordered leptons from the two Z -> lp lm decay
        call set_active(id_pt_4l_1st,       "ptl1st", &
                       & "transverse momentum of the leading lepton in the 2e2mu system")
        call set_active(id_y_4l_1st,        "yl1st", &
                       & "(pseudo-)rapidity of the leading lepton in the 2e2mu system")
        call set_active(id_abs_y_4l_1st,    "abs_yl1st", &
                       & "|yl1st|")
        call set_active(id_pt_4l_2nd,       "ptl2nd", &
                       & "transverse momentum of  the sub-leading lepton in the 2e2mu system")
        call set_active(id_y_4l_2nd,        "yl2nd", &
                       & "(pseudo-)rapidity of  the sub-leading lepton in the 2e2mu system")
        call set_active(id_abs_y_4l_2nd,    "abs_yl2nd", &
                       & "|yl2nd|")
        call set_active(id_pt_4l_3rd,       "ptl3rd", &
                       & "transverse momentum of the thrid-leading lepton in the 2e2mu system")
        call set_active(id_y_4l_3rd,        "yl3rd", &
                       & "(pseudo-)rapidity of  the thrid-leading lepton in the 2e2mu system")
        call set_active(id_abs_y_4l_3rd,    "abs_yl3rd", &
                       & "|yl3rd|")
        call set_active(id_pt_4l_4th,       "ptl4th", &
                       & "transverse momentum of the least-leading lepton in the 2e2mu system")
        call set_active(id_y_4l_4th,        "yl4th", &
                       & "(pseudo-)rapidity of the least-leading lepton in the 2e2mu system")
        call set_active(id_abs_y_4l_4th,    "abs_yl4th", &
                       & "|yl4th|")
        ! Z-boson = mu+ + mu- system
        call set_active(id_pt_V,        "ptmupmum", &
                       & "transverse momentum of Z-->mu+mu- ")
        call set_active(id_y_V,         "ymupmum", &
                       & "rapidity of Z-->mu+mu-")
        call set_active(id_abs_y_V,     "abs_ymupmum", &
                       & "|ymupmum|")
        call set_active(id_eta_V,       "etaepem", &
                       & "pseudo-rapidity of Z-->e+e-")
        call set_active(id_abs_eta_V,   "abs_etamupmum", &
                       & "|etamupmum|")
        call set_active(id_minv_V,      "mmupmum", &
                       & "invariant mass of Z-->mu+mu-")
        call set_active(id_et_V,     "etmupmum", &
                       & "transverse energy: sqrt(mmupmum^2 + ptz^2)")
        call set_active(id_dR_l12, "dr_mupmum", &
                       & "Delta R (mu+, mu-)")
        ! Z-boson = e+ + e- system
        call set_active(id_pt_V2,        "ptepem", &
                       & "transverse momentum of Z-->e+e- ")
        call set_active(id_y_V2,         "yepem", &
                       & "rapidity of Z-->e+e-")
        call set_active(id_abs_y_V2,     "abs_yepem", &
                       & "|yepem|")
        call set_active(id_eta_V2,       "etaepem", &
                       & "pseudo-rapidity of Z-->e+e-")
        call set_active(id_abs_eta_V2,   "abs_etaepem", &
                       & "|etaepem|")
        call set_active(id_minv_V2,      "mepem", &
                       & "invariant mass of Z-->e+e-")
        call set_active(id_et_V2,     "etepem", &
                       & "transverse energy: sqrt(mepem^2 + ptz^2)")
        call set_active(id_dR_l34, "dr_epem", &
                       & "Delta R (e+, e-)")
        ! Z-boson alternative l+l- system
        call set_active(id_minv_V23,      "mepmum", &
                       & "invariant mass of Z-->e+mu-")
        call set_active(id_minv_V14,      "memmup", &
                       & "invariant mass of Z-->e-mu+")
        ! angular separation
        call set_active(id_min_dR_l_sf,     "min_dr_sf", &
                       & "minimum of Delta R (same flavour leptons)")
        call set_active(id_min_dR_l_df,     "min_dr_df", &
                       & "minimum of Delta R (different flavour leptons)")
        call set_active(id_min_dR_l1234j, "min_dr_lj", &
                       & "minimum of Delta R (jets, leptons)")
        call set_active(id_min_dR_l12j, "min_dr_muj", &
                       & "minimum of Delta R (jets, muons)")
        call set_active(id_min_dR_l34j, "min_dr_ej", &
                       & "minimum of Delta R (jets, electrons)")
        call set_active(id_dR_j1_4l_1st, "dr_l1st_j1", &
                       & "Delta R distance between (leading jet, leading lepton)")
        ! Z-boson = four lepton ordering system
        call set_active(id_minv_mZ1,      "m2lnearmZ", &
                       & "invariant mass of lepton pair closest to the Z-mass")
        call set_active(id_minv_mZ2,      "m2lfarmZ", &
                       & "invariant mass of lepton pair fartest to the Z-mass")
        call set_active(id_minvSFOS_vs_mZ,    "m2em2muvsmZ", &
                       & "identify the SFOS minv closest to mZ and label 1 (2) for m2e (m2mu)")
        ! H-boson = l1 + l2 +l3 +l4
        call set_active(id_pt_V4l,        "pth", &
                       & "transverse momentum of H")
        call set_active(id_minv_V4l,      "m4l", &
                       & "invariant mass of H")
        call set_active(id_y_V4l,         "yh", &
                       & "rapidity of H")
        call set_active(id_abs_y_V4l,     "abs_yh", &
                       & "|yh|")
        call set_active(id_eta_V4l,       "etah", &
                       & "pseudo-rapidity of H")
        call set_active(id_abs_eta_V4l,   "abs_etah", &
                       & "|etah|")
        call set_active(id_et_4l,   "eth", &
                       & "Higgs transvere energy")
        ! dynamical scales
        call set_active(id_H4lJ_dscale1,     "dscale1", &
                       & "sqrt(m4l^2 + sum ptj{i}^2) [arXiv:1512.01291]")
        call set_active(id_H4lJ_dscale2,     "dscale2", &
                       & "sqrt(m4l^2 + ptz^2)")

      case ("HTO2L2NM","HTO2L2NJM","HTO2L2N","HTO2L2NJ","HTO2L2NJJ","HTO2L2NJJJ","HTO2L2NINC","HTO2L2NQT")
        ! H-boson = l1 + l2 +l3 +l4
        call set_active(id_pt_V4l,        "pth", &
                       & "transverse momentum of H")
        call set_active(id_minv_V4l,      "m2l2n", &
                       & "invariant mass of H")
        call set_active(id_y_V4l,         "yh", &
                       & "rapidity of H")
        call set_active(id_abs_y_V4l,     "abs_yh", &
                       & "|yh|")
        call set_active(id_eta_V4l,       "etah", &
                       & "pseudo-rapidity of H")
        call set_active(id_abs_eta_V4l,   "abs_etah", &
                       & "|etah|")
        ! dynamical scales
        call set_active(id_H4lJ_dscale1,     "dscale1", &
                       & "sqrt(m2l2n^2 + sum ptj{i}^2) [arXiv:1512.01291]")
        call set_active(id_H4lJ_dscale2,     "dscale2", &
                       & "sqrt(m2l2n^2 + ptz^2)")

      case ("VFH", "VFHJ", "VFHFULL")
        ! H-boson
        call set_active(id_pt_V,        "pth", &
                       & "transverse momentum of H")
        call set_active(id_y_V,         "yh", &
                       & "rapidity of H")
        call set_active(id_abs_y_V,     "abs_yh", &
                       & "|yh|")
        call set_active(id_eta_V,       "etah", &
                       & "pseudo-rapidity of H")
        call set_active(id_abs_eta_V,   "abs_etah", &
                       & "|etah|")
        call set_active(id_pt_Vjj,     "pthjj", &
                       & "transverse momentum of H plus two leading jets")

        ! including non-coloured final states
        call set_active(id_ht_full,     "ht_full", &
                       & "full HT")
        ! VFH cuts
        call set_active(id_VFH_deltay,  "deltay", &
                       & "|y1 - y2|")
        call set_active(id_VFH_y1xy2,  "y1xy2", &
                       & "y1*y2")
        call set_active(id_VFH_dscale,  "dscale", &
                       & "sqrt(mH/2 * sqrt(mH^2/4 + ptH^2))")
        call set_active(id_VFH_z3, "z3", &  ! normalised central rapidity distribution of 3rd jet:
                       & " z3 = (y3 - (y1+y2)/2)/(y1-y2)")
        call set_active(id_ZJ_HT,     "ht_parton", &
                       & "et_Higgs + sum pt{partons} [post Les Houches 2017]")


      case ("VFHTO2P", "VFHTO2PJ")
        ! H-boson
        call set_active(id_pt_V,        "pth", &
                       & "transverse momentum of H")

      case ("VFHTO2TAU", "VFHTO2TAUJ")
        ! H-boson
        call set_active(id_pt_V,        "pth", &
                       & "transverse momentum of H")

      case ("VFHTO2L1P", "VFHTO2L1PJ")
        ! H-boson
        call set_active(id_pt_V2l1p,        "pth", &
                       & "transverse momentum of H")
        call set_active(id_minv_V23,      "m23", &
                       & "invariant mass of di-lepton system")

      case ("VFHTO2E2MU", "VFHTO2E2MUJ")
        ! H-boson = l1 + l2 +l3 +l4
        call set_active(id_pt_V4l,        "pth", &
                       & "transverse momentum of H")

      case ("VFHTO4E", "VFHTO4EJ")
        ! H-boson = l1 + l2 +l3 +l4
        call set_active(id_pt_V4l,        "pth", &
                       & "transverse momentum of H")

      case ("VFHTO2L2N", "VFHTO2L2NJ")
        ! H-boson = l1 + l2 +l3 +l4
        call set_active(id_pt_V4l,        "pth", &
                       & "transverse momentum of H")

      case("GJ", "G_EW", "GJJ", "GJJJ")
         call set_active(id_nphotons,  "nphotons", &
                       & "number of (isolated) photon")
         call set_active(id_pt_gam1,  "pt_gam", &
                       & "pt of photon")
         call set_active(id_y_gam1,  "y_gam", &
                       & "rapidity of photon")
         call set_active(id_abs_y_gam1,  "abs_y_gam", &
                       & "|y_gam|")
         call set_active(id_sqrt_pt_gam1,  "sqrt_pt_gam", &
                       & "square root of pt_gam")
         call set_active(id_deltaphi_gam1j1,  "dphi_gam_j1", &
                       & "azimuthal angular separation between photon and leading jet")
         call set_active(id_minv_gam1j1,  "m_gam_j1", &
                       & "invariant mass of the photon and leading jet system")
         call set_active(id_costhstar_gam1j1,  "costhetastar_gam_j1", &
                       & "costhetastar between the photon and leading jet")
         call set_active(id_abs_costhstar_gam1j1,  "abs_costhetastar_gam_j1", &
                       & "|costhetastar_gam_j1|")
         call set_active(id_yPlus_gam1j1,  "y_gam_plus_y_j1", &
                       & "sum of y_gam and y_j1")
         call set_active(id_abs_yPlus_gam1j1,  "abs_y_gam_plus_y_j1", &
                       & "|y_gam_plus_y_j1|")
         call set_active(id_yMinus_gam1j1,  "y_gam_minus_y_j1", &
                       & "difference of y_gam and y_j1")
         call set_active(id_abs_yMinus_gam1j1,  "abs_y_gam_minus_y_j1", &
                       & "|y_gam_minus_y_j1|")
         call set_active(id_min_dR_gamj,  "min_dr_gamj", &
                       & "min(DetaR(photon,jet))")
         call set_active(id_min_dR_exp_gam1j1,  "min_dr_exp_gam1j1", &
                       & "min(DetaR_exp(photon,jet))")
         call set_active(id_imbalance_pt_gam1j1,  "imbalance_pt_gam1j1", &
                       & "pt photon / pt jet")

      case("GG", "GGJ", "GGJFC", "GGJJ", "GG_EW")
         call set_active(id_nphotons,  "nphotons", &
                       & "number of (isolated) photon")
        call set_active(id_pt_gam1,       "ptg1", &
                       & "transverse momentum of leading photon")
        call set_active(id_y_gam1,        "yg1", &
                       & "(pseudo-)rapidity of leading photon")
        call set_active(id_abs_y_gam1,    "abs_yg1", &
                       & "|yg1|")
        call set_active(id_pt_gam2,       "ptg2", &
                       & "transverse momentum of sub-leading photon")
        call set_active(id_y_gam2,        "yg2", &
                       & "(pseudo-)rapidity of sub-leading photon")
        call set_active(id_abs_y_gam2,    "abs_yg2", &
                       & "|yg2|")
        call set_active(id_min_dR_gamj, "min_dr_gj", &
                       & "minimum of Delta R (jets, photons)")
        call set_active(id_deltaphi_gam12,     "dphi_g1g2", &
                       & "Azimuthal angle difference of di-photon")
        call set_active(id_pi_deltaphi_gam12,     "pi_dphi_g1g2", &
                       & "pi - dphi_g1g2")
        call set_active(id_deltay_gam12,     "dy_g1g2", &
                       & "(pseudo-)rapidity difference of di-photon")
        call set_active(id_abs_deltay_gam12,     "abs_dy_g1g2", &
                       & "|dy_g1g2|")
        call set_active(id_deltaR_gam12, "dr_g1g2", &
                       & "Delta R (g1, g2)")
        call set_active(id_costhst_gam12,      "costar_gg", &
                       & "photon decay angles in the lab frame")
        call set_active(id_abscosthst_gam12,  "abscosthetastareta", &
                       & "ATLAS scattering angle variable, |cos(theta*_eta)| = tanh(|deta_gg|/2)")
        call set_active(id_abscosthstCS_gam12,      "abscostarCS_gg", &
                       & "photon decay angles in the Collins-Soper frame")
        call set_active(id_phi_star_gam12,     "phi_star", &
                       & "\phi^*_\eta [arXiv:1009.1580]")
        call set_active(id_ptt_gam12,     "ptt_g1g2", &
                       & "pTt of di-photon: component of pTgg transverse to diphoton thrust axis. Normalisation &
                       & is 1/(pt_g1 - pt_g2) which disagrees with the standard definition of the thrust axis &
                       & and is potentially problematic.")
        call set_active(id_absptt_gam12,    "pTt_g1g2", &
                       & "Standard implementation of pTt (component of pTgg transverse to diphoton thrust axis) &
                       & - beware similarities/differences with ptt_g1g2.  Seemingly called a_T in ATLAS diphoton studies.")
        call set_active(id_absat_gam12,     "at_g1g2", &
                       & "a_T of diphoton: either pTt (component of p_Tgg transverse to diphoton thrust axis), &
                       & if dphi_gg > pi/2, or p_T of diphoton system if dphi_gg <= pi/2 [see arXiv:0807.4956]")
        call set_active(id_minv_gam12,      "Mg1g2", &
                       & "invariant mass of diphoton system")
        call set_active(id_pt_gam12,      "pt_g1g2", &
                       & "pt of diphoton system")
        call set_active(id_ptavg_gam12,       "ptavg_g1g2", &
                       & "(ptg1+ptg2)/2")
        call set_active(id_ptavg_geom_gam12,   "ptavg_geom_g1g2", &
                       & "sqrt(ptg1*ptg2)")
        call set_active(id_y_gam12,      "yg1g2", &
                       & "rapidity diphoton system")
         call set_active(id_abs_y_gam12,      "abs_yg1g2", &
                       & "|yg1g2|")
        call set_active(id_minv_pt_gam12,       "minv_pt_g1g2", &
                       & "sqrt(m(g1g2)^2 + pt(g1g2)^2)/4")
        call set_active(id_abscosthstCS_gam12,      "abs_cos_thetaCS", &
                       & "photon decay angles in the Collins-Soper frame")
        !> gamma + jet specific observables
        call set_active(id_deltaphi_gam1j1,  "dphi_gam_j1", &
                       & "azimuthal angular separation between leading photon and leading jet")
        call set_active(id_abs_costhstar_gam1j1,  "abs_costhetastar_gam_j1", &
                       & "|costhetastar_gam_j1|")
        call set_active(id_minv_gam1j1,  "m_gam_j1", &
                       & "invariant mass of the photon and leading jet system")
        call set_active(id_abs_yPlus_gam1j1,  "abs_y_gam_plus_y_j1", &
                       & "|y_gam_plus_y_j1|")
        call set_active(id_yPlus_gam1j1,  "y_gam_plus_y_j1", &
                       & "sum of y_gam and y_j1")
        call set_active(id_abs_yPlus_gam1j1,  "abs_y_gam_plus_y_j1", &
                       & "|y_gam_plus_y_j1|")
        call set_active(id_yMinus_gam1j1,  "y_gam_minus_y_j1", &
                       & "difference of y_gam and y_j1")
        call set_active(id_abs_yMinus_gam1j1,  "abs_y_gam_minus_y_j1", &
                       & "|y_gam_minus_y_j1|")

      case("GGG")
         call set_active(id_nphotons,  "nphotons", &
                       & "number of (isolated) photon")
        call set_active(id_pt_gam1,       "ptg1", &
                       & "transverse momentum of leading photon")
        call set_active(id_y_gam1,        "yg1", &
                       & "(pseudo-)rapidity of leading photon")
        call set_active(id_abs_y_gam1,    "abs_yg1", &
                       & "|yg1|")
        call set_active(id_pt_gam2,       "ptg2", &
                       & "transverse momentum of sub-leading photon")
        call set_active(id_y_gam2,        "yg2", &
                       & "(pseudo-)rapidity of sub-leading photon")
        call set_active(id_abs_y_gam2,    "abs_yg2", &
                       & "|yg2|")
        call set_active(id_pt_gam3,       "ptg3", &
                       & "transverse momentum of sub-sub-leading photon")
        call set_active(id_y_gam3,        "yg3", &
                       & "(pseudo-)rapidity of sub-sub-leading photon")
        call set_active(id_abs_y_gam3,    "abs_yg3", &
                       & "|yg3|")
        call set_active(id_min_dR_gamj, "min_dr_gj", &
                       & "minimum of Delta R (jets, photons)")

      case ("DIS1J","SFDIS")
        ! DIS electron cuts
        call set_active(id_DIS_Q2,        "q2", &
                       & "momentum transfer of the lepton")
        call set_active(id_DIS_sqrtQ2,     "q",  &
                       & "sqrt of q2")
        call set_active(id_DIS_Ee,         "Ee", &
                       & "energy of the final-state electron")
        call set_active(id_DIS_thetae,         "thetae", &
                       & "polar angle to beam line of the final-state electron")
        call set_active(id_DIS_x,         "x", &
                       & "Bjorken x")
        call set_active(id_DIS_y,         "y", &
                       & "fraction of electron energy transferred to proton")
        call set_active(id_y01, "y01", &
                       & "0 to 1 transition rate (JADE) *before* jet cuts")
        call set_active(id_y12, "y12", &
                       & "1 to 2 transition rate (JADE) *before* jet cuts")
        call set_active(id_y23, "y23", &
                       & "2 to 3 transition rate (JADE) *before* jet cuts")
        call set_active(id_y34, "y34", &
                       & "3 to 4 transition rate (JADE) *before* jet cuts")
        call set_active(id_DIS_resrho, "resrho", &
                       & "resummed jet mass (rho)")
        call set_active(id_DIS_thetae,         "thetae", &
                       & "polar angle to beam line of the final-state electron")

        call set_active(id_DIS_ptl, "ptl", &
                       & "transverse momentum of outgoing neutrino")
        ! DIJET [FOR USE WITH NJET SELECTORS]
        call set_active(id_etavg_j12, "etavg_12", &
                       & "(etj1+etj2)/2")
        call set_active(id_et2_j12, "et2_12", &
                       & "(etj1+etj2)/2")
        call set_active(id_avgeta_j12, "avgeta_j12", &
                       & "(etaj1+etaj2)/2")
        call set_active(id_minv_j12,    "m12", &
                       &"dijet invariant mass")

      case("DISWM1J","DISWP1J","SFDISWM","SFDISWP")
        ! DIS electron cuts
        call set_active(id_DIS_Q2,        "q2", &
                       & "momentum transfer of the lepton")
        call set_active(id_DIS_sqrtQ2,     "q",  &
                       & "sqrt of q2")
        call set_active(id_DIS_Ee,         "Ee", &
                       & "energy of the final-state electron")
        call set_active(id_DIS_thetae,         "thetae", &
                       & "polar angle to beam line of the final-state electron")

        call set_active(id_DIS_x,         "x", &
                       & "Bjorken x")
        call set_active(id_DIS_y,         "y", &
                       & "fraction of electron energy transferred to proton")
        call set_active(id_y01, "y01", &
                       & "0 to 1 transition rate (JADE) *before* jet cuts")
        call set_active(id_y12, "y12", &
                       & "1 to 2 transition rate (JADE) *before* jet cuts")
        call set_active(id_y23, "y23", &
                       & "2 to 3 transition rate (JADE) *before* jet cuts")
        call set_active(id_y34, "y34", &
                       & "3 to 4 transition rate (JADE) *before* jet cuts")
        call set_active(id_DIS_ptl, "ptl", &
                       & "transverse momentum of outgoing neutrino")
        ! DIJET [FOR USE WITH NJET SELECTORS]
        call set_active(id_etavg_j12, "etavg_12", &
                       & "(etj1+etj2)/2")
        call set_active(id_et2_j12, "et2_12", &
                       & "(etj1+etj2)/2")
        call set_active(id_avgeta_j12, "avgeta_j12", &
                       & "(etaj1+etaj2)/2")
        call set_active(id_minv_j12,    "m12", &
                       &"dijet invariant mass")

      case ("DISG")
        call set_active(id_DISG_y,        "y_DISG", &
                       & "electron energy fraction carried by photon")
        call set_active(id_DISG_xgamma,        "xgamma_DISG", &
                       & "xgamma")
        call set_active(id_DISG_xproton,      "xproton_DISG", &
                       & "xproton")
        call set_active(id_DISG_cos,        "cos_DISG", &
                       & "cos")

      case ("DIS")
        ! DIS electron cuts
        call set_active(id_DIS_thetae,         "thetae", &
                       & "polar angle to beam line of the final-state electron")
        call set_active(id_DIS_dscl,        "dscl", &
                       & "sqrt((Q2+ptavg_j12**2)/2)")
        call set_active(id_DIS_dscl3j,        "dscl3j", &
                       & "sqrt((Q2+ptavg_j123**2)/2)")
        call set_active(id_DIS_dsclj1,        "dsclj1", &
                       & "sqrt((Q2+pt_jet1**2)/2)")
        call set_active(id_DIS_dsclj2,        "dsclj2", &
                       & "sqrt((Q2+pt_jet2**2)/2)")
        call set_active(id_DIS_dsclj3,        "dsclj3", &
                       & "sqrt((Q2+pt_jet3**2)/2)")
        call set_active(id_DIS_dsclj4,        "dsclj4", &
                       & "sqrt((Q2+pt_jet4**2)/2)")
        call set_active(id_DIS_dsclj1l,        "dsclj1l", &
                       & "sqrt((Q2+pt_jet1_lab**2)/2)")
        call set_active(id_DIS_dsclj2l,        "dsclj2l", &
                       & "sqrt((Q2+pt_jet2_lab**2)/2)")
        call set_active(id_DIS_dsclj3l,        "dsclj3l", &
                       & "sqrt((Q2+pt_jet3_lab**2)/2)")
        call set_active(id_DIS_dsclj4l,        "dsclj4l", &
                       & "sqrt((Q2+pt_jet4_lab**2)/2)")
        call set_active(id_DIS_dsclZEUS,        "dsclZEUS", &
                       & "sqrt(Q2+etavg_j12**2)")
        call set_active(id_DIS_dsclZEUS2,        "dsclZEUS2", &
                       & "sqrt(Q2+etavg_jall**2)")
        call set_active(id_DIS_Q2,        "q2", &
                       & "momentum transfer of the lepton")
        call set_active(id_DIS_W2,        "W2", &
                       & "(photon-proton energy)^2")
        call set_active(id_DIS_W,        "W", &
                       & "photon-proton energy")
        call set_active(id_DIS_nu,        "disnu", &
                       & "energy of photon in proton restframe")
        call set_active(id_DIS_visbyW,    "visbyW", &
                       & "E_visible/W")
        call set_active(id_DIS_cosgammah,        "cosgammah", &
                       & "cos(angle) of scattered quark ")
        call set_active(id_DIS_sqrtQ2,     "q",  &
                       & "sqrt of q2")
        call set_active(id_DIS_Ee,         "Ee", &
                       & "energy of the final-state electron")
        call set_active(id_DIS_x,         "x", &
                       & "Bjorken x")
        call set_active(id_DIS_y,         "y", &
                       & "fraction of electron energy transferred to proton")
        call set_active(id_DIS_xi2,         "xi2", &
                       & "xbj*(1d0+m12**2/q2)")
        call set_active(id_DIS_Thrust,         "dis_thrust", &
                       & "Thrust in DIS w.r.t. boson axis (tau=1-T)")
        call set_active(id_DIS_Thrust_c,         "dis_thrust_c", &
                       & "Thrust tau w.r.t. thrust axis in DIS")
        call set_active(id_DIS_JB,         "dis_JB", &
                       & "Jet Broadening w.r.t. boson axis in DIS")
        call set_active(id_DIS_JB_c,         "dis_JB_c", &
                       & "Jet Broadening w.r.t. thrust axis in DIS")
        call set_active(id_DIS_JM2,         "dis_JM2", &
                       & "Squared Jet Mass in DIS")
        call set_active(id_DIS_C,         "dis_C", &
                       & "C-parameter in DIS")
        call set_active(id_DIS_hera_eta_j1_0,         "eta1_0", &
                       & "HERA eta of leading jet in Breit frame before cuts")
        call set_active(id_DIS_hera_eta_j2_0,         "eta2_0", &
                       & "HERA eta of subleading jet in Breit frame before cuts")
        call set_active(id_DIS_Lgxi2,         "lgxi2", &
                       & "log(xi2)")
        call set_active(id_DIS_etas,         "etas", &
                       & "abs(eta_j1-eta_j2)/2")
        call set_active(id_DIS_xi3,         "xi3", &
                       & "xbj*(1d0+m123**2/q2)")
        call set_active(id_ptavg_j12, "ptavg_12", &
                       & "(ptj1+ptj2)/2")
        call set_active(id_ptavg_j123, "ptavg_123", &
                       & "(ptj1+ptj2+ptj3)/3")
        call set_active(id_ptavg_jall, "ptavg_all", &
                       & "(ptj1+ptj2+...)/njets")
        call set_active(id_etavg_j12, "etavg_12", &
                       & "(etj1+etj2)/2")
        call set_active(id_et2_j12, "et2_12", &
                       & "(etj1+etj2)/2")
        call set_active(id_etavg_j123, "etavg_123", &
                       & "(etj1+etj2+etj3)/3")
        call set_active(id_etavg_jall, "etavg_all", &
                       & "(etj1+etj2+...)/njets")
        call set_active(id_dis_hera_etj1, "hera_etj1", &
                       & "Et of leading jet in hera frame")
        call set_active(id_dis_hera_etj2, "hera_etj2", &
                       & "Et of subleading jet in hera frame")
        call set_active(id_dis_hera_etj3, "hera_etj3", &
                       & "Et of 3rd jet in hera frame")
        call set_active(id_dis_hera_etj4, "hera_etj4", &
                       & "Et of 4th jet in hera frame")
        call set_active(id_dis_hera_et2j1, "hera_et2j1", &
                       & "Et2 of leading jet in hera frame")
        call set_active(id_dis_hera_et2j2, "hera_et2j2", &
                       & "Et2 of subleading jet in hera frame")
        call set_active(id_dis_hera_et2j3, "hera_et2j3", &
                       & "Et2 of 3rd jet in hera frame")
        call set_active(id_dis_hera_et2j4, "hera_et2j4", &
                       & "Et2 of 4th jet in hera frame")
        call set_active(id_dis_hera_etaj1, "hera_etaj1", &
                       & "Eta of leading jet in hera frame")
        call set_active(id_dis_hera_etaj2, "hera_etaj2", &
                       & "Eta of subleading jet in hera frame")
        call set_active(id_dis_hera_etaj3, "hera_etaj3", &
                       & "Eta of 3rd jet in hera frame")
        call set_active(id_dis_hera_etaj4, "hera_etaj4", &
                       & "Eta of 4th jet in hera frame")
        call set_active(id_dis_hera_et2byQ2j1, "hera_et2byQ2j1", &
                       & "Et^2/Q2 of leading jet in hera frame")
        call set_active(id_dis_hera_et2byQ2j2, "hera_et2byQ2j2", &
                       & "Et^2/Q2 of subleading jet in hera frame")
        call set_active(id_dis_hera_et2byQ2j3, "hera_et2byQ2j3", &
                       & "Et^2/Q2 of 3rd jet in hera frame")
        call set_active(id_dis_hera_et2byQ2j4, "hera_et2byQ2j4", &
                       & "Et^2/Q2 of 4th jet in hera frame")
        call set_active(id_DIS_hera_FJ_reweight, "hera_FJ_reweight", &
                       & "Q2+sumET2")
        call set_active(id_dis_hera_deta1, "hera_deta1", &
                       & "etaj1-etaj2 for +2 jets")
        call set_active(id_dis_hera_deta2, "hera_deta2", &
                       & "etafj-etaj1 for +2 jets")
        call set_active(id_DIS_hera_etaavg_j12, "hera_etaavg_12", &
                       & "0.5*(etaj1+etaj2)")
        call set_active(id_DIS_hera_deltaeta_j12, "hera_deltaeta_12", &
                       & "|etaj1-etaj2|")
        call set_active(id_gammap_eta_j1, "gammap_eta1",&
                       & "eta1 in gamma proton frame")
        call set_active(id_gammap_eta_j2, "gammap_eta2",&
                       & "eta2 in gamma proton frame")
        call set_active(id_dis_delta_phis, "delta_phis",&
                       & "phi1-phi2 in proton gamma frame")
        call set_active(id_DIS_hera_xgamma, "xgamma",&
                       & "(E-pZ)_LabJets / (2*Ee*y)")

        call set_active(id_y01, "y01", &
                       & "0 to 1 transition rate (JADE) *before* jet cuts")
        call set_active(id_y12, "y12", &
                       & "1 to 2 transition rate (JADE) *before* jet cuts")
        call set_active(id_y23, "y23", &
                       & "2 to 3 transition rate (JADE) *before* jet cuts")
        call set_active(id_y34, "y34", &
                       & "3 to 4 transition rate (JADE) *before* jet cuts")
        call set_active(id_DIS_ptl, "ptl", &
                       & "transverse momentum of lepton")

      case ("DISWM")
        ! DIS electron cuts
        call set_active(id_DIS_dscl,        "dscl", &
                       & "sqrt((Q2+ptavg_j12**2)/2)")
        call set_active(id_DIS_dscl3j,        "dscl3j", &
                       & "sqrt((Q2+ptavg_j123**2)/2)")
        call set_active(id_DIS_dsclj1,        "dsclj1", &
                       & "sqrt((Q2+pt_jet1**2)/2)")
        call set_active(id_DIS_dsclj2,        "dsclj2", &
                       & "sqrt((Q2+pt_jet2**2)/2)")
        call set_active(id_DIS_dsclj3,        "dsclj3", &
                       & "sqrt((Q2+pt_jet3**2)/2)")
        call set_active(id_DIS_dsclj4,        "dsclj4", &
                       & "sqrt((Q2+pt_jet4**2)/2)")
        call set_active(id_DIS_dsclZEUS,        "dsclZEUS", &
                       & "sqrt(Q2+etavg_j12**2)")
        call set_active(id_DIS_dsclZEUS2,        "dsclZEUS2", &
                       & "sqrt(Q2+etavg_jall**2)")
        call set_active(id_DIS_Q2,        "q2", &
                       & "momentum transfer of the lepton")
        call set_active(id_DIS_W2,        "W2", &
                       & "(photon-proton energy)^2")
        call set_active(id_DIS_W,        "W", &
                       & "photon-proton energy")
        call set_active(id_DIS_nu,        "disnu", &
                       & "energy of photon in proton restframe")
        call set_active(id_DIS_visbyW,    "visbyW", &
                       & "E_visible/W")
        call set_active(id_DIS_cosgammah,        "cosgammah", &
                       & "cos(angle) of scattered quark ")
        call set_active(id_DIS_sqrtQ2,     "q",  &
                       & "sqrt of q2")
        call set_active(id_DIS_Ee,         "Ee", &
                       & "energy of the final-state electron")
        call set_active(id_DIS_x,         "x", &
                       & "Bjorken x")
        call set_active(id_DIS_y,         "y", &
                       & "fraction of electron energy transferred to proton")
        call set_active(id_DIS_xi2,         "xi2", &
                       & "xbj*(1d0+m12**2/q2)")
        call set_active(id_DIS_Thrust,         "dis_thrust", &
                       & "Thrust in DIS w.r.t. boson axis (tau=1-T)")
        call set_active(id_DIS_Thrust_c,         "dis_thrust_c", &
                       & "Thrust tau w.r.t. thrust axis in DIS")
        call set_active(id_DIS_JB,         "dis_JB", &
                       & "Jet Broadening w.r.t. boson axis in DIS")
        call set_active(id_DIS_JB_c,         "dis_JB_c", &
                       & "Jet Broadening w.r.t. thrust axis in DIS")
        call set_active(id_DIS_JM2,         "dis_JM2", &
                       & "Squared Jet Mass in DIS")
        call set_active(id_DIS_C,         "dis_C", &
                       & "C-parameter in DIS")
        call set_active(id_DIS_hera_eta_j1_0,         "eta1_0", &
                       & "HERA eta of leading jet in Breit frame before cuts")
        call set_active(id_DIS_hera_eta_j2_0,         "eta2_0", &
                       & "HERA eta of subleading jet in Breit frame before cuts")
        call set_active(id_DIS_Lgxi2,         "lgxi2", &
                       & "log(xi2)")
        call set_active(id_DIS_etas,         "etas", &
                       & "abs(eta_j1-eta_j2)/2")
        call set_active(id_DIS_xi3,         "xi3", &
                       & "xi3")
        call set_active(id_ptavg_j12, "ptavg_12", &
                       & "(ptj1+ptj2)/2")
        call set_active(id_ptavg_j123, "ptavg_123", &
                       & "(ptj1+ptj2+ptj3)/3")
        call set_active(id_ptavg_jall, "ptavg_all", &
                       & "(ptj1+ptj2+...)/njets")
        call set_active(id_etavg_j12, "etavg_12", &
                       & "(etj1+etj2)/2")
        call set_active(id_et2_j12, "et2_12", &
                       & "(etj1+etj2)/2")
        call set_active(id_etavg_j123, "etavg_123", &
                       & "(etj1+etj2+etj3)/3")
        call set_active(id_etavg_jall, "etavg_all", &
                       & "(etj1+etj2+...)/njets")
        call set_active(id_dis_hera_etj1, "hera_etj1", &
                       & "Et of leading jet in hera frame")
        call set_active(id_dis_hera_etj2, "hera_etj2", &
                       & "Et of subleading jet in hera frame")
        call set_active(id_dis_hera_etj3, "hera_etj3", &
                       & "Et of 3rd jet in hera frame")
        call set_active(id_dis_hera_etj4, "hera_etj4", &
                       & "Et of 4th jet in hera frame")
        call set_active(id_dis_hera_et2j1, "hera_et2j1", &
                       & "Et2 of leading jet in hera frame")
        call set_active(id_dis_hera_et2j2, "hera_et2j2", &
                       & "Et2 of subleading jet in hera frame")
        call set_active(id_dis_hera_et2j3, "hera_et2j3", &
                       & "Et2 of 3rd jet in hera frame")
        call set_active(id_dis_hera_et2j4, "hera_et2j4", &
                       & "Et2 of 4th jet in hera frame")
        call set_active(id_dis_hera_etaj1, "hera_etaj1", &
                       & "Eta of leading jet in hera frame")
        call set_active(id_dis_hera_etaj2, "hera_etaj2", &
                       & "Eta of subleading jet in hera frame")
        call set_active(id_dis_hera_etaj3, "hera_etaj3", &
                       & "Eta of 3rd jet in hera frame")
        call set_active(id_dis_hera_etaj4, "hera_etaj4", &
                       & "Eta of 4th jet in hera frame")
        call set_active(id_dis_hera_et2byQ2j1, "hera_et2byQ2j1", &
                       & "Et^2/Q2 of leading jet in hera frame")
        call set_active(id_dis_hera_et2byQ2j2, "hera_et2byQ2j2", &
                       & "Et^2/Q2 of subleading jet in hera frame")
        call set_active(id_dis_hera_et2byQ2j3, "hera_et2byQ2j3", &
                       & "Et^2/Q2 of 3rd jet in hera frame")
        call set_active(id_dis_hera_et2byQ2j4, "hera_et2byQ2j4", &
                       & "Et^2/Q2 of 4th jet in hera frame")
        call set_active(id_DIS_hera_FJ_reweight, "hera_FJ_reweight", &
                       & "Q2+sumET2")
        call set_active(id_dis_hera_deta1, "hera_deta1", &
                       & "etaj1-etaj2 for +2 jets")
        call set_active(id_dis_hera_deta2, "hera_deta2", &
                       & "etafj-etaj1 for +2 jets")
        call set_active(id_DIS_hera_etaavg_j12, "hera_etaavg_12", &
                       & "0.5*(etaj1+etaj2)")
        call set_active(id_DIS_hera_deltaeta_j12, "hera_deltaeta_12", &
                       & "|etaj1-etaj2|")
        call set_active(id_gammap_eta_j1, "gammap_eta1",&
                       & "eta1 in gamma proton frame")
        call set_active(id_gammap_eta_j2, "gammap_eta2",&
                       & "eta2 in gamma proton frame")
        call set_active(id_dis_delta_phis, "delta_phis",&
                       & "phi1-phi2 in proton gamma frame")
        call set_active(id_DIS_hera_xgamma, "xgamma",&
                       & "(E-pZ)_LabJets / (2*Ee*y)")
        call set_active(id_y01, "y01", &
                       & "0 to 1 transition rate (JADE)")
        call set_active(id_y12, "y12", &
                       & "1 to 2 transition rate (JADE)")
        call set_active(id_y23, "y23", &
                       & "2 to 3 transition rate (JADE)")
        call set_active(id_y34, "y34", &
                       & "3 to 4 transition rate (JADE)")
        call set_active(id_DIS_ptl, "ptl", &
                       & "transverse momentum of outgoing neutrino")

      case ("DISWP")
        ! DIS electron cuts
        call set_active(id_DIS_dscl,        "dscl", &
                       & "sqrt((Q2+ptavg_j12**2)/2)")
        call set_active(id_DIS_dscl3j,        "dscl3j", &
                       & "sqrt((Q2+ptavg_j123**2)/2)")
        call set_active(id_DIS_dsclj1,        "dsclj1", &
                       & "sqrt((Q2+pt_jet1**2)/2)")
        call set_active(id_DIS_dsclj2,        "dsclj2", &
                       & "sqrt((Q2+pt_jet2**2)/2)")
        call set_active(id_DIS_dsclj3,        "dsclj3", &
                       & "sqrt((Q2+pt_jet3**2)/2)")
        call set_active(id_DIS_dsclj4,        "dsclj4", &
                       & "sqrt((Q2+pt_jet4**2)/2)")
        call set_active(id_DIS_dsclZEUS,        "dsclZEUS", &
                       & "sqrt(Q2+etavg_j12**2)")
        call set_active(id_DIS_dsclZEUS2,        "dsclZEUS2", &
                       & "sqrt(Q2+etavg_jall**2)")
        call set_active(id_DIS_Q2,        "q2", &
                       & "momentum transfer of the lepton")
        call set_active(id_DIS_W2,        "W2", &
                       & "(photon-proton energy)^2")
        call set_active(id_DIS_W,        "W", &
                       & "photon-proton energy")
        call set_active(id_DIS_nu,        "disnu", &
                       & "energy of photon in proton restframe")
        call set_active(id_DIS_visbyW,    "visbyW", &
                       & "E_visible/W")
        call set_active(id_DIS_cosgammah,        "cosgammah", &
                       & "cos(angle) of scattered quark ")
        call set_active(id_DIS_sqrtQ2,     "q",  &
                       & "sqrt of q2")
        call set_active(id_DIS_Ee,         "Ee", &
                       & "energy of the final-state electron")
        call set_active(id_DIS_x,         "x", &
                       & "Bjorken x")
        call set_active(id_DIS_y,         "y", &
                       & "fraction of electron energy transferred to proton")
        call set_active(id_DIS_xi2,         "xi2", &
                       & "xbj*(1d0+m12**2/q2)")
        call set_active(id_DIS_Thrust,         "dis_thrust", &
                       & "Thrust in DIS w.r.t. boson axis (tau=1-T)")
        call set_active(id_DIS_Thrust_c,         "dis_thrust_c", &
                       & "Thrust tau w.r.t. thrust axis in DIS")
        call set_active(id_DIS_JB,         "dis_JB", &
                       & "Jet Broadening w.r.t. boson axis in DIS")
        call set_active(id_DIS_JB_c,         "dis_JB_c", &
                       & "Jet Broadening w.r.t. thrust axis in DIS")
        call set_active(id_DIS_JM2,         "dis_JM2", &
                       & "Squared Jet Mass in DIS")
        call set_active(id_DIS_C,         "dis_C", &
                       & "C-parameter in DIS")
        call set_active(id_DIS_hera_eta_j1_0,         "eta1_0", &
                       & "HERA eta of leading jet in Breit frame before cuts")
        call set_active(id_DIS_hera_eta_j2_0,         "eta2_0", &
                       & "HERA eta of subleading jet in Breit frame before cuts")
        call set_active(id_DIS_Lgxi2,         "lgxi2", &
                       & "log(xi2)")
        call set_active(id_DIS_etas,         "etas", &
                       & "abs(eta_j1-eta_j2)/2")
        call set_active(id_DIS_xi3,         "xi3", &
                       & "abs(eta_j1-eta_j2)/2")
        call set_active(id_ptavg_j12, "ptavg_12", &
                       & "(ptj1+ptj2)/2")
        call set_active(id_ptavg_j123, "ptavg_123", &
                       & "(ptj1+ptj2+ptj3)/3")
        call set_active(id_ptavg_jall, "ptavg_all", &
                       & "(ptj1+ptj2+...)/njets")
        call set_active(id_etavg_j12, "etavg_12", &
                       & "(etj1+etj2)/2")
        call set_active(id_et2_j12, "et2_12", &
                       & "(etj1+etj2)/2")
        call set_active(id_etavg_j123, "etavg_123", &
                       & "(etj1+etj2+etj3)/3")
        call set_active(id_etavg_jall, "etavg_all", &
                       & "(etj1+etj2+...)/njets")
        call set_active(id_dis_hera_etj1, "hera_etj1", &
                       & "Et of leading jet in hera frame")
        call set_active(id_dis_hera_etj2, "hera_etj2", &
                       & "Et of subleading jet in hera frame")
        call set_active(id_dis_hera_etj3, "hera_etj3", &
                       & "Et of 3rd jet in hera frame")
        call set_active(id_dis_hera_etj4, "hera_etj4", &
                       & "Et of 4th jet in hera frame")
        call set_active(id_dis_hera_et2j1, "hera_et2j1", &
                       & "Et2 of leading jet in hera frame")
        call set_active(id_dis_hera_et2j2, "hera_et2j2", &
                       & "Et2 of subleading jet in hera frame")
        call set_active(id_dis_hera_et2j3, "hera_et2j3", &
                       & "Et2 of 3rd jet in hera frame")
        call set_active(id_dis_hera_et2j4, "hera_et2j4", &
                       & "Et2 of 4th jet in hera frame")
        call set_active(id_dis_hera_etaj1, "hera_etaj1", &
                       & "Eta of leading jet in hera frame")
        call set_active(id_dis_hera_etaj2, "hera_etaj2", &
                       & "Eta of subleading jet in hera frame")
        call set_active(id_dis_hera_etaj3, "hera_etaj3", &
                       & "Eta of 3rd jet in hera frame")
        call set_active(id_dis_hera_etaj4, "hera_etaj4", &
                       & "Eta of 4th jet in hera frame")
        call set_active(id_dis_hera_et2byQ2j1, "hera_et2byQ2j1", &
                       & "Et^2/Q2 of leading jet in hera frame")
        call set_active(id_dis_hera_et2byQ2j2, "hera_et2byQ2j2", &
                       & "Et^2/Q2 of subleading jet in hera frame")
        call set_active(id_dis_hera_et2byQ2j3, "hera_et2byQ2j3", &
                       & "Et^2/Q2 of 3rd jet in hera frame")
        call set_active(id_dis_hera_et2byQ2j4, "hera_et2byQ2j4", &
                       & "Et^2/Q2 of 4th jet in hera frame")
        call set_active(id_DIS_hera_FJ_reweight, "hera_FJ_reweight", &
                       & "Q2+sumET2")
        call set_active(id_dis_hera_deta1, "hera_deta1", &
                       & "etaj1-etaj2 for +2 jets")
        call set_active(id_dis_hera_deta2, "hera_deta2", &
                       & "etafj-etaj1 for +2 jets")
        call set_active(id_DIS_hera_etaavg_j12, "hera_etaavg_12", &
                       & "0.5*(etaj1+etaj2)")
        call set_active(id_DIS_hera_deltaeta_j12, "hera_deltaeta_12", &
                       & "|etaj1-etaj2|")
        call set_active(id_gammap_eta_j1, "gammap_eta1",&
                       & "eta1 in gamma proton frame")
        call set_active(id_gammap_eta_j2, "gammap_eta2",&
                       & "eta2 in gamma proton frame")
        call set_active(id_dis_delta_phis, "delta_phis",&
                       & "phi1-phi2 in proton gamma frame")
        call set_active(id_DIS_hera_xgamma, "xgamma",&
                       & "(E-pZ)_LabJets / (2*Ee*y)")
        call set_active(id_y01, "y01", &
                       & "0 to 1 transition rate (JADE)")
        call set_active(id_y12, "y12", &
                       & "1 to 2 transition rate (JADE)")
        call set_active(id_y23, "y23", &
                       & "2 to 3 transition rate (JADE)")
        call set_active(id_y34, "y34", &
                       & "3 to 4 transition rate (JADE)")
        call set_active(id_DIS_ptl, "ptl", &
                       & "transverse momentum of outgoing neutrino")

        !> ep em observables
     case ("EPEM")
        call set_active(id_epem_C, "C", &
             & "C parameter")
        call set_active(id_epem_D, "D", &
             & "D parameter")
        call set_active(id_epem_WJB, "WJB", &
             & "Wide jet broadening")
        call set_active(id_epem_TJB, "TJB", &
             & "total jet broadening")
        call set_active(id_epem_T, "T", &
             & "Thrust")
        call set_active(id_epem_1mT, "1mT", &
             & "1-T")
        call set_active(id_epem_cosT, "cosT", &
             & "angle between thrust and z axis")
        call set_active(id_epem_angP, "angP", &
             & "angular projection for thrust")
        call set_active(id_epem_HJM, "HJM", &
             & "Heavy jet mass")
        call set_active(id_epem_SHM, "SHM", &
             & "Sum hemisphere masses")
        call set_active(id_y45 , "y45", &
             & "5 to 4 transition rate")
        call set_active(id_y34, "y34", &
             & "4 to 3 transition rate")
        call set_active(id_y23, "y23", &
             & "2 to 3 transition rate")
        call set_active(id_epem_costh_ej1, "cost_ej1", &
             & "costh between leading jet and electron direction")
        call set_active(id_epem_costh_en3j, "costh_en3j", &
             & "costh bewteen 3 jet plane and electron direction")
        call set_active(id_epem_chi, "orchi", &
             & "angle between 3 jet and e^- - leading jet plane")

      case ("1JET", "2JET", "1JETFC", "2JETFC", "3JET", "4JET", "5JET")
        !> multi jet observables
        call set_active(id_ptavg_j12, "ptavg_j12", &
                       & "(ptj1+ptj2)/2")
        call set_active(id_ptavg_jall, "ptavg_all", &
                       & "(ptj1+ptj2+...)/njets")
        call set_active(id_ptavg_geom_j12, "ptavg_geom_j12", &
                       & "sqrt(ptj1*ptj2)")
        call set_active(id_ptavg_geom_jall, "ptavg_geom_all", &
                       & "(ptj1*ptj2*...)^{1/njets}")
        !> "perfect" jet observables
        call set_active(id_pt_j1_nocut,    "ptj1_nocut", &
                       & "ptj1 with no jet cuts")
        call set_active(id_pt_j2_nocut,    "ptj2_nocut", &
                       & "ptj2 with no jet cuts")
        call set_active(id_ht_jall_nocut,    "ht_jets_nocut", &
                       & "ht_jets with no jet cuts")
        call set_active(id_ptavg_j12_nocut,    "ptavg_j12_nocut", &
                       & "(ptj1+ptj2)/2 with no jet cuts")
        call set_active(id_ptavg_jall_nocut,    "ptavg_jall_nocut", &
                       & "(ptj1+ptj2+...)/njets with no jet cuts")
        call set_active(id_ptavg_geom_j12_nocut,    "ptavg_geom_j12_nocut", &
                       & "sqrt(ptj1*ptj2) with no jet cuts")
        call set_active(id_ptavg_geom_jall_nocut,    "ptavg_geom_jall_nocut", &
                       & "(ptj1*ptj2*...)^{1/njets} with no jet cuts")
        !> R=1 jet observables (are "perfect")
        call set_active(id_pt_j1_R1,    "ptj1_R1", &
                       & "ptj1 using Rcone=1")
        call set_active(id_pt_j2_R1,    "ptj2_R1", &
                       & "ptj2 using Rcone=1")
        call set_active(id_ht_jall_R1,    "ht_jets_R1", &
                       & "ht_jets using Rcone=1")
        call set_active(id_ptavg_j12_R1,    "ptavg_j12_R1", &
                       & "(ptj1+ptj2)/2 using Rcone=1")
        call set_active(id_ptavg_jall_R1,    "ptavg_jall_R1", &
                       & "(ptj1+ptj2+...)/njets using Rcone=1")
        call set_active(id_ptavg_geom_j12_R1,    "ptavg_geom_j12_R1", &
                       & "sqrt(ptj1*ptj2) using Rcone=1")
        call set_active(id_ptavg_geom_jall_R1,    "ptavg_geom_jall_R1", &
                       & "(ptj1*ptj2*...)^{1/njets} using Rcone=1")
        call set_active(id_yb_part, "yb_part", &
                       & "technical parton-level observable")
        call set_active(id_ys_part, "ys_part", &
                       & "technical parton-level observable")

        call set_active(id_TEEC_phi, "TEEC_phi", &
                       & "transverse energy-energy correlation: phi")
        call set_active(id_TEEC_tau, "TEEC_tau", &
                       & "transverse energy-energy correlation: tau")
        call set_active(id_TEEC_cos_phi, "TEEC_cos_phi", &
                       & "transverse energy-energy correlation: cos(phi)")
        call set_active(id_TEEC_rwgt, "TEEC_rwgt", &
                       & "reweighting function for TEEC as regulator")

      case ("ZH","ZHJ","ZHJJ","ZHJJJ")
        ! leptons from the Z -> lp lm decay
        call set_active(id_pt_l1,       "ptlm", &
                       & "transverse momentum of l-")
        call set_active(id_y_l1,        "ylm", &
                       & "(pseudo-)rapidity of l-")
        call set_active(id_abs_y_l1,    "abs_ylm", &
                       & "|ylm|")
        call set_active(id_pt_l2,       "ptlp", &
                       & "transverse momentum of l+")
        call set_active(id_y_l2,        "ylp", &
                       & "(pseudo-)rapidity of l+")
        call set_active(id_abs_y_l2,    "abs_ylp", &
                       & "|ylp|")
          ! Z-boson
        call set_active(id_pt_V,        "ptz", &
                       & "transverse momentum of Z ")
        call set_active(id_y_V,         "yz", &
                       & "rapidity of Z")
        call set_active(id_abs_y_V,     "abs_yz", &
                       & "|yz|")
        call set_active(id_eta_V,       "etaz", &
                       & "pseudo-rapidity of Z")
        call set_active(id_abs_eta_V,   "abs_etaz", &
                       & "|etaz|")
        call set_active(id_minv_V,      "mz", &
                       & "invariant mass of Z")
        call set_active(id_et_V,     "etz", &
                       & "transverse energy: sqrt(mz^2 + ptz^2)")

        ! ZH system
        call set_active(id_pt_VH,        "ptzh", &
                       & "transverse momentum of ZH system")
        call set_active(id_minv_VH,      "mzh", &
                       & "invariant mass of ZH system")

        ! general flavour-tagging
        call set_active(id_flav_njets,     "flav_njets", &
                       & "number of flavour-tagged jets")
        call set_active(id_flav_pt_j1,     "flav_ptj1", &
                       &"transverse momentum of leading flavour-tagged jet")

        ! flavour-tagging related
        call set_active(id_minv_bb,      "mbb", &
                       & "invariant mass of two b-tagged jets closest to the Higgs mass")
        call set_active(id_pt_bb,       "ptbb", &
                       & "transverse momentum of two b-tagged jets whose invariant mass is closest to the Higgs mass")
        call set_active(id_dR_bb,       "dRbb", &
                       & "angular separation of two b-tagged jets whose invariant mass is closest to the Higgs mass")

      case ("WPH","WPHJ","WPHJJ","WPHJJJ")
        ! leptons from the W+ -> l+ nu decay
        call set_active(id_pt_l1,    "ptnu", &
                       & "transverse momentum of nu")
        call set_active(id_y_l1,     "ynu", &
                       & "(pseudo-)rapidity of nu")
        call set_active(id_abs_y_l1, "abs_ynu", &
                       & "|ynu|")
        call set_active(id_pt_l2,    "ptlp", &
                       & "transverse momentum of l+")
        call set_active(id_y_l2,     "ylp", &
                       & "(pseudo-)rapidity of l+")
        call set_active(id_abs_y_l2, "abs_ylp", &
                       & "|ylp|")
        ! W-boson
        call set_active(id_pt_V,      "ptw", &
                       & "transverse momentum of W+")
        call set_active(id_y_V,       "yw", &
                       & "rapidity of W+")
        call set_active(id_abs_y_V,   "abs_yw", &
                       & "|yw+|")
        call set_active(id_eta_V,     "etaw", &
                       & "pseudo-rapidity of W+")
        call set_active(id_abs_eta_V, "abs_etaw", &
                       & "|etaw+|")
        call set_active(id_minv_V,    "mw", &
                       & "invariant mass of W+")
        call set_active(id_et_V,      "etw", &
                       & "transverse energy: sqrt(mw^2 + ptw^2)")

        ! WH system
        call set_active(id_pt_VH,        "ptwh", &
                       & "transverse momentum of WH system")
        call set_active(id_minv_VH,      "mwh", &
                       & "invariant mass of WH system")

        ! general flavour-tagging
        call set_active(id_flav_njets,     "flav_njets", &
                       & "number of flavour-tagged jets")
        call set_active(id_flav_pt_j1,     "flav_ptj1", &
                       &"transverse momentum of leading flavour-tagged jet")

        ! flavour-tagging related
        call set_active(id_minv_bb,      "mbb", &
                       & "invariant mass of two b-tagged jets closest to the Higgs mass")
        call set_active(id_pt_bb,       "ptbb", &
                       & "transverse momentum of two b-tagged jets whose invariant mass is closest to the Higgs mass")
        call set_active(id_dR_bb,       "dRbb", &
                       & "angular separation of two b-tagged jets whose invariant mass is closest to the Higgs mass")

      case ("WMH","WMHJ","WMHJJ","WMHJJJ")
        ! leptons from the W- -> nub lm decay
        call set_active(id_pt_l1,    "ptlm", &
                       & "transverse momentum of l-")
        call set_active(id_y_l1,     "ylm", &
                       & "(pseudo-)rapidity of l-")
        call set_active(id_abs_y_l1, "abs_ylm", &
                       & "|ylm|")
        call set_active(id_pt_l2,    "ptnu", &
                       & "transverse momentum of nub")
        call set_active(id_y_l2,     "ynu", &
                       & "(pseudo-)rapidity of nub")
        call set_active(id_abs_y_l2, "abs_ynu", &
                       & "|ylnub|")
        ! W-boson
        call set_active(id_pt_V,      "ptw", &
                       & "transverse momentum of W-")
        call set_active(id_y_V,       "yw", &
                       & "rapidity of W-")
        call set_active(id_abs_y_V,   "abs_yw", &
                       & "|yw-|")
        call set_active(id_eta_V,     "etaw", &
                       & "pseudo-rapidWty of W-")
        call set_active(id_abs_eta_V, "abs_etaw", &
                       & "|etaw-|")
        call set_active(id_minv_V,    "mw", &
                       & "invariant mass of W-")
        call set_active(id_et_V,      "etw", &
                       & "transverse energy: sqrt(mw^2 + ptw^2)")

        ! WH system
        call set_active(id_pt_VH,        "ptwh", &
                       & "transverse momentum of WH system")
        call set_active(id_minv_VH,      "mwh", &
                       & "invariant mass of WH system")

        ! general flavour-tagging
        call set_active(id_flav_njets,     "flav_njets", &
                       & "number of flavour-tagged jets")
        call set_active(id_flav_pt_j1,     "flav_ptj1", &
                       &"transverse momentum of leading flavour-tagged jet")

        ! flavour-tagging related
        call set_active(id_minv_bb,      "mbb", &
                       & "invariant mass of two b-tagged jets closest to the Higgs mass")
        call set_active(id_pt_bb,       "ptbb", &
                       & "transverse momentum of two b-tagged jets whose invariant mass is closest to the Higgs mass")
        call set_active(id_dR_bb,       "dRbb", &
                       & "angular separation of two b-tagged jets whose invariant mass is closest to the Higgs mass")

      !Observables form epemZH2gg and epemZH2bb
      case ("EPEMZH2BB","EPEMZH2GG","EPEMZHJYDECAY","EPEMZHJDECAY")
        call set_active(id_y12, "y12", &
                       & "1 to 2 transition rate (JADE) *before* jet cuts")
        call set_active(id_y23, "y23", &
                       & "2 to 3 transition rate (JADE) *before* jet cuts")
        call set_active(id_y34, "y34", &
                       & "3 to 4 transition rate (JADE) *before* jet cuts")
        call set_active(id_minv_Z_epemZH,       "minvZ", &
                       & "invariant mass of Z")
        call set_active(id_pt_Z_epemZH,       "ptZ", &
                       & "transverse momentum of Z")
        call set_active(id_y_l1_epemZH,       "ylm", &
                       & "(pseudo-)rapidity of l-")
        call set_active(id_abs_y_l1_epemZH,   "abs_ylm", &
                       & "|ylm|")
        call set_active(id_y_l2_epemZH,       "ylp", &
                       & "(pseudo-)rapidity of l+")
        call set_active(id_abs_y_l2_epemZH,   "abs_ylp", &
                       & "|ylp|")
        call set_active(id_minv_H_recoil_epemZH,   "m_recoil", &
                       & "invariant mass of Higgs boson computed from the recoiling Z decay products")
        call set_active(id_e_j1_epemZH,   "ej1_energy", &
                                      & "energy of the leading jet in energy")
        call set_active(id_e_j2_epemZH,   "ej2_energy", &
                                      & "energy of the subleading jet in energy")
        call set_active(id_y_j1_epemZH,   "yj1_energy", &
                                      & "rapidity of the leading jet in energy")
        call set_active(id_y_j2_epemZH,   "yj2_energy", &
                                      & "rapidity of the subleading jet in energy")
        call set_active(id_minv_j12_epemZH,   "m12_epemZH", &
                                      & "invariant mass of the leading and subleading jets ordered in energy")
        call set_active(id_minv_alljets_epemZH,   "m_alljets_epemZH", &
                                      & "invariant mass of the all the jets in the event")
        call set_active(id_costh_j12_epemZH,   "costh_j12", &
                                      & "angular distance (cos_theta_j12) between the two leading jets")
        call set_active(id_dR_j12_epemZH,   "dR_j12", &
                                      & "dR distance (rapidity-azimuth plane) between the two leading jets")
        call set_active(id_costh_l12_epemZH,   "costh_l12", &
                                      & "angular distance (cos_theta_l12) between the two leptons")
        call set_active(id_min_costh_l1j_epemZH,   "min_costh_lmj", &
                                      & "angular distance (cos_theta_lmj) between the l- and the closest jet")
        call set_active(id_min_costh_l2j_epemZH,   "min_costh_lpj", &
                                      & "angular distance (cos_theta_lpj) between the l+ and the closest jet")
        call set_active(id_E_Higgs_epemZH,   "E_H", &
                                      & "Energy of the reconstructed Higgs")

! for Higgs boson we only need the already registered jet observables

    end select


    ! Spikeplots
    call set_active(id_s13,     "s13", &
                   & "s13 invariant / shat")
    call set_active(id_s14,     "s14", &
                   & "s14 invariant / shat")
    call set_active(id_s15,     "s15", &
                   & "s15 invariant / shat")
    call set_active(id_s16,     "s16", &
                   & "s16 invariant / shat")
    call set_active(id_s17,     "s17", &
                   & "s17 invariant / shat")
    call set_active(id_s18,     "s18", &
                   & "s18 invariant / shat")
    call set_active(id_s23,     "s23", &
                   & "s23 invariant / shat")
    call set_active(id_s24,     "s24", &
                   & "s24 invariant / shat")
    call set_active(id_s25,     "s25", &
                   & "s25 invariant / shat")
    call set_active(id_s26,     "s26", &
                   & "s26 invariant / shat")
    call set_active(id_s27,     "s27", &
                   & "s27 invariant / shat")
    call set_active(id_s28,     "s28", &
                   & "s28 invariant / shat")
    call set_active(id_s34,     "s34", &
                   & "s34 invariant / shat")
    call set_active(id_s35,     "s35", &
                   & "s35 invariant / shat")
    call set_active(id_s36,     "s36", &
                   & "s36 invariant / shat")
    call set_active(id_s37,     "s37", &
                   & "s37 invariant / shat")
    call set_active(id_s38,     "s38", &
                   & "s38 invariant / shat")
    call set_active(id_s45,     "s45", &
                   & "s45 invariant / shat")
    call set_active(id_s46,     "s46", &
                   & "s46 invariant / shat")
    call set_active(id_s47,     "s47", &
                   & "s47 invariant / shat")
    call set_active(id_s48,     "s48", &
                   & "s48 invariant / shat")
    call set_active(id_s56,     "s56", &
                   & "s56 invariant / shat")
    call set_active(id_s57,     "s57", &
                   & "s57 invariant / shat")
    call set_active(id_s58,     "s58", &
                   & "s58 invariant / shat")
    call set_active(id_s67,     "s67", &
                   & "s67 invariant / shat")
    call set_active(id_s68,     "s68", &
                   & "s68 invariant / shat")
    call set_active(id_s78,     "s78", &
                   & "s78 invariant / shat")

    !----------------------
    ! set jet observables !
    !----------------------
    ! number of reconstructed jets
    call set_active(id_njets,       "njets", &
                   &"number of reconstructed jets")
    call set_active(id_npartons,       "npartons", &
                   &"number of final-state partons (for debugging!)")
    ! leading jet
    call set_active(id_pt_j1,       "ptj1", &
                   &"transverse momentum of leading jet")
    call set_active(id_e_j1,       "ej1", &
                   &"energy of leading jet")
    call set_active(id_y_j1,        "yj1", &
                   &"rapidity of leading jet")
    call set_active(id_abs_y_j1,    "abs_yj1", &
                   &"|yj1|")
    call set_active(id_eta_j1,      "etaj1", &
                   &"pseudo-rapidity of leading jet")
    call set_active(id_abs_eta_j1,  "abs_etaj1", &
                   &"|etaj1|")
    ! sub-leading jet
    call set_active(id_pt_j2,       "ptj2", &
                   &"transverse momentum of sub-leading jet")
    call set_active(id_e_j2,       "ej2", &
                   &"energy of sub-leading jet")
    call set_active(id_y_j2,        "yj2", &
                   &"rapidity of sub-leading jet")
    call set_active(id_abs_y_j2,    "abs_yj2", &
                   &"|yj2|")
    call set_active(id_eta_j2,      "etaj2", &
                   &"pseudo-rapidity of sub-leading jet")
    call set_active(id_abs_eta_j2,  "abs_etaj2", &
                   &"|etaj2|")
    ! 3rd jet
    call set_active(id_pt_j3,       "ptj3", &
                   &"transverse momentum of 3rd jet")
    call set_active(id_e_j3,       "ej3", &
                   &"energy of 3rd jet")
    call set_active(id_y_j3,        "yj3", &
                   &"rapidity of sub-leading jet")
    call set_active(id_abs_y_j3,    "abs_yj3", &
                   &"|yj3|")
    call set_active(id_eta_j3,      "etaj3", &
                   &"pseudo-rapidity of 3rd jet")
    call set_active(id_abs_eta_j3,  "abs_etaj3", &
                   &"|etaj3|")
    ! 4th jet
    call set_active(id_pt_j4,       "ptj4", &
                   &"transverse momentum of 4th jet")
    call set_active(id_e_j4,       "ej4", &
                   &"energy of 4th jet")
    call set_active(id_y_j4,        "yj4", &
                   &"rapidity of sub-leading jet")
    call set_active(id_abs_y_j4,    "abs_yj4", &
                   &"|yj4|")
    call set_active(id_eta_j4,      "etaj4", &
                   &"pseudo-rapidity of 4th jet")
    call set_active(id_abs_eta_j4,  "abs_etaj4", &
                   &"|etaj4|")
    call set_active(id_sum_pt_jets, "ptsum_jets", &
                   &"sum of jet pt's")
    ! 5th jet
    call set_active(id_pt_j5,       "ptj5", &
                   &"transverse momentum of 5th jet")
    call set_active(id_e_j5,       "ej5", &
                   &"energy of 5th jet")
    call set_active(id_y_j5,        "yj5", &
                   &"rapidity of sub-leading jet")
    call set_active(id_abs_y_j5,    "abs_yj5", &
                   &"|yj5|")
    call set_active(id_eta_j5,      "etaj5", &
                   &"pseudo-rapidity of 5th jet")
    call set_active(id_abs_eta_j5,  "abs_etaj5", &
                   &"|etaj5|")
    ! dijet invariant mass
    call set_active(id_minv_j12,    "m12", &
                   &"dijet invariant mass")
    call set_active(id_minv_j45,    "m45", &
                   &"dijet invariant mass j4+j5")
    ! more di-jet observables
    call set_active(id_deltapt_j12, "deltapt_j12", &
                   & "|ptj1-ptj2|")
    call set_active(id_pt_j12, "pt_j12", &
                   & "pT of the dijet system")
    call set_active(id_dR_j12, "dR_j12", &
                   & "delta R between leading and subleading jet")
    call set_active(id_deltaeta_j12, "deltaeta_j12", &
                   & "|etaj1-etaj2|")
    call set_active(id_avgeta_j12, "avgeta_j12", &
                   & "(etaj1+etaj2)/2")
    call set_active(id_avgeta_j123, "avgeta_j123", &
                   & "(etaj1+etaj2+etaj3)/3")
    call set_active(id_deltay_j12, "deltay_j12", &
                   & "|yj1-yj2|")
    call set_active(id_deltay_j13, "deltay_j13", &
                   & "|yj1-yj3|")
    call set_active(id_deltay_j23, "deltay_j23", &
                   & "|yj2-yj3|")
    call set_active(id_deltaphi_j12, "deltaphi_j12", &
                   & "azimuthal angle between j1 & j2")
    call set_active(id_chi_j12, "chi", &
                   & "chi = exp(|yj1-yj2|)")
    call set_active(id_ystar_j12, "ystar", &
                   & "ystar = |yj1-yj2|/2")
    call set_active(id_yboost_j12, "yboost", &
                   & "yboost = |yj1+yj2|/2")
    call set_active(id_max_abs_y_j12, "max_abs_y_j12", &
                   & "max(|yj1|,|yj2|)")
    call set_active(id_pt_j1expYstar,   "ptj1EXP_03ystar", &
                   &"ptj1*dexp(0.3*ystar)")

    call set_active(id_deltaeta_jfb, "deltaeta_jfb", &
                   & "|etajf-etajb| (most fwd & bwd jet)")
    call set_active(id_deltay_jfb, "deltay_jfb", &
                   & "|yjf-yjb| (most fwd & bwd jet)")
    call set_active(id_deltaphi_jfb, "deltaphi_jfb", &
                   & "azimuthal angle between jf & jb (most fwd & bwd jet)")

    ! trijet
    call set_active(id_minv_j123,    "m123", &
                   &"trijet invariant mass")
    call set_active(id_ystar_j123, "ystar_j123", &
                   & "ystar = |yj1-yj2|+|yj2-yj3|+|yj1-yj3|")
    call set_active(id_ymax_j123, "ymax_j123", &
                   & "ymax [1412.1633]")
    call set_active(id_abs_ymax_j123, "abs_ymax_j123", &
                   & "|ymax|")
    call set_active(id_deltaphi_j13, "deltaphi_j13", &
                   & "azimuthal angle between j1 & j3")
    call set_active(id_deltaphi_j23, "deltaphi_j23", &
                   & "azimuthal angle between j2 & j3")

    ! HT only summing over coloured final-state particles
    call set_active(id_ht_jets,     "ht_jets", &
                   &"HT of jets")
    call set_active(id_ht_part,     "ht_part", &
                   &"HT of partons")

    ! jettiness observables
    call set_active(id_jettiness_tau0,     "tau0", &
         &"0-jettiness (no dimension)")
    call set_active(id_jettiness_tau1,     "tau1", &
         &"1-jettiness (no dimension)")
    call set_active(id_jettiness_tau2,     "tau2", &
         &"2-jettiness (no dimension)")
    call set_active(id_jettiness_tau3,     "tau3", &
         &"3-jettiness (no dimension)")

    !> PDF momentum fractions
    call set_active(id_x1_pdf,       "x1_pdf", &
                   &"momentum fraction entering PDF (+z direction)")
    call set_active(id_x2_pdf,       "x2_pdf", &
                   &"momentum fraction entering PDF (-z direction)")



    !> set the intrinsic Fortran random number generator
    call random_seed()


    !> @todo set of pseudo-observables like `log(sij)` etc... for debugging

    contains

      subroutine set_active(id,name,desc)
        integer, intent(in) :: id
        character(len=*), intent(in) :: name, desc
        list_obs(id) = Observable_t(.true., .false., name, desc)
      end subroutine set_active

  end subroutine init_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> routine to deallocate global members
  !-----------------------------------------------------------------------------
  subroutine destroy_obs()
    deallocate(mapUsed2All_obs)
  end subroutine destroy_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> mark the observable (id) as used
  !
  !> @param[in] id unique observable identifier
  !-----------------------------------------------------------------------------
  recursive subroutine setUsed_obs(id)
    use Flavour_mod, only : setActive_flav
    integer, intent(in) :: id
    integer :: i, j
    if ( .not.list_obs(id)%qactive ) then
      print*, "setUsed_obs: can't set an inactive observables to a used state: ", id
      stop
    end if

    if (.not.list_obs(id)%qused) then
      list_obs(id)%qused = .true.
      nUsed_obs = nUsed_obs + 1
      select case (id) ! Spike plots
      case(id_s13, id_s14, id_s15, id_s16, id_s17, id_s18, id_s23, id_s24, id_s25, id_s26, id_s27, id_s28, &
           & id_s34, id_s35, id_s36, id_s37, id_s38, id_s45, id_s46, id_s47, id_s48, id_s56, id_s57, id_s58, id_s67, id_s68, id_s78)
         select case (id)
         case (id_s13)
            i = 1 ; j = 3
         case (id_s14)
            i = 1 ; j = 4
         case (id_s15)
            i = 1 ; j = 5
         case (id_s16)
            i = 1 ; j = 6
         case (id_s17)
            i = 1 ; j = 7
         case (id_s18)
            i = 1 ; j = 8
         case (id_s23)
            i = 2 ; j = 3
         case (id_s24)
            i = 2 ; j = 4
         case (id_s25)
            i = 2 ; j = 5
         case (id_s26)
            i = 2 ; j = 6
         case (id_s27)
            i = 2 ; j = 7
         case (id_s28)
            i = 2 ; j = 8
         case (id_s34)
            i = 3 ; j = 4
         case (id_s35)
            i = 3 ; j = 5
         case (id_s36)
            i = 3 ; j = 6
         case (id_s37)
            i = 3 ; j = 7
         case (id_s38)
            i = 3 ; j = 8
         case (id_s45)
            i = 4 ; j = 5
         case (id_s46)
            i = 4 ; j = 6
         case (id_s47)
            i = 4 ; j = 7
         case (id_s48)
            i = 4 ; j = 8
         case (id_s56)
            i = 5 ; j = 6
         case (id_s57)
            i = 5 ; j = 7
         case (id_s58)
            i = 5 ; j = 8
         case (id_s67)
            i = 6 ; j = 7
         case (id_s68)
            i = 6 ; j = 8
         case (id_s78)
            i = 7 ; j = 8
         end select
         call initialiseSpike(i,j)
      end select
    end if
    !> turn on flavour-tagging if flavour-sensitive observable is switched on
    if (needsFlav_obs(id)) call setActive_flav(.true.)
  end subroutine setUsed_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> purge all un-used observables and set up the mapping arrays
  !-----------------------------------------------------------------------------
  subroutine purgeUsed_obs()
    integer :: i,j

    ! character(len=*), parameter :: fmt_act = '(1x,"*",3x,A10,"---",3x,A50,"*")'
    ! print*, "used observables"
    ! do i=1,n_obs
    !   if (.not.list_obs(i)%qused) cycle
    !     write(*,fmt_act) list_obs(i)%name, list_obs(i)%desc
    ! end do

    allocate(mapUsed2All_obs(nUsed_obs))
    mapUsed2All_obs = 0
    mapAll2Used_obs = 0
    j = 0
    do i = 1,n_obs
      if (list_obs(i)%qused) then
        j = j+1
        mapUsed2All_obs(j) = i
        mapAll2Used_obs(i) = j
      end if
    end do
    if ( j.ne.nUsed_obs ) stop "purgeUsed_obs: number mismatch"
  end subroutine purgeUsed_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> inqure if an observable is used in a run
  !
  !> @param[in] id unique observable identifier
  !> @return .true. if used, .false. otherwise
  !-----------------------------------------------------------------------------
  logical function isUsed_obs(id)
    integer, intent(in) :: id
    isUsed_obs = .false.
    if (id <= 0) return
    isUsed_obs = list_obs(id)%qused
  end function isUsed_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> print out a list of active observables
  !-----------------------------------------------------------------------------
  subroutine digestActive_obs()
    integer :: i
    character(len=*), parameter :: fmt_act = '(1x,"*",3x,A20,"---",3x,A60,"*")'
    character(len=*), parameter :: fmt_one = '(1x,"*",3x,A86,"*")'

    write(*,fmt_one) " "
    write(*,fmt_one) "  > jet veto specifiers <  "
    write(*,fmt_one) " "
    do i=1,n_obsj
      if (.not.list_obsj(i)%qactive) cycle
      write(*,fmt_one) list_obsj(i)%name
    end do

    write(*,fmt_one) " "
    write(*,fmt_one) "  > process-specific observables <  "
    write(*,fmt_one) " "
    do i=1,n_obs
      if (.not.list_obs(i)%qactive) cycle
        write(*,fmt_act) list_obs(i)%name, list_obs(i)%desc
    end do

  end subroutine digestActive_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> routine to initialize the (threadprivate) observables cache
  !
  !> @param[in] maxnpartons largest # partons
  !-----------------------------------------------------------------------------
  subroutine initBuffer_obs(maxnpartons)
    integer, intent(in) :: maxnpartons
    allocate(valueUsed_obs(nUsed_obs))
    allocate(validUsed_obs(nUsed_obs))
    npar_current = -1
    !> composite observables may need additional dynamical storage
    if ( list_obs(id_TEEC_phi)%qused .or.  &
       & list_obs(id_TEEC_tau)%qused .or.  &
       & list_obs(id_TEEC_cos_phi)%qused ) then
      ! print*, ">>> allocating TEEC:", (maxnpartons*(maxnpartons-1))/2
      allocate( list_TEEC( (maxnpartons*(maxnpartons-1))/2 ) )
    end if
  end subroutine initBuffer_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> routine to deallocate the (threadprivate) observables cache
  !-----------------------------------------------------------------------------
  subroutine destroyBuffer_obs()
    deallocate(valueUsed_obs)
    deallocate(validUsed_obs)
    if (allocated(list_TEEC)) deallocate(list_TEEC)
  end subroutine destroyBuffer_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> Convert the observable identifier to its corresponding name string
  !
  !> @param[in] id unique observable identifier
  !> @return name string
  !-----------------------------------------------------------------------------
  function getNameFromId_obs(id)
    character(len=max_obs_name_length) :: getNameFromId_obs
    integer, intent(in) :: id
    if (id < 0) then ! negative id's = jet observables in the reconstruction
      if ( -id > n_obsj .or. .not.list_obsj(-id)%qactive)  &
        &  stop "invalid jet observable id"
      getNameFromId_obs = list_obsj(-id)%name
    else
      if (id < 1 .or. id > n_obs) stop "invalid observable id"
      getNameFromId_obs = list_obs(id)%name
    end if
  end function getNameFromId_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> Convert a name string to the observable identifier
  !
  !> @param[in] name string containing the name of an observable
  !> @return observable id (0 if unsuccessful)
  !-----------------------------------------------------------------------------
  function getIdFromName_obs(name)
    use StrHelper_mod, only : to_upper_str
    integer :: getIdFromName_obs
    character(len=*), intent(in) :: name
    integer :: i
    getIdFromName_obs = 0
    do i=1,n_obs
      if (.not.list_obs(i)%qactive) cycle
      if ( trim(to_upper_str(list_obs(i)%name)) == &
         & trim(to_upper_str(name)) ) then
        getIdFromName_obs = i
        return
      endif
    end do
    ! didn't find it in the set of Observables, check jet-observables
    do i=1,n_obsj
      if (.not.list_obsj(i)%qactive) cycle
      if ( trim(to_upper_str(list_obsj(i)%name)) == &
         & trim(to_upper_str(name)) ) then
        getIdFromName_obs = -i ! negative id's for jet observables
        return
      endif
    end do
  end function getIdFromName_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> Evaluate all registered observables (non flavour-sensitive)
  !
  !> @param[in] npar kinematics specified by the number of external particles
  !> @param[in] skipJetAlgo optional flag to skip jet clustering
  !> @param[in] skipCache optional flag to skip reading & writing to the cache
  !-----------------------------------------------------------------------------
  subroutine evalAll_obs(npar, skipJetAlgo, skipCache)
    use KinData_mod
    integer, intent(in) :: npar
    logical, intent(in), optional :: skipJetAlgo, skipCache
    integer :: i
    logical :: skipJ, skipC

    !> save the current npar
    npar_current =  npar

    skipC = .false.  ! default
    if (present(skipCache)) skipC = skipCache

    !> clean up the local cache before calling `eval_obs`
    call clearCache_obs()

    if ( kin(npar)%qcachedObs .and. .not.skipC ) then
      !> we have the observables cached, read in
      call readCacheObs_kin(npar, valueUsed_obs)
      do i=1,nUsed_obs
        validUsed_obs(i) = isValid_obs(mapUsed2All_obs(i) , npar)
      end do

    else
      !> need to actually compute the observables
      skipJ = .false.
      if (present(skipJetAlgo)) skipJ = skipJetAlgo
      if (.not.skipJ) call recombine_jet(npar)

      !> set manual observables here...
      ! call evalAll_manual(npar)

      !> compute all used observables
      do i=1,nUsed_obs
        !> flavour-sensitive observables *cannot* be cached!
        !> default init to invalid state so cannot be cut on
        if (needsFlav_obs(mapUsed2All_obs(i))) then
          validUsed_obs(i) = .false.
          valueUsed_obs(i) = 0d0
          cycle
        end if
        !> validUsed must be set *AFTER* the jet algorithm
        validUsed_obs(i) = isValid_obs(mapUsed2All_obs(i) , npar)
        if ( validUsed_obs(i) ) then
          valueUsed_obs(i) = eval_obs( mapUsed2All_obs(i) , npar)
        else
          valueUsed_obs(i) = 0d0
        end if
      end do
      !> store in the kin cache
      if (.not.skipC) call writeCacheObs_kin(npar, valueUsed_obs)
    end if

  end subroutine evalAll_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> Evaluate flavour-sensitive registered observables
  !
  !> @param[in] npar kinematics specified by the number of external partlicles
  !> @param[in] skipCache optional flag to skip reading & writing to the cache
  !-----------------------------------------------------------------------------
  subroutine evalFlav_obs(npar, skipCache)
    use Flavour_mod, only : writeObs_flav
    integer, intent(in) :: npar
    logical, intent(in), optional :: skipCache
    integer :: i
    logical :: skipC

    skipC = .false.  ! default
    if (present(skipCache)) skipC = skipCache

    !> clean up the local cache before calling `eval_obs`
    call clearCache_obs(onlyFlav=.true.)
    ! print*, "evalFlav_obs: finished clearCache_obs"


    ! print*, "about to fucking seg fault here"
    !> tag jets
    ! print*, "calling recombineFlav_jet"
    ! call recombineFlav_jet(npar)
    ! print*, "passing recombineFlav_jet"

    !> compute all flavour-sensitive observables
    do i=1,nUsed_obs
      if (.not.needsFlav_obs(mapUsed2All_obs(i))) cycle
      !> validUsed must be set *AFTER* the jet algorithm
      validUsed_obs(i) = isValid_obs(mapUsed2All_obs(i) , npar)
      if ( validUsed_obs(i) ) then
        valueUsed_obs(i) = eval_obs( mapUsed2All_obs(i) , npar)
      else
        valueUsed_obs(i) = 0d0
      end if
    end do

    !> store in the flavour buffer
    if (.not.skipC) then
      !print*, "calling writeObs_flav"
      call writeObs_flav(valueUsed_obs, validUsed_obs)
    end if

  end subroutine evalFlav_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> Load observable values & flags from the flavour-buffer
  !-----------------------------------------------------------------------------
  subroutine loadFlav_obs()
    use Flavour_mod, only : readObs_flav

    call readObs_flav(valueUsed_obs, validUsed_obs)

  end subroutine loadFlav_obs


!  !-----------------------------------------------------------------------------
!  !> @brief
!  !> Copy current observables into arrays outside of Observables_mod
!  !
!  !> @param[out] valueUsed array to copy current values for the used observables
!  !> @param[out] validUsed array to copy current status for the used observables
!  !-----------------------------------------------------------------------------
!  subroutine copyAll_obs(valueUsed, validUsed)
!    double precision, intent(out) :: valueUsed(:)
!    logical, intent(out) :: validUsed(:)
!    valueUsed(1:nUsed_obs) = valueUsed_obs(1:nUsed_obs)
!    validUsed(1:nUsed_obs) = validUsed_obs(1:nUsed_obs)
!  end subroutine copyAll_obs
!
!
!  !-----------------------------------------------------------------------------
!  !> @brief
!  !> Overwrite current observables with values from arrays
!  !
!  !> @param[in] valueUsed array to copy current values for the used observables
!  !> @param[in] validUsed array to copy current status for the used observables
!  !-----------------------------------------------------------------------------
!  subroutine overwriteAll_obs(valueUsed, validUsed)
!    double precision, intent(in) :: valueUsed(:)
!    logical, intent(in) :: validUsed(:)
!    valueUsed_obs(1:nUsed_obs) = valueUsed(1:nUsed_obs)
!    validUsed_obs(1:nUsed_obs) = validUsed(1:nUsed_obs)
!  end subroutine overwriteAll_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> Print all registered observables
  !
  !> @param[in] npar kinematics specified by the number of external partlicles
  !> @param[in] skipCache optional flag to skip reading from the cache
  !> @param[in] unit optional logical unit connected for formatted output (file, screen)
  !-----------------------------------------------------------------------------
  subroutine printAll_obs(npar, skipCache, unit)
    use KinData_mod
    integer, intent(in) :: npar
    logical, intent(in), optional :: skipCache
    integer, intent(in), optional :: unit
    double precision, dimension(nUsed_obs) :: valueUsed_npar
    logical,          dimension(nUsed_obs) :: validUsed_npar
    integer :: i, iout
    logical :: skipC
    character(len=*), parameter :: fmt_int     = '(1x,"*",3x,A,T30,I10,T51,"*")'
    character(len=*), parameter :: fmt_dble    = '(1x,"*",3x,A,T30,1e18.12,T51,"*")'
    character(len=*), parameter :: fmt_invalid = '(1x,"*",3x,A,T30,"<invalid>",T51,"*")'

    skipC = .false.  ! default
    if (present(skipCache)) skipC = skipCache

    if (present(unit)) then
      iout = unit
    else
      iout = 6 ! output to screen
    endif

    !> get the cached values or recompute and store in local arrays
    if ( kin(npar)%qcachedObs .and. .not.skipC ) then
      call readCacheObs_kin(npar, valueUsed_npar)
      do i=1,nUsed_obs
        validUsed_npar(i) = isValid_obs(mapUsed2All_obs(i) , npar)
      end do
    else
      write(iout,*) ">>> re-evaluate observables <<<"
      !> clean up the local cache before calling `eval_obs`
      call clearCache_obs()
      !> then re-compute them
      do i=1,nUsed_obs
        !> depending on where the write statement is, the global varibale might not been set yet
        !> will then be printed as invalid!
        if(isGlobal_obs(mapUsed2All_obs(i)).and. .not.isCached_obs(mapUsed2All_obs(i)))  cycle
        validUsed_npar(i) = isValid_obs(mapUsed2All_obs(i) , npar)
        if ( validUsed_npar(i)) then
          valueUsed_npar(i) = eval_obs( mapUsed2All_obs(i) , npar)
        else
          valueUsed_npar(i) = 0d0
        end if
      end do
    endif

    !> pretty printout
    write(iout,'(/,1x,50("*"),T15," printAll_obs(",I1,") ")') npar
    write(iout,fmt_int) "cacheID", kin(npar)%cacheID
    write(iout,fmt_int) "npar_from", kin(npar)%npar_from
    do i=1,nUsed_obs
        if ( validUsed_npar(i) ) then
          if ( isInteger_obs(mapUsed2All_obs(i)) ) then
            write(iout,fmt_int) trim(getNameFromId_obs(mapUsed2All_obs(i))), INT(valueUsed_npar(i))
          else
            write(iout,fmt_dble) trim(getNameFromId_obs(mapUsed2All_obs(i))), valueUsed_npar(i)
          end if
        else
          write(iout,fmt_invalid) trim(getNameFromId_obs(mapUsed2All_obs(i)))
        end if
    end do
    write(iout,'(1x,50("*"))')

  end subroutine printAll_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> Compare observables between currently cached ones and cache in KinData
  !
  !> @param[in] npar kinematics specified by the number of external partlicles
  !> @param[in] threshold optional value for the threshold
  !> @param[in] verbose optional integer flag to control verbosity
  !> @param[out] fail optional flag to check if obs agree within threshold
  !-----------------------------------------------------------------------------
  subroutine compCache_obs(npar, threshold, verbose, fail)
    use KinData_mod
    integer, intent(in) :: npar
    double precision, intent(in), optional :: threshold
    integer, intent(in), optional :: verbose
    logical, intent(out), optional :: fail
    double precision :: thresh
    integer :: vrb
    integer :: i
    double precision :: diff,sum,reldiff, maxreldiff
    double precision, dimension(nUsed_obs) :: valueUsed_npar
    logical,          dimension(nUsed_obs) :: validUsed_npar
    character(len=*), parameter :: fmt_int      = '(1x,"*",3x,A,T30,I10,T95,"*")'
    character(len=*), parameter :: fmt_dble     = '(1x,"*",3x,A,T30,1e18.12,T95,"*")'
    character(len=*), parameter :: fmt_one_dble = '(1e18.12)'
    character(len=*), parameter :: fmt_comp     = '(1x,"*",3x,A,T20,A,T45,A,T70,A,T95,"*")'
    character(len=*), parameter :: fmt_invalid  = '(1x,"*",3x,A,T30,"<invalid>",T95,"*")'
    character(len=30) :: v1, v2, v3


    !> check if cached
    if ( .not. kin(npar)%qcachedObs ) then
      print*, "compCache_obs: no cached observables to compare to:", npar
      return
    end if

    !> threshold
    thresh = 1d-3  ! default value: ~ 3-4 digit agreement
    if (present(threshold)) thresh = threshold

    !> verbosity
    vrb = 1
    if (present(verbose)) vrb = verbose

    !> get the npar-cache values
    call readCacheObs_kin(npar, valueUsed_npar)
    do i=1,nUsed_obs
      validUsed_npar(i) = isValid_obs(mapUsed2All_obs(i) , npar)
    end do

    !> compute maxreldiff
    maxreldiff = 0d0
    do i=1,nUsed_obs
      if ( .not.validUsed_obs(i) .and. .not.validUsed_npar(i) ) cycle
      if ( .not.validUsed_obs(i) .or.  .not.validUsed_npar(i) ) then
        reldiff = thresh
      else
        diff = valueUsed_obs(i) - valueUsed_npar(i)
        sum  = valueUsed_obs(i) + valueUsed_npar(i)
        reldiff = 0d0
        if ( sum .ne. 0d0 ) reldiff = diff / sum
      end if
      if ( abs(reldiff) > maxreldiff ) maxreldiff = abs(reldiff)
    end do

    !> flag compatibility
    if (present(fail)) fail = ( maxreldiff >= thresh )

    !> optional output
    if (vrb > 0) then
      !> pretty printout
      write(*,'(/,1x,94("*"),T35," compCache_obs(",I1,") ")') npar
      write(*,fmt_int) "cacheID", kin(npar)%cacheID
      write(*,fmt_int) "npar_from", kin(npar)%npar_from
      write(*,fmt_dble) "threshold", thresh
      write(*,fmt_dble) "maxreldiff", maxreldiff
      if ( maxreldiff >= thresh ) then
        write(*,fmt_comp) "----------", "Observables", "KinData", "rel. diff"
        do i=1,nUsed_obs
          if ( .not.validUsed_obs(i) .and. .not.validUsed_npar(i) ) cycle
          write(v1,fmt_one_dble) valueUsed_obs(i)
          write(v2,fmt_one_dble) valueUsed_npar(i)
          if ( .not.validUsed_obs(i) .or.  .not.validUsed_npar(i) ) then
            v3 = '<invalid>'
            if ( .not.validUsed_obs(i) )  v1 = '<invalid>'
            if ( .not.validUsed_npar(i) ) v2 = '<invalid>'
          else
            diff = valueUsed_obs(i) - valueUsed_npar(i)
            sum  = valueUsed_obs(i) + valueUsed_npar(i)
            reldiff = 0d0
            if ( sum .ne. 0d0 ) reldiff = diff / sum
            write(v3,fmt_one_dble) reldiff
          end if
          write(*,fmt_comp) trim(getNameFromId_obs(mapUsed2All_obs(i))), &
            & v1, v2, v3
        end do
      end if
    end if

  end subroutine compCache_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> retrieve the value for the observable (id)
  !
  !> @param[in] id unique observable identifier
  !> @param[out] valid flag
  !> @return value of the observable
  !-----------------------------------------------------------------------------
  function getValue_obs(id, valid)
    double precision :: getValue_obs
    integer, intent(in) :: id
    logical, intent(out) :: valid

    if (id < 1) stop "getValue_obs: invalid input"

    if (.not.list_obs(id)%qused) stop "getValue_obs: inactive observable"

    if ( isGlobal_obs(id) ) then
      !> global observables default to true
      !> getManual_obs will error out if value not set
      !> we should *not* retrieve this value from the array
      !> reason is that once isCached is true, it will never
      !> be reset. Since this function can be called before
      !> evalAll_obs which fills the array it has to be treated
      !> separately!
      !> manual observables are determined on a kinematics basis
      !> and should therefore be read in from the array, the "local"
      !> value in the EvalObs_mod is not necessarily the up-to-date
      !> one if we read in from the kinematics cache
      valid        = .true.
      getValue_obs = getManual_obs(id)
    else
      valid        = validUsed_obs(mapAll2Used_obs(id))
      getValue_obs = valueUsed_obs(mapAll2Used_obs(id))
    end if
  end function getValue_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> retrieve the value for the observable (id)
  !
  !> @param[in] id unique observable identifier
  !> @param[out] valid flag
  !> @param[in] isub optional index for composite observables
  !> @param[inout] wgt optional weight for the binning
  !> @return value of the observable
  !-----------------------------------------------------------------------------
  function getValueComposite_obs(id, valid, isub, wgt)
    use Constants_mod, only : pi
    double precision :: getValueComposite_obs
    integer, intent(in) :: id
    logical, intent(out) :: valid
    integer, optional, intent(in) :: isub
    double precision, optional, intent(inout) :: wgt
    integer :: nsub

    if (id < 1) stop "getValueComposite_obs: invalid input"

    if (.not.list_obs(id)%qused) stop "getValueComposite_obs: inactive observable"

    if ( .not. isComposite_obs(id) ) then
      print*, "getValueComposite_obs: not a composite observable", id
      stop
    end if

    !> nothing to do if invalid state
    valid = validUsed_obs(mapAll2Used_obs(id))
    if (.not.valid) return

    !> no isub: return number of sub-entries
    if ( .not. present(isub) ) then
      getValueComposite_obs = valueUsed_obs(mapAll2Used_obs(id))
      return
    end if

    !> from here on: isub passed and "parent" observable valid
    valid = .false.
    nsub  = int(valueUsed_obs(mapAll2Used_obs(id)))
    if (isub < 1 .or. isub > nsub) return

    select case (id)
    case(id_TEEC_phi)
      valid = list_TEEC(isub)%valid
      getValueComposite_obs = list_TEEC(isub)%value
      if ( present(wgt) ) wgt = wgt * list_TEEC(isub)%weight
    case(id_TEEC_tau)
      valid = list_TEEC(isub)%valid
      getValueComposite_obs = sin( (pi - list_TEEC(isub)%value) / 2d0 )**2
      if ( present(wgt) ) wgt = wgt * list_TEEC(isub)%weight
    case(id_TEEC_cos_phi)
      valid = list_TEEC(isub)%valid
      getValueComposite_obs = cos( list_TEEC(isub)%value )
      if ( present(wgt) ) wgt = wgt * list_TEEC(isub)%weight
    case default
      print*, "getValueComposite_obs: cannot deal with composite observable", id
      stop
    end select

  end function getValueComposite_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> retrieve the value for the observable (id)
  !
  !> @param[in] id unique observable identifier
  !> @return value of the observable
  !-----------------------------------------------------------------------------
  function getValid_obs(id)
    logical :: getValid_obs
    integer, intent(in) :: id
    if (id < 1) stop "getValid_obs: invalid input"
    if ( isGlobal_obs(id) ) then
      !> global observables default to true
      !> getManual_obs will error out if value not set
      getValid_obs = .true.
    else
      getValid_obs = validUsed_obs(mapAll2Used_obs(id))
    end if
  end function getValid_obs


  !-----------------------------------------------------------------------------
  !> @brief
  !> Apply the jet recombination and store the jets in descending order of
  !> transverse momentum in kd%pjets.
  !
  !> @param[in] npar kinematics specified by the number of particles
  !> @param[in] skipInit optional flag to skil initialisation `initRecomb_jet`
  !>            This ensures that `njets_jet` is not reset and subsequent
  !>            `cluster_jet` calls have no side effect (needed for democratic)
  !-----------------------------------------------------------------------------
  recursive subroutine recombine_jet(npar, skipInit)
    use Flavour_mod, only: isActive_flav
    integer, intent(in) :: npar
    logical, optional, intent(in) :: skipInit
    logical :: qskip
    type(Kin_t), pointer :: kd
    integer :: i, j, f, f_id, ipart
    !>----- for special 2->2 config in dijets
    double precision :: pt2j1, pt2j2, del_pt2_abs, del_pt2_rel
    double precision, parameter :: threshold_del_pt2_abs = 1d-3**2  ! GeV**2
    double precision, parameter :: threshold_del_pt2_rel = 1d-7
    integer :: npar_copy
    integer :: test_fj, test_mj

    ! qskip =.false.
    qskip = qskip_init_jet
    qskip_init_jet = .false.
    if ( present(skipInit) ) qskip = skipInit

    !> prettify code
    kd => kin(npar)

    !> recombination has been performed already in the past
    ! if ( kd%qcachedObs .and. kd%njets >= 0 ) then
    if ( kd%njets >= 0 ) then
      return
    end if

    !> no jet algo
    if (jetalg == 0) then
      kd%njets = 0
      return
    end if

    if ( (.not.qskip) .and. (.not.softdrop) ) then
      call initRecomb_jet(npar)
    end if

    !> run flavour-sensitive jet algorithm
    if ( isActive_flav() ) call cluster_flavjet()

    !> cluster normal jets
#ifdef USEFASTJET
    if ( softdrop ) then
       call initRecomb_jet(npar)
       call cluster_softdrop_fj(npar)
    else
       call cluster_fastjet(npar)
    end if
#else
    select case (jetalg)
    case(4,6)
      !> JADE/Durham
      call cluster_jade_jet()
    case(5)
      if ( .not.isActive_flav() ) stop &
        & "recombine_jet: tag a flavour for using the flavour-kt algorithm"
    case default
      call cluster_jet()
    end select
#endif

    if ( isActive_flav() ) call match_flavjet(npar)
    call applyCuts_jet()
    !print*, "Recombine_jet stage!"
    call sort_jet()
    !call sort_jet_energy() !SC: Not working and probably not needed, should modify also code below to be ordered in energy
    !print*, "OLD 1", jets(pt_sort_jet(1))%p(1:4)
    !print*, "OLD 2", jets(pt_sort_jet(2))%p(1:4)
    !if (njets_jet>2)  print*, "OLD 3", jets(pt_sort_jet(3))%p(1:4)

    !------ WRITE OUT INTO KINDATA (need to do this before any matching)
    kd%RconeSq  = RconeSq
    kd%njets    = njets_jet
    kd%qflavjet = .false.
    if ( isActive_flav() ) kd%flav_njets = flav_njets_jet
    do i=1,njets_jet
      kd%pjets(:,i) = jets(pt_sort_jet(i))%p(:)
      if ( isActive_flav() ) then
        if ( jets(pt_sort_jet(i))%isFlavoured ) kd%qflavjet(i) = .true.
      end if
    end do


    !------ treat ambiguous 2->2(+soft) configuration where pt2j1~pt2j2
    ! if ( njets_jet >= 2 ) then
    ! IR-safe jet algorithm  should always cluster down to two jets
    ! in the unresolved limits where cancellations are relevant
    if ( njets_jet == 2 ) then

      ! note: these are pt^2 [GeV^2]
      pt2j1 = jets(pt_sort_jet(1))%pt2
      pt2j2 = jets(pt_sort_jet(2))%pt2
      del_pt2_abs = abs( pt2j1-pt2j2 )
      del_pt2_rel = del_pt2_abs / abs( pt2j1+pt2j2 )
      if ( del_pt2_abs > threshold_del_pt2_abs .and.  &
      &    del_pt2_rel > threshold_del_pt2_rel ) then
        return
      end if

      ! !_______ DEBUG
      ! call randJJ(kd)
      ! return
      ! !_______ DEBUG

      !-- try resolving the ambiguity to match to the higher momentum set
      npar_copy = kd%npar_from

      if ( npar_copy <= kd%npar ) then
        ! no mapping: out of options -> randomize
        ! if (del_pt2_abs == 0d0) call randJJ
        call randJJ
        return
      end if

      !> we're in a subtraction term
      !>  => determine assignment from real-emission kinemtics
      !> make sure clustering was performed in the higher momentum set
      call recombine_jet(npar_copy)
      if ( kin(npar_copy)%njets == 0 ) then
      ! if ( kin(npar_copy)%njets /= 2 ) then
        !> in an unresolved limit (where cancellations are relevant)
        !> njets must match, i.e. must be two
        !> if the higher momentum set has a different # of jets
        !> we can just ramdomise the assignment
        ! if (del_pt2_abs == 0d0) call randJJ
        call randJJ
      else if (   deltaJJ(kd%pjets(:,1),kin(npar_copy)%pjets(:,1)) &
      &         > deltaJJ(kd%pjets(:,2),kin(npar_copy)%pjets(:,1)) ) then
        !> align the leading jets
        call flipJJ
      end if

    end if

    return

  contains ! functions local to `recombine_jet`

    !> funtion to measure "closeness" of jet momenta (for matching)
    pure double precision function deltaJJ(p1, p2)
      double precision, dimension(4), intent(in) :: p1, p2
      integer :: i

      ! deltaJJ = 0d0
      ! do i=1,4
      !   deltaJJ = deltaJJ + (p1(i)-p2(i))**2
      ! end do

      deltaJJ = v2_delta_R(p1,p2)

      ! deltaJJ = 0d0
      ! do i=1,3
      !   deltaJJ = deltaJJ + (p1(i)-p2(i))**2
      ! end do

      !deltaJJ = abs( dot(p1,p2) )

    end function deltaJJ

    !> routine to flip j1,j2
    subroutine flipJJ
      double precision :: pi
      integer :: i
      !print*, "FLIP"
      do i=1,4
        pi            = kd%pjets(i,1)
        kd%pjets(i,1) = kd%pjets(i,2)
        kd%pjets(i,2) = pi
      end do
    end subroutine flipJJ

    !> routine to randomise j1,j2
    subroutine randJJ
      double precision :: rnd
      call random_number(rnd)
      !print*, "RAND"
      !> default assignment is deterministic: j1=3, j2=4
      !> flip the two with a 50% probability
      if (rnd < 0.5d0) call flipJJ
    end subroutine randJJ

  end subroutine recombine_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> Apply the democratic jet clustering
  !
  !> @param[in] npar kinematics specified by the number of particles
  !> @param[in] nphotons number of photons
  !> @param[inout] pphotons momentum of photon `i` <-> pphotons(1:4,i)
  !> @param[in] zcut minimum (transverse) energy fraction for a photon:
  !>            E_T[photon] > zcut * EE_T[jet]  =>  "jet" identified as a photon
  !-----------------------------------------------------------------------------
  recursive subroutine recombine_democratic_jet(npar, nphotons, pphotons, zcut)
    use Flavour_mod, only: isActive_flav
    integer, intent(in) :: npar, nphotons
    double precision, dimension(1:4,nphotons), intent(inout) :: pphotons
    double precision, intent(in) :: zcut
    type(Kin_t), pointer :: kd
    integer, dimension(nphotons) :: idxphotons
    integer :: i, j, f, f_id, ipart

    !> prettify code
    kd => kin(npar)

    !> recombination has been performed already in the past
    ! if ( kd%qcachedObs .and. kd%njets >= 0 ) then
    if ( kd%njets >= 0 ) then
      return
    end if

    !> no jet algo
    if ( (jetalg == 0) .or. softdrop ) then
      print*, "recombine_democratic_jet: invalid settings"
      print*, "jet algorithm:", jetalg
      print*, "softdrop:", softdrop
      stop
    end if

    call initRecomb_jet(npar)

    !> register all photons as additional proto-jets
    do i=1,nphotons
      idxphotons(i) = pushProto_jet( pphotons(1:4,i) )
    end do

    !> cluster normal jets
#ifdef USEFASTJET
    call cluster_fastjet(npar)
#else
    call cluster_jet()
#endif

    call applyZcut_jet()

    !> can't call recombination because photons are not yet
    !> stored in KinData at this point! need to flag the next
    !> call to skip the initialisation instead
    qskip_init_jet = .true.
    ! call recombine_jet(npar, skipInit=.true.)

  contains

    subroutine applyZcut_jet()
      integer :: i, j, k, igam, ijet, iproto, jetroot, gamout
      integer :: jet_nphotons, jet_nparticles
      double precision, dimension(1:4) :: pgam
      double precision :: ET_gam, ET_jet, zval

      do ijet = 1,nproto_jet
        if ( jets(ijet)%isJet /= 1 ) cycle
        jet_nphotons = 0
        jet_nparticles = 0
        pgam(:) = 0d0
        do iproto = 1,nproto_jet
          jetroot = iproto
          do while (.true.)
            if ( clusterHist_jet(jetroot) == jetroot ) exit
            jetroot = clusterHist_jet(jetroot)
          end do
          if (jetroot /= ijet) cycle
          !> `iproto` is constituten of jet `ijet`
          jet_nparticles = jet_nparticles + 1
          !> check if the particle was a photon
          do igam = 1,nphotons
            if ( iproto == idxphotons(igam) ) then
              jet_nphotons = jet_nphotons + 1
              pgam(1:4) = pgam(1:4) + pphotons(1:4,igam)
              exit
            end if
          end do  ! igam
        end do  ! iproto
        !> know all constituents, apply zcut
        ET_jet = v1_et( jets(ijet)%p(1:4) )
        ET_gam = v1_et( pgam )
        zval = ET_gam / ET_jet
        ! print*, "# jet_nparticles:", jet_nparticles
        ! print*, "# jet_nphotons:  ", jet_nphotons
        ! print*, "# zval: ", zval, "(",ET_gam,ET_jet,")"
        if ( (zval > zcut) .or. (jet_nphotons == jet_nparticles) ) then
          ! print*, "IS PHOTON"
          !> reset all photons but one (= carries jet momentum)
          gamout = -1
          do igam = 1,nphotons
            jetroot = idxphotons(igam)
            do while (.true.)
              if ( clusterHist_jet(jetroot) == jetroot ) exit
              jetroot = clusterHist_jet(jetroot)
            end do
            if ( jetroot /= ijet ) cycle
            pphotons(1:4,igam) = 0d0
            gamout = igam
          end do  ! igam
          pphotons(1:4,gamout) = jets(ijet)%p(1:4)
          !> kill the jet
          jets(ijet)%isJet = 0
          njets_jet = njets_jet - 1
        else
          ! print*, "IS JET..."
          !> reset all photons (they are part of the jet now)
          do igam = 1,nphotons
            jetroot = idxphotons(igam)
            do while (.true.)
              if ( clusterHist_jet(jetroot) == jetroot ) exit
              jetroot = clusterHist_jet(jetroot)
            end do
            if ( jetroot /= ijet ) cycle
            pphotons(1:4,igam) = 0d0
          end do  ! igam
        end if
        !> independent of zcut (<=> used to *identify* if jet/photon)
        !> want a cut to reject jets based on ET fraction
        !> *without* identifying it as a photon
        if ( .not. qpass_jet(idj_zgam,zval) ) then
          ! print*, "NOT!"
          jets(ijet)%isJet = 0
          njets_jet = njets_jet - 1
        end if
      end do  ! ijet

      ! print*, "# jets surviving zcut:", njets_jet

      ! do igam=1,nphotons
      !   ET_gam = v1_et( pphotons(1:4,igam) )
      !   !> find in which jet it ended up
      !   ijet = idxphotons(igam)
      !   do while (.true.)
      !     if ( clusterHist_jet(ijet) == ijet ) exit
      !     ijet = clusterHist_jet(ijet)
      !   end do
      !   ET_jet = v1_et( jets(ijet)%p(1:4) )
      !   !> decide if it's a photon or a jet
      !   zval = ET_gam / ET_jet
      !   !> `or`: photon was never clustered with anything
      !   !>  => zval=1 => always identify as photon (no rounding errors)
      !   print*, ">", igam, ":", zval, ijet, idxphotons(igam)
      !   if ( (zval > zcut) .or. (ijet == idxphotons(igam)) ) then
      !     print*, "IS PHOTON"
      !     pphotons(1:4,igam) = jets(ijet)%p(1:4)
      !     jets(ijet)%isJet = 0
      !     njets_jet = njets_jet - 1
      !   else
      !     print*, "IS JET..."
      !     pphotons(1:4,igam) = 0d0
      !   end if
      !   !> independent of zcut (<=> used to *identify* if jet/photon)
      !   !> want a cut to reject jets based on ET fraction
      !   !> *without* identifying it as a photon
      !   if ( .not. qpass_jet(idj_zgam,zval) ) then
      !     print*, "NOT!"
      !     jets(ijet)%isJet = 0
      !     njets_jet = njets_jet - 1
      !   end if
      ! end do  ! igam (nphotons)

    end subroutine applyZcut_jet

  end subroutine recombine_democratic_jet


  !-----------------------------------------------------------------------------
  !> @brief
  !> Match flavour information acquired from doing recombining flavour-kt jets
  !> with separately recombined jets that only use kinematic information (i.e.
  !> antikt, kt, cam, jade) jets. The matching is done via comparing clustering
  !> history of the hardest flavoured parton in a flavour-kt flavoured jet.
  !
  !> @param[in] npar kinematics specified by the number of particles
  !-----------------------------------------------------------------------------
  subroutine match_flavjet(npar)
    use Flavour_mod, only: tagId_flav, getId_flav, qKeepEvenTagged_flav
    integer, intent(in) :: npar
    type(Kin_t), pointer :: kd
    integer :: j, pj, pj_id, hardest_pj(nproto_jet)
    real(8) :: pt2, max_pt2(nproto_jet)

    if (jetalg==5) then
      !> using flavour-kt, simple copy
      jets           = flavjets
      njets_jet      = njets_flavjet
      flav_njets_jet = flav_njets_flavjet

    else
      !> not using flavour-kt
      if ( qKeepEvenTagged_flav() ) stop &
        & "match_flavjet: even-tagged jets should be excluded when not using flavour-kt"

        ! print*, "hello matching"
        !> prettify code
        kd => kin(npar)

        flav_njets_jet  = 0

        if ( antikt_flav_debug ) then
           !> each jet contains only one parton, hence we just look at the
           !> flavour of the parton to assign the flavour of the jet

           do pj = 1, nproto_jet
              !> flavour id for brevity
              pj_id = getId_flav(npar, kd%ijets_lower + pj - 1)
              if ( abs(pj_id) /= tagId_flav() ) cycle
              !> 'pj' is a flavoured parton
              j = pj
              do while (clusterHist_jet(j) /= j)
                 j = clusterHist_jet(j)
              end do
              jets(j)%isFlavoured = .true.
              flav_njets_jet = flav_njets_jet + 1
           end do

        else

           !> temporary storage to find hardest flavoured parton in a flavoured jet
           hardest_pj = 0
           max_pt2    = 0d0

           do pj = 1, nproto_jet
              !> flavour id for brevity
              pj_id = getId_flav(npar, kd%ijets_lower + pj - 1)
              if ( abs(pj_id) /= tagId_flav() ) cycle
              !> 'pj' is a flavoured parton
              j = pj
              do while (clusterHist_flavjet(j) /= j)
                 j = clusterHist_flavjet(j)
              end do
              if ( .not.flavjets(j)%isFlavoured ) cycle
              !> 'j' is a flavoured (odd-tagged) flavjet
              !> flavoured parton 'pj' is inside 'j'
              pt2 = v1_pt2( kd%p(:, kd%ijets_lower + pj - 1) )
              if ( .not.pt2.ge.max_pt2(j) ) cycle
              hardest_pj(j) = pj
              max_pt2(j) = pt2
           end do

           ! print*, "hardest_pj: ", hardest_pj
           ! read*

           !> The array hardest_pj should contain the protojet index of the hardest
           !> flavoured partons that end up in a flavour-kt flavoured jet.
           !> Follow the clustering history of these to their respective antikt jets.
           do pj = 1, nproto_jet
              j = hardest_pj(pj)
              if (j==0) cycle
              do while (clusterHist_jet(j) /= j)
                 j = clusterHist_jet(j)
              end do

              !> toggle isFlavoured property
              if ( .not.jets(j)%isFlavoured ) then
                 !> odd-tagging
                 jets(j)%isFlavoured = .true.
                 flav_njets_jet = flav_njets_jet + 1
              else
                 !> even-tag veto
                 jets(j)%isFlavoured = .false.
                 flav_njets_jet = flav_njets_jet - 1
              end if
           end do

        end if

      end if
  end subroutine


  !-----------------------------------------------------------------------------
  !> @brief
  !> Apply the jet recombination and store the jets in descending order of
  !> transverse momentum in kd%pjets.
  !
  !> @param[in] npar kinematics specified by the number of particles
  !-----------------------------------------------------------------------------
  ! recursive subroutine recombineFlav_jet(npar)
  !   use Flavour_mod, only : tagId_flav, getId_flav, isTagged_flav
  !   integer, intent(in) :: npar
  !   type(Kin_t), pointer :: kd
  !   integer :: ijet, ipos, ipart, itarget
  !   integer :: nflav_q, nflav_qb

    !> prettify code
    ! kd => kin(npar)

    !> for the moment, consider a flavour-insensitive clustering
    !>    => use the clustering from the normal algorithm

    ! nproto_jet = kd%nproto
    ! flav_njets_jet = 0

    ! do ipart = 1, nproto
    !   if ( getId_flav(npar, kd%ijets_lower+ipart-1) == +tagId_flav() ) nflav_q  = nflav_q  + 1
    !   if ( getId_flav(npar, kd%ijets_lower+ipart-1) == -tagId_flav() ) nflav_qb = nflav_qb + 1
    ! end do

    ! call cluster_flavjet() ! flavour-kt

    ! do ijet = 1, kd%njets
    !   print*, "      i-th jet:", ijet, "/", kd%njets
    !   ipos = pt_sort_jet(ijet)
    !   print*, "      ipos:", ipos
    !   nflav_q  = 0
    !   nflav_qb = 0
    !   !read*
    !   do ipart = 1, kd%nproto
    !     itarget = ipart
    !     !read*
    !     do while (clusterHist_jet(itarget) /= itarget)
    !       itarget = clusterHist_jet(itarget)
    !     end do

    !     !> this target is not the target you're looking for *wavehand*
    !     if (itarget /= ipos) cycle
    !     !> ipart was clustered into ipos: check flavour & count

    !     print*, "       > ", ipart, ":", getId_flav(npar, kd%ijets_lower+ipart-1), tagId_flav()
    !     if ( getId_flav(npar, kd%ijets_lower+ipart-1) == +tagId_flav() ) nflav_q  = nflav_q  + 1
    !     if ( getId_flav(npar, kd%ijets_lower+ipart-1) == -tagId_flav() ) nflav_qb = nflav_qb + 1
    !   end do
    !   !> finished counting quarks & anti-quarks of tagging flavour
    !   !> check if it results into a tagged jet
    !   ! print*, "       > q, qb", nflav_q, nflav_qb
    !   if ( isTagged_flav(nflav_q, nflav_qb) ) then
    !     ! print*, "       > TAG"
    !     !> increment the counter
    !     flav_njets_jet = flav_njets_jet + 1
    !     !> copy over information
    !     flav_jets(flav_njets_jet)%p(:)     = jets(ipos)%p(:)
    !     flav_jets(flav_njets_jet)%pt2      = jets(ipos)%pt2
    !     flav_jets(flav_njets_jet)%y        = jets(ipos)%y
    !     flav_jets(flav_njets_jet)%phi      = jets(ipos)%phi
    !     flav_jets(flav_njets_jet)%nflav_q  = nflav_q
    !     flav_jets(flav_njets_jet)%nflav_qb = nflav_qb
    !   end if
    ! end do
  !   print*, "       > flav_njets", flav_njets_jet

  ! end subroutine recombineFlav_jet


end module Observables_mod
