// ukca_hetero_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_hetero_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// ukca_hetero (ukca_hetero_mod.f90 lines 66-724)
void ukca_hetero(int n_points, lg* have_nat_p, lg* stratflag_p) {
  V1<lg> have_nat{have_nat_p, 1};
  V1<lg> stratflag{stratflag_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_HETERO";
  [[maybe_unused]] static lg gpsa = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] static lg gphocl = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] static lg gppsc = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] static lg gpsimp = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_ukca_sulphur = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_ukca_presaer = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int jh = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int n_hk = uninit_value<int>();
  static int ih2o = 0;
  static int ihno3 = 0;
  static int ihcl = 0;
  static int iclono2 = 0;
  static int ihocl = 0;
  static int in2o5 = 0;
  static int ihbr = 0;
  static int ibrono2 = 0;
  static int ihobr = 0;
  static int n_clono2_hcl = 0;
  static int n_clono2_h2o = 0;
  static int n_n2o5_h2o = 0;
  static int n_n2o5_hcl = 0;
  static int n_hocl_hcl = 0;
  static int n_brono2_hcl = 0;
  static int n_brono2_h2o = 0;
  static int n_hobr_hcl = 0;
  static int n_hobr_hbr = 0;
  static int n_hocl_hbr = 0;
  static int n_clono2_hbr = 0;
  static int n_brono2_hbr = 0;
  static int n_n2o5_hbr = 0;
  static lg first = true;
  static lg first_pass = true;
  [[maybe_unused]] A1<double> zp(1, n_points);
  [[maybe_unused]] A1<double> zt(1, n_points);
  [[maybe_unused]] A1<double> zhno3(1, n_points);
  [[maybe_unused]] A1<double> zh2o(1, n_points);
  [[maybe_unused]] A1<double> zhcl(1, n_points);
  [[maybe_unused]] A1<double> zclono2(1, n_points);
  [[maybe_unused]] A1<double> zn2o5(1, n_points);
  [[maybe_unused]] A1<double> zhocl(1, n_points);
  [[maybe_unused]] A1<double> zbrono2(1, n_points);
  [[maybe_unused]] A1<double> zhobr(1, n_points);
  [[maybe_unused]] A1<double> zhbr(1, n_points);
  [[maybe_unused]] A1<double> psc1(1, n_points);
  [[maybe_unused]] A1<double> psc2(1, n_points);
  [[maybe_unused]] A1<double> psc3(1, n_points);
  [[maybe_unused]] A1<double> psc4(1, n_points);
  [[maybe_unused]] A1<double> psc5(1, n_points);
  [[maybe_unused]] A2<double> hk(1, n_points, 1, 5);
  [[maybe_unused]] double zrate = uninit_value<double>();
  [[maybe_unused]] double zdhcl = uninit_value<double>();
  [[maybe_unused]] double zdhbr = uninit_value<double>();
  [[maybe_unused]] double zfact = uninit_value<double>();
  [[maybe_unused]] A1<double> c_cf(1, n_points);
  [[maybe_unused]] A1<double> psc1sa(1, n_points);
  [[maybe_unused]] A1<double> psc2sa(1, n_points);
  [[maybe_unused]] A2<double> kpsc(1, n_points, 1, 13);
  [[maybe_unused]] A1<double> gam1(1, 13);
  [[maybe_unused]] A1<double> gam2(1, 13);
  [[maybe_unused]] A1<double> gam3(1, 13);
  [[maybe_unused]] A2<double> gam_calc(1, n_points, 1, 7);
  [[maybe_unused]] A2<double> gam3calc(1, n_points, 1, 8);
  [[maybe_unused]] A1<double> mm_arr(1, 13);
  [[maybe_unused]] double amu = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("ukca_hetero: lines 217-723 not ported (not run in the BOMEX reference)");
}

// ukca_solidphase (ukca_hetero_mod.f90 lines 1125-1218)
void ukca_solidphase(int n_points) {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_SOLIDPHASE";
  std::string cmessage;
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  static int ihno3 = 0;
  static lg firstcall = true;
  static lg first_pass = true;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("ukca_solidphase: lines 1193-1217 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::uk
