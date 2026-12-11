// ukca_coag_coff_v (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_coag_coff_v.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"

namespace lfric::physics::uk {

// ukca_coag_coff_v (ukca_coag_coff_v.f90 lines 48-358)
void ukca_coag_coff_v(int nv, lg* mask_p, double* ri_p, double* rj_p, double* vi_p, double* vj_p, double* rhoi_p, double* rhoj_p, double* mfpa_p, double* dvisc_p, double* t_p, double* kij_p, int coag_on, int icoag) {
  using ukca_constants::pi;
  using ukca_config_constants_mod::boltzmann;
  V1<lg> mask{mask_p, 1};
  V1<double> ri{ri_p, 1};
  V1<double> rj{rj_p, 1};
  V1<double> vi{vi_p, 1};
  V1<double> vj{vj_p, 1};
  V1<double> rhoi{rhoi_p, 1};
  V1<double> rhoj{rhoj_p, 1};
  V1<double> mfpa{mfpa_p, 1};
  V1<double> dvisc{dvisc_p, 1};
  V1<double> t{t_p, 1};
  V1<double> kij{kij_p, 1};
  const double ukca_mfp_ref = 6.6e-8;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_COAG_COFF_V";
  [[maybe_unused]] A1<double> dpi(1, nv);
  [[maybe_unused]] A1<double> dpj(1, nv);
  [[maybe_unused]] A1<double> veli(1, nv);
  [[maybe_unused]] A1<double> dcoefi(1, nv);
  [[maybe_unused]] A1<double> mfppi(1, nv);
  [[maybe_unused]] A1<double> deli(1, nv);
  [[maybe_unused]] A1<double> kni(1, nv);
  [[maybe_unused]] A1<double> cci(1, nv);
  [[maybe_unused]] A1<double> velj(1, nv);
  [[maybe_unused]] A1<double> dcoefj(1, nv);
  [[maybe_unused]] A1<double> mfppj(1, nv);
  [[maybe_unused]] A1<double> delj(1, nv);
  [[maybe_unused]] A1<double> knj(1, nv);
  [[maybe_unused]] A1<double> ccj(1, nv);
  [[maybe_unused]] A1<double> vel(1, nv);
  [[maybe_unused]] A1<double> dcoef(1, nv);
  [[maybe_unused]] A1<double> mfpp(1, nv);
  [[maybe_unused]] A1<double> kn(1, nv);
  [[maybe_unused]] A1<double> cc(1, nv);
  [[maybe_unused]] A1<double> rtot(1, nv);
  [[maybe_unused]] A1<double> dtot(1, nv);
  [[maybe_unused]] A1<double> rmid(1, nv);
  [[maybe_unused]] A1<double> vmid(1, nv);
  [[maybe_unused]] A1<double> rhomid(1, nv);
  [[maybe_unused]] A1<double> termv1(1, nv);
  [[maybe_unused]] A1<double> termv2(1, nv);
  [[maybe_unused]] A1<double> termv3(1, nv);
  [[maybe_unused]] A1<double> termv4(1, nv);
  [[maybe_unused]] double term1 = uninit_value<double>();
  [[maybe_unused]] double term2 = uninit_value<double>();
  [[maybe_unused]] double term3 = uninit_value<double>();
  [[maybe_unused]] double term4 = uninit_value<double>();
  [[maybe_unused]] double term5 = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i1 = 1; _i1 <= nv; ++_i1)
    kij(_i1) = 0.0;
  if ((coag_on == 0)) {
    return;
  }
  term1 = ((8.0 * boltzmann) / pi);
  term2 = (boltzmann / ((6.0 * pi)));
  term3 = (8.0 / pi);
  term4 = (4.0e6 * pi);
  term5 = (16.0e6 * pi);
  if ((icoag == 1)) {
    for (int _i2 = 1; _i2 <= nv; ++_i2)
      if ((mask(_i2))) dpi(_i2) = (2.0 * ri(_i2));
    for (int _i3 = 1; _i3 <= nv; ++_i3)
      if ((mask(_i3))) veli(_i3) = std::sqrt(((term1 * t(_i3)) / ((rhoi(_i3) * vi(_i3)))));
    for (int _i4 = 1; _i4 <= nv; ++_i4)
      if ((mask(_i4))) kni(_i4) = (mfpa(_i4) / ri(_i4));
    for (int _i5 = 1; _i5 <= nv; ++_i5)
      if ((mask(_i5))) cci(_i5) = (1.0 + (kni(_i5) * ((1.257 + (0.4 * std::exp((-(1.1 / kni(_i5)))))))));
    for (int _i6 = 1; _i6 <= nv; ++_i6)
      if ((mask(_i6))) dcoefi(_i6) = (((term2 * cci(_i6)) * t(_i6)) / ((ri(_i6) * dvisc(_i6))));
    for (int _i7 = 1; _i7 <= nv; ++_i7)
      if ((mask(_i7))) mfppi(_i7) = ((term3 * dcoefi(_i7)) / veli(_i7));
    for (int _i8 = 1; _i8 <= nv; ++_i8)
      if ((mask(_i8))) deli(_i8) = ((((fipow(((dpi(_i8) + mfppi(_i8))), 3) - std::sqrt(fipow((((dpi(_i8) * dpi(_i8)) + (mfppi(_i8) * mfppi(_i8)))), 3)))) / (((3.0 * dpi(_i8)) * mfppi(_i8)))) - dpi(_i8));
    for (int _i9 = 1; _i9 <= nv; ++_i9)
      if ((mask(_i9))) dpj(_i9) = (2.0 * rj(_i9));
    for (int _i10 = 1; _i10 <= nv; ++_i10)
      if ((mask(_i10))) velj(_i10) = std::sqrt(((term1 * t(_i10)) / ((rhoj(_i10) * vj(_i10)))));
    for (int _i11 = 1; _i11 <= nv; ++_i11)
      if ((mask(_i11))) knj(_i11) = (mfpa(_i11) / rj(_i11));
    for (int _i12 = 1; _i12 <= nv; ++_i12)
      if ((mask(_i12))) ccj(_i12) = (1.0 + (knj(_i12) * ((1.257 + (0.4 * std::exp((-(1.1 / knj(_i12)))))))));
    for (int _i13 = 1; _i13 <= nv; ++_i13)
      if ((mask(_i13))) dcoefj(_i13) = (((term2 * ccj(_i13)) * t(_i13)) / ((rj(_i13) * dvisc(_i13))));
    for (int _i14 = 1; _i14 <= nv; ++_i14)
      if ((mask(_i14))) mfppj(_i14) = ((term3 * dcoefj(_i14)) / velj(_i14));
    for (int _i15 = 1; _i15 <= nv; ++_i15)
      if ((mask(_i15))) delj(_i15) = ((((fipow(((dpj(_i15) + mfppj(_i15))), 3) - std::sqrt(fipow((((dpj(_i15) * dpj(_i15)) + (mfppj(_i15) * mfppj(_i15)))), 3)))) / (((3.0 * dpj(_i15)) * mfppj(_i15)))) - dpj(_i15));
    for (int _i16 = 1; _i16 <= nv; ++_i16)
      if ((mask(_i16))) rtot(_i16) = (ri(_i16) + rj(_i16));
    for (int _i17 = 1; _i17 <= nv; ++_i17)
      if ((mask(_i17))) dtot(_i17) = (dcoefi(_i17) + dcoefj(_i17));
    for (int _i18 = 1; _i18 <= nv; ++_i18)
      if ((mask(_i18))) termv1(_i18) = (rtot(_i18) / ((rtot(_i18) + std::sqrt(((deli(_i18) * deli(_i18)) + (delj(_i18) * delj(_i18)))))));
    for (int _i19 = 1; _i19 <= nv; ++_i19)
      if ((mask(_i19))) termv2(_i19) = (((4.0 * dtot(_i19)) / std::sqrt(((veli(_i19) * veli(_i19)) + (velj(_i19) * velj(_i19))))) / rtot(_i19));
    for (int _i20 = 1; _i20 <= nv; ++_i20)
      if ((mask(_i20))) kij(_i20) = (((term4 * rtot(_i20)) * dtot(_i20)) / ((termv1(_i20) + termv2(_i20))));
  }
  if ((icoag == 2)) {
    for (int _i21 = 1; _i21 <= nv; ++_i21)
      if ((mask(_i21))) rmid(_i21) = (0.5 * ((ri(_i21) + rj(_i21))));
    for (int _i22 = 1; _i22 <= nv; ++_i22)
      if ((mask(_i22))) vmid(_i22) = (((pi / 0.75)) * fipow(rmid(_i22), 3));
    for (int _i23 = 1; _i23 <= nv; ++_i23)
      if ((mask(_i23))) rhomid(_i23) = (0.5 * ((rhoi(_i23) + rhoj(_i23))));
    for (int _i24 = 1; _i24 <= nv; ++_i24)
      if ((mask(_i24))) vel(_i24) = std::sqrt(((term1 * t(_i24)) / ((rhomid(_i24) * vmid(_i24)))));
    for (int _i25 = 1; _i25 <= nv; ++_i25)
      if ((mask(_i25))) kn(_i25) = (mfpa(_i25) / rmid(_i25));
    for (int _i26 = 1; _i26 <= nv; ++_i26)
      if ((mask(_i26))) cc(_i26) = (1.0 + (kn(_i26) * ((1.257 + (0.4 * std::exp((-(1.1 / kn(_i26)))))))));
    for (int _i27 = 1; _i27 <= nv; ++_i27)
      if ((mask(_i27))) dcoef(_i27) = (((term2 * cc(_i27)) * t(_i27)) / ((rmid(_i27) * dvisc(_i27))));
    for (int _i28 = 1; _i28 <= nv; ++_i28)
      if ((mask(_i28))) termv1(_i28) = ((4.0 * dcoef(_i28)) / ((vel(_i28) * rmid(_i28))));
    for (int _i29 = 1; _i29 <= nv; ++_i29)
      if ((mask(_i29))) mfpp(_i29) = ((2.0 * dcoef(_i29)) / ((pi * vel(_i29))));
    for (int _i30 = 1; _i30 <= nv; ++_i30)
      if ((mask(_i30))) termv2(_i30) = (rmid(_i30) / ((rmid(_i30) + mfpp(_i30))));
    for (int _i31 = 1; _i31 <= nv; ++_i31)
      if ((mask(_i31))) kij(_i31) = (((term5 * rmid(_i31)) * dcoef(_i31)) / ((termv1(_i31) + termv2(_i31))));
  }
  if ((icoag == 3)) {
    for (int _i32 = 1; _i32 <= nv; ++_i32)
      if ((mask(_i32))) termv3(_i32) = (((((2.0e6 * boltzmann) * t(_i32)) / 3.0) / dvisc(_i32)));
    for (int _i33 = 1; _i33 <= nv; ++_i33)
      if ((mask(_i33))) termv4(_i33) = ((1.591 * ukca_mfp_ref) * ((((1.0 / ri(_i33)) / ri(_i33)) + ((1.0 / rj(_i33)) / rj(_i33)))));
    for (int _i34 = 1; _i34 <= nv; ++_i34)
      if ((mask(_i34))) kij(_i34) = ((termv3(_i34) * ((ri(_i34) + rj(_i34)))) * ((((1.0 / ri(_i34)) + (1.0 / rj(_i34))) + termv4(_i34))));
  }
  if ((icoag == 4)) {
    for (int _i35 = 1; _i35 <= nv; ++_i35)
      if ((mask(_i35))) kni(_i35) = (mfpa(_i35) / ri(_i35));
    for (int _i36 = 1; _i36 <= nv; ++_i36)
      if ((mask(_i36))) cci(_i36) = (1.0 + (kni(_i36) * ((1.257 + (0.4 * std::exp((-(1.1 / kni(_i36)))))))));
    for (int _i37 = 1; _i37 <= nv; ++_i37)
      if ((mask(_i37))) knj(_i37) = (mfpa(_i37) / rj(_i37));
    for (int _i38 = 1; _i38 <= nv; ++_i38)
      if ((mask(_i38))) ccj(_i38) = (1.0 + (knj(_i38) * ((1.257 + (0.4 * std::exp((-(1.1 / knj(_i38)))))))));
    for (int _i39 = 1; _i39 <= nv; ++_i39)
      if ((mask(_i39))) termv3(_i39) = (((((2.0e6 * boltzmann) * t(_i39)) / 3.0) / dvisc(_i39)));
    for (int _i40 = 1; _i40 <= nv; ++_i40)
      if ((mask(_i40))) termv4(_i40) = ((((mfppi(_i40) * cci(_i40)) / ri(_i40)) / ri(_i40)) + (((mfppj(_i40) * ccj(_i40)) / rj(_i40)) / rj(_i40)));
    for (int _i41 = 1; _i41 <= nv; ++_i41)
      if ((mask(_i41))) kij(_i41) = ((termv3(_i41) * ((ri(_i41) + rj(_i41)))) * ((((1.0 / ri(_i41)) + (1.0 / rj(_i41))) + termv4(_i41))));
  }
  return;
}

}  // namespace lfric::physics::uk
