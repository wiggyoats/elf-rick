// ukca_cond_coff_v (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_cond_coff_v.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"

namespace lfric::physics::uk {

// ukca_cond_coff_v (ukca_cond_coff_v.f90 lines 50-230)
void ukca_cond_coff_v(int nv, lg* mask_p, double* rp_p, double* tsqrt_p, double* airdm3_p, double* rhoa_p, double mmcg, double se, double dmol, int ifuchs, double* cc_p, double* sinkarr_p, double* pmid_p, double* t_p, double difvol, int idcmfp) {
  using ukca_config_constants_mod::rmol;
  using ukca_config_constants_mod::boltzmann;
  using ukca_config_constants_mod::avogadro;
  using ukca_constants::pi;
  const auto& rgas = planet_constants_mod::r;
  V1<lg> mask{mask_p, 1};
  V1<double> rp{rp_p, 1};
  V1<double> tsqrt{tsqrt_p, 1};
  V1<double> airdm3{airdm3_p, 1};
  V1<double> rhoa{rhoa_p, 1};
  V1<double> cc{cc_p, 1};
  V1<double> sinkarr{sinkarr_p, 1};
  V1<double> pmid{pmid_p, 1};
  V1<double> t{t_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_COND_COFF_V";
  [[maybe_unused]] A1<double> vel_cp(1, nv);
  [[maybe_unused]] A1<double> mfp_cp(1, nv);
  [[maybe_unused]] A1<double> dcoff_cp(1, nv);
  [[maybe_unused]] A1<double> kn(1, nv);
  [[maybe_unused]] A1<double> fkn(1, nv);
  [[maybe_unused]] A1<double> akn(1, nv);
  [[maybe_unused]] A1<double> denom(1, nv);
  [[maybe_unused]] double zz = uninit_value<double>();
  [[maybe_unused]] double term1 = uninit_value<double>();
  [[maybe_unused]] double term2 = uninit_value<double>();
  [[maybe_unused]] double term3 = uninit_value<double>();
  [[maybe_unused]] double term4 = uninit_value<double>();
  [[maybe_unused]] double term5 = uninit_value<double>();
  [[maybe_unused]] double term6 = uninit_value<double>();
  [[maybe_unused]] double term7 = uninit_value<double>();
  [[maybe_unused]] double term8 = uninit_value<double>();
  [[maybe_unused]] double dair = uninit_value<double>();
  [[maybe_unused]] double mm_da = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  term1 = std::sqrt(((8.0 * rmol) / ((pi * mmcg))));
  mm_da = ((avogadro * boltzmann) / rgas);
  zz = (mmcg / mm_da);
  term2 = (1.0 / ((((pi * std::sqrt((1.0 + zz))) * dmol) * dmol)));
  term3 = ((3.0 / ((((8.0 * avogadro) * dmol) * dmol))));
  term4 = std::sqrt((((((rgas * mm_da) * mm_da) / ((2.0 * pi)))) * ((((mmcg + mm_da)) / mmcg))));
  term5 = (term3 * term4);
  term6 = (4.0e6 * pi);
  term7 = std::sqrt((((1.0 / ((mm_da * 1000.0)))) + ((1.0 / ((mmcg * 1000.0))))));
  dair = 19.7;
  term8 = fipow(((frpow(dair, ((1.0 / 3.0))) + frpow(difvol, ((1.0 / 3.0))))), 2);
  for (int _i1 = 1; _i1 <= nv; ++_i1)
    cc(_i1) = 0.0;
  for (int _i2 = 1; _i2 <= nv; ++_i2)
    sinkarr(_i2) = 0.0;
  for (int _i3 = 1; _i3 <= nv; ++_i3)
    if ((mask(_i3))) vel_cp(_i3) = (term1 * tsqrt(_i3));
  if ((idcmfp == 1)) {
    for (int _i4 = 1; _i4 <= nv; ++_i4)
      if ((mask(_i4))) dcoff_cp(_i4) = ((term5 * tsqrt(_i4)) / rhoa(_i4));
  }
  if ((idcmfp == 2)) {
    for (int _i5 = 1; _i5 <= nv; ++_i5)
      if ((mask(_i5))) dcoff_cp(_i5) = ((((1.0e-7 * (frpow(t(_i5), 1.75))) * term7)) / (((pmid(_i5) / 101325.0) * term8)));
  }
  if ((idcmfp == 1)) {
    for (int _i6 = 1; _i6 <= nv; ++_i6)
      if ((mask(_i6))) mfp_cp(_i6) = (term2 / airdm3(_i6));
  }
  if ((idcmfp == 2)) {
    for (int _i7 = 1; _i7 <= nv; ++_i7)
      if ((mask(_i7))) mfp_cp(_i7) = ((3.0 * dcoff_cp(_i7)) / vel_cp(_i7));
  }
  if ((ifuchs == 1)) {
    for (int _i8 = 1; _i8 <= nv; ++_i8)
      if ((mask(_i8))) denom(_i8) = ((((4.0 * dcoff_cp(_i8)) / (((se * vel_cp(_i8)) * rp(_i8))))) + ((rp(_i8) / ((rp(_i8) + mfp_cp(_i8))))));
    for (int _i9 = 1; _i9 <= nv; ++_i9)
      if ((mask(_i9))) cc(_i9) = (((term6 * dcoff_cp(_i9)) * rp(_i9)) / denom(_i9));
    for (int _i10 = 1; _i10 <= nv; ++_i10)
      if ((mask(_i10))) sinkarr(_i10) = ((rp(_i10) * 1.0e6) / denom(_i10));
  }
  if ((ifuchs == 2)) {
    for (int _i11 = 1; _i11 <= nv; ++_i11)
      if ((mask(_i11))) kn(_i11) = (mfp_cp(_i11) / rp(_i11));
    for (int _i12 = 1; _i12 <= nv; ++_i12)
      if ((mask(_i12))) fkn(_i12) = (((1.0 + kn(_i12))) / (((1.0 + (1.71 * kn(_i12))) + ((1.33 * kn(_i12)) * kn(_i12)))));
    for (int _i13 = 1; _i13 <= nv; ++_i13)
      if ((mask(_i13))) akn(_i13) = (1.0 / ((1.0 + (((1.33 * kn(_i13)) * fkn(_i13)) * (((1.0 / se) - 1.0))))));
    for (int _i14 = 1; _i14 <= nv; ++_i14)
      if ((mask(_i14))) cc(_i14) = ((((term6 * dcoff_cp(_i14)) * rp(_i14)) * fkn(_i14)) * akn(_i14));
    for (int _i15 = 1; _i15 <= nv; ++_i15)
      if ((mask(_i15))) sinkarr(_i15) = (((rp(_i15) * 1.0e6) * fkn(_i15)) * akn(_i15));
  }
  return;
}

}  // namespace lfric::physics::uk
