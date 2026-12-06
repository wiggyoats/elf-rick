// finalise_photol_incr_mod (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/finalise_photol_incr_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/gas_list_pcf.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// finalise_photol_incr (finalise_photol_incr_mod.f90 lines 30-160)
void finalise_photol_incr(strctrl& control, strspecdata& sp, stratm& atm, lg* l_path_p, int nd_flux_profile, int nd_layer, int n_profile, int n_layer, double* photolysis_div_incr_p, double* photolysis_rate_incr_p, double* actinic_flux_incr_p) {
  using gas_list_pcf::molar_weight;
  using rad_ccf::h_planck;
  using rad_ccf::c_light;
  using rad_ccf::n_avogadro;
  Fa<lg, 1> l_path(l_path_p, 1, sp.dim.nd_pathway);
  Fa<double, 3> photolysis_div_incr(photolysis_div_incr_p, 1, nd_flux_profile, 1, nd_layer, 1, sp.dim.nd_pathway);
  Fa<double, 3> photolysis_rate_incr(photolysis_rate_incr_p, 1, nd_flux_profile, 1, nd_layer, 1, sp.dim.nd_pathway);
  Fa<double, 2> actinic_flux_incr(actinic_flux_incr_p, 1, nd_flux_profile, 1, nd_layer);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "FINALISE_PHOTOL_INCR";
  [[maybe_unused]] int i_gas_last = uninit_value<int>();
  [[maybe_unused]] int i_path = uninit_value<int>();
  [[maybe_unused]] int i_gas = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double photol_work = uninit_value<double>();
  [[maybe_unused]] double threshold_wavenumber = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> photol_rate_work; photol_rate_work.allocate(1, n_profile, 1, n_layer);
  static double tol = std::sqrt(std::numeric_limits<double>::min());
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  i_gas_last = 0;
  { const int _e1 = sp.photol.n_pathway;
  for (i_path = 1; i_path <= _e1; ++i_path) {
    if (l_path(i_path)) {
      i_gas = sp.photol.pathway_absorber(i_path);
      if ((i_gas != i_gas_last)) {
        photol_work = ((molar_weight(sp.gas.type_absorb(i_gas)) * 1.0e-03) / (((n_avogadro * h_planck) * c_light)));
        if ((!control.l_photol_only(sp.gas.type_absorb(i_gas)))) {
          {
            const auto _l11 = fview(photol_rate_work);
            const auto _v9 = fview(atm.gas_mix_ratio.sec<2>(RG(1, n_profile, 1), RG(1, n_layer, 1), IX(i_gas)));
            const auto _v10 = fview(atm.gas_mix_ratio.sec<2>(RG(1, n_profile, 1), RG(1, n_layer, 1), IX(i_gas)));
            for (int _i3 = 1; _i3 <= _l11.ext[1]; ++_i3)
              for (int _i2 = 1; _i2 <= _l11.ext[0]; ++_i2)
                if (((_v9.at(_i2, _i3) > tol))) _l11.at(_i2, _i3) = (photol_work / _v10.at(_i2, _i3));
          }
          {
            const auto _l20 = fview(photol_rate_work);
            const auto _v19 = fview(atm.gas_mix_ratio.sec<2>(RG(1, n_profile, 1), RG(1, n_layer, 1), IX(i_gas)));
            for (int _i13 = 1; _i13 <= _l20.ext[1]; ++_i13)
              for (int _i12 = 1; _i12 <= _l20.ext[0]; ++_i12)
                if ((true) && !((_v19.at(_i12, _i13) > tol))) _l20.at(_i12, _i13) = 0.0;
          }
        }
        i_gas_last = i_gas;
      }
      if (control.l_photol_only(sp.gas.type_absorb(i_gas))) {
        { const int _e21 = n_layer;
        for (i = 1; i <= _e21; ++i) {
          { const int _e22 = n_profile;
          for (l = 1; l <= _e22; ++l) {
            photolysis_rate_incr(l, i, i_path) = ((photolysis_rate_incr(l, i, i_path) * actinic_flux_incr(l, i)) * photol_work);
          } }
        } }
      } else if (sp.photol.l_thermalise(i_path)) {
        { const int _e23 = n_layer;
        for (i = 1; i <= _e23; ++i) {
          { const int _e24 = n_profile;
          for (l = 1; l <= _e24; ++l) {
            photolysis_rate_incr(l, i, i_path) = ((photolysis_rate_incr(l, i, i_path) * actinic_flux_incr(l, i)) * photol_rate_work(l, i));
          } }
        } }
      } else {
        threshold_wavenumber = (1.0 / sp.photol.threshold_wavelength(i_path));
        { const int _e25 = n_layer;
        for (i = 1; i <= _e25; ++i) {
          { const int _e26 = n_profile;
          for (l = 1; l <= _e26; ++l) {
            photolysis_rate_incr(l, i, i_path) = (photolysis_rate_incr(l, i, i_path) * actinic_flux_incr(l, i));
            photolysis_div_incr(l, i, i_path) = ((photolysis_rate_incr(l, i, i_path) * atm.mass(l, i)) * threshold_wavenumber);
            photolysis_rate_incr(l, i, i_path) = (photolysis_rate_incr(l, i, i_path) * photol_rate_work(l, i));
          } }
        } }
      }
    }
  } }
}

}  // namespace lfric::physics
