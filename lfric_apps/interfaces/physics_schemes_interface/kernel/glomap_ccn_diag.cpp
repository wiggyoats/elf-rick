// glomap_ccn_diag_kernel_mod (lfric_atm interfaces/physics_schemes_interface/source/kernel/glomap_ccn_diag_kernel_mod.F90): the number
// concentrations of particles above three dry diameters, and the dust mass concentrations.
#include "interfaces/physics_schemes_interface/kernel/glomap_ccn_diag.hpp"

#include <cmath>
#include <initializer_list>

namespace lfric::physics {

void glomap_ccn_diag_code(const int32_t nlayers, double* ccn_number_conc_3nm, double* ccn_number_conc_30nm, double* ccn_number_conc_50nm,
                          double* mconc_du_acc_ins, double* mconc_du_cor_ins, const double rd, const double* sigmag, const double* rho_in_wth,
                          const double* const* number, const double* const* drydp_field, const double* acc_ins_du, const double* cor_ins_du,
                          const int32_t* map_wth) {
  constexpr double boltzmann = 1.3804e-23;  // science_chemistry_constants_mod
  constexpr double root_two = 1.4142135623730951;  // sqrt(2.0_r_def)
  const int b = map_wth[0] - 1;  // Fortran field(map_wth(1) + k) is field[b + k]
  double* const ccn[3] = {ccn_number_conc_3nm, ccn_number_conc_30nm, ccn_number_conc_50nm};
  static constexpr double dp0[3] = {3.0e-9, 30.0e-9, 50.0e-9};

  if (ccn[0] || ccn[1] || ccn[2]) {
    double recip_width[glomap_ccn_modes];
    for (int i = 0; i < glomap_ccn_modes; ++i) recip_width[i] = 1.0 / (root_two * std::log(sigmag[i]));
    for (int k = 1; k <= nlayers; ++k) {
      const double air_num_dens = rho_in_wth[b + k] * rd / boltzmann;
      double number_conc[glomap_ccn_modes], drydp[glomap_ccn_modes];
      for (int i = 0; i < glomap_ccn_modes; ++i) {
        number_conc[i] = number[i][b + k] * air_num_dens;
        drydp[i] = drydp_field[i][b + k];
      }
      for (int d = 0; d < 3; ++d) {
        if (!ccn[d]) continue;
        double tail_sum = 0.0;
        for (int i = 0; i < glomap_ccn_modes; ++i)
          if (drydp[i] > 0.0 && number_conc[i] > 0.0)
            tail_sum = tail_sum + 0.5 * number_conc[i] * (1.0 - std::erf(std::log(dp0[d] / drydp[i]) * recip_width[i]));
        ccn[d][b + k] = tail_sum;
      }
    }
  }
  if (mconc_du_acc_ins)
    for (int k = 1; k <= nlayers; ++k) mconc_du_acc_ins[b + k] = acc_ins_du[b + k] * rho_in_wth[b + k];
  if (mconc_du_cor_ins)
    for (int k = 1; k <= nlayers; ++k) mconc_du_cor_ins[b + k] = cor_ins_du[b + k] * rho_in_wth[b + k];
  // the zeroth level is the first
  for (double* f : {ccn_number_conc_3nm, ccn_number_conc_30nm, ccn_number_conc_50nm, mconc_du_acc_ins, mconc_du_cor_ins})
    if (f) f[b] = f[b + 1];
}

}  // namespace lfric::physics
