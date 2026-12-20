// Storage of the UM module variables that JULES and UKCA read through their host interfaces (jules/host, ukca/host),
// where they are declared extern; the module mirrors here declare them extern too. Including the libraries' host
// headers here makes the compiler check that their declarations match these definitions, and the static_asserts
// check that the parameters the libraries keep copies of equal the UM's.
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/cderived_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/rad_input_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/ukca_option_mod.hpp"
#include "science/physics_schemes/um/modules/umprintmgr.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"

#include "jules/host/bl_option_mod.hpp"
#include "jules/host/conversions_mod.hpp"
#include "jules/host/gen_phys_inputs_mod.hpp"
#include "jules/host/planet_constants_mod.hpp"
#include "jules/host/rad_input_mod.hpp"
#include "jules/host/timestep_mod.hpp"
#include "jules/host/water_constants_mod.hpp"
#include "jules/modules/dust_parameters_mod.hpp"
#include "ukca/host/atm_fields_bounds_mod.hpp"
#include "ukca/host/cderived_mod.hpp"
#include "ukca/host/conversions_mod.hpp"
#include "ukca/host/planet_constants_mod.hpp"
#include "ukca/host/ukca_option_mod.hpp"
#include "ukca/host/umprintmgr.hpp"
#include "ukca/modules/ukca_um_legacy_mod.hpp"

namespace lfric::physics {

namespace planet_constants_mod {
double r = 0.0, cp = 0.0, g = 0.0, pref = 0.0, repsilon = 0.0, recip_epsilon = 0.0, kappa = 0.0;
double p_zero = 0.0, recip_kappa = 0.0, grcp = 0.0, lcrcp = 0.0, lfrcp = 0.0, ls = 0.0, lsrcp = 0.0;
double c_virtual = 0.0, etar = 0.0, one_minus_epsilon = 0.0;
double planet_radius = -32768.0 * 32768.0;  // rmdi
}  // namespace planet_constants_mod

namespace timestep_mod {
double timestep = 0.0;
}

namespace gen_phys_inputs_mod {
bool l_mr_physics = true;  // set .true. in um_control_init_mod (LFRic default is .false. in the module)
}

namespace rad_input_mod {
double co2_mmr = -1073741824.0;  // rmdi; set by the JULES kernels from co2_mix_ratio_now
}

namespace atm_fields_bounds_mod {
array_dims pdims{}, tdims{};
}

namespace cderived_mod {
double delta_lambda = -1073741824.0;
double delta_phi = -1073741824.0;
}

namespace ukca_option_mod {
int i_ukca_radaer_prescribe_ssa = 0;  // (the RADAER single-scattering albedo is not prescribed)
}

namespace umprintmgr {
int printstatus = prstatus_normal;
std::string ummessage;
}

// The copies of UM parameters in the libraries' host interfaces.
static_assert(jules_host::planet_constants_mod::rv == planet_constants_mod::rv);
static_assert(jules_host::planet_constants_mod::vkman == planet_constants_mod::vkman);
static_assert(uk::planet_constants_mod::vkman == planet_constants_mod::vkman);
static_assert(jules_host::water_constants_mod::tm == water_constants_mod::tm);
static_assert(jules_host::water_constants_mod::lc == water_constants_mod::lc);
static_assert(jules_host::water_constants_mod::rho_water == water_constants_mod::rho_water);
static_assert(jules_host::water_constants_mod::dpsidt == water_constants_mod::dpsidt);
static_assert(jules_host::water_constants_mod::tfs == water_constants_mod::tfs);
static_assert(jules_host::water_constants_mod::lf == water_constants_mod::lf);
static_assert(jules_host::water_constants_mod::hcapw == water_constants_mod::hcapw);
static_assert(jules_host::water_constants_mod::hcapi == water_constants_mod::hcapi);
static_assert(jules_host::water_constants_mod::rho_ice == water_constants_mod::rho_ice);
static_assert(jules_host::conversions_mod::pi == conversions_mod::pi);
static_assert(jules_host::conversions_mod::zerodegc == conversions_mod::zerodegc);
static_assert(jules_host::conversions_mod::rsec_per_hour == conversions_mod::rsec_per_hour);
static_assert(uk::conversions_mod::pi == conversions_mod::pi);
static_assert(jules_host::bl_option_mod::max_stress_grad == bl_option_mod::max_stress_grad);
static_assert(uk::ukca_option_mod::do_not_prescribe == ukca_option_mod::do_not_prescribe);
static_assert(uk::umprintmgr::prstatus_min == umprintmgr::prstatus_min);
static_assert(uk::umprintmgr::prstatus_normal == umprintmgr::prstatus_normal);
static_assert(uk::umprintmgr::prstatus_oper == umprintmgr::prstatus_oper);
static_assert(uk::umprintmgr::prstatus_diag == umprintmgr::prstatus_diag);
static_assert(uk::ukca_um_legacy_mod::l_dust == dust_parameters_mod::l_dust);
static_assert(uk::ukca_um_legacy_mod::l_twobin_dust == dust_parameters_mod::l_twobin_dust);

}  // namespace lfric::physics
