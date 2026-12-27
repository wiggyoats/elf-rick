// lfric_atm's stochastic physics at the fast placement (stochastic_physics =
// 'um'): ports of stph_main_alg, spt_main_alg (stochastically perturbed
// tendencies), skeb_main_alg (stochastic kinetic energy backscatter) with the
// finite-difference options, stph_fp_main_alg (the spectral forcing pattern),
// and the start-of-run set-up in gungho_init_fields (random_seed_gen_alg and
// the power laws). The kernels are in physics/stph.
//
// The forcing pattern draws from gfortran's RANDOM_NUMBER stream, which only
// this scheme uses once the run has started: the generator is seeded once
// from the start date and kept for the run.
//
// The fields are the store's host arrays (atm_fields.hpp). The loops run the
// cells in order, as the Fortran's PSy layer does, since several kernels
// write dofs that neighbouring cells share.
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <Kokkos_Core.hpp>

#include "applications/gungho_model/atm_physics.hpp"
#include "applications/gungho_model/column_physics.hpp"
#include "applications/gungho_model/ffsl.hpp"
#include "applications/gungho_model/ffsl_kernels.hpp"
#include "applications/gungho_model/lam_kernels.hpp"
#include "applications/gungho_model/physics.hpp"
#include "applications/gungho_model/physics_kernels.hpp"
#include "applications/gungho_model/skeb_kernels.hpp"
#include "applications/gungho_model/time_axis.hpp"
#include "support/gfortran_random.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/parallel.hpp"
#include "science/physics_schemes/stph/stph_kernels.hpp"
#include "science/physics_schemes/um/modules/level_heights_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "jules/host/stochastic_physics_run_mod.hpp"
#include "jules/modules/jules_surface_types_mod.hpp"
#include "components/science/builtins.hpp"
#include "science/gungho/dynamics_kernels.hpp"
#include "components/science/coordinates.hpp"
#include "science/gungho/idealised.hpp"
#include "components/science/intergrid.hpp"
#include "components/science/kernels.hpp"
#include "components/science/mass_matrix_solver.hpp"
#include "components/science/operators.hpp"

namespace gungho_model {

using namespace atm;
using lfric::FsKind;
namespace stph = lfric::physics::stph;

namespace {
constexpr double pi = 3.141592653589793238462643383279502884197;  // constants_mod's PI
const std::string mr_v = "mr(imr_v)";                               // the store's vapour
}

struct StphState {
  std::optional<lfric::GfortranRandom> rng;
  int dim = 0;  // stph_spectral_dim
  // spectral coefficients and power laws, index n - 1 for the Fortran's n
  std::vector<double> spt_c, spt_s, spt_pl, skeb_c, skeb_s, skeb_pl;
  std::vector<double> pnm;              // get_Pnm_star's table, stride dim per cell (one value more at the end)
  std::vector<double> lat_w3, lon_w3;   // get_latitude_fv / get_longitude_fv on the 2D mesh's W3 (by its dofs)
  std::vector<double> lat_w2;           // ... and on its W2
  std::shared_ptr<const lfric::FunctionSpace> w3_2d, w2_2d;
  std::vector<double> rmult_w0, rmult_w1;  // get_rmultiplicity_fv
  std::optional<lfric::Operator> div_h, project_w3_to_w1;  // the finite-element SKEB options' operators, built on first use
  Fld dx_at_w2, da_at_w2, panel_id;     // panel_id laid out as a W3 field (its value in every layer)
  int level2km = 0, model_wavenumber_max = 0;
  std::vector<std::int32_t> blpert_area;  // blpert: 1 in the owned columns that may be perturbed
  // the random-parameter scheme's time-correlated random values (modeldb's rp_*_rand), by RpRand
  bool rp = false;
  std::array<double, 14> rp_rand{};
};

namespace {

// A field of the store's kind in a space of the model, zeroed.
Fld make_field(const std::string& name, std::shared_ptr<const lfric::FunctionSpace> fs) {
  Fld f;
  f.name = name;
  f.fs = std::move(fs);
  f.ndf = f.fs->ndf();
  f.nlay = f.fs->nlayers();
  f.r.assign(std::size_t(f.fs->undf()), 0.0);
  return f;
}

// The cell's 1-based dofmap.
std::vector<int32_t> cmap(const lfric::FunctionSpace& fs, int c) {
  std::vector<int32_t> m(fs.ndf());
  for (int df = 0; df < fs.ndf(); ++df) m[df] = fs.dofmap_host(c, df) + 1;
  return m;
}

// A cell's stencil dofmap, (ndf, stencil cell) 1-based, and its size.
struct CellStencil {
  std::vector<int32_t> map;
  int size = 0;
};
CellStencil stencil(const lfric::StencilDofmap& st, int ndf, int c) {
  const auto ls = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), st.local_size);
  const auto dm = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), st.dofmap);
  CellStencil s;
  s.size = ls(c);
  s.map.assign(std::size_t(ndf) * s.size, 0);
  for (int m = 0; m < s.size; ++m)
    for (int df = 0; df < ndf; ++df) s.map[df + std::size_t(ndf) * m] = dm(c, m, df) + 1;
  return s;
}

std::vector<double> host_copy(const lfric::Field& f) {
  const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.data());
  return std::vector<double>(h.data(), h.data() + h.extent(0));
}

// Brings the field's halo up to date to depth 1 (a no-op on one process).
void exchange(Store& store, Fld& f) {
  if (store.nhalo1 == store.nowned) return;
  lfric::Field tmp(f.fs, f.name);
  auto d = tmp.data();
  double* v = f.r.data();
  for (std::size_t b = 0; b < f.r.size(); ++b) d(b) = v[b];
  tmp.halo_exchange(1);
  for (std::size_t b = 0; b < f.r.size(); ++b) v[b] = d(b);
}

void inc_X_plus_bY(Fld& x, double b, const Fld& y) {
  const double* yv = y.r.data();
  double* xv = x.r.data();
  for (std::size_t k = 0; k < x.r.size(); ++k) xv[k] = xv[k] + b * yv[k];
}
void inc_X_times_Y(Fld& x, const Fld& y) {
  const double* yv = y.r.data();
  double* xv = x.r.data();
  for (std::size_t k = 0; k < x.r.size(); ++k) xv[k] = xv[k] * yv[k];
}
void a_times_X(Fld& z, double a, const Fld& x) {
  const double* xv = x.r.data();
  double* zv = z.r.data();
  for (std::size_t k = 0; k < z.r.size(); ++k) zv[k] = a * xv[k];
}
void inc_X_powreal_a(Fld& x, double a) {
  for (double& v : x.r) v = std::pow(v, a);
}
void setval_c(Fld& x, double v) { std::fill(x.r.begin(), x.r.end(), v); }

// compute_latlon on the sphere at the space's nodal points of the 2D mesh: the prime mesh's chi in the bottom layer,
// evaluated there, then chi2llr (as AtmPhysics::geometry for the W3 latitude), in the nc cells the physics covers.
void latlon_2d(Model& m, const lfric::FunctionSpace& fs2d, int nc, std::vector<double>& lat, std::vector<double>& lon) {
  const lfric::Coordinates& cc = m.coordinates;
  if (!m.meshes.prime->is_spherical() || cc.transform.xyz || cc.transform.to_stretch)
    throw std::runtime_error("stochastic physics: the latitude is ported for native spherical coordinates only");
  for (const lfric::Field& g : cc.chi) lfric::ops::exchange_if_dirty(g);
  lfric::ops::exchange_if_dirty(cc.panel_id);
  const std::vector<double> chi1 = host_copy(cc.chi[0]), chi2 = host_copy(cc.chi[1]), chi3 = host_copy(cc.chi[2]),
                            pid = host_copy(cc.panel_id);
  const lfric::FunctionSpace& wx = cc.chi[0].fs();
  std::vector<std::array<double, 3>> nodes;
  for (int df = 0; df < fs2d.ndf(); ++df) nodes.push_back(fs2d.nodal_coords(df));
  const auto basis = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx.basis_at(nodes, false));
  lat.assign(std::size_t(fs2d.undf()), 0.0);
  lon.assign(std::size_t(fs2d.undf()), 0.0);
  for (int c = 0; c < nc; ++c) {
    const int ipanel = static_cast<int>(pid[cc.panel_id.fs().dofmap_host(c, 0)]);
    for (int dfn = 0; dfn < fs2d.ndf(); ++dfn) {
      double a = 0.0, b = 0.0, h = 0.0;
      for (int df = 0; df < wx.ndf(); ++df) {
        a = a + chi1[wx.dofmap_host(c, df)] * basis(0, df, dfn);
        b = b + chi2[wx.dofmap_host(c, df)] * basis(0, df, dfn);
        h = h + chi3[wx.dofmap_host(c, df)] * basis(0, df, dfn);
      }
      double lo, la, r;
      lfric::kernels::chi2llr(cc.transform, a, b, h, ipanel, lo, la, r);
      lat[fs2d.dofmap_host(c, dfn)] = la;
      lon[fs2d.dofmap_host(c, dfn)] = lo;
    }
  }
}

// get_rmultiplicity_fv: one over the number of cells sharing each dof.
std::vector<double> rmultiplicity(Model& m, FsKind kind) {
  const auto fs = m.fs(kind);
  const lfric::Field mult(fs, "multiplicity"), ones(fs, "ones"), r(fs, "rmultiplicity");
  lfric::builtins::setval_c(mult, 0.0);
  lfric::builtins::setval_c(ones, 1.0);
  lfric::psy::invoke(lfric::kernels::multiplicity_kernel{}, mult);
  lfric::builtins::X_divideby_Y(r, ones, mult);
  return host_copy(r);
}

// random_seed_gen_alg: the seed from the date (xios_get_current_date at the start of the run) and the ensemble
// member, as eight values of iarg times gfortran's first eight random numbers from a seed of iarg in every element.
std::array<int32_t, 8> random_seed_gen(const std::string& start, int32_t ensemble_number) {
  int year = 0, month = 0, day = 0, hour = 0, minute = 0, second = 0;
  if (std::sscanf(start.c_str(), "%d-%d-%d %d:%d:%d", &year, &month, &day, &hour, &minute, &second) < 5)
    throw std::runtime_error("stochastic physics: cannot read the calendar start '" + start + "'");
  hour = hour + 1;
  const int32_t milli_ensemble_number = ensemble_number + 100;
  year = year - 100 * int32_t(std::lround(0.01 * year));  // nint
  const int32_t julian = day - 32075 + 1461 * (year + 4800 + (month - 14) / 12) / 4 +
                         367 * (month - 2 - (month - 14) / 12 * 12) / 12 -
                         3 * ((year + 4900 + (month - 14) / 12) / 100) / 4;
  const double x = double(julian * 1000) + std::pow(double(milli_ensemble_number), 2.86) +
                   std::pow(double(ensemble_number), 3.79) + std::pow(double(hour), 5.12) +
                   std::pow(double(minute), 3.24);
  int32_t iarg = int32_t(x);  // int(): truncation
  const int32_t max_iarg = int32_t(std::floor(std::sqrt(double(2147483647))));
  iarg = iarg % max_iarg;  // mod (the sign of iarg)
  iarg = std::max(iarg, 256);
  lfric::GfortranRandom g(iarg);
  std::array<int32_t, 8> seed{};
  for (int i = 0; i < 8; ++i) seed[i] = int32_t(double(iarg) * g.next());
  return seed;
}

// The random-parameter scheme's values, in stph_rp_init_alg's order.
enum RpRand {
  rp_bl_a_ent_1, rp_bl_cld_top_diffusion, rp_bl_mix, rp_bl_stab, rp_lsfc_albedo, rp_lsfc_lai_mult,
  rp_lsfc_orog_drag_param, rp_lsfc_z0hm_pft, rp_lsfc_z0v, rp_mp_fxd_cld_num, rp_mp_fspd, rp_mp_mp_czero, rp_mp_mpof,
  rp_mp_ndrop_surf
};

// rp_update_alg
double rp_update(double rand_no, double param_min, double param_max, double param_0) {
  if (rand_no < 0.0) return param_0 + (param_0 - param_min) * rand_no;
  return param_0 + (param_max - param_0) * rand_no;
}

// stph_time_corr_pert_alg
void time_corr_pert(double mu, double rand_numb, double shock_amp, double pert_min, double pert_max, double& pert) {
  const double rand_mult = 2.0 * rand_numb - 1.0;
  pert = mu * pert + std::sqrt(1.0 - mu * mu) * rand_mult * shock_amp;
  if (pert > pert_max) pert = 2.0 * pert_max - pert;
  if (pert < pert_min) pert = 2.0 * pert_min - pert;
}

std::string es16(double x) {
  char b[32];
  std::snprintf(b, sizeof b, "%16.8E", x);
  return b;
}

}  // namespace

// um_physics_init: the random-parameter (RP2b) settings, from the stochastic_physics namelist.
void random_parameters_module_init(const lfric::NamelistFile& n) {
  namespace rp = lfric::physics::stochastic_physics_run_mod;
  if (n.get_string("section_choice", "stochastic_physics", "none") != "um" ||
      !n.get_logical("stochastic_physics", "use_random_parameters", false))
    return;
  if (n.get_logical("jules_surface", "l_urban2t", false))
    throw std::runtime_error("random parameters with l_urban2t (rp_lsfc_z0_urban_mult) not ported");
  if (n.get_logical("stochastic_physics", "rp_cycle_in", false) || n.get_logical("stochastic_physics", "rp_cycle_out", false))
    throw std::runtime_error("random parameters: rp_cycle_in / rp_cycle_out not ported");
  rp::l_rp2 = true;
  rp::i_rp_scheme = rp::i_rp2b;
  const auto three = [&](const char* key) {
    const std::vector<double> v = n.get_real_list("stochastic_physics", key);
    if (v.size() != 3) throw std::runtime_error(std::string("random parameters: ") + key + " needs three values");
    return rp::Rp{{v[0], v[1], v[2]}};
  };
  rp::a_ent_1_rp = three("rp_bl_a_ent_1");
  rp::a_ent_shr_rp = n.get_real("stochastic_physics", "rp_bl_a_ent_shr");
  rp::a_ent_shr_rp_max = n.get_real("stochastic_physics", "rp_bl_a_ent_shr_max");
  rp::cbl_mix_fac_rp = three("rp_bl_cbl_mix_fac");
  rp::cs_rp = three("rp_bl_smag_coef");
  rp::fxd_cld_num_rp = three("rp_mp_fxd_cld_num");
  rp::g0_rp = three("rp_bl_stable_ri_coef");
  rp::g1_rp = three("rp_bl_cld_top_diffusion");
  rp::ice_fspd_rp = three("rp_mp_ice_fspd");
  rp::lambda_min_rp = three("rp_bl_min_mix_length");
  rp::m_ci_rp = three("rp_mp_ci");
  rp::mp_czero_rp = three("rp_mp_mp_czero");
  rp::mpof_rp = three("rp_mp_mpof");
  rp::ndrop_surf_rp = three("rp_mp_ndrop_surf");
  rp::orog_drag_param_rp = three("rp_lsfc_orog_drag_param");
  rp::par_mezcla_rp = three("rp_bl_neutral_mix_length");
  rp::ricrit_rp = three("rp_bl_ricrit");
  rp::snow_fspd_rp = three("rp_mp_snow_fspd");
  rp::z0_soil_rp = three("rp_lsfc_z0_soil");
  rp::z0hm_soil_rp = three("rp_lsfc_z0hm_soil");
  // (x1r_rp and zhloc_depth_fac_rp are not set: UPSTREAM_ISSUES N18)
  const std::vector<double> z0hm = n.get_real_list("stochastic_physics", "rp_lsfc_z0hm_pft");
  const auto pft = [&](const char* key) {
    const std::vector<double> v = n.get_real_list("stochastic_physics", key);
    if (v.size() < z0hm.size()) throw std::runtime_error(std::string("random parameters: ") + key + " is short");
    return v;
  };
  const std::vector<double> alnir = pft("rp_lsfc_alnir"), alpar = pft("rp_lsfc_alpar"), omega = pft("rp_lsfc_omega"),
                            omnir = pft("rp_lsfc_omnir"), z0v = pft("rp_lsfc_z0v");
  const double lai_mult = n.get_real("stochastic_physics", "rp_lsfc_lai_mult");
  for (std::size_t i = 0; i < z0hm.size(); ++i) {
    rp::alnir_rp[i] = alnir[i];
    rp::alpar_rp[i] = alpar[i];
    rp::lai_mult_rp[i] = lai_mult;
    rp::omega_rp[i] = omega[i];
    rp::omnir_rp[i] = omnir[i];
    rp::z0hm_pft_rp[i] = z0hm[i];
    rp::z0v_rp[i] = z0v[i];
  }
}

// stph_rp_main_alg: every rp_callfreq seconds, the random values take a time-correlated step and the parameters
// move between their minimum and maximum with them. The three-entry arrays of stochastic_physics_run_mod are set
// whole to the perturbed value, as the Fortran's assignments do (UPSTREAM_ISSUES N19).
void AtmPhysics::random_parameters(int timestep) {
  if (!stph_ || !stph_->rp) return;
  namespace rp = lfric::physics::stochastic_physics_run_mod;
  StphState& st = *stph_;
  const lfric::NamelistFile& n = nml_;
  const char* g = "stochastic_physics";
  const double dt = model_.settings.dt;
  const int callfreq = n.get_int(g, "rp_callfreq");
  const int32_t lead_time = int32_t(dt * (timestep - 1));
  if (lead_time % callfreq != 0) return;
  lfric::log_event("gungho_driver: Running Random Parameter Scheme");
  const int npft = lfric::physics::jules_surface_types_mod::npft;
  const double mu = 1.0 - (callfreq / n.get_real(g, "rp_decorr_ts"));
  constexpr double shock_amp = 2.0, rand_max = 1.0, rand_min = -1.0;
  std::vector<double> r(std::size_t(n.get_int(g, "rp_ran_max")));
  for (double& x : r) x = st.rng->next();
  std::size_t c = 0;
  auto& rr = st.rp_rand;
  const auto list = [&](const char* key) { return n.get_real_list(g, key); };
  const auto debug = [&](const std::string& name, double pert, double p0) {
    lfric::log_event("stph_rp_main: " + name + ": " + es16(pert) + es16(p0), lfric::LogLevel::Debug);
  };
  // (index 0, 1, 2 for the minimum, the value and the maximum)
  const auto upd3 = [&](double rnd, const std::vector<double>& v, const std::string& name) {
    const double p = rp_update(rnd, v[0], v[2], v[1]);
    debug(name, p, v[1]);
    return p;
  };

  const double lai_mult = n.get_real(g, "rp_lsfc_lai_mult"), lai_min = n.get_real(g, "rp_lsfc_lai_mult_min"),
               lai_max = n.get_real(g, "rp_lsfc_lai_mult_max");
  const double lai_mult_pert_prev = rp_update(rr[rp_lsfc_lai_mult], lai_min, lai_max, lai_mult);

  time_corr_pert(mu, r[c++], shock_amp, rand_min, rand_max, rr[rp_bl_a_ent_1]);
  const double a_ent_1 = upd3(rr[rp_bl_a_ent_1], list("rp_bl_a_ent_1"), "rp_bl_a_ent_1");
  time_corr_pert(mu, r[c++], shock_amp, rand_min, rand_max, rr[rp_bl_cld_top_diffusion]);
  const double cld_top_diffusion =
      upd3(rr[rp_bl_cld_top_diffusion], list("rp_bl_cld_top_diffusion"), "rp_bl_cld_top_diffusion");
  time_corr_pert(mu, r[c++], shock_amp, rand_min, rand_max, rr[rp_bl_mix]);
  const double cbl_mix_fac = upd3(rr[rp_bl_mix], list("rp_bl_cbl_mix_fac"), "rp_bl_cbl_mix_fac");
  const double min_mix_length = upd3(rr[rp_bl_mix], list("rp_bl_min_mix_length"), "rp_bl_min_mix_length");
  const double neutral_mix_length =
      upd3(rr[rp_bl_mix], list("rp_bl_neutral_mix_length"), "rp_bl_neutral_mix_length");
  const double smag_coef = upd3(rr[rp_bl_mix], list("rp_bl_smag_coef"), "rp_bl_smag_coef");
  time_corr_pert(mu, r[c++], shock_amp, rand_min, rand_max, rr[rp_bl_stab]);
  const double stable_ri_coef = upd3(rr[rp_bl_stab], list("rp_bl_stable_ri_coef"), "rp_bl_stable_ri_coef");
  const double ricrit = upd3(rr[rp_bl_stab], list("rp_bl_ricrit"), "rp_bl_ricrit");
  time_corr_pert(mu, r[c++], shock_amp, rand_min, rand_max, rr[rp_mp_fxd_cld_num]);
  const double fxd_cld_num = upd3(rr[rp_mp_fxd_cld_num], list("rp_mp_fxd_cld_num"), "rp_mp_fxd_cld_num");
  time_corr_pert(mu, r[c++], shock_amp, rand_min, rand_max, rr[rp_mp_fspd]);
  const double ice_fspd = upd3(rr[rp_mp_fspd], list("rp_mp_ice_fspd"), "rp_mp_ice_fspd");
  const double snow_fspd = upd3(rr[rp_mp_fspd], list("rp_mp_snow_fspd"), "rp_mp_snow_fspd");
  time_corr_pert(mu, r[c++], shock_amp, rand_min, rand_max, rr[rp_mp_mp_czero]);
  const double mp_czero = upd3(rr[rp_mp_mp_czero], list("rp_mp_mp_czero"), "rp_mp_mp_czero");
  time_corr_pert(mu, r[c++], shock_amp, rand_min, rand_max, rr[rp_mp_mpof]);
  const double mpof = upd3(rr[rp_mp_mpof], list("rp_mp_mpof"), "rp_mp_mpof");
  // (without droplet_tpr the Fortran assigns an undefined value to ndrop_surf_rp: UPSTREAM_ISSUES N20)
  if (!n.get_logical("microphysics", "droplet_tpr", false))
    throw std::runtime_error("random parameters without droplet_tpr not ported");
  time_corr_pert(mu, r[c++], shock_amp, rand_min, rand_max, rr[rp_mp_ndrop_surf]);
  const double ndrop_surf = upd3(rr[rp_mp_ndrop_surf], list("rp_mp_ndrop_surf"), "rp_mp_ndrop_surf");

  time_corr_pert(mu, r[c++], shock_amp, rand_min, rand_max, rr[rp_lsfc_albedo]);
  std::vector<double> alnir(npft), alpar(npft), omnir(npft), omega(npft), z0hm_pft(npft), z0v(npft);
  {
    const auto x = list("rp_lsfc_alnir"), xmin = list("rp_lsfc_alnir_min"), xmax = list("rp_lsfc_alnir_max");
    const auto p = list("rp_lsfc_alpar"), pmin = list("rp_lsfc_alpar_min"), pmax = list("rp_lsfc_alpar_max");
    const auto o = list("rp_lsfc_omnir"), omin = list("rp_lsfc_omnir_min"), omax = list("rp_lsfc_omnir_max");
    const auto w = list("rp_lsfc_omega"), wmin = list("rp_lsfc_omega_min"), wmax = list("rp_lsfc_omega_max");
    const double a = rr[rp_lsfc_albedo];
    for (int i = 0; i < npft; ++i) {
      alnir[i] = rp_update(a, xmin[i], xmax[i], x[i]);
      alpar[i] = rp_update(a, pmin[i], pmax[i], p[i]);
      omnir[i] = rp_update(a, omin[i], omax[i], o[i]);
      omega[i] = rp_update(a, wmin[i], wmax[i], w[i]);
    }
  }
  time_corr_pert(mu, r[c++], shock_amp, rand_min, rand_max, rr[rp_lsfc_lai_mult]);
  const double lai_mult_pert = rp_update(rr[rp_lsfc_lai_mult], lai_min, lai_max, lai_mult);
  debug("rp_lsfc_lai_mult", lai_mult_pert, lai_mult);
  time_corr_pert(mu, r[c++], shock_amp, rand_min, rand_max, rr[rp_lsfc_orog_drag_param]);
  const double orog_drag_param =
      upd3(rr[rp_lsfc_orog_drag_param], list("rp_lsfc_orog_drag_param"), "rp_lsfc_orog_drag_param");
  time_corr_pert(mu, r[c++], shock_amp, rand_min, rand_max, rr[rp_lsfc_z0hm_pft]);
  {
    const auto x = list("rp_lsfc_z0hm_pft"), xmin = list("rp_lsfc_z0hm_pft_min"), xmax = list("rp_lsfc_z0hm_pft_max");
    for (int i = 0; i < npft; ++i) z0hm_pft[i] = rp_update(rr[rp_lsfc_z0hm_pft], xmin[i], xmax[i], x[i]);
  }
  const double z0hm_soil = upd3(rr[rp_lsfc_z0hm_pft], list("rp_lsfc_z0hm_soil"), "rp_lsfc_z0hm_soil");
  time_corr_pert(mu, r[c++], shock_amp, rand_min, rand_max, rr[rp_lsfc_z0v]);
  const bool spec_veg_z0 = n.get_logical("jules_vegetation", "l_spec_veg_z0", false);
  if (spec_veg_z0) {
    const auto x = list("rp_lsfc_z0v"), xmin = list("rp_lsfc_z0v_min"), xmax = list("rp_lsfc_z0v_max");
    for (int i = 0; i < npft; ++i) z0v[i] = rp_update(rr[rp_lsfc_z0v], xmin[i], xmax[i], x[i]);
  }
  const double z0_soil = upd3(rr[rp_lsfc_z0v], list("rp_lsfc_z0_soil"), "rp_lsfc_z0_soil");

  // the leaf area index: the previous multiplier undone, the new one applied
  {
    Fld& lai = store["leaf_area_index"];
    for (double& x : lai.r) x = x / lai_mult_pert_prev;
    for (double& x : lai.r) x = lai_mult_pert * x;
  }

  const auto all = [](double v) { return rp::Rp{{v, v, v}}; };
  rp::a_ent_1_rp = all(a_ent_1);
  rp::cbl_mix_fac_rp = all(cbl_mix_fac);
  rp::cs_rp = all(smag_coef);
  rp::fxd_cld_num_rp = all(fxd_cld_num);
  rp::g0_rp = all(stable_ri_coef);
  rp::g1_rp = all(cld_top_diffusion);
  rp::ice_fspd_rp = all(ice_fspd);
  rp::lambda_min_rp = all(min_mix_length);
  rp::mp_czero_rp = all(mp_czero);
  rp::mpof_rp = all(mpof);
  rp::ndrop_surf_rp = all(ndrop_surf);
  rp::orog_drag_param_rp = all(orog_drag_param);
  rp::par_mezcla_rp = all(neutral_mix_length);
  rp::ricrit_rp = all(ricrit);
  rp::snow_fspd_rp = all(snow_fspd);
  rp::z0_soil_rp = all(z0_soil);
  rp::z0hm_soil_rp = all(z0hm_soil);
  for (int i = 0; i < npft; ++i) {
    rp::alnir_rp[i] = alnir[i];
    rp::alpar_rp[i] = alpar[i];
    rp::lai_mult_rp[i] = lai_mult_pert;
    rp::omega_rp[i] = omega[i];
    rp::omnir_rp[i] = omnir[i];
    rp::z0hm_pft_rp[i] = z0hm_pft[i];
    if (spec_veg_z0) rp::z0v_rp[i] = z0v[i];
  }
}

namespace {
}  // namespace

void AtmPhysics::stochastic_physics_init() {
  Model& m = model_;
  const lfric::NamelistFile& n = nml_;
  const bool use_rp = n.get_logical("stochastic_physics", "use_random_parameters", false);
  if (!n.get_logical("stochastic_physics", "use_spt", false) && !n.get_logical("stochastic_physics", "use_skeb", false) &&
      n.get_string("stochastic_physics", "blpert_type", "off") == "off" && !use_rp)
    return;
  // (SPT reads the microphysics' vapour increment, which mphys_alg copies into dmv_mphys; init_microphysics_fields
  // zeroes it)
  if (!store.has("dmv_mphys")) setval_c(store.create_like("dmv_mphys", store["theta"]), 0.0);
  auto st = std::make_shared<StphState>();
  const int nmax = n.get_int("stochastic_physics", "stph_n_max");
  const int nmin = n.get_int("stochastic_physics", "stph_n_min");
  st->dim = (nmax + 1) * (nmax + 2) / 2 - 1;
  const int dim = st->dim;
  const double dt = m.settings.dt;
  const bool use_spt = n.get_logical("stochastic_physics", "use_spt", false);
  const bool use_skeb = n.get_logical("stochastic_physics", "use_skeb", false);
  const int32_t ens = (use_spt || use_skeb || use_rp) ? n.get_int("stochastic_physics", "ens_memb") : 0;
  // (xios_get_current_date: a restart's clock starts at its first step; it makes the random parameters again from there, then
  // read_checkpoint_physics puts the checkpoint's seed)
  std::string start = n.get_string("time", "calendar_start", "");
  if (m.config.io.checkpoint_read) {
    const ancil::Date d = ancil::date_from_seconds(ancil::parse_date(start).seconds() + static_cast<double>(m.timestep) * dt);
    char date[64];
    const int sod = static_cast<int>(d.sod);
    std::snprintf(date, sizeof date, "%04d-%02d-%02d %02d:%02d:%02d", d.year, d.month, d.day, sod / 3600, sod / 60 % 60, sod % 60);
    start = date;
  }
  const std::array<int32_t, 8> ranseed = random_seed_gen(start, ens);
  if (use_rp) {
    // stph_rp_init_alg, from the seed just put: rp_ran_max numbers, the first fourteen made into [-1, 1)
    lfric::GfortranRandom g(ranseed);
    std::vector<double> r(std::size_t(n.get_int("stochastic_physics", "rp_ran_max")));
    for (double& x : r) x = g.next();
    for (std::size_t k = 0; k < st->rp_rand.size(); ++k) st->rp_rand[k] = 2.0 * r[k] - 1.0;
    st->rp = true;
  }
  // (and the seed is put again for the schemes in the time steps)
  st->rng.emplace(ranseed);
  for (auto* v : {&st->spt_c, &st->spt_s, &st->spt_pl, &st->skeb_c, &st->skeb_s, &st->skeb_pl}) v->assign(dim, 0.0);

  if (use_spt) {
    // spt_init_power_law (planet_radius of the extrusion namelist)
    const double radius = n.get_real("extrusion", "planet_radius");
    const double alpha = 1 - std::exp(-dt / n.get_real("stochastic_physics", "spt_decorrelation_time"));
    const double Lbeta = 500e3;
    const double beta = 0.5 * std::pow(Lbeta / radius, 2.0);
    double gamma = 1.0 / (2.0 - alpha);
    for (int k = 1; k <= nmax; ++k)
      gamma = gamma + double(2 * k + 1) / (1 - 0.5 * alpha) * std::exp(-(2 * beta * k * (k + 1)));
    const double sigma = 1.0 / std::sqrt(12.0);
    int n_row = 0;
    for (int k = 1; k <= nmax; ++k) {
      n_row = n_row + k;
      for (int mm = 0; mm <= k; ++mm)
        st->spt_pl[n_row + mm - 1] = std::exp(-(beta * k * (k + 1))) / (sigma * std::sqrt(gamma));
    }
  }
  if (use_skeb) {
    // skeb_init_power_law (planet_radius of planet_constants_mod)
    lfric::physics::planet_constants_mod::init(n);
    const double P = -1.27, TWOP_P1 = 2.0 * P + 1.0, FOUR_ON_VAR = 48.0;
    const double alpha = 1 - std::exp(-dt / n.get_real("stochastic_physics", "skeb_decorrelation_time"));
    const double backscatter = n.get_real("stochastic_physics", "skeb_total_backscatter");
    double gamma = 0.0;
    for (int k = nmin; k <= nmax; ++k) gamma = gamma + double((k + 1) * (2 * k + 1)) * std::pow(double(k), TWOP_P1);
    gamma = gamma / alpha;
    int n_row = 0;
    for (int k = 1; k <= nmin - 1; ++k) n_row = n_row + k;
    const double spl_coeff = lfric::physics::planet_constants_mod::planet_radius *
                             std::sqrt(FOUR_ON_VAR * pi * backscatter / (dt * gamma));
    for (int k = nmin; k <= nmax; ++k) {
      n_row = n_row + k;
      for (int mm = 0; mm <= k; ++mm) st->skeb_pl[n_row + mm - 1] = spl_coeff * std::pow(double(k), P);
    }
  }
  stph_ = st;
}

// The values the persistor checkpoints (gungho_model_mod): the seed array, and the spectral arrays of SPT and SKEB.
namespace {
std::vector<double>* stph_array(StphState& st, const std::string& name) {
  if (name == "spt_spectral_coeffc") return &st.spt_c;
  if (name == "spt_spectral_coeffs") return &st.spt_s;
  if (name == "spt_power_law") return &st.spt_pl;
  if (name == "skeb_spectral_coeffc") return &st.skeb_c;
  if (name == "skeb_spectral_coeffs") return &st.skeb_s;
  if (name == "skeb_power_law") return &st.skeb_pl;
  return nullptr;
}
}  // namespace

std::vector<double> AtmPhysics::stph_value(const std::string& name) const {
  if (!stph_) throw std::runtime_error("checkpoint: the stochastic physics is not set up for " + name);
  if (name == "random_seed") {
    const std::array<int32_t, 8> seed = stph_->rng->get();
    return std::vector<double>(seed.begin(), seed.end());
  }
  const std::vector<double>* a = stph_array(*stph_, name);
  if (!a) throw std::runtime_error("checkpoint: no stochastic physics value " + name);
  return *a;
}

void AtmPhysics::stph_set_value(const std::string& name, const std::vector<double>& values) {
  if (!stph_) throw std::runtime_error("checkpoint: the stochastic physics is not set up for " + name);
  if (name == "random_seed") {
    if (values.size() != 8) throw std::runtime_error("checkpoint: random_seed has not 8 values");
    std::array<int32_t, 8> seed{};
    for (int i = 0; i < 8; ++i) seed[i] = static_cast<int32_t>(std::lround(values[i]));  // (int() of the double: exact)
    stph_->rng->put(seed);
    return;
  }
  std::vector<double>* a = stph_array(*stph_, name);
  if (!a) throw std::runtime_error("checkpoint: no stochastic physics value " + name);
  if (values.size() != a->size())
    throw std::runtime_error("checkpoint: " + name + " has " + std::to_string(values.size()) + " values, expected " +
                             std::to_string(a->size()));
  *a = values;
}

// The constants the schemes read, made on first use.
void AtmPhysics::stochastic_physics_geometry() {
  Model& m = model_;
  StphState& st = *stph_;
  if (st.w3_2d) return;
  const int nmax = nml_.get_int("stochastic_physics", "stph_n_max");
  st.w3_2d = m.spaces.get_fs(m.meshes.twod, 0, 0, FsKind::W3);
  st.w2_2d = m.spaces.get_fs(m.meshes.twod, 0, 0, FsKind::W2);
  std::vector<double> unused;
  latlon_2d(m, *st.w3_2d, store.ncells, st.lat_w3, st.lon_w3);
  latlon_2d(m, *st.w2_2d, store.ncells, st.lat_w2, unused);
  // get_Pnm_star: zeroed, then the owned cells in order (UPSTREAM_ISSUES N14: each cell's last value lands on the
  // next cell's first, and the last owned cell's beyond them all)
  st.pnm.assign(std::size_t(store.ncells) * st.dim + 1, 0.0);
  for (int c = 0; c < store.nowned; ++c) {
    const int32_t map_sp = c * st.dim + 1;
    const int32_t map_2d = st.w3_2d->dofmap_host(c, 0) + 1;
    stph::get_Pnm_star_code(st.pnm.data(), st.lat_w3.data(), nmax, &map_sp, &map_2d);
  }
  st.rmult_w0 = rmultiplicity(m, FsKind::W0);
  st.rmult_w1 = rmultiplicity(m, FsKind::W1);
  // get_dx_at_w2 = detj_at_w2 / dA_at_w2, get_dA_at_w2
  st.dx_at_w2 = make_field("dx_at_w2", m.fs(FsKind::W2));
  st.da_at_w2 = make_field("dA", m.fs(FsKind::W2));
  import_field(st.dx_at_w2, get_detj_at_w2(m), store.ncells);
  import_field(st.da_at_w2, m.physics->da_at_w2, store.ncells);
  for (std::size_t k = 0; k < st.dx_at_w2.r.size(); ++k) st.dx_at_w2.r[k] = st.dx_at_w2.r[k] / st.da_at_w2.r[k];
  // get_panel_id, as a W3 field
  {
    st.panel_id = make_field("panel_id", m.fs(FsKind::W3));
    const std::vector<double> pid = host_copy(m.coordinates.panel_id);
    const lfric::FunctionSpace& w3 = *st.panel_id.fs;
    for (int c = 0; c < store.ncells; ++c)
      for (int k = 0; k < w3.nlayers(); ++k)
        st.panel_id.r[w3.dofmap_host(c, 0) + k] = pid[m.coordinates.panel_id.fs().dofmap_host(c, 0)];
  }
  // um_domain_init: the first level above 2 km, and the largest wavenumber the mesh resolves
  {
    const double domain_height = nml_.get_real("extrusion", "domain_height");
    const auto& eta = lfric::physics::level_heights_mod::eta_theta_levels;
    int k = 1;
    while (domain_height * eta[k] < 2000.0) {
      k = k + 1;
      if (k > int(eta.size()) - 1) throw std::runtime_error("stochastic physics: the top level must be above 2 km for SKEB");
    }
    st.level2km = k;
    const double n_cells = lfric::parallel::global_sum(double(store.nowned));
    const int n_panels = m.meshes.prime->is_spherical() ? 6 : 1;
    const int cells_per_side = int(std::lround(std::sqrt(double(int(n_cells) / n_panels))));
    st.model_wavenumber_max = n_panels > 1 ? 2 * cells_per_side : cells_per_side / 2;
  }
}

// The Fortran's dx_at_w2 is one field: an exchange elsewhere gives the faces shared with another process the owner's values here too
void AtmPhysics::stph_dx_exchanged(const lfric::Field& dx_at_w2) {
  if (!stph_ || stph_->dx_at_w2.r.empty()) return;
  const std::vector<double> dx = host_copy(dx_at_w2);
  std::copy(dx.begin(), dx.begin() + dx_at_w2.fs().last_dof_annexed(), stph_->dx_at_w2.r.begin());
}

// stph_fp_main_alg: the coefficients move on by a step of the AR(1) process, then the pattern at levels
// level_bottom..level_top of fp (cells' columns from map_hgt(1)) is their sum over the wavenumbers.
void AtmPhysics::stochastic_forcing_pattern(int level_bottom, int level_top, int level_offset, int wavenumber_min,
                                            int wavenumber_max, double alpha, const std::vector<double>& power_law,
                                            std::vector<double>& coeffc, std::vector<double>& coeffs, Fld& fp) {
  StphState& st = *stph_;
  const int dim = st.dim;
  std::vector<double> rc(dim), rs(dim);
  for (double& x : rc) x = st.rng->next();
  for (double& x : rs) x = st.rng->next();
  for (int k = 0; k < dim; ++k) {
    coeffc[k] = (1 - alpha) * coeffc[k] + std::sqrt(alpha) * power_law[k] * (rc[k] - 0.5);
    coeffs[k] = (1 - alpha) * coeffs[k] + std::sqrt(alpha) * power_law[k] * (rs[k] - 0.5);
  }
  // coeff*_phase(level_top, dim), column-major (levels below level_bottom are never read)
  std::vector<double> cphase(std::size_t(level_top) * dim, 0.0), sphase(std::size_t(level_top) * dim, 0.0);
  const double domain_height = nml_.get_real("extrusion", "domain_height");
  const auto& eta = lfric::physics::level_heights_mod::eta_theta_levels;
  int n_row = 0;
  for (int n = 1; n <= wavenumber_min - 1; ++n) n_row = n_row + n;
  for (int n = wavenumber_min; n <= wavenumber_max; ++n) {
    n_row = n_row + n;
    for (int mm = 0; mm <= n; ++mm) {
      const double c = coeffc[n_row + mm - 1], s = coeffs[n_row + mm - 1];
      const double rad = std::sqrt(c * c + s * s);
      const double phi = std::atan2(s, c);
      const double shift = double(wavenumber_max - std::max(n, mm)) * pi / double(wavenumber_max - wavenumber_min);
      for (int k = level_bottom; k <= level_top; ++k) {
        const double kr = (domain_height * eta[k + level_offset]) / 12.0e3;
        const std::size_t i = std::size_t(k - 1) + std::size_t(level_top) * (n_row + mm - 1);
        cphase[i] = rad * std::cos(phi + kr * shift);
        sphase[i] = rad * std::sin(phi + kr * shift);
      }
    }
  }
  for (int c = 0; c < store.nowned; ++c) {
    const int32_t map_hgt = fp.fs->dofmap_host(c, 0) + 1;
    const int32_t map_2d = st.w3_2d->dofmap_host(c, 0) + 1;
    const int32_t map_sp = c * dim + 1;
    stph::spectral_2_cs_code(fp.r.data(), st.lon_w3.data(), st.pnm.data(), level_top, cphase.data(), sphase.data(),
                             level_bottom, level_top, wavenumber_min, wavenumber_max, &map_hgt, &map_2d, &map_sp);
  }
}

void AtmPhysics::spt_main(Fld& dtheta_stph, Fld& dmv_stph) {
  Model& m = model_;
  const lfric::NamelistFile& n = nml_;
  StphState& st = *stph_;
  auto g = [&](const char* k) { return n.get_real("stochastic_physics", k); };
  auto gi = [&](const char* k) { return n.get_int("stochastic_physics", k); };
  auto gl = [&](const char* k) { return n.get_logical("stochastic_physics", k, false); };
  const int nl = store.nlayers;
  const double dt = m.settings.dt;
  const int bottom = gi("spt_level_bottom"), top = gi("spt_level_top");
  const bool mse = gl("spt_mse_conservation");
  const auto wth = m.fs(FsKind::Wtheta);
  const Fld& exner_wth = store["exner_in_wth"];
  const Fld& mv = store[mr_v];

  Fld fp = make_field("fp_spt", wth);
  const double alpha = 1 - std::exp(-dt / g("spt_decorrelation_time"));
  stochastic_forcing_pattern(bottom, top, 0, 1, gi("stph_n_max"), alpha, st.spt_pl, st.spt_c, st.spt_s, fp);

  Fld dtheta_spt = make_field("dtheta_spt", wth), dt_spt = make_field("dt_spt", wth), dmv_spt = make_field("dmv_spt", wth);
  Fld pressure = make_field("pressure", wth);
  setval_X(pressure, exner_wth);
  inc_X_powreal_a(pressure, lfric::physics::planet_constants_mod::recip_kappa);
  inc_a_times_X(n.get_real("planet", "p_zero"), pressure);

  if (gl("spt_use_radiation")) {
    if (!mse) inc_X_plus_bY(dtheta_spt, g("spt_stddev_radiation"), store["dtheta_rad"]);
    inc_X_plus_bY(dmv_spt, g("spt_stddev_radiation"), store["dmv_pc2_rad"]);
  }
  if (gl("spt_use_microphysics")) {
    if (!mse) inc_X_plus_bY(dtheta_spt, g("spt_stddev_microphysics"), store["dtheta_mphys"]);
    inc_X_plus_bY(dmv_spt, g("spt_stddev_microphysics"), store["dmv_mphys"]);
  }
  auto each_owned = [&](auto&& f) {
    for (int c = 0; c < store.nowned; ++c) f(c, cmap(*wth, c));
  };
  if (gl("spt_use_convection")) {
    Fld dt_conv_cfl = make_field("dt_conv_cfl", wth), dmv_conv_cfl = make_field("dmv_conv_cfl", wth);
    setval_X(dt_conv_cfl, store["dt_conv"]);
    setval_X(dmv_conv_cfl, store["dmv_conv"]);
    const Fld& mf_up = store["massflux_up"];
    if (gl("spt_convection_cfl_limit")) {
      const double dt_timestep = n.get_real("timestepping", "dt");
      if (!mse)
        each_owned([&](int, const std::vector<int32_t>& mw) {
          stph::spt_convection_cfl_limit_cap_code(nl, dt_conv_cfl.r.data(), mf_up.r.data(), fp.r.data(),
                                                  pressure.r.data(), bottom, top, dt_timestep, mw.data());
        });
      each_owned([&](int, const std::vector<int32_t>& mw) {
        stph::spt_convection_cfl_limit_cap_code(nl, dmv_conv_cfl.r.data(), mf_up.r.data(), fp.r.data(),
                                                pressure.r.data(), bottom, top, dt_timestep, mw.data());
      });
    }
    if (!mse) {
      inc_X_divideby_Y(dt_conv_cfl, exner_wth);
      inc_X_plus_bY(dtheta_spt, g("spt_stddev_convection"), dt_conv_cfl);
    }
    inc_X_plus_bY(dmv_spt, g("spt_stddev_convection"), dmv_conv_cfl);
  }
  if (!mse) {
    inc_X_times_Y(dtheta_spt, fp);
    X_times_Y(dt_spt, dtheta_spt, exner_wth);
  }
  inc_X_times_Y(dmv_spt, fp);
  const int tb = gi("spt_level_begin_tapering_bottom"), tt = gi("spt_level_begin_tapering_top");
  if (!mse)
    each_owned([&](int, const std::vector<int32_t>& mw) {
      stph::spt_levels_cap_code(nl, dtheta_spt.r.data(), bottom, top, tb, tt, mw.data());
    });
  each_owned([&](int, const std::vector<int32_t>& mw) {
    stph::spt_levels_cap_code(nl, dmv_spt.r.data(), bottom, top, tb, tt, mw.data());
  });
  const Fld& sd_orog = store["sd_orog"];
  const double orog_fp = g("spt_orog_forcing_pattern_thresh"), orog_sd = g("spt_stddev_orog_thres");
  auto orog_cap = [&](Fld& x) {
    each_owned([&](int c, const std::vector<int32_t>& mw) {
      const int32_t m2 = sd_orog.fs->dofmap_host(c, 0) + 1;
      stph::spt_orog_cap_code(x.r.data(), fp.r.data(), sd_orog.r.data(), bottom, top, orog_fp, orog_sd, mw.data(), &m2);
    });
  };
  if (!mse) orog_cap(dtheta_spt);
  orog_cap(dmv_spt);
  {
    Fld T_latest = make_field("T_latest", wth);
    X_times_Y(T_latest, store["theta_latest"], exner_wth);
    each_owned([&](int, const std::vector<int32_t>& mw) {
      stph::spt_saturation_cap_code(dtheta_spt.r.data(), dmv_spt.r.data(), T_latest.r.data(), mv.r.data(),
                                    pressure.r.data(), mse, bottom, top, mw.data());
    });
  }
  const int iters = gi("spt_n_smoothing_iters");
  if (iters > 0) {
    // wth_to_w0_average over the cells to halo depth 1, w0_to_wth_average over the owned cells
    const auto w0 = m.fs(FsKind::W0);
    Fld field_w0 = make_field("field_w0", w0);
    auto smooth = [&](Fld& x) {
      for (int it = 1; it <= iters; ++it) {
        setval_c(field_w0, 0.0);
        exchange(store, x);
        for (int c = 0; c < store.nhalo1; ++c) {
          const auto m0 = cmap(*w0, c), mw = cmap(*wth, c);
          stph::wth_to_w0_average_code(nl, field_w0.r.data(), x.r.data(), st.rmult_w0.data(), m0.data(), mw.data());
        }
        setval_c(x, 0.0);
        each_owned([&](int c, const std::vector<int32_t>& mw) {
          const auto m0 = cmap(*w0, c);
          stph::w0_to_wth_average_code(nl, x.r.data(), field_w0.r.data(), mw.data(), m0.data());
        });
      }
    };
    if (!mse) smooth(dtheta_spt);
    smooth(dmv_spt);
  }
  if (gl("spt_moisture_conservation")) {
    // (the invoke passes dz_wth where the kernel declares rho_wth, and rho_in_wth for dz_wth: UPSTREAM_ISSUES N15)
    const Fld& dz_wth = store["dz_wth"];
    const Fld& rho_in_wth = store["rho_in_wth"];
    each_owned([&](int, const std::vector<int32_t>& mw) {
      stph::spt_moisture_conservation_code(dmv_spt.r.data(), mv.r.data(), dz_wth.r.data(), rho_in_wth.r.data(),
                                           bottom, top, mw.data());
    });
  }
  if (mse) {
    a_times_X(dt_spt, (-1.0) * lfric::physics::planet_constants_mod::lcrcp, dmv_spt);
    X_divideby_Y(dtheta_spt, dt_spt, exner_wth);
  }
  if (gl("spt_add_increments")) {
    inc_X_plus_Y(dtheta_stph, dtheta_spt);
    inc_X_plus_Y(dmv_stph, dmv_spt);
  }
}

// skeb_ndisp_alg (skeb_numerical_dissipation 'fe'): the biharmonic dissipation from the gradients of the horizontal
// divergence and of the vertical vorticity of the wind at the start of the step, worked out with the finite-element
// operators, written to the W3 field ndisp.
void AtmPhysics::skeb_ndisp_fe(const lfric::Field& u, Fld& ndisp_fld) {
  namespace sk = skeb_kernels;
  using lfric::Field;
  Model& m = model_;
  StphState& st = *stph_;
  lfric::FemConstants& cst = *m.constants;
  const lfric::Coordinates& coords = m.coordinates;
  const auto w1 = m.fs(FsKind::W1), w2h = m.fs(FsKind::W2H), w2 = m.fs(FsKind::W2), w3 = m.fs(FsKind::W3);
  const double dt = m.settings.dt;
  if (!st.div_h) {
    st.div_h.emplace(w3, w2h, "div_h");
    lfric::ops::compute_div_operator(*st.div_h, coords, cst.quadrature());
  }
  const lfric::Operator& div_h = *st.div_h;
  const lfric::Operator& m3_inv = cst.inverse_mass_matrix_w3();
  const lfric::Operator& curl = cst.curl();
  const FfslMeshConstants& fc = get_ffsl_mesh_constants(m);
  const auto selector_ew = lfric::psy::read_only(fc.face_selector_ew, *fc.w3_2d),
             selector_ns = lfric::psy::read_only(fc.face_selector_ns, *fc.w3_2d);

  Field u_h(w2h, "u_h"), r_div_u(w3, "r_div_u"), div_u_h(w3, "div_u_h"), xi(w1, "xi"), r_xi(w1, "r_xi"),
      r_u(w2h, "r_u"), grad_div_u(w2h, "grad_div_u"), grad_perp_xi(w2, "grad_perp_xi"), norm_gu(w3, "norm_gu"),
      norm_xi(w3, "norm_xi"), ndisp(w3, "ndisp");
  std::array<Field, 3> physical_grad_div, physical_grad_xi;
  for (int i = 0; i < 3; ++i) {
    physical_grad_div[i] = Field(w3, "physical_grad_div");
    physical_grad_xi[i] = Field(w3, "physical_grad_xi");
    lfric::builtins::setval_c(physical_grad_div[i], 0.0);
    lfric::builtins::setval_c(physical_grad_xi[i], 0.0);
  }
  using lfric::psy::invoke;
  // the horizontal divergence at cell centres, the vertical vorticity in W1
  lfric::builtins::setval_c(u_h, 0.0);
  invoke(ffsl_k::extract_uv_kernel{}, u_h, u, selector_ew, selector_ns);
  lfric::ops::dg_matrix_vector(r_div_u, u_h, div_h);
  lfric::ops::dg_matrix_vector(div_u_h, r_div_u, m3_inv);
  lfric::builtins::setval_c(r_xi, 0.0);
  lfric::ops::transpose_matrix_vector(r_xi, u, curl);
  lfric::ops::enforce_bc(r_xi);
  lfric::builtins::setval_c(xi, 0.0);
  lfric::mass_matrix_solver_alg(cst, m.settings.solver, xi, r_xi);
  invoke(sk::set_w1h_dofs_kernel{}, xi, 0.0);
  // the gradients: the strong curl of xi, the weak gradient of the divergence
  invoke(sk::strong_curl_kernel{}, grad_perp_xi, xi);
  lfric::builtins::inc_a_times_X(0.5, grad_perp_xi);
  lfric::builtins::setval_c(r_u, 0.0);
  lfric::ops::transpose_matrix_vector(r_u, div_u_h, div_h);
  lfric::builtins::inc_a_times_X(-1.0, r_u);
  lfric::ops::enforce_bc(r_u);
  lfric::builtins::setval_c(grad_div_u, 0.0);
  lfric::mass_matrix_solver_alg(cst, m.settings.solver, grad_div_u, r_u);
  // their norms
  lfric::builtins::setval_c(norm_gu, 0.0);
  lfric::builtins::setval_c(norm_xi, 0.0);
  invoke(sk::dg_convert_hdiv_field_kernel{coords.transform}, physical_grad_xi, grad_perp_xi, coords.chi, coords.panel_id);
  invoke(sk::dg_convert_hdiv_field_kernel{coords.transform}, physical_grad_div, grad_div_u, coords.chi, coords.panel_id);
  invoke(sk::dot_product_of_components_kernel{}, norm_gu, physical_grad_div);
  invoke(sk::dot_product_of_components_kernel{}, norm_xi, physical_grad_xi);
  lfric::builtins::X_plus_Y(ndisp, norm_gu, norm_xi);
  // delta_x = planet_radius sin(360 / (2 n_max) degrees), k_amp = 3 delta_x^4 / (128 dt)
  const double delta_x = lfric::physics::planet_constants_mod::planet_radius *
                         std::sin(360.0 / double(2 * st.model_wavenumber_max) * lfric::degrees_to_radians);
  const double dx2 = delta_x * delta_x;
  const double k_amp = 3.0 * (dx2 * dx2) / (128.0 * dt);
  lfric::builtins::inc_a_times_X(k_amp, ndisp);
  import_field(ndisp_fld, ndisp, store.ncells);
}

void AtmPhysics::skeb_main(Fld& du_stph) {
  Model& m = model_;
  const lfric::NamelistFile& n = nml_;
  StphState& st = *stph_;
  auto g = [&](const char* k) { return n.get_real("stochastic_physics", k); };
  auto gi = [&](const char* k) { return n.get_int("stochastic_physics", k); };
  auto gl = [&](const char* k) { return n.get_logical("stochastic_physics", k, false); };
  auto gs = [&](const char* k) { return n.get_string("stochastic_physics", k, ""); };
  for (const char* o : {"skeb_numerical_dissipation", "skeb_rot_du", "skeb_div_du"})
    if (gs(o) != "fd" && gs(o) != "fe") throw std::runtime_error(std::string("stochastic physics: ") + o + " must be 'fd' or 'fe'");
  const bool fe_ndisp = gs("skeb_numerical_dissipation") == "fe", fe_rot = gs("skeb_rot_du") == "fe",
             fe_div = gs("skeb_div_du") == "fe";
  const int nl = store.nlayers;
  const double dt = m.settings.dt;
  const int bottom = gi("skeb_level_bottom"), top = gi("skeb_level_top");
  const auto w3 = m.fs(FsKind::W3), w2 = m.fs(FsKind::W2), w1 = m.fs(FsKind::W1), wth = m.fs(FsKind::Wtheta);
  const double backscatter = g("skeb_total_backscatter");

  Fld ndisp = make_field("ndisp", w3), cdisp = make_field("cdisp", w3), total_disp = make_field("total_disp", w3),
      psif_hat = make_field("psif_hat", w3), fp = make_field("fp_skeb", w3);
  const double alpha = 1 - std::exp(-dt / g("skeb_decorrelation_time"));
  stochastic_forcing_pattern(bottom - 1, top - 1, 1, gi("stph_n_min"), gi("stph_n_max"), alpha, st.skeb_pl, st.skeb_c,
                             st.skeb_s, fp);
  const Fld& wetrho_w3 = store["wetrho_in_w3"];
  const Fld& rdz_w3 = store["rdz_w3"];
  const Fld& dx = st.dx_at_w2;
  auto each_owned = [&](auto&& f) {
    for (int c = 0; c < store.nowned; ++c) f(c);
  };

  if (gl("skeb_convective_dissipation")) {
    const Fld& cape = store["cape_diluted"];
    Fld massflux_diff = make_field("massflux_diff", wth);
    X_minus_Y(massflux_diff, store["massflux_up"], store["massflux_down"]);
    const Fld& height_wth = store["height_wth"];
    const double gravity = n.get_real("planet", "gravity");
    each_owned([&](int c) {
      const auto m3 = cmap(*w3, c), mt = cmap(*wth, c);
      const int32_t m2 = cape.fs->dofmap_host(c, 0) + 1;
      stph::skeb_conv_disp_code(cdisp.r.data(), wetrho_w3.r.data(), massflux_diff.r.data(), cape.r.data(),
                                height_wth.r.data(), bottom, top, gravity, m3.data(), mt.data(), &m2);
    });
    if (gl("skeb_convective_dissipation_modulation"))
      inc_a_times_X(std::sqrt(216.0 / double(st.model_wavenumber_max)), cdisp);
    inc_X_plus_bY(total_disp, g("skeb_convective_dissipation_factor"), cdisp);
  }
  if (fe_ndisp) {
    if (!u_n_) throw std::runtime_error("stochastic physics: the finite-element numerical dissipation needs the wind at the start of the step");
    skeb_ndisp_fe(*u_n_, ndisp);
  } else {
    // the finite-difference numerical dissipation: vorticity and divergence, then their biharmonic
    Fld divergence = make_field("divergence", w3), vorticity = make_field("vorticity", w1);
    // (the Fortran exchanges the derived field u_physics itself, so every later reader in the step, such as the
    // implicit boundary layer's 10 m wind on the next outer iteration, sees each annexed face with the owner's value)
    Fld& u_phys = store["u_physics"];
    exchange(store, u_phys);
    const Fld& wetrho_wth = store["wetrho_in_wth"];
    const Fld& w_in_wth = store["w_in_wth"];
    const auto& cross_w2 = w2->stencil_cross(1);
    const auto& cross_w3 = w3->stencil_cross(1);
    each_owned([&](int c) {
      const CellStencil su = stencil(cross_w2, w2->ndf(), c), sp = stencil(cross_w3, 1, c);
      const auto m1 = cmap(*w1, c), m3 = cmap(*w3, c), m2 = cmap(*w2, c), mt = cmap(*wth, c);
      stph::skeb_vort_div_code(vorticity.r.data(), divergence.r.data(), u_phys.r.data(), su.size, su.map.data(),
                               dx.r.data(), wetrho_w3.r.data(), wetrho_wth.r.data(), w_in_wth.r.data(),
                               rdz_w3.r.data(), bottom, top, st.panel_id.r.data(), sp.map.data(), m1.data(), m3.data(),
                               m2.data(), mt.data(), m3.data(), w2->ndf());
    });
    exchange(store, divergence);
    std::vector<double> unused(1, 0.0);
    each_owned([&](int c) {
      const CellStencil sd = stencil(cross_w3, 1, c);
      const auto m3 = cmap(*w3, c), m1 = cmap(*w1, c), m2 = cmap(*w2, c);
      stph::skeb_biharm_diss_code(ndisp.r.data(), vorticity.r.data(), divergence.r.data(), sd.map.data(), dx.r.data(),
                                  bottom, top, dt, unused.data(), unused.data(), false, false, m3.data(), m1.data(),
                                  m2.data());
    });
  }
  inc_X_plus_bY(total_disp, g("skeb_numerical_dissipation_factor"), ndisp);
  {
    double crit = 1.0e4 * backscatter;
    Fld total_disp_temp = total_disp;
    exchange(store, total_disp_temp);
    const auto& region = w3->stencil_region(1);
    each_owned([&](int c) {
      const CellStencil s = stencil(region, 1, c);
      const auto m3 = cmap(*w3, c);
      stph::enforce_crit_code(nl, total_disp.r.data(), total_disp_temp.r.data(), s.size, s.map.data(), crit, 0.0,
                              st.level2km, 1, m3.data());
    });
    const double max_backscatter = 1.0e3 * backscatter;
    crit = 1.0e3 * backscatter;
    each_owned([&](int c) {
      const auto m3 = cmap(*w3, c);
      stph::enforce_upper_bound_code(nl, total_disp.r.data(), crit, max_backscatter, 1, m3.data());
    });
  }
  Fld field_w1 = make_field("field_w1", w1);
  const int iters = gi("skeb_n_smoothing_iters");
  if (iters <= 0)
    throw std::runtime_error("stochastic physics: SKEB without smoothing reads rmultiplicity_w1 unset in the Fortran");
  auto w3_to_w1 = [&](Fld& x) {
    setval_c(field_w1, 0.0);
    exchange(store, x);
    for (int c = 0; c < store.nhalo1; ++c) {
      const auto m1 = cmap(*w1, c), m3 = cmap(*w3, c);
      stph::w3_to_w1_average_code(nl, field_w1.r.data(), x.r.data(), st.rmult_w1.data(), m1.data(), m3.data());
    }
  };
  for (int it = 1; it <= iters; ++it) {
    w3_to_w1(total_disp);
    setval_c(total_disp, 0.0);
    each_owned([&](int c) {
      const auto m3 = cmap(*w3, c), m1 = cmap(*w1, c);
      stph::w1_to_w3_average_code(nl, total_disp.r.data(), field_w1.r.data(), m3.data(), m1.data());
    });
  }
  a_times_X(psif_hat, g("skeb_br") / backscatter, total_disp);
  inc_X_powreal_a(psif_hat, 0.5);
  inc_X_times_Y(psif_hat, fp);

  Fld du_skeb = make_field("du_skeb", w2), du_rot = make_field("du_rot_w2", w2), du_div = make_field("du_div_w2", w2),
      field_w2 = make_field("field_w2", w2);
  // the finite-element options work on the model's own fields
  std::optional<lfric::Field> psif_f;
  if (fe_rot || fe_div) {
    psif_f.emplace(w3, "psif_hat");
    export_field(psif_hat, *psif_f, store.ncells);
  }
  const lfric::Coordinates& coords = m.coordinates;
  if (fe_rot) {
    // psif_hat projected to W1V (the vertical component of the local vector, integrated), the mass matrix inverted,
    // then the strong curl, times -1 (the sign of a streamfunction)
    if (!st.project_w3_to_w1) {
      st.project_w3_to_w1.emplace(w1, w3, "project_r_dot_to_w1");
      lfric::psy::invoke(skeb_kernels::project_ws_to_w1_operator_kernel{coords.transform, m.meshes.prime->is_spherical()},
                         *st.project_w3_to_w1, coords.chi, coords.panel_id, 3, m.constants->quadrature());
    }
    lfric::Field psif_hat_w1(w1, "psif_hat_w1"), r_psif_hat(w1, "r_psif_hat"), du_rot_f(w2, "du_rot_w2");
    lfric::builtins::setval_c(psif_hat_w1, 0.0);
    lfric::builtins::setval_c(r_psif_hat, 0.0);
    lfric::builtins::setval_c(du_rot_f, 0.0);
    lfric::ops::matrix_vector(r_psif_hat, *psif_f, *st.project_w3_to_w1);
    lfric::mass_matrix_solver_alg(*m.constants, m.settings.solver, psif_hat_w1, r_psif_hat);
    lfric::psy::invoke(skeb_kernels::strong_curl_kernel{}, du_rot_f, psif_hat_w1);
    lfric::builtins::inc_a_times_X(-1.0, du_rot_f);
    import_field(du_rot, du_rot_f, store.ncells);
  } else {
    // rotational: psif_hat averaged to the vertical edges, its curl
    w3_to_w1(psif_hat);
    each_owned([&](int c) {
      const auto m2 = cmap(*w2, c), m1 = cmap(*w1, c);
      stph::skeb_durot_code(du_rot.r.data(), field_w1.r.data(), dx.r.data(), bottom, top, m2.data(), m1.data());
    });
    inc_X_times_Y(du_rot, st.da_at_w2);
  }
  if (fe_div) {
    // the weak gradient of psif_hat in W2 (no vertical part), the mass matrix inverted, then the sign of the
    // hemisphere
    lfric::Field r_du_div(w2, "r_du_div_w2"), du_div_f(w2, "du_div_w2");
    lfric::builtins::setval_c(r_du_div, 0.0);
    lfric::builtins::setval_c(du_div_f, 0.0);
    lfric::ops::transpose_matrix_vector(r_du_div, *psif_f, m.constants->div());
    lfric::builtins::inc_a_times_X(-1.0, r_du_div);
    lfric::ops::enforce_bc(r_du_div);
    lfric::psy::invoke(phys::set_any_dof_kernel{}, r_du_div, 6, 0.0);  // T: the top face of every cell
    lfric::mass_matrix_solver_alg(*m.constants, m.settings.solver, du_div_f, r_du_div);
    import_field(du_div, du_div_f, store.ncells);
    // scale_by_lat_kernel on the owned cells: field_out = field_in * sign(1, latitude(map_2d(df))) * -1, over the
    // dofs of a W2 cell (the 2D mesh's W2 has the same six dofs as the 3D one, so map_2d covers them all)
    setval_X(field_w2, du_div);
    const lfric::FunctionSpace& f2 = *st.w2_2d;
    if (f2.ndf() != w2->ndf()) throw std::runtime_error("stochastic physics: scale_by_lat needs the 2D W2 to have the 3D W2's dofs");
    const double* from = std::as_const(field_w2).r.data();
    double* to = du_div.r.data();
    each_owned([&](int c) {
      for (int df = 0; df < w2->ndf(); ++df) {
        const double lat = st.lat_w2[std::size_t(f2.dofmap_host(c, df))];
        for (int k = 0; k < nl; ++k) {
          const std::size_t i = std::size_t(w2->dofmap_host(c, df)) + k;
          to[i] = from[i] * std::copysign(1.0, lat) * (-1.0);
        }
      }
    });
  } else {
    // divergent: the gradient of psif_hat, signed by the hemisphere
    {
      exchange(store, psif_hat);
      const auto& cross_w3 = w3->stencil_cross(1);
      each_owned([&](int c) {
        const CellStencil s = stencil(cross_w3, 1, c);
        const auto m2 = cmap(*w2, c), mlat = cmap(*st.w2_2d, c);
        stph::skeb_dudiv_code(du_div.r.data(), psif_hat.r.data(), s.map.data(), dx.r.data(), st.lat_w2.data(), bottom,
                              top, m2.data(), mlat.data());
      });
    }
    inc_X_times_Y(du_div, st.da_at_w2);
  }
  inc_a_times_X(dt, du_div);
  inc_a_times_X(dt, du_rot);
  const int bottom_cap = gi("skeb_level_bottom_cap");
  auto levels_cap = [&](Fld& x) {
    setval_X(field_w2, x);
    each_owned([&](int c) {
      const auto m2 = cmap(*w2, c);
      stph::skeb_levels_cap_code(nl, x.r.data(), field_w2.r.data(), bottom_cap, top, st.level2km, w2->ndf(),
                                 m2.data());
    });
  };
  levels_cap(du_rot);
  levels_cap(du_div);
  inc_X_plus_Y(du_skeb, du_rot);
  inc_X_plus_Y(du_skeb, du_div);
  {
    // w2_filter_alg: the winds at cell centres, and back to the faces
    lfric::Field w(w2, "du_skeb"), u_lon(w3, "u_lon"), u_lat(w3, "u_lat"), u_up(w3, "u_up"), u_up_wt(wth, "u_up_wt"),
        filtered(w2, "w2_h_filtered");
    lfric::builtins::setval_c(u_up_wt, 0.0);
    lfric::builtins::setval_c(filtered, 0.0);
    export_field(du_skeb, w, store.ncells);
    map_physics_winds_of(m, u_lon, u_lat, u_up, w);
    set_wind(m, filtered, u_lon, u_lat, u_up_wt);
    import_field(du_skeb, filtered, store.ncells);
  }
  if (gl("skeb_add_increments")) inc_X_plus_Y(du_stph, du_skeb);
}

// stph_main_alg (at the first outer iteration), then the increments it keeps added to the state's theta, vapour
// and wind at every outer iteration.
void AtmPhysics::stochastic_physics(int outer) {
  if (!stph_) return;
  const bool spt = nml_.get_logical("stochastic_physics", "use_spt", false);
  const bool skeb = nml_.get_logical("stochastic_physics", "use_skeb", false);
  if (spt || skeb) stochastic_physics_geometry();
  if (!store.has("du_stph")) {
    store.create_like("du_stph", store["u_physics"]);
    store.create_like("dtheta_stph", store["theta"]);
    store.create_like("dmv_stph", store["theta"]);
  }
  Fld& du_stph = store["du_stph"];
  Fld& dtheta_stph = store["dtheta_stph"];
  Fld& dmv_stph = store["dmv_stph"];
  if (outer == 1) {
    setval_c(du_stph, 0.0);
    setval_c(dtheta_stph, 0.0);
    setval_c(dmv_stph, 0.0);
    if (spt) spt_main(dtheta_stph, dmv_stph);
    if (skeb) skeb_main(du_stph);
  }
  inc_X_plus_Y(store["theta_latest"], dtheta_stph);
  inc_X_plus_Y(store[mr_v], dmv_stph);
  inc_X_plus_Y(store["u_latest"], du_stph);
  if (nml_.get_string("stochastic_physics", "blpert_type", "off") != "off") {
    Fld& dth = store.has("dtheta_blpert") ? store["dtheta_blpert"] : store.create_like("dtheta_blpert", store["theta"]);
    Fld& dmv = store.has("dmv_blpert") ? store["dmv_blpert"] : store.create_like("dmv_blpert", store["theta"]);
    blpert_main(outer, dth, dmv);
    inc_X_plus_Y(store["theta_latest"], dth);
    inc_X_plus_Y(store[mr_v], dmv);
  }
}

// blpert_main_alg: the boundary-layer perturbations. A random field on a coarse mesh of the multigrid chain (one
// number per coarse cell, drawn for the whole global mesh in order of global id), prolonged to the prime mesh, kept
// in the columns with an unstable surface layer (and, with blpert_only_near_edge, within blpert_npts_from_edge cells of
// the mesh's edge), perturbs theta and the vapour in the boundary layer.
void AtmPhysics::blpert_main(int outer, Fld& dtheta_blpert, Fld& dmv_blpert) {
  using lfric::FsKind;
  Model& m = model_;
  StphState& st = *stph_;
  const lfric::NamelistFile& n = nml_;
  const std::string sp = "stochastic_physics";
  const std::string type = n.get_string(sp, "blpert_type");
  if (type != "theta_mag" && type != "theta_star" && type != "theta_and_moist")
    throw std::runtime_error("stochastic physics: blpert_type='" + type + "' is not known");
  const int nc = store.nowned;
  // init_stph_fields
  if (!store.has("blpert_flag")) {
    store.create_like("blpert_rand_fld", store["zh"]);
    store.create_like("blpert_flag", store["ntml"]);
  }
  if (store["blpert_flag"].i[0] == imdi) {  // not yet set (a restart's values are 0 or 1)
    Store::setval(store["blpert_rand_fld"], 0.0);
    Store::setval(store["blpert_flag"], std::int32_t(0));
  }
  Fld& rand_fld = store["blpert_rand_fld"];
  Fld& flag = store["blpert_flag"];
  // the coarse mesh: a level of the multigrid chain
  const std::string mesh_name = n.get_string(sp, "blpert_mesh_name");
  const auto& tags = m.settings.chain_mesh_tags;
  int L = -1;
  for (std::size_t i = 1; i < tags.size() && i <= m.coarse_levels.size(); ++i)
    if (tags[i] == mesh_name) L = static_cast<int>(i);
  if (L < 0) throw std::runtime_error("stochastic physics: blpert_mesh_name='" + mesh_name + "' is not a coarser mesh of the multigrid chain");
  const auto& coarse_mesh = m.coarse_levels[L - 1]->meshes.prime;
  const auto cw3 = m.spaces.get_fs(coarse_mesh, 0, 0, FsKind::W3);
  const auto w3 = m.fs(FsKind::W3);
  // map_scalar_intermesh with the lowest order: each fine cell takes the value of the coarse cell that covers it
  const auto prolong = [&](const lfric::Field& coarse) {
    lfric::Field cur = coarse;
    for (int i = L - 1; i >= 0; --i) {
      const auto& finer = i == 0 ? m.meshes.prime : m.coarse_levels[i - 1]->meshes.prime;
      lfric::Field fine(m.spaces.get_fs(finer, 0, 0, FsKind::W3), "blpert_prolonged");
      lfric::builtins::setval_c(fine, 0.0);
      lfric::ops::prolong_scalar_unweighted(fine, cur, m.coarse_levels[i]->map_to_finer);
      cur = fine;
    }
    return cur;
  };
  const auto bottom = [&](const lfric::Field& f, std::vector<double>& out) {
    out.assign(std::size_t(nc), 0.0);
    const auto d = f.data();
    for (int c = 0; c < nc; ++c) out[std::size_t(c)] = d(w3->dofmap_host(c, 0));
  };
  if (st.blpert_area.empty()) {
    st.blpert_area.assign(std::size_t(nc), 1);
    if (n.get_logical(sp, "blpert_only_near_edge")) {
      int ncpc = 1;
      for (int i = 0; i < L; ++i) ncpc *= m.coarse_levels[i]->map_to_finer.ncpc_x;
      const int npts = n.get_int(sp, "blpert_npts_from_edge");
      if (npts % ncpc != 0)
        throw std::runtime_error("stochastic physics: blpert_npts_from_edge = " + std::to_string(npts) +
                                 " must be divisible by " + std::to_string(ncpc));
      const lfric::Field edge(cw3, "coarse_edge_field"), buff(cw3, "coarse_buff_field");
      lfric::builtins::setval_c(edge, 0.0);
      lfric::builtins::setval_c(buff, 0.0);
      lfric::psy::invoke(lam_masks::create_edge_mask_kernel{}, edge, lfric::psy::stencil(buff, 1), 1);
      lfric::builtins::setval_X(buff, edge);
      for (int iter = 1; iter <= npts / ncpc - 1; ++iter) {
        lfric::psy::invoke(lam_masks::propagate_onion_layers_kernel{}, edge, lfric::psy::stencil(buff, 1));
        lfric::builtins::inc_min_aX(1.0, edge);
        lfric::builtins::setval_X(buff, edge);
      }
      std::vector<double> e;
      bottom(prolong(edge), e);
      for (int c = 0; c < nc; ++c) st.blpert_area[std::size_t(c)] = static_cast<std::int32_t>(e[std::size_t(c)]);
    }
  }
  // the random numbers, uniform on [-1, 1), one per coarse cell
  std::vector<double> rand_numb;
  {
    const int ng = coarse_mesh->local_mesh().ncells_global;
    std::vector<double> g(static_cast<std::size_t>(ng));
    for (auto& x : g) x = st.rng->next();
    const lfric::Field rc(cw3, "rand_numb_coarse");
    lfric::builtins::setval_c(rc, 0.0);
    {
      auto d = rc.data();
      const int nl = coarse_mesh->nlayers();
      for (int cell = 0; cell < coarse_mesh->last_edge_cell(); ++cell) {
        const double v = 2.0 * g[std::size_t(coarse_mesh->gid_from_lid(cell))] - 1.0;
        for (int k = 0; k < nl; ++k) d(cw3->dofmap_host(cell, 0) + k) = v;
      }
      rc.set_dirty();
    }
    bottom(prolong(rc), rand_numb);
  }
  const double dt = m.settings.dt;
  const bool time_corr = n.get_logical(sp, "blpert_time_correlation");
  const double auto_corr_coeff = time_corr ? std::exp(-dt / n.get_real(sp, "blpert_decorrelation_time")) : 0.0;
  const bool noncumulus = n.get_logical(sp, "blpert_noncumulus_points");
  const bool flux_type = type == "theta_star" || type == "theta_and_moist";
  const Fld& cumulus = store["cumulus"];
  const Fld& tss = store["theta_star_surf"];
  const Fld& qss = store["qv_star_surf"];
  const auto k2 = [&](const Fld& f, int c) { return std::size_t(f.fs->dofmap_host(c, 0)); };
  // blpert_update_rand_kernel
  std::vector<std::int32_t> sw(static_cast<std::size_t>(nc));
  for (int c = 0; c < nc; ++c) {
    const bool area_flag = st.blpert_area[std::size_t(c)] == 1;
    const bool cumulus_flag = noncumulus || cumulus.i[k2(cumulus, c)] == 1;
    const bool sflux_flag = flux_type ? tss.r[k2(tss, c)] > 0.0 : true;
    sw[std::size_t(c)] = (area_flag && cumulus_flag && sflux_flag) ? 1 : 0;
    double& r = rand_fld.r[k2(rand_fld, c)];
    std::int32_t& fl = flag.i[k2(flag, c)];
    if (sw[std::size_t(c)] == 1) {
      if (time_corr && fl == 1) {
        if (outer == 1) {
          r = auto_corr_coeff * r + std::sqrt(1.0 - auto_corr_coeff * auto_corr_coeff) * rand_numb[std::size_t(c)] * 1.0;
          if (r > 1.0) r = 2.0 * 1.0 - r;
          if (r < -1.0) r = 2.0 * -1.0 - r;
        }
      } else {
        r = rand_numb[std::size_t(c)];
      }
      fl = 1;
    }
  }
  // the perturbed levels
  const double domain_height = n.get_real("extrusion", "domain_height");
  const double hb = n.get_real(sp, "blpert_height_bottom"), ht = n.get_real(sp, "blpert_height_top");
  if (hb > domain_height || ht > domain_height)
    throw std::runtime_error("stochastic physics: blpert_height_bottom or blpert_height_top is outside the domain");
  const auto& eta = m.meshes.prime->eta();
  const int nlayers = store.nlayers;
  int pert_lev_bot = 0, pert_lev_top = 0;  // (undefined in the Fortran if no level qualifies)
  for (int k = 1; k <= nlayers; ++k)
    if (domain_height * eta[std::size_t(k)] >= hb) {
      pert_lev_bot = std::max(k - 1, 1);
      break;
    }
  for (int k = 1; k <= nlayers; ++k)
    if (domain_height * eta[std::size_t(k)] >= ht) {
      pert_lev_top = k - 1;
      break;
    }
  const double tfac = time_corr ? dt / 60.0 : 1.0;
  // blpert_increment_kernel
  const double max_mag = n.get_real(sp, "blpert_max_magnitude");
  const bool vshape = n.get_logical(sp, "blpert_add_vertical_shape");
  const Fld& mv = store[mr_v];
  const Fld& height = store["height_wth"];
  const Fld& ntml = store["ntml"];
  for (int c = 0; c < nc; ++c) {
    const std::size_t mw = std::size_t(dtheta_blpert.fs->dofmap_host(c, 0));
    const std::size_t mm = std::size_t(mv.fs->dofmap_host(c, 0)), mh = std::size_t(height.fs->dofmap_host(c, 0));
    double* dth = &dtheta_blpert.r[mw];
    double* dmv = &dmv_blpert.r[std::size_t(dmv_blpert.fs->dofmap_host(c, 0))];
    if (sw[std::size_t(c)] != 1) {
      for (int k = 0; k <= nlayers; ++k) dth[k] = dmv[k] = 0.0;
      continue;
    }
    const double rf = rand_fld.r[k2(rand_fld, c)];
    double dtheta_base = 0.0, dmv_base = 0.0;
    if (type == "theta_mag") {
      dtheta_base = rf * tfac * max_mag;
    } else if (type == "theta_star") {
      dtheta_base = rf * std::min(tfac * tss.r[k2(tss, c)], max_mag);
    } else {
      dtheta_base = rf * std::min(tfac * tss.r[k2(tss, c)], max_mag);
      const double max_mv_mag = 0.1 * mv.r[mm];
      dmv_base = rf * std::min(tfac * qss.r[k2(qss, c)], max_mv_mag);
    }
    for (int k = 0; k <= pert_lev_bot - 1; ++k) dth[k] = dmv[k] = 0.0;
    const int nt = ntml.i[k2(ntml, c)];
    int kmax_pert;
    if (type == "theta_and_moist" && vshape) {
      kmax_pert = std::min(pert_lev_top, nt);
      const double zmix = height.r[mh + std::size_t(nt + 1)];
      for (int k = pert_lev_bot; k <= kmax_pert; ++k) {
        const double h = height.r[mh + std::size_t(k)];
        const double zfac = std::min(2.0 * h / zmix, 2.0 * (1.0 - h / zmix));
        dth[k] = dtheta_base * zfac;
        dmv[k] = dmv_base * zfac;
      }
    } else {
      kmax_pert = std::min(pert_lev_top, 2 * nt / 3);
      for (int k = pert_lev_bot; k <= kmax_pert; ++k) {
        dth[k] = dtheta_base;
        dmv[k] = type == "theta_and_moist" ? dmv_base : 0.0;
      }
    }
    for (int k = kmax_pert + 1; k <= nlayers; ++k) dth[k] = dmv[k] = 0.0;
  }
}

}  // namespace gungho_model
