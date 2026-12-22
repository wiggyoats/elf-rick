// The aerosol chain on a coarser mesh: see coarse_aerosol.hpp.
#include "applications/gungho_model/coarse_aerosol.hpp"

#include <algorithm>
#include <stdexcept>

#include "applications/gungho_model/ffsl.hpp"
#include "applications/gungho_model/ffsl_kernels.hpp"
#include "applications/gungho_model/intermesh_kernels.hpp"
#include "applications/gungho_model/nudging_kernels.hpp"
#include "applications/gungho_model/physics_kernels.hpp"
#include "applications/gungho_model/sample_w3_to_wtheta_kernel.hpp"
#include "components/science/builtins.hpp"
#include "components/science/intergrid.hpp"
#include "components/science/operators.hpp"
#include "infrastructure/invoke.hpp"

namespace gungho_model {

using namespace lfric;
using atm::Fld;

Field compute_detj_at_w3_shifted(Model& model);  // transport.cpp

namespace {

// The levels of a column of the field (nlayers + 1 for Wtheta, 1 on the 2D mesh)
int levels(const Fld& f) { return f.fs->kind() == FsKind::Wtheta ? f.nlay + 1 : f.nlay; }

// The first index of data value `mode` of cell c: the store's layer-first layout, each data value a block of the column
std::size_t column(const Fld& f, const int c, const int mode) {
  return std::size_t(f.fs->dofmap_host(c, 0)) * std::size_t(f.ndata) + std::size_t(mode) * std::size_t(levels(f));
}

// Data value `mode` of a store field as a field of the model (halo dirty, as the physics kernels leave it)
Field field_of(const Fld& f, const int mode = 0) {
  if (f.empty || f.is_int || !f.fs) throw std::runtime_error("aerosol mesh: " + f.name + " is not a real field with values");
  const Field p(f.fs, f.name);
  const auto d = p.data();
  Kokkos::fence();
  const int nl = levels(f);
  for (int c = 0; c < f.fs->ncell(); ++c) {
    const std::size_t from = column(f, c, mode);
    const int to = f.fs->dofmap_host(c, 0);
    for (int k = 0; k < nl; ++k) d(to + k) = f.r[from + std::size_t(k)];
  }
  p.set_dirty();
  return p;
}

// ... and back: the owned cells
void store_owned(Fld& f, const Field& p, const int mode = 0) {
  if (f.empty || f.is_int || f.fs->undf() != p.fs().undf()) throw std::runtime_error("aerosol mesh: " + f.name + " is in another space than the mapped field");
  Kokkos::fence();
  const auto d = p.data();
  const int nl = levels(f), nowned = f.fs->mesh().last_edge_cell();
  for (int c = 0; c < nowned; ++c) {
    const std::size_t to = column(f, c, mode);
    const int from = f.fs->dofmap_host(c, 0);
    for (int k = 0; k < nl; ++k) f.r[to + std::size_t(k)] = d(from + k);
  }
}

// enforce_lower_bound_kernel(f, 0) over the owned cells
void clip_owned(Fld& f) {
  const int nl = levels(f), nowned = f.fs->mesh().last_edge_cell();
  for (int c = 0; c < nowned; ++c) {
    const std::size_t b = column(f, c, 0);
    for (int k = 0; k < nl; ++k)
      if (f.r[b + std::size_t(k)] < 0.0) f.r[b + std::size_t(k)] = 0.0;
  }
}

Field mass_matrix_diagonal(const MeshLevel& level, const std::shared_ptr<const FunctionSpace>& w3, const char* name) {
  const Field d(w3, name);
  builtins::setval_c(d, 0.0);
  ops::mm_diagonal(d, level.constants->mass_matrix(FsKind::W3));
  return d;
}

Field intermesh_weights(const Field& mm_fine, const Field& mm_coarse, const MeshMap& map) {
  const Field w(mm_fine.fs_ptr(), "intermesh_weights_w3");
  psy::invoke(intermesh_kernels::weights_intermesh_w3_kernel{}, w, mm_fine, mm_coarse, map);
  return w;
}

const char* const dust_fields[] = {"n_acc_ins", "acc_ins_du", "n_cor_ins", "cor_ins_du"};
const char* const radaer_fields[] = {"aer_mix_ratio",     "aer_sw_absorption", "aer_sw_scattering", "aer_sw_asymmetry",
                                     "aer_lw_absorption", "aer_lw_scattering", "aer_lw_asymmetry"};

}  // namespace

const std::vector<std::string>& CoarseAerosol::climatology_fields() {
  static const std::vector<std::string> names = {
      "n_ait_sol", "ait_sol_su", "ait_sol_bc", "ait_sol_om", "n_acc_sol", "acc_sol_su", "acc_sol_bc", "acc_sol_om", "acc_sol_ss",
      "n_cor_sol", "cor_sol_su", "cor_sol_bc", "cor_sol_om", "cor_sol_ss", "n_ait_ins", "ait_ins_bc", "ait_ins_om"};
  return names;
}

bool CoarseAerosol::holds(const std::string& name) const {
  const auto& names = climatology_fields();
  return rad_ && std::find(names.begin(), names.end(), name) != names.end();
}

std::shared_ptr<const FunctionSpace> CoarseAerosol::fs(const FsKind kind, const bool twod) const {
  return model_.spaces.get_fs(twod ? level_.meshes.twod : level_.meshes.prime, model_.k_h, model_.k_v, kind);
}

Fld CoarseAerosol::wtheta_field(const std::string& name) const {
  Fld f;
  f.name = name;
  f.fs = fs(FsKind::Wtheta);
  f.ndf = f.fs->ndf();
  f.nlay = f.fs->nlayers();
  f.r.assign(std::size_t(f.fs->undf()), atm::real_unset());
  return f;
}

CoarseAerosol::CoarseAerosol(Model& model, const atm::Store& fine) : model_(model), level_(*model.aerosol_level) {
  const Settings& s = model.settings;
  rad_ = s.aerosol_mesh.rad;
  const auto w3 = fs(FsKind::W3), wth = fs(FsKind::Wtheta);
  const Mesh& mesh = w3->mesh();
  store.ncells = w3->ncell();
  store.nowned = mesh.last_edge_cell();
  store.nhalo1 = mesh.halo_depth() >= 1 ? mesh.last_halo_cell(1) : store.nowned;
  store.nlayers = w3->nlayers();
  store.rad = fine.rad;
  store.nst = fine.nst;
  store.allocated = fine.allocated;
  store.axis_size = fine.axis_size;
  store.config = fine.config;
  store.get_space = [this](FsKind kind, bool twod) { return fs(kind, twod); };
  if (!rad_) return;

  // the fields of the aerosol collection that create_physics_prognostics puts on the aerosol mesh, and the local coarse fields of
  // slow_physics_alg, glomap_aerosol_alg, strat_aerosol_alg and radaer_alg
  for (const std::string& n : climatology_fields()) store.create(n);
  for (const char* n : {"n_nuc_sol", "nuc_sol_su", "nuc_sol_om"}) store.create(n);  // (empty without UKCA)
  for (const char* n : dust_fields) store.create(n);
  for (const char* m : {"ait_sol", "acc_sol", "cor_sol", "ait_ins", "acc_ins", "cor_ins"}) {
    store.create(std::string("drydp_") + m);
    store.create(std::string("rhopar_") + m);
    if (std::string(m).find("_sol") != std::string::npos) store.create(std::string("wetdp_") + m);
    store.create(std::string("aod_ukca_") + m);  // (empty: the optional depth diagnostics are not made)
    store.create(std::string("aaod_ukca_") + m);
  }
  for (const char* n : {"wat_ait_sol", "wat_acc_sol", "wat_cor_sol", "su_ait_sol", "bc_ait_sol", "om_ait_sol", "su_acc_sol", "bc_acc_sol",
                        "om_acc_sol", "ss_acc_sol", "su_cor_sol", "bc_cor_sol", "om_cor_sol", "ss_cor_sol", "bc_ait_ins", "om_ait_ins",
                        "du_acc_ins", "du_cor_ins"})
    store.create(std::string("pvol_") + n);
  for (const char* n : radaer_fields) store.create(n);
  store.create("trop_level");
  store.create("lit_fraction_rts");
  store.create("exner");
  for (const char* n : {"theta", "exner_in_wth", "rho_in_wth", "bulk_fraction", "liquid_fraction", "cloud_drop_no_conc", "sulphuric",
                        "mr_ice", "mr_n(imr_v)", "mr_n(imr_s)", "height_wth", "dz_wth"})
    store.add(wtheta_field(n));

  // get_height_fv and get_dz_at_wtheta (calc_dz_face_code, without the surface layer) on the aerosol mesh
  height_w3_ = compute_height(level_.coordinates, w3);
  height_wth_ = compute_height(level_.coordinates, wth);
  atm::import_field(store["height_wth"], height_wth_, store.ncells);
  {
    Kokkos::fence();
    const auto h3 = height_w3_.data(), ht = height_wth_.data();
    Fld& dz = store["dz_wth"];
    const int nl = store.nlayers;
    for (int c = 0; c < store.ncells; ++c) {
      const int b = wth->dofmap_host(c, 0), m = w3->dofmap_host(c, 0);
      dz.r[std::size_t(b)] = h3(m) - ht(b);
      for (int k = 1; k <= nl - 1; ++k) dz.r[std::size_t(b + k)] = h3(m + k) - h3(m + k - 1);
      dz.r[std::size_t(b + nl)] = 2.0 * (ht(b + nl) - h3(m + nl - 1));
    }
  }

  // the weights of the conservative restriction, on the prime and shifted extrusions
  detj_ = mass_matrix_diagonal(level_, w3, "detj_at_w3_aerosol");
  weights_ = intermesh_weights(get_mm_w3_diag(model), detj_, level_.map_to_finer);
  // check_moisture_advective: a transported field named 'mr' in advective form
  const NamelistTransport& t = s.transport;
  for (std::size_t i = 0; i < t.field_names.size() && i < t.equation_form.size(); ++i)
    if (t.field_names[i] == "mr" && t.equation_form[i] == 2) moisture_advective_ = true;
  if (!moisture_advective_) {
    if (!model.shifted || !model.aerosol_shifted)
      throw std::runtime_error("aerosol mesh: the conservative mapping of the mixing ratios needs the shifted meshes, which the transport options do not build");
    const auto w3_shifted = model.spaces.get_fs(model.aerosol_shifted->meshes.prime, 0, 0, FsKind::W3);
    detj_shifted_ = mass_matrix_diagonal(*model.aerosol_shifted, w3_shifted, "detj_at_w3_aerosol_shifted");
    weights_shifted_ = intermesh_weights(compute_detj_at_w3_shifted(model), detj_shifted_, level_.map_to_finer);
  }
}

void CoarseAerosol::to_coarse(Fld& coarse, const Fld& fine) const {
  if (coarse.ndata != 1 || fine.ndata != 1) throw std::runtime_error("aerosol mesh: the restriction of the multidata field " + fine.name + " is not ported");
  const Field c(coarse.fs, coarse.name);
  ops::restrict_scalar_unweighted(c, field_of(fine), level_.map_to_finer);
  store_owned(coarse, c);
}

void CoarseAerosol::to_fine(Fld& fine, const Fld& coarse, const bool lowest_order, const Field* mask) const {
  if (fine.ndata != coarse.ndata) throw std::runtime_error("aerosol mesh: " + fine.name + " has another number of data values on the aerosol mesh");
  const bool constant = lowest_order || model_.settings.aerosol_mesh.recovery_order == "constant";
  if (fine.ndata > 1 && !constant && !mask) throw std::runtime_error("aerosol mesh: the prolongation of " + fine.name + " needs a mask");
  for (int mode = 0; mode < fine.ndata; ++mode) {
    const Field c = field_of(coarse, mode);
    const Field f(fine.fs, fine.name);
    builtins::setval_c(f, 0.0);
    if (constant)
      ops::prolong_scalar_unweighted(f, c, level_.map_to_finer);
    else if (fine.ndata > 1)
      psy::invoke(intermesh_kernels::prolong_multidata_linear_kernel{}, f, psy::stencil(c, 1), psy::stencil(*mask, 1), level_.map_to_finer);
    else
      psy::invoke(nudging_kernels::prolong_scalar_linear_kernel{}, f, psy::stencil(c, 1), level_.map_to_finer);
    store_owned(fine, f, mode);
  }
}

Field CoarseAerosol::restrict_rho(const Field& fine, const Field& weights, const std::shared_ptr<const FunctionSpace>& w3) const {
  const Field coarse(w3, "restricted_density");
  ops::detail::check_restrict_layers(coarse, "restrict_scalar_weighted");
  psy::invoke(intermesh_kernels::restrict_scalar_weighted_kernel{}, coarse, fine, weights, level_.map_to_finer);
  return coarse;
}

void CoarseAerosol::restrict_mr(Fld& coarse, const Fld& fine) const {
  if (moisture_advective_) {
    to_coarse(coarse, fine);
  } else {
    // restrict_mr: the density of the species on the shifted mesh, restricted as a density, over the dry density there. (The Fortran
    // passes the Wtheta mixing ratio beside shifted W3 fields: the same dof numbering.)
    const Field rho_x(rho_shifted_fine_.fs_ptr(), "rho_X_source");
    builtins::X_times_Y(rho_x, rho_shifted_fine_, field_of(fine).viewed_on(rho_shifted_fine_.fs_ptr()));
    const Field rho_x_coarse = restrict_rho(rho_x, weights_shifted_, detj_shifted_.fs_ptr());
    const Field mr(coarse.fs, coarse.name);
    builtins::X_divideby_Y(mr.viewed_on(rho_shifted_.fs_ptr()), rho_x_coarse, rho_shifted_);
    store_owned(coarse, mr);
  }
  clip_owned(coarse);  // enforce_lower_bound_kernel, whatever negative_correction is
}

// slow_physics_alg: the state at the start of the step mapped to the aerosol mesh
void CoarseAerosol::map_state(atm::Store& fine) {
  to_coarse(store["theta"], fine["theta"]);
  to_coarse(store["exner"], fine["exner"]);
  const Field rho_fine = field_of(fine["rho"]);
  const Field rho = restrict_rho(rho_fine, weights_, detj_.fs_ptr());
  to_coarse(store["exner_in_wth"], fine["exner_in_wth"]);
  // map_physics_scalars (sample_physics_scalars): rho_in_wth from the restricted density with the aerosol mesh's heights
  const Field rho_in_wth(height_wth_.fs_ptr(), "rho_in_wth");
  psy::invoke(sci_k::sample_w3_to_wtheta_kernel<>{}, rho_in_wth, rho, height_wth_, height_w3_);
  store_owned(store["rho_in_wth"], rho_in_wth);
  // obtain_shifted_rho on both meshes (map_mr_intermesh makes them at every call from the same densities)
  if (!moisture_advective_) {
    rho_shifted_fine_ = obtain_shifted_rho(model_, rho_fine);
    rho_shifted_ = Field(detj_shifted_.fs_ptr(), "rho_shifted_aerosol");
    psy::invoke(ffsl_k::apply_w3_to_sh_w3_kernel{}, rho_shifted_, rho, detj_shifted_, detj_);
  }
  // map_mr_bundle_intermesh (the fields one by one: negative_correction 'consistent' with the reversible reconstruction is refused).
  // The Fortran maps the whole bundle; the chain reads the vapour and the snow only.
  for (const char* n : {"mr_n(imr_v)", "mr_n(imr_s)"}) restrict_mr(store[n], fine[n]);
}

void CoarseAerosol::slow_aerosol(atm::Store& fine, const Calls& calls) {
  const bool lowest = model_.settings.aerosol_mesh.lowest_order;
  map_state(fine);
  // locate_tropopause_alg on the aerosol mesh
  if (calls.tropopause) {
    store.create_like("trop_level", store["trop_level"]);
    store.call("locate_tropopause");
  }
  // glomap_aerosol_alg
  if (calls.glomap) {
    for (const char* n : {"bulk_fraction", "liquid_fraction", "cloud_drop_no_conc"}) to_coarse(store[n], fine[n]);
    atm::setval_X(store["mr_ice"], store["mr_n(imr_s)"]);  // (without CASIM)
    // "Remove any negative values in these fields": the dust, prognostic and on the prime mesh
    for (const char* n : dust_fields) clip_owned(fine[n]);
    // The Fortran passes the kernel the prime mesh's dust fields themselves beside fields of the aerosol mesh, and its PSy layer takes the
    // dofmap of the first (theta on the aerosol mesh) for them all: coarse cell c reads the dust of the c-th local cell of the
    // prime mesh, not of the cells under it (UPSTREAM_ISSUES N51). Reproduced: the first values of the prime mesh's array.
    for (const char* n : dust_fields) {
      Fld& c = store[n];
      const Fld& f = fine[n];
      std::copy_n(f.r.begin(), std::min(c.r.size(), f.r.size()), c.r.begin());
    }
    store.call("glomap_aerosol", {{"rad_this_tstep", calls.rad_this_tstep}}, {{"theta_in_wth", "theta"}});
    to_fine(fine["cloud_drop_no_conc"], store["cloud_drop_no_conc"], lowest);
  }
  // strat_aerosol_alg
  if (calls.stratospheric) {
    store.call("strat_aerosol.2");
    to_fine(fine["sulphuric"], store["sulphuric"], lowest);
  }
}

void CoarseAerosol::radaer(atm::Store& fine) {
  for (const char* n : radaer_fields) atm::Store::setval(store[n], 0.0);
  to_coarse(store["lit_fraction_rts"], fine["lit_fraction_rts"]);
  // map_mr_intermesh: the dust (here mapped, unlike in glomap_aerosol_alg)
  for (const char* n : dust_fields) restrict_mr(store[n], fine[n]);
  store.call("radaer", {}, {{"dz_in_wth", "dz_wth"}, {"exner_in_w3", "exner"}, {"theta_in_wth", "theta"}});
  const Field mask = field_of(store["lit_fraction_rts"]);
  for (const char* n : radaer_fields) to_fine(fine[n], store[n], model_.settings.aerosol_mesh.lowest_order, &mask);
}

}  // namespace gungho_model
