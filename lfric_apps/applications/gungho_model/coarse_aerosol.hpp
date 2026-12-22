// The aerosol mesh of the multi-resolution coupling (&multires_coupling coarse_rad_aerosol, aerosol_mesh_name; &initialization
// coarse_aerosol_ancil and coarse_ozone_ancil): the GLOMAP climatology, stratospheric aerosol and RADAER chain of slow_physics_alg run on
// a coarser mesh of the mesh file, with the inter-mesh maps of intermesh_mappings_alg_mod, and the ozone and aerosol ancillaries
// read on that mesh. The design is in ATM_SUITE_ROADMAP.md ("The aerosol mesh").
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "applications/gungho_model/atm_fields.hpp"
#include "applications/gungho_model/gungho_model.hpp"

namespace gungho_model {

class CoarseAerosol {
 public:
  // `fine` is the physics' store on the prime mesh, whose configuration callbacks the aerosol mesh's store shares.
  CoarseAerosol(Model& model, const atm::Store& fine);

  atm::Store store;  // the fields on the aerosol mesh (with coarse_rad_aerosol; empty when only the ancillaries are on it)
  bool rad() const { return rad_; }
  // The fields the Fortran makes on the aerosol mesh in its aerosol collection that a checkpoint or an ancillary holds (the 17 GLOMAP
  // climatology fields: the dust, coarse=.false. in create_physics_prognostics, stays on the prime mesh).
  static const std::vector<std::string>& climatology_fields();
  bool holds(const std::string& name) const;
  const std::string& mesh_name() const { return model_.settings.aerosol_mesh.mesh_name; }

  // map_scalar_intermesh between the two meshes (the owned cells of the target): down, the mean of the fine cells; up, the recovery
  // of the namelist (recovery_order), or constant with lowest_order; `mask` is a 2D field of the aerosol mesh, needed by a multidata field.
  void to_coarse(atm::Fld& coarse, const atm::Fld& fine) const;
  void to_fine(atm::Fld& fine, const atm::Fld& coarse, bool lowest_order, const lfric::Field* mask = nullptr) const;
  // A new Wtheta field of the aerosol mesh, unset.
  atm::Fld wtheta_field(const std::string& name) const;

  // slow_physics_alg with coarse_rad_aerosol: the state mapped down, then the tropopause, glomap_aerosol_alg and strat_aerosol_alg.
  struct Calls {
    bool tropopause = false, glomap = false, stratospheric = false, rad_this_tstep = false;
  };
  void slow_aerosol(atm::Store& fine, const Calls& calls);
  // radaer_alg with coarse_rad_aerosol
  void radaer(atm::Store& fine);

 private:
  std::shared_ptr<const lfric::FunctionSpace> fs(lfric::FsKind kind, bool twod = false) const;
  void map_state(atm::Store& fine);
  // restrict_rho, and map_mr_intermesh to the aerosol mesh
  lfric::Field restrict_rho(const lfric::Field& fine, const lfric::Field& weights,
                            const std::shared_ptr<const lfric::FunctionSpace>& w3) const;
  void restrict_mr(atm::Fld& coarse, const atm::Fld& fine) const;

  Model& model_;
  const MeshLevel& level_;
  bool rad_ = false, moisture_advective_ = false;
  lfric::Field height_w3_, height_wth_;              // get_height_fv on the aerosol mesh
  lfric::Field detj_, detj_shifted_;                 // get_detj_at_w3_fv on the aerosol mesh and its shifted mesh
  lfric::Field weights_, weights_shifted_;           // get_intermesh_weights_w3_rdef, prime and shifted
  lfric::Field rho_shifted_fine_, rho_shifted_;      // obtain_shifted_rho of the step's densities
};

}  // namespace gungho_model
