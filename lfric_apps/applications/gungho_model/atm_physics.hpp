// lfric_atm's physics for the BOMEX single column: ports of the algorithms
// (init_physics_prognostics_alg, slow_physics_alg, fast_physics_alg and what
// they call) that run the ported kernels (interfaces/*/kernel) on the host-array
// fields of atm_fields.hpp.
#pragma once

#include <array>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "applications/gungho_model/ancil.hpp"
#include "applications/gungho_model/atm_fields.hpp"
#include "applications/gungho_model/coarse_aerosol.hpp"
#include "applications/gungho_model/gungho_model.hpp"

namespace gungho_model {

// um_physics_init: the random-parameter settings of stochastic_physics_run_mod (stochastic_physics.cpp)
void random_parameters_module_init(const lfric::NamelistFile& nml);

class AtmPhysics {
 public:
  AtmPhysics(Model& model, const std::string& config_path);

  // init_physics_prognostics_alg: creates the fields and sets their initial values.
  void initialise();
  // the time-varying ancillaries over the checkpoint's fields: a restart with updating ancillaries, or a checkpoint dump
  void restart_ancillaries();
  // The fields map_physics_fields_alg derives from the model's, and the
  // prognostic ones themselves, copied into the store.
  void map_physics_fields();
  // aerosol_ukca_alg: the UKCA aerosol step at the end of a time step (GLOMAP-mode dust)
  void aerosol_ukca();
  // update_variable_fields and update_ancils_alg (ancil_option 'updating'), at the end of a step
  void update_ancils(int timestep);
  // stph_rp_main_alg: the random parameters, before the time step's dynamics (gungho_driver)
  void random_parameters(int timestep);
  // The stochastic physics' checkpointed values (the io_values of the persistor): "random_seed" (the generator's seed array, as
  // random_seed(get=)) and spt_/skeb_ spectral_coeffc, spectral_coeffs and power_law. Empty/ignored when the scheme is not on.
  std::vector<double> stph_value(const std::string& name) const;
  void stph_set_value(const std::string& name, const std::vector<double>& values);
  // slow_physics_alg and fast_physics_alg: the increments the step adds.
  void slow_physics(const lfric::Field& du, const lfric::Field& dtheta, const std::array<lfric::Field, nummr>& mr);
  // fast_physics_alg for one outer iteration: theta_star and u_star are the model's predictors; the increments
  // dtheta and du are set and the mixing ratios the model holds updated.
  // u_n is the wind at the start of the step (the stepper's state_n), which the finite-element SKEB options read.
  void fast_physics(const lfric::Field& du, const lfric::Field& dtheta, const lfric::Field& theta_star, const lfric::Field& u_star,
                    int outer, const lfric::Field* u_n = nullptr);
  // flexchem_alg (chem_scheme 'flexchem'): the gas abundances of the Burrows and Sharp (1999) scheme from the pressure and
  // temperature of the level, set in the chemistry fields the radiation reads.
  void flexchem_alg();
  // surf_temp_forcing_alg (surf_temp_forcing 'int_flux', with l_planet_grey_surface)
  void surf_temp_forcing_alg();
  // electric_main_alg: the lightning scheme (its flash potential, read by nothing else).
  void electric_main(double dt);
  // smagorinsky_alg with placement 'outer': the mixing of the current state, whose increments are added to the
  // fast physics' dtheta and du and to the mixing ratios the model holds.
  void smagorinsky_end(const lfric::Field& theta, const lfric::Field& u, const lfric::Field& rho);
  void smagorinsky_outer(const lfric::Field& theta, const lfric::Field& u, const lfric::Field& rho, const lfric::Field& dtheta,
                         const lfric::Field& du);
  // cld_alg at the end of the step (the PC2 pressure forcing and initiation): theta (the state's), its increment
  // dtheta_cld, and the mixing ratios, which the model holds.
  void cloud_update(const lfric::Field& theta, const lfric::Field& exner, const lfric::Field& theta_n, const lfric::Field& dtheta_cld,
                    bool b4_conv = false, const lfric::Field* rho = nullptr);
  // moisture_fluxes_alg (write_conservation_diag): the moisture mass the boundary layer adds and the microphysics and
  // convection remove in the step.
  void moisture_fluxes();
  // lake_water_correction (jules_extra_alg, lake_water_conservation): the lake evaporation of the whole globe taken from the bottom soil
  // layer of the land points that are moist enough
  void lake_water_correction();
  // sum_fluxes_alg (the energy correction): the step's surface, top-of-atmosphere and precipitation energy fluxes added to
  // the 2D field accumulated_fluxes.
  void sum_fluxes(const lfric::Field& accumulated_fluxes);

  // gungho_diagnostics_driver's derived physics fields, by their own names
  // and pressure_diag_alg's pressures
  void write_derived_fields();

  atm::Store store;
  // The fields and maps of the aerosol mesh (coarse_rad_aerosol, coarse ancillaries), or null
  CoarseAerosol* coarse_aerosol() const { return coarse_aerosol_.get(); }
  // The store that holds a field of the prognostic collections: the aerosol mesh's for the fields made on it, else `store`
  atm::Store& store_holding(const std::string& name) { return coarse_aerosol_ && coarse_aerosol_->holds(name) ? coarse_aerosol_->store : store; }

  // sync_multidata_field_dimensions and sync_time_dimensions: the XIOS axis sizes and zoom axes lfric_atm sets
  // before the I/O context closes.
  std::vector<std::pair<std::string, int>> multidata_axis_dimensions() const {
    return multidata_axis_dimensions(nml_, store.nlayers);
  }
  struct ZoomAxis {
    std::string id;
    int begin, n;
  };
  std::vector<ZoomAxis> multidata_zoom_axes() const { return multidata_zoom_axes(nml_); }
  // The same from the namelist alone, for the I/O context, which closes before the physics is built (gungho_model_mod's
  // basic_initialisations sets the sizes they need: the surface tiles, the spectral bands and the aerosol modes).
  static void basic_initialisations(const lfric::NamelistFile& nml, int ncells);
  static std::vector<std::pair<std::string, int>> multidata_axis_dimensions(const lfric::NamelistFile& nml, int nlayers);
  static std::vector<ZoomAxis> multidata_zoom_axes(const lfric::NamelistFile& nml);

 private:
  void geometry();  // the constants: heights, dz, delta, rdz, dtrdz, face selectors ...
  bool sampled(const std::string& unique_id) const;  // is the diagnostic sampled at this step
  atm::Fld& fresh(const std::string& name);  // a field local to an algorithm: unset again
  atm::Fld& fresh_like(const std::string& name, const std::string& like);  // copy_field_properties: made anew, unset
  void planet_constants_mod_init();
  void update_tile_temperature();
  struct Sections {
    bool mphys = false, rad = false, bl = false, jules = false, cloud_um = false, pc2 = false, conv_um = false;
    std::string cv_scheme;
  };
  void casim_activate_alg(bool initialise, const std::string& theta_name);
  bool casim_arg_activation() const;
  // stochastic_physics.cpp: SPT and SKEB (stph_main_alg) at the fast placement, their start-of-run set-up and state
  void stochastic_physics_init();
  void stochastic_physics(int outer);
  void stochastic_physics_geometry();
  void blpert_main(int outer, atm::Fld& dtheta_blpert, atm::Fld& dmv_blpert);
  void stochastic_forcing_pattern(int level_bottom, int level_top, int level_offset, int wavenumber_min,
                                  int wavenumber_max, double alpha, const std::vector<double>& power_law,
                                  std::vector<double>& coeffc, std::vector<double>& coeffs, atm::Fld& fp);
  void spt_main(atm::Fld& dtheta_stph, atm::Fld& dmv_stph);
  void skeb_main(atm::Fld& du_stph);
  // the finite-element options of skeb_main_alg (stochastic_physics.cpp)
  void skeb_ndisp_fe(const lfric::Field& u, atm::Fld& ndisp);
  const lfric::Field* u_n_ = nullptr;
  std::shared_ptr<struct StphState> stph_;
  std::shared_ptr<ancil::Updater> ancil_updater_;
  std::shared_ptr<CoarseAerosol> coarse_aerosol_;
  Sections sections() const;  // the section_choice of the configuration
  // slow_physics' radiation: pressure and temperature in Wtheta, rad_cloud_alg, illuminate_alg, rad_tile_alg, radiation_alg
  void rad_pressure_temperature();
  void rad_cloud_alg(bool rad_this, bool rad_inc, bool cosp_this);
  void illuminate_alg();
  void radaer_alg();
  void coarse_slow_aerosol();  // slow_physics' aerosol calls with coarse_rad_aerosol
  // aerosol_diags.cpp: the GLOMAP and RADAER diagnostics, where the Fortran writes them
  bool diagnostic_requested(const std::string& id) const;
  void trop_level_diag();       // locate_tropopause_alg
  void glomap_aerosol_diags();  // glomap_aerosol_alg, after its kernel
  void ukca_aerosol_diags();    // aerosol_ukca_alg, after its kernel
  bool radaer_diags_begin(atm::Store& s);  // radaer_alg, before its kernel: the requested depth fields made in the kernel's store
  void radaer_diags_end(atm::Store& s);    // ... and after it: written, when radaer_diags_begin made any
  void glomap_ccn_diags(bool ukca);
  void write_aerosol_fields(const std::vector<std::string>& names);
  void write_diagnostic(const std::string& id, const atm::Fld& f, const atm::Store& s) const;
  // diagnostic_table.inc's store fields of one Fortran output routine, where that routine writes them
  void write_site(const char* site);
  // ... and the diagnostics that routine makes from other fields (made_diags.cpp)
  void write_made_fields(const std::string& site);
  void column_totals();
  void cloud_amounts();
  void column_diagnostics();
  atm::Fld relative_humidity(bool water_only);
  void mean_sea_level_pressure();  // pmsl.cpp
  // plev_diags.cpp
  void pressure_level_diagnostics();
  void vorticity_and_divergence_diagnostics();
  atm::Fld blank_levels(std::size_t n) const;
  atm::Fld on_pressure_levels(const atm::Fld& data, const atm::Fld& exner, const std::vector<double>& levels) const;
  std::shared_ptr<lfric::Operator> im3_div_h_;  // the inverse W3 mass matrix times the horizontal divergence
  // SKEB's copy of dx_at_w2, once a diagnostic has exchanged the model's
  void stph_dx_exchanged(const lfric::Field& dx_at_w2);
  // init_diagnostic_field of an optional output of a kernel: the store's field `name`, zero and on `like` ("2d", "w3", "wtheta", or a field of the store) when a file takes the
  // diagnostic at this step (or another one `needs` it), else empty, which the kernel takes as not wanted
  void optional_diagnostic(const std::string& id, const std::string& name, const std::string& like, bool needed = false);
  // The optional diagnostics of one call site: `make` calls optional_diagnostic for each. On the first step always, which leaves the empty fields; from then
  // on only if some output file takes one of the diagnostics it asked about (sampled), at whatever step: that does not change during a run.
  struct OptionalSite { bool made = false, asked = false; };
  template <class Make>
  void optional_diagnostics(OptionalSite& site, Make&& make) {
    if (site.made && !(site.asked && writes_diagnostics_)) return;
    optional_site_ = &site;
    make();
    optional_site_ = nullptr;
    site.made = true;
  }
  OptionalSite optional_rad_, optional_mphys_, optional_jules_exp_, optional_bl_exp_, optional_drag_, optional_conv_, optional_soil_, optional_jules_imp_;
  OptionalSite* optional_site_ = nullptr;  // the site whose diagnostics are being made
  bool writes_diagnostics_ = false;        // write_diag and use_xios_io
  atm::Fld blank(const std::string& shape) const;
  void convection_diagnostics(bool comorph);
  std::pair<lfric::Field, lfric::Field> winds_of_the_surface(const std::string& w2_field);
  // ... for the routines that run every &io diagnostic_frequency steps only
  void write_site_at_frequency(const char* site);
  void easyaerosol_alg();
  // cosp_alg (after PC2 in slow_physics' Socrates branch, on the steps with a COSP diagnostic sampled): the inputs of the
  // cosp kernel and its call; the COSP simulators are not ported yet (the kernel stops there)
  void cosp_alg(bool diag_always_on);
  // output_diags_for_bl_extra (fast_physics_alg after jules_extra_alg, when write_diag and use_xios_io): the bl_extra_diags kernel
  // for the diagnostics that are sampled, and their output
  void bl_extra_diags_alg(bool diag_always_on);
  void rad_tile_alg(const Sections& sc, bool rad_this, bool rad_inc);
  void radiation_alg(bool rad_this, bool rad_inc);
  bool illuminate_first_call_ = true;
  int illuminate_year_ = 0, illuminate_doy_ = 0;
  int ukca_previous_[7] = {};
  bool ukca_geometry_ = false;  // aerosol_ukca_alg: detj_shifted and cell_area set  // aerosol_ukca_alg: the date of its previous call (zero before the first)
  double illuminate_sod_ = 0.0;

  Model& model_;
  lfric::Field rho_in_wth_p_, dtheta_forcing_p_, exner_wth_p_;
  void bl_imp_alg(int outer);
  void pc2_conv_coupling_alg();
  std::map<std::string, lfric::Field> port_tmp_;  // model fields the port's own routines work on
  // get_da_at_w2 as the physics sees it: see da_now
  lfric::Field da_exchanged_;
  long first_slow_step_ = -1;
  const lfric::Field& da_now(bool slow);
  lfric::NamelistFile nml_;
};

}  // namespace gungho_model
