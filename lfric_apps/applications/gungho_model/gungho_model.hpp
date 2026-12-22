// Port of the LFRic gungho_model app: the nonlinear, compressible dynamical
// core (wind, density, potential temperature and Exner pressure) without
// physics.
//
// Ported so far (see README): the gravity-wave idealised test on the cubed
// sphere and the constant-lapse-rate state with a constant wind, dry, lowest-order
// elements, flat or analytic orography; explicit Runge-Kutta and
// semi-implicit time stepping.
#pragma once

#include <map>
#include <array>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "components/driver/coordinates.hpp"
#include "infrastructure/config.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/function_space.hpp"
#include "components/lfric-xios/output.hpp"
#include "components/science/fem_constants.hpp"
#include "science/gungho/idealised.hpp"
#include "components/science/mass_matrix_solver.hpp"

namespace gungho_model {

namespace ancil { struct SurfaceAltitude; }

using lfric::r_def;

// The parts of the &transport namelist the port reads.
struct NamelistTransport {
  std::string max_vert_cfl_calc;  // 'dep_point' or 'uniform'
  r_def cfl_mol_3d_stab = 1.0, cfl_mol_2d_stab = lfric::RMDI, cfl_mol_1d_stab = lfric::RMDI;
  std::string dry_field_name = "density";
  std::string si_outer_transport = "none";  // none, advective, horizontal_sl or no_mono
  std::string vertical_sl_order = "cubic";
  std::string runge_kutta_method;  // for the method-of-lines stages
  int fv_horizontal_order = 2, fv_vertical_order = 2;
  // Per transported field, in the order of field_names.
  std::vector<std::string> field_names;
  std::vector<int> scheme, splitting, equation_form, horizontal_monotone, vertical_monotone;
  std::vector<bool> log_space, reversible, enforce_min_value;
  bool transport_ageofair = false;  // the age-of-air tracer (transported with the 'pos_tracer' settings)
  int ageofair_reset_level = 0;     // its levels from the surface that are reset to zero each step
  bool oned_reconstruction = false, cheap_update = false, use_density_predictor = false, consistent_metric = false;
  double cap_density_predictor = 0.5;
  std::string operators, panel_edge_treatment, substep_transport, calculate_detj;
  // Split and FFSL transport (scheme 3 / method 2).
  std::vector<int> horizontal_method, vertical_method, ffsl_splitting, ffsl_vertical_order;
  std::vector<int> special_edges_monotone, vertical_monotone_order;
  std::vector<r_def> min_value;
  int ffsl_inner_order = 0, ffsl_outer_order = 1, dep_pt_stencil_extent = 3;
  bool ffsl_unity_3d = false, panel_edge_high_order = true, adjust_vhv_wind = false, share_stencil_extent = true;
  bool wind_mono_top = false;
  bool native_w2_wind_transport = false;  // the wind split into W2H and Wtheta parts (FFSL path only)
  int wind_mono_top_depth = 0;
  // mr_indices_mod's nummr_to_transport as um_physics_init sets it: the mixing ratios transported (the rest copied);
  // 4 (v, cl, r, s), 5 with UM microphysics and modified graupel, 6 with CASIM
  int nummr_to_transport = 4;
  bool theta_dispersion_correction = false;
  std::string theta_variable = "dry";  // dry, virtual_dry (moist is not ported)
  bool adjust_theta = false;
  r_def adjust_theta_above = 0.0;
  std::string departure_horizontal_limit = "cap";  // &departure_points horizontal_limit
  std::string min_val_method = "clipping";

  int index_of(const std::string& name) const {
    for (std::size_t i = 0; i < field_names.size(); ++i)
      if (field_names[i] == name) return static_cast<int>(i);
    throw std::runtime_error("No transport settings for field '" + name + "'");
  }
};

// The parts of &mixed_solver and &helmholtz_solver the port reads: the
// semi-implicit time step's outer (wind and pressure) and inner (pressure
// only) linear solvers.
struct NamelistSemiImplicitSolver {
  // mixed_solver
  std::string si_method, si_preconditioner, eliminate_variables;
  r_def si_tolerance = 0.0, mixed_solver_a_tol = 0.0, reference_reset_time = 0.0;
  int si_maximum_iterations = 0, gcrk = 0;
  r_def chebyshev_lmin = 0.0, chebyshev_lmax = 0.0;  // si_method 'chebyshev'
  bool split_w = true, monitor_convergence = true, fail_on_non_converged = true, guess_np1 = false;
  // helmholtz_solver
  std::string pressure_method, pressure_preconditioner;
  r_def si_pressure_tolerance = 0.0, si_pressure_a_tol = 0.0;
  int si_pressure_maximum_iterations = 0;
  bool pressure_monitor_convergence = true, pressure_fail_on_non_converged = true, normalise = false;
};

// Namelist values the app uses beyond the common configuration.
struct Settings {
  // timestepping
  std::string method;  // 'no_timestepping', 'rk' or 'semi_implicit'
  std::string runge_kutta_method;
  r_def dt = 0.0;
  // semi-implicit: off-centring weights and iteration counts
  r_def alpha = 0.5, tau_u = 0.5, tau_t = 0.5, tau_r = 0.5;
  int outer_iterations = 0;
  std::vector<int> inner_iterations_si;
  std::vector<int> inner_iterations_tr, inner_iterations_bdf2;  // tr_bdf2
  NamelistSemiImplicitSolver si;
  // formulation switches the semi-implicit step depends on
  bool exner_from_eos = false, p2theta_vert = false, dry_static_adjust = false, lagged_orog = false;
  bool dlayer_on = false, l_multigrid = false, si_momentum_equation = false, use_physics = false;
  bool vector_invariant = false, vorticity_in_w1 = false;
  struct DampingLayer {  // &damping_layer
    r_def dl_base = 0.0, dl_str = 0.0;
    std::string dl_type = "standard";
  } damping_layer;
  bool use_wavedynamics = true, horizontal_transport_predictor = false, horizontal_physics_predictor = false;
  bool limit_cfl = false;
  bool moisture_in_solver = false, solver_moisture_conservation = false, theta_moist_source = false;
  // &multigrid (when l_multigrid)
  std::vector<std::string> chain_mesh_tags;
  int multigrid_chain_nitems = 1, n_presmooth = 0, n_postsmooth = 0, n_coarsesmooth = 0;
  r_def smooth_relaxation = 0.0;
  lfric::MassMatrixSolverSettings solver;  // &solver
  NamelistTransport transport;             // &transport
  std::string departure_vertical_method;   // &departure_points
  // formulation
  bool rotating = false, shallow = true, init_exner_bt = true;
  bool viscosity = false;  // &mixing: constant-coefficient viscosity after each step
  r_def viscosity_mu = 0.0;
  // &mixing with smagorinsky = .true. (horizontal Smagorinsky mixing, without the UM boundary layer).
  struct Smagorinsky {
    bool on = false;
    r_def mix_factor = 0.0, max_diff_factor = 0.0;
    bool conservative_diffusion = false, density_weighted = false, fullstress = false;
    bool use_geo = false;  // smag_l_calc = 'use_geo'
    bool fast_um = false;  // smagorinsky_placement = 'fast' with the UM boundary layer: done by the fast physics (see atm_physics)
    bool outer_um = false;  // placement 'outer' with the UM boundary layer: after the fast physics of each outer iteration
    bool end_um = false;    // placement 'end' with the UM boundary layer: in mixing_alg at the end of the step
  } smagorinsky;
  std::string eos_method, moisture_formulation;
  // idealised test and initial state
  std::string test, pressure_method, wind_profile;
  r_def omega = 0.0;  // &planet omega, unscaled
  r_def f_lat = -32768.0 * 32768.0, f_lon = -32768.0 * 32768.0;  // planar: &base_mesh f_lat_deg, &idealised f_lon_deg (rmdi if unset)
  std::vector<r_def> profile_data, profile_heights;  // test 'specified_profiles': &initial_temperature
  // test 'specified_profiles': &initial_temperature profile_variable
  // ('potential' or 'absolute') and the &initial_vapour profile (moist runs).
  std::string temp_profile_variable = "potential", vapour_profile_variable = "mr";
  std::vector<r_def> vapour_profile_data, vapour_profile_heights;
  bool perturb_init = false;  // &idealised: random perturbation of the initial theta
  int perturb_magnitude = 0, perturb_seed = 0;
  r_def wind_u = 0.0, wind_v = 0.0;
  bool smp_init_wind = false;  // sample the initial wind (u0, v0) at W2 nodes  // 'constant_uv': eastward and northward wind
  lfric::idealised::GravityWaveTest gw;
  // planet
  r_def gravity, cp, rd, p_zero, kappa, planet_radius;
  // orography: 'none' or 'analytic' (the DCMIP 2.0.0 mountain on the sphere)
  std::string orog_init_option = "none", orog_profile;
  int orography_order = 2;  // &orography: the order of the surface altitude's W0 nodes + 1
  // (the surface altitude read from a file: its own ancillary, or the start dump's field)
  bool orography_from_file() const { return (orog_init_option == "ancil" && ancil.on) || orog_init_option == "start_dump"; }
  // init_option 'fd_start_dump' (with use_physics): the initial state read from a UM2LFRic start dump (start_dump.cpp). `path` is also
  // set for orog_init_option 'start_dump' without it: the file is then read for the surface altitude alone (a restart does that too).
  struct StartDump {
    bool on = false;
    bool w2h_wind = false;  // read_w2h_wind: the wind normal to the cell faces, on the W2H dofs, instead of the zonal and meridional winds
    std::string path, exner_method = "hydrostatic";
    int eos_height = 0;
    bool sort_theta = false;
  } start_dump;
  bool regrav_interp = false;  // the start dump's temperature is given at geopotential heights (a deep atmosphere only)
  // init_option 'checkpoint_dump': the initial state read from a checkpoint file (of another run) in the start dump's place,
  // <start_dump_directory>/<start_dump_filename>; a new run otherwise (checkpoint_read is a restart)
  struct CheckpointDump {
    bool on = false;
    std::string path;  // (without the .nc)
  } checkpoint_dump;
  // ancil_option 'fixed' or 'updating' (ancil.cpp): the ancillary files are read at start-up (and with 'updating' again as the clock runs); their directory and the
  // paths of the &files namelist (relative to it, without the .nc)
  struct Ancil {
    bool on = false;
    bool from_start_dump = false;  // ancil_option 'start_dump' (`on` is off): the ozone and the sea surface temperature are fields of the dump
    bool updating = false;  // ancil_option 'updating': the time-varying ancillaries follow the clock (ancil.hpp Updater)
    std::string directory;
    std::string easy_directory;  // ea_ancil_directory: the easy aerosol files' directory
    std::map<std::string, std::string> path;  // &files key (e.g. "soil_ancil_path") -> path
    bool idealised = false;  // ancil_option 'idealised' (`on` is false): the radiatively active gases, and the internal flux
  } ancil;
  // The aerosol mesh of &multires_coupling (coarse_aerosol.cpp): the GLOMAP climatology, RADAER and stratospheric aerosol chain on a
  // coarser mesh (coarse_rad_aerosol), and the ozone and aerosol ancillaries read on it (&initialization coarse_*_ancil)
  struct AerosolMesh {
    bool rad = false;            // coarse_rad_aerosol (with section_choice aerosol 'um')
    bool ancil = false;          // coarse_ozone_ancil, and coarse_aerosol_ancil when the aerosol file is read
    std::string mesh_name;       // aerosol_mesh_name
    std::string recovery_order;  // 'constant' or 'linear' (reconstruction 'simple')
    bool lowest_order = false;   // lowest_order_aero_flag
    std::string directory;       // &files coarse_ancil_directory
    bool on() const { return rad || ancil; }
  } aerosol_mesh;
  struct Dcmip200 {
    r_def mountain_height = 0, radius = 0, osc_half_width = 0, lambda_centre = 0, phi_centre = 0;
  } dcmip200;
  struct Bell {  // orography_bell_spherical, converted to radians as bell_spherical_constructor does
    r_def mountain_height = 0, radius_lon = 0, radius_lat = 0, lambda_centre1 = 0, lambda_centre2 = 0, phi_centre1 = 0,
          phi_centre2 = 0;
  } bell;
  struct CartesianMountain {  // orography_schar_cartesian / orography_agnesi_cartesian
    r_def mountain_height = 0, half_width_x = 0, half_width_y = 0, wavelength = 0, x_centre = 0, y_centre = 0;
    std::string direction = "x";
  } cart_mountain;
// A prescribed forcing or relaxation profile (&temp_tend_data,
// &vapour_forcing, &wind_forcing, ...): number_heights values at each of
// number_times times, time-major; data_v holds the v profile of a wind.
struct ProfileForcing {
  std::string coordinate = "height";
  int number_heights = 0, number_times = 0;
  std::vector<r_def> heights, times, data, data_v;
  r_def timescale = 0;           // relaxation schemes
  std::string variable = "mr";   // &vapour_relax
};
// &initial_wind's piecewise-linear profiles ('pw_linear' with smp_init_wind).
struct PwLinearWind {
  std::vector<r_def> heights_uv, data_u, data_v, heights_w, data_w;
};
PwLinearWind pw_linear;


  // &boundaries: a limited-area model (lbc_method 'coordinate_based', on a
  // periodic mesh, with analytic lateral boundary conditions).
  struct Lam {
    bool on = false;
    int boundary_s = 0, boundary_n = 0, boundary_e = 0, boundary_w = 0;
    int rim_width_ns = 0, rim_width_ew = 0, outer_width_ns = 0, outer_width_ew = 0;
    int inner_width_ns = 0, inner_width_ew = 0, edge_cells_ns = 0, edge_cells_ew = 0;
    bool normal_only = true;
    std::string blend_frequency = "inner", lbc_option = "none";
    // lbc_option 'um2lfric_file': the LBC file (&files lbc_directory, lbc_filename) and &boundaries lbc_eos_height
    std::string lbc_directory, lbc_filename;
    int lbc_eos_height = 0;
    bool casim_lbc = false;  // um2lfric LBCs with CASIM: its number fields' blending zone is set
    r_def tau_r = 1.0;
    // lbc_method 'onion_layer' (on a non-periodic mesh): the blending zone in cells from the mesh's edge
    bool onion = false;
    std::vector<r_def> blending_weights, blending_weights_w2v;
    int solver_boundary_depth = 0, transport_boundary_depth = 0;
    std::string transport_overwrite_freq = "final";
    bool non_periodic = false;  // base_mesh topology
  } lam;

  struct Physics {  // use_physics: &section_choice, &physics, &initialization
    std::string cloud = "none", evap_condense_placement = "fast";
    bool sample_physics_scalars = true, sample_physics_winds = true, sample_physics_winds_correction = false,
         zero_w2v_wind = false;
    bool external_forcing = false;                        // &section_choice
    bool write_conservation_diag = false;                 // &io (dry runs only)
    std::string theta_forcing = "none", wind_forcing = "none";  // &external_forcing
    std::string vapour_forcing_kind = "none";                   // &external_forcing vapour_forcing
    ProfileForcing temp_tend, vapour_forcing, wind_forcing_profile;  // theta 'temp_tend', vapour and wind 'profile'
    bool vertadvect_forcing = false;                            // &external_forcing
    ProfileForcing vertadvect;                                  // &vertadvect (profile_data_w)
    bool geostrophic_forcing = false;                           // &external_forcing
    ProfileForcing geostrophic;                                 // &geostrophic_forcing (u and v)
    bool theta_relaxation = false, vapour_relaxation = false, wind_relaxation = false;
    ProfileForcing theta_relax, vapour_relax, wind_relax;       // &theta_relax, &vapour_relax, &wind_relax
    bool um_physics = false;  // lfric_atm's UM/JULES schemes (atm_physics.cpp)
    // &energy_correction: 'none', 'diag' (the correction is computed and logged) or 'apply' (it also heats the model);
    // the correction is updated when a multiple of reset_hours hours has passed
    std::string encorr_usage = "none";
    int encorr_reset_hours = 0;
    std::string unported;  // the first physics option set that the port lacks, if any
  } physics;
  // &section_choice iau, iau_surf and iau_sst, and &iau: the incremental analysis update (iau.cpp): the modes 'instantaneous' (added
  // once, to the initial state), 'time_window' (added over the window) and 'time_mixed' (the analysis increments instantaneous, the
  // control-pert increments over the window), with analysis, control-pert (pertinc), additive inflation (addinf) and bias
  // correction (bcorr) increments, the last three also as tendencies, the multifile reads of analysis, addinf and bcorr increments,
  // the level-one temperature, and the land-surface and SST increments
  struct Iau {
    struct File {  // a &iau_ainc_io, &iau_addinf_io or &iau_bcorr_io instance: a file read from a step on (start_time seconds)
      std::string name, filename;
      int start_time = 0;
    };
    bool on = false;
    std::string mode = "instantaneous", path;  // &iau iau_mode; &files iau_path
    bool pc2 = false, wet_density = false;
    bool tendency_ainc = false, tendency_pertinc = false, tendency_addinf = false, tendency_bcorr = false;
    bool use_pertinc = false, use_addinf = false, use_bcorr = false, use_level_one_temp = false, ainc_multifile = false, outerloop = false;
    bool surf = false, sst = false;  // section_choice iau_surf, iau_sst
    std::string pert_path, addinf_path, bcorr_path, surf_path, sst_path;  // &files iau_pert_path, ...
    std::vector<File> ainc_io, addinf_io, bcorr_io;
    int ts_start = 1, window_length = 0;
  } iau;
  // &nudging, &files nudging_directory and nudging_filename (nudging.cpp): theta and the wind relaxed towards a reference
  // file when &external_forcing theta_forcing and wind_forcing are 'nudging'
  struct Nudging {
    bool on = false;
    bool coarse = false;      // multires_coupling coarse_nudging: the reference fields and the relaxation on the nudging mesh
    std::string mesh_name;    // multires_coupling nudging_mesh_name (with coarse_nudging)
    std::string method = "convolution", source = "ecmwf", directory, filename;
    double relax_time_theta = 0, relax_time_u = 0, relax_time_v = 0;  // hours
    double spinup_start = 0, spinup_end = 0, stop_time = 0;           // hours
    int level_bottom = 0, level_taper_bottom = 0, level_taper_top = 0, level_top = 0, min_tropopause_level = 0, num_ref_data_levels = 137;
    int spectral_kmax = 0, spectral_kmin = 0, spectral_stencil_extent = 0;
    double spectral_envelope_width = 0;
  } nudging;
  // &initial_temperature perturb='random': Gaussian-free uniform noise of +-size on theta between start and end (m)
  bool theta_perturb_random = false;
  r_def theta_pert_size = 0, theta_pert_start = 0, theta_pert_end = 0;
  std::string stretching_method = "linear";  // &extrusion: how levels follow the surface
  r_def stretching_height = 0;

  static Settings from_file(const std::string& path);
};

// Indices into the moisture factors (moist_dyn): they are all one when dry.
enum { gas_law = 0, total_mass = 1, water = 2, num_moist_factors = 3 };
// Indices into the mixing ratios (mr_indices_mod): vapour, cloud liquid,
// rain, snow, graupel, cloud ice.
enum { imr_v = 0, imr_cl = 1, imr_r = 2, imr_s = 3, imr_g = 4, imr_ci = 5, nummr = 6 };
// Gas constant of water vapour (driver_water_constants_mod), J/kg/K.
inline constexpr lfric::r_def gas_constant_h2o = 461.51;

// Indices into a bundle of the four prognostic fields.
enum { igh_u = 0, igh_t = 1, igh_d = 2, igh_p = 3, bundle_size = 4 };
using Bundle = std::array<lfric::Field, bundle_size>;

struct Model;

// Mesh-dependent fields the transport scheme needs, built on first use
// (ports of parts of transport_constants_mod and sci_geometric_constants_mod).
struct TransportConstants {
  lfric::Field detj_at_w3;        // cell volume factor: det J at W3 nodes
  lfric::Field mm_w3_diag;        // diagonal of the W3 mass matrix
  lfric::Field detj_at_w2;        // det J at W2 nodes, averaged between the cells sharing a face
  lfric::Field detj_at_w2_above;  // as detj_at_w2, but vertical faces take the cell above
  lfric::Field detj_at_w2_below;  // ... or the cell below
  // Reconstruction weights of the method-of-lines scheme, as the Fortran holds them: multidata fields, ndata first
  // (transport_constants_mod).
  // Horizontal: W3 on the 2D mesh, ndata = 4 faces x stencil cells.
  lfric::Field hori_w3_mol_coeffs;
  // Vertical weights, Wtheta, ndata values per level: the "reversible" set
  // (two cells centred on a face) and the upwind-biased set (three cells).
  lfric::Field rev_vert_w3_mol_coeffs, vert_w3_mol_coeffs;
  // W3 -> W2 operators projecting a Cartesian velocity component onto the wind.
  std::array<lfric::Operator, 3> project_to_w2;
  lfric::Field hori_wt_mol_coeffs;                // as hori_w3, for fields on Wtheta
  // Vertical derivative weights (Wtheta, ndata = 2 (order + 1) per level), centred and upwind-biased
  lfric::Field rev_vert_wt_mol_coeffs, vert_wt_mol_coeffs;
  lfric::Field height_wth_shifted;  // get_height_fv(shifted mesh, Wtheta), for the Koren limiter
  lfric::Field mm_wtheta_lumped_inv;              // 1 / (row sums of the Wtheta mass matrix)
  lfric::Field mm_wtheta_diag;                    // diagonal of the Wtheta mass matrix
  // panel_edge_treatment = 'extended_mesh': halo cells across a panel edge
  // seen in the owned panel's coordinates, and the remap weights onto them.
  std::array<lfric::Field, 3> extended_chi;
  // The remap weights and indices (get_extended_mesh_weights / _indices): W3 multidata data on the 2D mesh, two
  // values per cell (the linear remap), computed for every cell out to the edge of the halo and never exchanged.
  // An index is the position of a source cell in the line of cells through the halo cell (zero-based).
  lfric::View<r_def*> ext_remap_weights;
  lfric::View<int*> ext_remap_indices;
  std::shared_ptr<const lfric::FunctionSpace> ext_remap_fs;
};

// Which time-stepping scheme is calling transport: it decides the wind the
// fields are transported with.
enum class Stepper { rk, siqn, tr, bdf2 };  // tr, bdf2: the stages of TR-BDF2

// Port of gungho_transport_control_alg: the increments to density, wind and
// potential temperature from advection over one step. Runge-Kutta stepping
// transports with wind_n; the semi-implicit scheme with the mean of wind_n
// and wind_np1.
// With moisture, mr_out receives the transported mixing ratios mr_in.
// The cheap transport update (cheap_update) and the dry density at the start
// of the step (rho_d_n), as the semi-implicit stepper passes them.
struct FfslTransport;  // ffsl.hpp
struct TransportOuterState {
  int outer = 1;
  const Bundle* prev_inc = nullptr;      // the previous outer iteration's increments
  const lfric::Field* wind_prev = nullptr;
  const lfric::Field* rho_d_n = nullptr;
  // The physics tracers' transport (tracer_transport.hpp), called after the potential temperature's.
  std::function<void(FfslTransport&)> tracer_hook;
  // TR-BDF2: the dry density at the start of the step, and the dry mass flux
  // built up over the step (with moisture, the tracers' reference flux).
  const lfric::Field* rho_d_n_start = nullptr;
  const lfric::Field* total_dry_flux = nullptr;
};
void gungho_transport_control_alg(Model& model, const Bundle& advection_inc, const Bundle& advected_fields,
                                  const lfric::Field& wind_np1, const lfric::Field& wind_n, Stepper stepper,
                                  const std::array<lfric::Field, 6>* mr_out = nullptr,
                                  const std::array<lfric::Field, 6>* mr_in = nullptr,
                                  const TransportOuterState* outer_state = nullptr);
struct Model;
// Port of moist_dyn_factors_alg (gungho_model.cpp).
void moist_dyn_factors(Model& model);

// A time-stepping scheme (port of timestep_method_type).
class TimestepMethod {
 public:
  virtual ~TimestepMethod() = default;
  virtual void step(Model& model) = 0;
};

// A coarser mesh of the multigrid chain, with its own coordinates and
// constants, and the map from its cells to the next finer level's.
struct MeshLevel {
  lfric::Meshes meshes;
  lfric::Coordinates coordinates;
  std::unique_ptr<lfric::FemConstants> constants;
  lfric::MeshMap map_to_finer;
  lfric::Field mm_wtheta_lumped_inv;  // built on first use
};

// One level of the multigrid chain as the solver code sees it: level 0 is
// the prime mesh.
struct LevelRef {
  lfric::FunctionSpaceCollection* spaces;
  const lfric::Meshes* meshes;
  const lfric::Coordinates* coordinates;
  lfric::FemConstants* constants;
  lfric::Field* mm_wtheta_lumped_inv;
  int k_h = 0, k_v = 0;  // element orders
  std::shared_ptr<const lfric::FunctionSpace> fs(lfric::FsKind kind) const {
    return spaces->get_fs(meshes->prime, k_h, k_v, kind);
  }
};

struct PhysicsFields;  // physics.hpp
struct EnergyCorrection;  // energy_correction.hpp
class AtmPhysics;      // atm_physics.hpp
struct LamFields;      // lam.hpp
struct FfslState;  // ffsl.cpp: constants and caches of FFSL transport
struct IauState;   // iau.cpp: the analysis increments
struct NudgingState;  // nudging.cpp: the reference file's fields and time axis
struct Model;
// The diagonal of the W3 mass matrix: each cell's volume (transport.cpp).
const lfric::Field& get_detj_at_w3(Model& model);
const lfric::Field& get_mm_w3_diag(Model& model);  // get_detj_at_w3_fv on the prime mesh
lfric::Field compute_detj_at_w3_extended(const lfric::Coordinates& coords,
                                         const std::shared_ptr<const lfric::FunctionSpace>& w3);
const lfric::Field& get_detj_at_w2(Model& model);  // get_detj_at_w2_fv (transport.cpp)
lfric::Field compute_detj_at_w2(const lfric::Coordinates& coordinates,
                                const std::shared_ptr<const lfric::FunctionSpace>& w2);  // on any mesh
// The height of each node of a space above the surface (gungho_model.cpp).
lfric::Field compute_height(Model& model, lfric::FsKind kind);
lfric::Field compute_height_continuous(Model& model, lfric::FsKind kind);  // W1, W2
lfric::Field compute_height(const lfric::Coordinates& c, const std::shared_ptr<const lfric::FunctionSpace>& fs);

struct Model {
  lfric::Config config;
  Settings settings;
  lfric::FunctionSpaceCollection spaces;
  lfric::Meshes meshes;
  lfric::Coordinates coordinates;
  // the prime mesh's chi before the orography is assigned: the Fortran sets the XIOS domains up (their lat/lon) before assign_orography_field
  std::unique_ptr<lfric::Coordinates> coordinates_before_orography;
  std::unique_ptr<lfric::FemConstants> constants;
  lfric::Field height_w3, height_wth;  // height above the surface at W3 and Wtheta nodes
  lfric::Field geopotential;           // at W3 nodes (dycore_constants)
  lfric::Operator coriolis;            // W2 -> W2, built on first use
  TransportConstants transport;
  std::unique_ptr<TimestepMethod> timestep_method;
  int timestep = 0;                    // the current step (the clock's step)
  lfric::Field u, rho, theta, exner;   // prognostic fields
  std::array<lfric::Field, num_moist_factors> moist_dyn;
  std::array<lfric::Field, nummr> mr;  // moisture mixing ratios (Wtheta)

  std::vector<std::unique_ptr<MeshLevel>> coarse_levels;  // multigrid levels 1, 2, ...
  std::shared_ptr<FfslState> ffsl;                         // built on first FFSL transport
  std::shared_ptr<LamFields> lam;                          // limited-area masks and LBCs
  std::unique_ptr<MeshLevel> shifted;                      // LFRic's SHIFTED mesh, when transport needs it
  std::shared_ptr<PhysicsFields> physics;                  // derived fields of physics, when use_physics
  std::shared_ptr<AtmPhysics> atm;                         // lfric_atm's UM and JULES schemes, when um_physics
  std::shared_ptr<IauState> iau;                           // the analysis increments, when section_choice iau
  std::shared_ptr<ancil::SurfaceAltitude> surface_altitude;  // the surface altitude read from the ancillary (orog_init_option 'ancil'): the nudging mesh's orography is mapped from it
  std::unique_ptr<MeshLevel> nudging_level;                // coarse nudging: the nudging mesh, made before the I/O context closes (its domains) and taken by the nudging state
  std::unique_ptr<MeshLevel> aerosol_level;                // the aerosol mesh (settings.aerosol_mesh.on()), with its map to the prime mesh
  std::unique_ptr<MeshLevel> aerosol_shifted;              // its shifted mesh, when the prime mesh has one
  std::shared_ptr<NudgingState> nudging;                   // the nudging reference fields, when theta_forcing is 'nudging'
  std::shared_ptr<EnergyCorrection> encorr;                // the energy correction's state, when encorr_usage is not 'none'
  std::string config_path;                                 // the configuration namelist file
  std::unique_ptr<lfric::io::Output> output;               // diagnostic output (XIOS), when use_xios_io
  // The reference state of the semi-implicit operators (theta_ref, rho_ref, exner_ref and the moist_dyn_*_ref): copied from
  // the state when the operators are rebuilt, checkpointed when the run starts or ends off a rebuild step, and read back
  // by a restart that starts off one (checkpoint.cpp).
  struct ReferenceState {
    lfric::Field theta, rho, exner;
    std::array<lfric::Field, num_moist_factors> moist_dyn;
  } ref;

  int k_h = 0, k_v = 0;  // element orders (finite_element namelist)
  std::shared_ptr<const lfric::FunctionSpace> fs(lfric::FsKind kind) {
    return spaces.get_fs(meshes.prime, k_h, k_v, kind);
  }
  int n_levels() const { return 1 + static_cast<int>(coarse_levels.size()); }
  LevelRef level(int i) {
    if (i == 0) return {&spaces, &meshes, &coordinates, constants.get(), &transport.mm_wtheta_lumped_inv, k_h, k_v};
    MeshLevel& l = *coarse_levels[i - 1];
    return {&spaces, &l.meshes, &l.coordinates, l.constants.get(), &l.mm_wtheta_lumped_inv, k_h, k_v};
  }
};

// Constants of the dynamical core, built on first use.
const lfric::Field& get_geopotential(Model& model);
const lfric::Operator& get_coriolis(Model& model);
Bundle clone_bundle(const Bundle& x);

// Port of semi_implicit_timestep_alg_mod (semi_implicit.cpp).
std::unique_ptr<TimestepMethod> make_semi_implicit_timestep(Model& model);
std::unique_ptr<TimestepMethod> make_tr_bdf2_timestep(Model& model);

// Diagnostic output (diagnostics.cpp): ports of gungho's XIOS set-up and
// gungho_diagnostics_driver.
// init_io: the XIOS context, made after the meshes and coordinates and closed before any input is read (the files
// written and read, the persistor's checkpoint and restart fields, the multidata and time axis sizes).
void initialise_io(Model& model);
// write_initial_output: the output clock's initialisation step, and the initial diagnostics.
void initialise_output(Model& model);
void advance_output(Model& model, int timestep);
void write_diagnostics(Model& model, int timestep);
void finalise_output(Model& model);

void initialise(const std::string& program_name, Model& model);

// The analytic orography (orog_init_option 'analytic') assigned to the heights of another mesh's coordinates (the nudging mesh).
void assign_analytic_orography_to(const Model& model, const lfric::Coordinates& coords);
void step(const std::string& program_name, Model& model, int timestep);
void finalise(const std::string& program_name, Model& model);

}  // namespace gungho_model
