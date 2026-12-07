// Tests of psy::invoke itself: the halo rules read from kernel metadata (checked against what PSyclone generated for
// the Fortran), rules the converted kernels do not exercise, and invoke's run-time behaviour on a real mesh: loops,
// colouring, halo exchanges, dirty/clean marks, reductions and the argument checks. Built into unit_tests (one
// process) and mpi_tests (run under mpirun with 1, 2 and 6 processes).
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "apps/gungho_model/smagorinsky_kernels.hpp"
#include "apps/simple_diffusion/simple_diffusion.hpp"
#include "driver/coordinates.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/function_space.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/parallel.hpp"
#include "science/builtins.hpp"
#include "science/kernels.hpp"

using namespace lfric;
using Catch::Matchers::ContainsSubstring;
namespace smag = gungho_model::smag;

namespace {

// ============================================================================
// The rule tables, as the rules compute them
// ============================================================================

// The halo depth each argument is read to; stencil_extent is used where the argument has a stencil.
template <class K>
constexpr auto read_depths(const int stencil_extent) {
  std::array<int, K::meta_args.size()> d{};
  const int loop = psy::cell_loop_halo_depth<K>();
  for (std::size_t i = 0; i < d.size(); ++i) {
    const psy::Arg& a = K::meta_args[i];
    d[i] = psy::read_halo_depth(a, loop, a.stencil.shape == psy::StencilShape::None ? 0 : stencil_extent);
  }
  return d;
}

// How many halo levels the loop leaves clean for each field it writes (-1 for an argument it does not write).
template <class K>
constexpr auto clean_depths() {
  std::array<int, K::meta_args.size()> d{};
  const int loop = psy::cell_loop_halo_depth<K>();
  for (std::size_t i = 0; i < d.size(); ++i) {
    const psy::Arg& a = K::meta_args[i];
    d[i] = a.type == psy::ArgType::Field && psy::writes(a.access) ? psy::written_clean_depth(a, K::operates_on, loop)
                                                                  : -1;
  }
  return d;
}

template <class K>
constexpr int loop_depth() {
  return psy::cell_loop_halo_depth<K>();
}

template <class K>
constexpr int iteration_arg() {
  return psy::detail::iteration_arg<K>();
}

template <std::size_t N>
using Depths = std::array<int, N>;

using kernels::calc_detj_at_w2_kernel;
using kernels::calc_dA_at_w2_kernel;
using kernels::multiplicity_kernel;
using simple_diffusion::tracer_tutorial_diff_kernel;

}  // namespace

// Each expectation is read from the PSy layer PSyclone generated for the Fortran (paths under reference/src), not
// from the rules: the loop's upper bound (get_last_edge_cell() is halo depth 0, get_last_halo_cell(1) depth 1), the
// halo_exchange(depth=...) calls before the loop, and set_dirty() / set_clean(n) after it. "Read depth" is the depth
// the argument's halo must be clean to (0: no exchange); "clean depth" what the loop leaves clean on a field it writes.
// Where the generated code leaves an exchange out because an earlier loop of the same invoke left the field clean
// (a static skip), or always exchanges because an earlier loop left it dirty, the comment says so: psy::invoke is
// called once per kernel and decides these from the fields' run-time flags, which agree.
TEST_CASE("Rule tables: converted kernels agree with the PSy layer PSyclone generated") {
  // calc_dA_at_w2, calc_detj_at_w2 and multiplicity, in invoke_create_dx_at_w2 of
  //   lfric_core/applications/simple_diffusion/working/simple_diffusion/algorithm/
  //   simple_diffusion_constants_mod_psy.f90
  // Loops 3, 4 and 5 run to get_last_halo_cell(1): each updates a GH_INC field on a continuous space. calc_dA:
  // halo_exchange(depth=1), if dirty, of chi(1), chi(2), chi(3) and panel_id; nothing for the INC field dA. calc_detj:
  // no exchange at all, a static skip (chi and panel_id were left clean by calc_dA's and nothing wrote them since).
  // multiplicity: no exchange. After each loop: set_dirty() on the INC field and no set_clean().
  STATIC_REQUIRE((loop_depth<calc_dA_at_w2_kernel>() == 1));
  STATIC_REQUIRE((read_depths<calc_dA_at_w2_kernel>(0) == Depths<3>{0, 1, 1}));
  STATIC_REQUIRE((clean_depths<calc_dA_at_w2_kernel>() == Depths<3>{0, -1, -1}));
  STATIC_REQUIRE((loop_depth<calc_detj_at_w2_kernel>() == 1));
  STATIC_REQUIRE((read_depths<calc_detj_at_w2_kernel>(0) == Depths<3>{0, 1, 1}));  // generated: none (static skip)
  STATIC_REQUIRE((clean_depths<calc_detj_at_w2_kernel>() == Depths<3>{0, -1, -1}));
  STATIC_REQUIRE((loop_depth<multiplicity_kernel>() == 1));
  STATIC_REQUIRE((read_depths<multiplicity_kernel>(0) == Depths<1>{0}));
  STATIC_REQUIRE((clean_depths<multiplicity_kernel>() == Depths<1>{0}));
  // PSyclone's iteration_space_arg: the first updated field on a continuous space (the INC field).
  STATIC_REQUIRE((iteration_arg<calc_dA_at_w2_kernel>() == 0));
  STATIC_REQUIRE((iteration_arg<calc_detj_at_w2_kernel>() == 0));
  STATIC_REQUIRE((iteration_arg<multiplicity_kernel>() == 0));

  // tracer_tutorial_diff, in invoke_compute_diffusion of
  //   lfric_core/applications/simple_diffusion/working/simple_diffusion/algorithm/simple_diffusion_alg_mod_psy.f90
  // Loop 2 runs to get_last_edge_cell() (GH_WRITE on Wtheta). halo_exchange(depth=stencil_depth) of field_in, if dirty,
  // the only exchange; theta_inc is set_dirty() after, with no set_clean().
  STATIC_REQUIRE((loop_depth<tracer_tutorial_diff_kernel>() == 0));
  STATIC_REQUIRE((read_depths<tracer_tutorial_diff_kernel>(1) == Depths<4>{0, 1, 0, 0}));
  STATIC_REQUIRE((read_depths<tracer_tutorial_diff_kernel>(2) == Depths<4>{0, 2, 0, 0}));
  STATIC_REQUIRE((clean_depths<tracer_tutorial_diff_kernel>() == Depths<4>{0, -1, -1, -1}));
  STATIC_REQUIRE((iteration_arg<tracer_tutorial_diff_kernel>() == 0));

  // calc_delta_at_wtheta, in invoke_13_calc_delta_at_wtheta_kernel_type of
  //   lfric_apps/applications/lfric_atm/working/algorithm/sci_geometric_constants_mod_psy.f90
  // get_last_edge_cell(); no exchange; set_dirty() of delta_at_wtheta after.
  STATIC_REQUIRE((loop_depth<smag::calc_delta_at_wtheta_kernel>() == 0));
  STATIC_REQUIRE((read_depths<smag::calc_delta_at_wtheta_kernel>(0) == Depths<2>{0, 0}));
  STATIC_REQUIRE((clean_depths<smag::calc_delta_at_wtheta_kernel>() == Depths<2>{0, -1}));
  STATIC_REQUIRE((iteration_arg<smag::calc_delta_at_wtheta_kernel>() == 0));

  // The Smagorinsky kernels, in
  //   lfric_apps/applications/lfric_atm/working/algorithm/diffusion/smagorinsky_alg_mod_psy.f90
  // cap_diffusion_coeff (invoke_2): GH_READWRITE on Wtheta, a loop to get_last_edge_cell(), no exchange, set_dirty().
  STATIC_REQUIRE((loop_depth<smag::cap_diffusion_coeff_kernel>() == 0));
  STATIC_REQUIRE((read_depths<smag::cap_diffusion_coeff_kernel>(0) == Depths<2>{0, 0}));
  STATIC_REQUIRE((clean_depths<smag::cap_diffusion_coeff_kernel>() == Depths<2>{0, -1}));
  STATIC_REQUIRE((iteration_arg<smag::cap_diffusion_coeff_kernel>() == 0));

  // diffusion_flux (invoke_12, loop 2): GH_INC on W2H, get_last_halo_cell(1). halo_exchange(depth=1) of tracer_shifted
  // (always: setval_X earlier in the invoke left it dirty, a static decision), then visc_h, rho_in_w2h, dx_at_w2, da
  // and rmult if dirty; none for the INC field flux (its setval_c made it clean to 1 anyway). After: set_dirty() only.
  STATIC_REQUIRE((loop_depth<smag::diffusion_flux_kernel>() == 1));
  STATIC_REQUIRE((read_depths<smag::diffusion_flux_kernel>(0) == Depths<7>{0, 1, 1, 1, 1, 1, 1}));
  STATIC_REQUIRE((clean_depths<smag::diffusion_flux_kernel>() == Depths<7>{0, -1, -1, -1, -1, -1, -1}));
  STATIC_REQUIRE((iteration_arg<smag::diffusion_flux_kernel>() == 0));

  // fv_divergence_2d (invoke_12, loop 3): GH_WRITE on W3, get_last_edge_cell(); no exchange (the flux is read at its
  // annexed dofs only); set_dirty() of increment_shifted.
  STATIC_REQUIRE((loop_depth<smag::fv_divergence_2d_kernel>() == 0));
  STATIC_REQUIRE((read_depths<smag::fv_divergence_2d_kernel>(0) == Depths<3>{0, 0, 0}));
  STATIC_REQUIRE((clean_depths<smag::fv_divergence_2d_kernel>() == Depths<3>{0, -1, -1}));
  STATIC_REQUIRE((iteration_arg<smag::fv_divergence_2d_kernel>() == 0));

  // sample_wtheta_to_w3 (invoke_15, loop 2): GH_WRITE on W3, get_last_edge_cell(); no exchange; set_dirty().
  STATIC_REQUIRE((loop_depth<smag::sample_wtheta_to_w3_kernel>() == 0));
  STATIC_REQUIRE((read_depths<smag::sample_wtheta_to_w3_kernel>(0) == Depths<2>{0, 0}));
  STATIC_REQUIRE((clean_depths<smag::sample_wtheta_to_w3_kernel>() == Depths<2>{0, -1}));
  STATIC_REQUIRE((iteration_arg<smag::sample_wtheta_to_w3_kernel>() == 0));

  // diffusion_momentum_flux (invoke_16, loop 7): five GH_WRITE fields (W3, W3, W1, W1, ANY_SPACE(1)),
  // get_last_edge_cell(). halo_exchange(depth=smag_stencil_depth) of u_physics (always: X_divideby_Y earlier in the
  // invoke left it dirty), then dx_at_w2, da_at_w2, visc_m_w2h, rho_in_w2h and panel_id if dirty: the six stencil
  // arguments (5, 6, 7, 10, 15, 16); nothing for the others. After: set_dirty() of the five written fields.
  // PSyclone's iteration_space_arg is the first updated field on a continuous space, uflux_w1 (index 2); the generated
  // code takes nlayers from the first field instead, uflux_w3: the same on every mesh used.
  STATIC_REQUIRE((loop_depth<smag::diffusion_momentum_flux_kernel>() == 0));
  STATIC_REQUIRE((read_depths<smag::diffusion_momentum_flux_kernel>(1) ==
                  Depths<20>{0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0}));
  STATIC_REQUIRE((clean_depths<smag::diffusion_momentum_flux_kernel>() ==
                  Depths<20>{0, 0, 0, 0, 0, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1}));
  STATIC_REQUIRE((iteration_arg<smag::diffusion_momentum_flux_kernel>() == 2));

  // divergence_momentum_flux (invoke_16, loop 8): GH_WRITE on W2, get_last_edge_cell(). halo_exchange(depth=
  // smag_stencil_depth) of uflux_w3 and vflux_w3 (always: the previous loop left them dirty); none for panel_id, a
  // static skip (the exchange before loop 7 left it clean); nothing for the rest. After: set_dirty() of du.
  STATIC_REQUIRE((loop_depth<smag::divergence_momentum_flux_kernel>() == 0));
  STATIC_REQUIRE((read_depths<smag::divergence_momentum_flux_kernel>(1) ==
                  Depths<13>{0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0}));  // panel_id (9): generated none, static skip
  STATIC_REQUIRE((clean_depths<smag::divergence_momentum_flux_kernel>() ==
                  Depths<13>{0, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1}));
  STATIC_REQUIRE((iteration_arg<smag::divergence_momentum_flux_kernel>() == 0));

  // smagorinsky_shear, in invoke_2_smagorinsky_shear_kernel_type of
  //   lfric_apps/applications/lfric_atm/working/algorithm/physics/map_physics_fields_alg_mod_psy.f90
  // GH_WRITE on Wtheta, get_last_edge_cell(); halo_exchange(depth=1), if dirty, of u_physics and panel_id (the two
  // stencil arguments); set_dirty() of shear.
  STATIC_REQUIRE((loop_depth<smag::smagorinsky_shear_kernel>() == 0));
  STATIC_REQUIRE((read_depths<smag::smagorinsky_shear_kernel>(1) == Depths<6>{0, 1, 0, 0, 0, 1}));
  STATIC_REQUIRE((clean_depths<smag::smagorinsky_shear_kernel>() == Depths<6>{0, -1, -1, -1, -1, -1}));
  STATIC_REQUIRE((iteration_arg<smag::smagorinsky_shear_kernel>() == 0));
}

// ============================================================================
// Synthetic metadata: the rules the converted kernels do not exercise
// ============================================================================

namespace {

// A kernel that is only metadata, for the rule tables.
template <auto Meta>
struct Synthetic {
  static constexpr const char* name = "synthetic";
  static constexpr auto meta_args = Meta;
  static constexpr auto operates_on = psy::CELL_COLUMN;
};

using psy::ANY_DISCONTINUOUS_SPACE;
using psy::ANY_SPACE;
using psy::GH_INC;
using psy::GH_READ;
using psy::GH_READINC;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::STENCIL;
using psy::W2;
using psy::W3;
using psy::Wtheta;
using psy::field;

// GH_READINC: a continuous field read and incremented. The loop runs into the halo like an INC loop, but unlike an
// INC field (whose outermost level is only a partial sum and is not read) a READINC field must be clean to the full
// depth to be read. PSyclone HaloReadAccess: needs_clean_outer is false only for access INC.
using ReadInc = Synthetic<psy::args(field(GH_REAL, GH_READINC, W2), field(GH_REAL, GH_READ, W2))>;

// GH_WRITE on a continuous space: every cell writes the same value to a shared dof, so the loop covers owned cells
// only and leaves nothing dirty in the halo. Threaded it is still coloured (cells share dofs).
using WriteContinuous = Synthetic<psy::args(field(GH_REAL, GH_WRITE, W2), field(GH_REAL, GH_READ, W3))>;

// GH_INC on ANY_SPACE: assumed continuous.
using IncAnySpace = Synthetic<psy::args(field(GH_REAL, GH_INC, ANY_SPACE(1)), field(GH_REAL, GH_READ, ANY_SPACE(1)))>;

// A depth-2 stencil read in a loop that already runs one cell into the halo: 1 + 2.
using Stencil2InHaloLoop =
    Synthetic<psy::args(field(GH_REAL, GH_INC, W2), field(GH_REAL, GH_READ, W3, STENCIL(psy::CROSS)),
                        field(GH_REAL, GH_READ, W3, STENCIL(psy::CROSS, 2)))>;

// A vector field read: the depth is per argument (every component is exchanged to it).
using VectorRead = Synthetic<psy::args(field(GH_REAL, GH_INC, W2),
                                       psy::field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(1)))>;

// A kernel updating a discontinuous and a continuous field: the continuous one decides the loop (halo depth 1, an INC
// update), and the discontinuous field written into the halo is clean to that depth.
using DiscontinuousThenContinuous = Synthetic<psy::args(field(GH_REAL, GH_WRITE, Wtheta), field(GH_REAL, GH_INC, W2))>;
using ContinuousThenDiscontinuous = Synthetic<psy::args(field(GH_REAL, GH_INC, W2), field(GH_REAL, GH_WRITE, Wtheta))>;
// All updates GH_WRITE: owned cells only, clean to depth 0 on both.
using AllWrites = Synthetic<psy::args(field(GH_REAL, GH_WRITE, Wtheta), field(GH_REAL, GH_WRITE, W2))>;

// iteration_space_arg: named continuous before ANY_SPACE before discontinuous, whatever the argument order.
using AnyThenNamed = Synthetic<psy::args(field(GH_REAL, GH_WRITE, ANY_SPACE(1)), field(GH_REAL, GH_WRITE, W2))>;
using DiscontinuousThenAny =
    Synthetic<psy::args(field(GH_REAL, GH_WRITE, Wtheta), field(GH_REAL, GH_WRITE, ANY_SPACE(2)))>;
using DiscontinuousThenAnyDisc =
    Synthetic<psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)), field(GH_REAL, GH_WRITE, W3))>;
// Only scalars updated: the first field.
using ScalarOnly = Synthetic<psy::args(psy::scalar(GH_REAL, psy::GH_SUM), field(GH_REAL, GH_READ, W3),
                                       field(GH_REAL, GH_READ, W2))>;

}  // namespace

TEST_CASE("Rule tables: metadata the converted kernels do not exercise") {
  // GH_READINC: depth-1 loop; the READINC field itself must be clean to 1; set_dirty() only afterwards.
  STATIC_REQUIRE((loop_depth<ReadInc>() == 1));
  STATIC_REQUIRE((read_depths<ReadInc>(0) == Depths<2>{1, 1}));
  STATIC_REQUIRE((clean_depths<ReadInc>() == Depths<2>{0, -1}));
  // ... where an INC field in the same position needs no halo exchange (compare diffusion_flux).
  STATIC_REQUIRE((read_depths<Synthetic<psy::args(field(GH_REAL, GH_INC, W2), field(GH_REAL, GH_READ, W2))>>(0) ==
                  Depths<2>{0, 1}));

  // GH_WRITE on a continuous space: owned cells only, nothing left dirty, coloured when threaded.
  STATIC_REQUIRE((loop_depth<WriteContinuous>() == 0));
  STATIC_REQUIRE((read_depths<WriteContinuous>(0) == Depths<2>{0, 0}));
  STATIC_REQUIRE((clean_depths<WriteContinuous>() == Depths<2>{0, -1}));
  STATIC_REQUIRE(psy::writes_shared_dofs<WriteContinuous>());

  // GH_INC on ANY_SPACE.
  STATIC_REQUIRE((loop_depth<IncAnySpace>() == 1));
  STATIC_REQUIRE((read_depths<IncAnySpace>(0) == Depths<2>{0, 1}));
  STATIC_REQUIRE((clean_depths<IncAnySpace>() == Depths<2>{0, -1}));
  STATIC_REQUIRE(psy::writes_shared_dofs<IncAnySpace>());

  // A depth-2 stencil in a halo-depth-1 loop reads to 1 + 2 = 3 (the extent in the metadata is used when the
  // algorithm gives none: the second stencil argument names 2).
  STATIC_REQUIRE((loop_depth<Stencil2InHaloLoop>() == 1));
  STATIC_REQUIRE((read_depths<Stencil2InHaloLoop>(2) == Depths<3>{0, 3, 3}));
  STATIC_REQUIRE((read_depths<Stencil2InHaloLoop>(1) == Depths<3>{0, 2, 2}));

  // A vector field read: one depth for the argument.
  STATIC_REQUIRE((loop_depth<VectorRead>() == 1));
  STATIC_REQUIRE((read_depths<VectorRead>(0) == Depths<2>{0, 1}));

  // Continuous and discontinuous updates in one kernel.
  STATIC_REQUIRE((loop_depth<DiscontinuousThenContinuous>() == 1));
  STATIC_REQUIRE((clean_depths<DiscontinuousThenContinuous>() == Depths<2>{1, 0}));
  STATIC_REQUIRE((iteration_arg<DiscontinuousThenContinuous>() == 1));
  STATIC_REQUIRE((loop_depth<ContinuousThenDiscontinuous>() == 1));
  STATIC_REQUIRE((clean_depths<ContinuousThenDiscontinuous>() == Depths<2>{0, 1}));
  STATIC_REQUIRE((iteration_arg<ContinuousThenDiscontinuous>() == 0));
  STATIC_REQUIRE((loop_depth<AllWrites>() == 0));
  STATIC_REQUIRE((clean_depths<AllWrites>() == Depths<2>{0, 0}));

  // iteration_space_arg's order.
  STATIC_REQUIRE((iteration_arg<AnyThenNamed>() == 1));
  STATIC_REQUIRE((iteration_arg<DiscontinuousThenAny>() == 1));
  STATIC_REQUIRE((iteration_arg<DiscontinuousThenAnyDisc>() == 0));
  STATIC_REQUIRE((iteration_arg<ScalarOnly>() == 1));
}

// ============================================================================
// What the compile-time diagnostics accept and refuse
// ============================================================================

namespace {

// Wrong accessor for a GH_WRITE argument (in<> where out<> is needed).
struct wrong_accessor_kernel {
  static constexpr const char* name = "wrong_accessor";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column&, const psy::in<>&) const {}
};
// No psy::Column.
struct no_column_kernel {
  static constexpr const char* name = "no_column";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::out<>&) const {}
};
// Basis function the metadata asks for but the signature lacks.
struct missing_basis_kernel {
  static constexpr const char* name = "missing_basis";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2), field(GH_REAL, GH_READ, ANY_SPACE(1)));
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(1), psy::GH_BASIS));
  static constexpr auto gh_shape = psy::GH_EVALUATOR;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column&, const psy::inout<>&, const psy::in<>&) const {}
};
struct no_name_kernel {
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta));
  static constexpr auto operates_on = psy::CELL_COLUMN;
};
// Updates fields on two spaces: a multi-target evaluator.
struct two_space_evaluator {
  static constexpr const char* name = "two_space_evaluator";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2), field(GH_REAL, GH_WRITE, W3));
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, psy::GH_BASIS));
  static constexpr auto gh_shape = psy::GH_EVALUATOR;
  static constexpr auto operates_on = psy::CELL_COLUMN;
};
struct redundant_dof_reader {
  static constexpr const char* name = "redundant_dof_reader";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, ANY_SPACE(1)), field(GH_REAL, GH_READ, ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  static constexpr int redundant_halo_depth = 1;
};

}  // namespace

TEST_CASE("Compile-time diagnostics: operator() against the metadata") {
  using F = Field;
  namespace d = psy::detail;
  // The converted kernels fit their metadata for the argument types the algorithms pass.
  STATIC_REQUIRE((d::signature_ok<multiplicity_kernel, F>()));
  STATIC_REQUIRE((d::signature_ok<smag::calc_delta_at_wtheta_kernel, F, F>()));
  STATIC_REQUIRE((d::signature_ok<smag::cap_diffusion_coeff_kernel, F, F>()));
  STATIC_REQUIRE((d::signature_ok<calc_dA_at_w2_kernel, F, std::array<F, 3>, F>()));
  STATIC_REQUIRE((d::signature_ok<tracer_tutorial_diff_kernel, F, psy::StencilArg<F>, F, F>()));
  STATIC_REQUIRE((d::signature_ok<builtins::setval_X_kernel<double>, F, F>()));
  STATIC_REQUIRE((d::signature_ok<builtins::inc_aX_plus_Y_kernel<double>, double, F, F>()));
  STATIC_REQUIRE((d::signature_ok<builtins::X_innerproduct_Y_kernel<double>, psy::Reduction, F, F>()));
  STATIC_REQUIRE((d::signature_ok<builtins::real_to_real_X_kernel<double, float>, F, FieldT<float>>()));
  // ... and the wrong signatures are not.
  STATIC_REQUIRE_FALSE((d::signature_ok<wrong_accessor_kernel, F>()));
  STATIC_REQUIRE_FALSE((d::signature_ok<no_column_kernel, F>()));
  STATIC_REQUIRE_FALSE((d::signature_ok<missing_basis_kernel, F, F>()));
  STATIC_REQUIRE_FALSE((d::signature_ok<multiplicity_kernel, FieldT<float>>()));  // a float field is not r_def
  // The other checks.
  STATIC_REQUIRE(d::HasName<multiplicity_kernel>);
  STATIC_REQUIRE_FALSE(d::HasName<no_name_kernel>);
  STATIC_REQUIRE(d::updates_one_space<calc_dA_at_w2_kernel>());
  STATIC_REQUIRE_FALSE(d::updates_one_space<two_space_evaluator>());
  STATIC_REQUIRE(d::reads_a_field<redundant_dof_reader>());
  STATIC_REQUIRE_FALSE(d::reads_a_field<builtins::setval_c_kernel<double>>());
}

// ============================================================================
// invoke on a real mesh
// ============================================================================

namespace {

constexpr int nlayers = 4;
constexpr int halo_depth = 2;

// A mesh set with the given halo depth (kept until Kokkos finalizes, with the spaces built on it).
struct MeshSet {
  Meshes m;
  FunctionSpaceCollection spaces;
};

MeshSet& mesh_set(const int depth) {
  static std::map<int, MeshSet> sets;
  static bool hooked = false;
  if (!hooked) {
    hooked = true;
    Kokkos::push_finalize_hook([] { sets.clear(); });
  }
  MeshSet& set = sets[depth];
  Meshes& m = set.m;
  if (!m.prime) {
    Config config{};
    const std::string mesh_file = LFRIC_TEST_MESH;
    config.base_mesh.file_prefix = mesh_file.substr(0, mesh_file.size() - 3);  // drop ".nc"
    config.base_mesh.prime_mesh_name = "C24";
    config.base_mesh.geometry = Geometry::Spherical;
    config.base_mesh.topology = Topology::Periodic;
    config.extrusion.domain_height = 1000.0;
    config.extrusion.number_of_layers = nlayers;
    config.planet.scaled_radius = 50000.0;
    config.partitioning.generate_inner_halos = true;
    Logger::instance().set_level(LogLevel::Warning);
    m = init_mesh(config, depth);
  }
  return set;
}

std::shared_ptr<const FunctionSpace> space(const FsKind kind, const int depth = halo_depth) {
  MeshSet& set = mesh_set(depth);
  const bool chi = kind == FsKind::Wchi;
  return set.spaces.get_fs(set.m.prime, chi ? 1 : 0, chi ? 1 : 0, kind);
}

// A value that identifies a dof on every process.
r_def value_of(const std::int64_t global_id) { return static_cast<r_def>(global_id) + 0.5; }

// Owned dofs carry their global id's value; halo dofs hold `halo`.
void fill(const Field& f, const r_def halo) {
  const FunctionSpace& fs = f.fs();
  auto h = Kokkos::create_mirror_view(f.data());
  for (int df = 0; df < fs.undf(); ++df)
    h(df) = df < fs.last_dof_owned() ? value_of(fs.global_dof_id()[df]) : halo;
  Kokkos::deep_copy(f.data(), h);
}

std::vector<r_def> host(const Field& f) {
  const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.data());
  return std::vector<r_def>(h.data(), h.data() + h.extent(0));
}

// Restores psy::options() when a test changes it.
struct ReferenceOrder {
  bool saved = psy::options().reference_order;
  explicit ReferenceOrder(const bool on) { psy::options().reference_order = on; }
  ~ReferenceOrder() { psy::options().reference_order = saved; }
};

// --- kernels written for these tests ------------------------------------------------------------------------

// GH_WRITE on Wtheta reading a W3 field through a stencil whose extent the algorithm chooses, and a plain W3 field.
struct stencil_reader_kernel {
  static constexpr const char* name = "stencil_reader";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),
                                              field(GH_REAL, GH_READ, W3, STENCIL(psy::CROSS)),
                                              field(GH_REAL, GH_READ, W3));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& o, const psy::in_stencil<>& s,
                               const psy::in<>& p) const {
    for (int k = 0; k < col.nlayers; ++k) o(0, k) = s(0, 0, k) + p(0, k);
  }
};

// Updates a discontinuous (GH_WRITE) and a continuous (GH_INC) field.
struct mixed_update_kernel {
  static constexpr const char* name = "mixed_update";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta), field(GH_REAL, GH_INC, W2));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& a, const psy::inout<>& b) const {
    for (int k = 0; k < col.nlayers; ++k) a(0, k) = 1.0;
    for (int df = 0; df < b.ndf(); ++df)
      for (int k = 0; k < col.nlayers; ++k) b(df, k) = b(df, k) + 1.0;
  }
};

// Accepts any of W2, W2H and W2V.
struct any_w2_kernel {
  static constexpr const char* name = "any_w2";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, psy::ANY_W2));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& f) const {
    for (int df = 0; df < f.ndf(); ++df)
      for (int k = 0; k < col.nlayers; ++k) f(df, k) = f(df, k) + 1.0;
  }
};

// x = y on a discontinuous space, two fields sharing the label.
struct copy_discontinuous_kernel {
  static constexpr const char* name = "copy_discontinuous";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(r_def& x, const r_def y) const { x = y; }
};

// A metadata space the port has no function space for.
struct broken_space_kernel {
  static constexpr const char* name = "broken_space";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, psy::W2broken));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(r_def& x) const { x = 0.0; }
};

// A vector field whose components might be on different spaces.
struct vector_reader_kernel {
  static constexpr const char* name = "vector_reader";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, Wtheta), psy::field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(1)));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& o, const psy::in_vector<3>& v) const {
    for (int k = 0; k < col.nlayers; ++k) o(0, k) = v(0, 0, k) + v(1, 0, k) + v(2, 0, k);
  }
};

// Reductions.
struct field_min_kernel {
  static constexpr const char* name = "field_min";
  static constexpr auto meta_args = psy::args(psy::scalar(GH_REAL, psy::GH_MIN), field(GH_REAL, GH_READ, ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(r_def& m, const r_def x) const { m = x < m ? x : m; }
};
struct field_max_kernel {
  static constexpr const char* name = "field_max";
  static constexpr auto meta_args = psy::args(psy::scalar(GH_REAL, psy::GH_MAX), field(GH_REAL, GH_READ, ANY_SPACE(1)));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(r_def& m, const r_def x) const { m = x > m ? x : m; }
};

}  // namespace

TEST_CASE("invoke: an INC kernel gives identical results in reference order and coloured") {
  const auto fs = space(FsKind::W2);
  const Field reference(fs, "reference"), coloured(fs, "coloured");
  {
    const ReferenceOrder order(true);
    psy::invoke(multiplicity_kernel{}, reference);
  }
  {
    const ReferenceOrder order(false);
    psy::invoke(multiplicity_kernel{}, coloured);
  }
  const auto a = host(reference), b = host(coloured);
  REQUIRE(a.size() == b.size());
  int differ = 0;
  r_def most = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    differ += a[i] != b[i];
    most = std::max(most, a[i]);
  }
  CHECK(differ == 0);
  CHECK(most > 1.0);  // some dofs are shared between cells, so colouring mattered
  // Every owned dof is touched by at least one of the cells the loop covers.
  for (int df = 0; df < fs->last_dof_owned(); ++df) REQUIRE(a[df] >= 1.0);
}

TEST_CASE("invoke: written fields are marked as the rules say") {
  const auto wtheta = space(FsKind::Wtheta), w2 = space(FsKind::W2), w3 = space(FsKind::W3);
  SECTION("a discontinuous GH_WRITE and a continuous GH_INC in a depth-1 loop") {
    const Field a(wtheta, "a"), b(w2, "b");
    a.set_clean(halo_depth);
    b.set_clean(halo_depth);
    psy::invoke(mixed_update_kernel{}, a, b);
    CHECK_FALSE(a.is_dirty(1));  // a discontinuous field written into the halo is clean to the loop depth
    CHECK(a.is_dirty(2));
    CHECK(b.is_dirty(1));  // the continuous one's outermost level is a partial sum: clean to depth 0
    CHECK(b.is_dirty(2));
  }
  SECTION("GH_INC on ANY_SPACE leaves the halo dirty") {
    const Field f(w2, "f");
    f.set_clean(halo_depth);
    psy::invoke(multiplicity_kernel{}, f);
    CHECK(f.is_dirty(1));
    CHECK(f.is_dirty(2));
  }
  SECTION("GH_WRITE on a discontinuous space in an owned-cells loop is dirty at every depth") {
    const Field out(w3, "out"), in(wtheta, "in");
    out.set_clean(halo_depth);
    psy::invoke(smag::sample_wtheta_to_w3_kernel{}, out, in);
    CHECK(out.is_dirty(1));
    CHECK(out.is_dirty(2));
    CHECK(in.is_dirty(1));  // read at depth 0: not exchanged
  }
  SECTION("a DOF kernel's redundant halo is clean (setval_c)") {
    const Field f(w2, "f");
    builtins::setval_c(f, 1.0);
    CHECK_FALSE(f.is_dirty(1));
    CHECK(f.is_dirty(2));
    builtins::setval_X(f, f);  // no redundant computation: dirty at every depth
    CHECK(f.is_dirty(1));
  }
}

TEST_CASE("invoke: a dirty stencil field is exchanged when the rules say, a clean one is not") {
  const auto wtheta = space(FsKind::Wtheta), w3 = space(FsKind::W3);
  const Field out(wtheta, "out"), stencil(w3, "stencil"), plain(w3, "plain");
  fill(stencil, -1.0);
  fill(plain, -1.0);
  REQUIRE(stencil.is_dirty(1));

  // Read through a depth-1 stencil (the only depth the port builds): the stencil field is exchanged to depth 1;
  // the plain one (depth 0) is not.
  psy::invoke(stencil_reader_kernel{}, out, psy::stencil(stencil, 1), plain);
  CHECK_FALSE(stencil.is_dirty(1));
  CHECK(stencil.is_dirty(2));
  CHECK(plain.is_dirty(1));
  CHECK(out.is_dirty(1));
  const auto s = host(stencil), p = host(plain);
  int wrong = 0, kept = 0;
  int beyond = 0;  // dofs past halo depth 1 were not asked for and stay as they were
  for (int df = 0; df < w3->undf(); ++df) {
    if (df < w3->last_dof_halo(1)) wrong += s[df] != value_of(w3->global_dof_id()[df]);
    else beyond += s[df] != -1.0;
    kept += df >= w3->last_dof_owned() && p[df] == -1.0;
  }
  CHECK(wrong == 0);
  CHECK(beyond == 0);
  CHECK(kept == w3->undf() - w3->last_dof_owned());

  // The stencil field is now clean: a second call exchanges nothing, so a halo value changed by hand stays changed.
  auto h = Kokkos::create_mirror_view(stencil.data());
  for (int df = w3->last_dof_owned(); df < w3->undf(); ++df) h(df) = -7.0;
  Kokkos::deep_copy(stencil.data(), h);
  psy::invoke(stencil_reader_kernel{}, out, psy::stencil(stencil, 1), plain);
  const auto s2 = host(stencil);
  for (int df = w3->last_dof_owned(); df < w3->undf(); ++df) REQUIRE(s2[df] == -7.0);

  // A stencil of depth 1 needs only the first level clean: with level 1 clean and level 2 dirty, nothing is exchanged.
  stencil.set_dirty();
  stencil.set_clean(1);
  psy::invoke(stencil_reader_kernel{}, out, psy::stencil(stencil, 1), plain);
  CHECK_FALSE(stencil.is_dirty(1));
  CHECK(stencil.is_dirty(2));
}

TEST_CASE("invoke: a DOF reduction equals a plain loop over the owned dofs") {
  const auto fs = space(FsKind::Wtheta);
  const Field x(fs, "x"), y(fs, "y");
  fill(x, 1.0e30);  // halo values must not enter a reduction
  fill(y, -1.0e30);
  auto yh = Kokkos::create_mirror_view(y.data());
  for (int df = 0; df < fs->undf(); ++df) yh(df) = df < fs->last_dof_owned() ? 1.0 / (1.0 + (df % 7)) : -1.0e30;
  Kokkos::deep_copy(y.data(), yh);
  const auto xs = host(x), ys = host(y);
  r_def sum = 0.0, lo = std::numeric_limits<r_def>::max(), hi = -std::numeric_limits<r_def>::max();
  for (int df = 0; df < fs->last_dof_owned(); ++df) {
    const r_def product = xs[df] * ys[df];
    sum = sum + product;
    lo = xs[df] < lo ? xs[df] : lo;
    hi = xs[df] > hi ? xs[df] : hi;
  }
  const r_def global_sum = parallel::global_sum(sum), global_lo = parallel::global_min(lo),
              global_hi = parallel::global_max(hi);

  // GH_SUM, reduced dof by dof as the unthreaded Fortran does: the same bits, whatever the thread count.
  CHECK(builtins::X_innerproduct_Y(x, y, true) == global_sum);
  // ... and as a parallel reduction: the same up to the order of the additions.
  CHECK(builtins::X_innerproduct_Y(x, y, false) == Catch::Approx(global_sum).epsilon(1e-12));
  for (const bool ordered : {true, false}) {
    r_def got_lo = 0.0, got_hi = 0.0;
    psy::invoke(field_min_kernel{}, psy::reduce(got_lo, ordered), x);
    psy::invoke(field_max_kernel{}, psy::reduce(got_hi, ordered), x);
    CHECK(got_lo == global_lo);
    CHECK(got_hi == global_hi);
  }
}

TEST_CASE("invoke: arguments on the wrong space throw before anything runs") {
  const auto wtheta = space(FsKind::Wtheta), w2 = space(FsKind::W2), w3 = space(FsKind::W3),
             w2h = space(FsKind::W2H), w2v = space(FsKind::W2V);
  SECTION("a fixed space must match") {
    const Field delta(w3, "delta"), dx(w2, "dx");  // calc_delta_at_wtheta wants Wtheta first
    delta.set_clean(halo_depth);
    CHECK_THROWS_WITH(psy::invoke(smag::calc_delta_at_wtheta_kernel{}, delta, dx),
                      ContainsSubstring("calc_delta_at_wtheta") && ContainsSubstring("argument 1") &&
                          ContainsSubstring("expects a field on Wtheta") && ContainsSubstring("W3"));
    CHECK_FALSE(delta.is_dirty(1));  // nothing ran, nothing was marked
    const Field right(wtheta, "right"), wrong(w3, "wrong");
    CHECK_THROWS_WITH(psy::invoke(smag::calc_delta_at_wtheta_kernel{}, right, wrong),
                      ContainsSubstring("argument 2") && ContainsSubstring("expects a field on W2"));
    CHECK_NOTHROW(psy::invoke(smag::calc_delta_at_wtheta_kernel{}, right, dx));
  }
  SECTION("ANY_W2 accepts the W2 family only") {
    const Field a(w2, "a"), b(w2h, "b"), c(w2v, "c"), d(w3, "d");
    CHECK_NOTHROW(psy::invoke(any_w2_kernel{}, a));
    CHECK_NOTHROW(psy::invoke(any_w2_kernel{}, b));
    CHECK_NOTHROW(psy::invoke(any_w2_kernel{}, c));
    CHECK_THROWS_WITH(psy::invoke(any_w2_kernel{}, d), ContainsSubstring("expects a field on ANY_W2") &&
                                                           ContainsSubstring("W3"));
  }
  SECTION("ANY_DISCONTINUOUS_SPACE must be discontinuous, and one label one space") {
    const Field w3_a(w3, "w3_a"), w3_b(w3, "w3_b"), theta(wtheta, "theta"), cont(w2, "cont");
    CHECK_NOTHROW(psy::invoke(copy_discontinuous_kernel{}, w3_a, w3_b));
    CHECK_THROWS_WITH(psy::invoke(copy_discontinuous_kernel{}, cont, w3_b),
                      ContainsSubstring("argument 1") && ContainsSubstring("ANY_DISCONTINUOUS_SPACE(1)") &&
                          ContainsSubstring("W2"));
    CHECK_THROWS_WITH(psy::invoke(copy_discontinuous_kernel{}, w3_a, theta),
                      ContainsSubstring("argument 2") && ContainsSubstring("argument 1") &&
                          ContainsSubstring("Wtheta") && ContainsSubstring("W3"));
  }
  SECTION("fields sharing an ANY_SPACE label must share a space (built-ins)") {
    const Field a(w3, "a"), b(wtheta, "b"), c(w3, "c");
    CHECK_NOTHROW(builtins::setval_X(a, c));
    CHECK_THROWS_WITH(builtins::setval_X(a, b), ContainsSubstring("setval_X") && ContainsSubstring("argument 2") &&
                                                    ContainsSubstring("ANY_SPACE(1)"));
    CHECK_THROWS_WITH(b.viewed_on(w3), ContainsSubstring("differ in size"));  // only equal-sized spaces can be viewed
  }
  SECTION("every component of a field vector must be on one space") {
    const Field out(wtheta, "out");
    const std::array<Field, 3> good{Field(w2, "x"), Field(w2, "y"), Field(w2, "z")};
    const std::array<Field, 3> bad{Field(w2, "x"), Field(w2h, "y"), Field(w2, "z")};
    CHECK_NOTHROW(psy::invoke(vector_reader_kernel{}, out, good));
    CHECK_THROWS_WITH(psy::invoke(vector_reader_kernel{}, out, bad),
                      ContainsSubstring("argument 2") && ContainsSubstring("component 2"));
  }
  SECTION("a metadata space the port has no function space for is an error only when used") {
    const Field a(w3, "a");
    CHECK_THROWS_WITH(psy::invoke(broken_space_kernel{}, a), ContainsSubstring("broken_space") &&
                                                                 ContainsSubstring("W2broken") &&
                                                                 ContainsSubstring("no function space"));
    CHECK_NOTHROW(psy::invoke(any_w2_kernel{}, Field(w2, "ok")));
  }
}

// Updates a continuous field (GH_INC, so the loop runs to halo depth 1) and reads a W3 field through a stencil, which
// then needs depth 2.
struct inc_stencil_kernel {
  static constexpr const char* name = "inc_stencil";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_INC, W2), field(GH_REAL, GH_READ, W3, STENCIL(psy::CROSS)));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& o, const psy::in_stencil<>& s) const {
    for (int k = 0; k < col.nlayers; ++k) o(0, k) = o(0, k) + s(0, 0, k);
  }
};

TEST_CASE("invoke: a halo depth the mesh does not have throws before anything runs") {
  // The stencil field must be clean to depth 2 (loop depth 1 + stencil extent 1): fine on a mesh with two halo
  // layers, an error on a mesh with one. Stencils are built to depth 1 only, so the mesh is what is short.
  {
    const auto w2 = space(FsKind::W2), w3 = space(FsKind::W3);
    const Field inc(w2, "inc"), stencil(w3, "stencil");
    CHECK_NOTHROW(psy::invoke(inc_stencil_kernel{}, inc, psy::stencil(stencil, 1)));
  }
  const auto w2 = space(FsKind::W2, 1), w3 = space(FsKind::W3, 1);
  const Field inc(w2, "inc"), stencil(w3, "stencil");
  stencil.set_dirty();
  CHECK_THROWS_WITH(psy::invoke(inc_stencil_kernel{}, inc, psy::stencil(stencil, 1)),
                    ContainsSubstring("inc_stencil") && ContainsSubstring("argument 2") &&
                        ContainsSubstring("halo depth 2") && ContainsSubstring("halo depth 1"));
  CHECK(inc.is_dirty(1));  // not marked clean
  CHECK(stencil.is_dirty(1));             // not exchanged
}

TEST_CASE("Kernels called directly on one column with hand-built accessors") {
  // Two columns of four layers, the second one's values twice the first's.
  const int nl = 4, nlev = nl + 1;
  Kokkos::View<r_def*> visc("visc", 2 * nlev), cap("cap", 2 * nlev), wt("wt", 2 * nlev), w3("w3", 2 * nl);
  Kokkos::View<int**> map_wt("map_wt", 2, 2), map_w3("map_w3", 2, 1);
  auto visc_h = Kokkos::create_mirror_view(visc);
  auto cap_h = Kokkos::create_mirror_view(cap);
  auto wt_h = Kokkos::create_mirror_view(wt);
  auto mw = Kokkos::create_mirror_view(map_wt);
  auto m3 = Kokkos::create_mirror_view(map_w3);
  for (int cell = 0; cell < 2; ++cell) {
    mw(cell, 0) = cell * nlev;
    mw(cell, 1) = cell * nlev + 1;
    m3(cell, 0) = cell * nl;
    for (int k = 0; k < nlev; ++k) {
      visc_h(cell * nlev + k) = 1.0 + k + 10.0 * cell;
      cap_h(cell * nlev + k) = 3.0 + 10.0 * cell;
      wt_h(cell * nlev + k) = (1.0 + k) * (1.0 + cell);
    }
  }
  Kokkos::deep_copy(visc, visc_h);
  Kokkos::deep_copy(cap, cap_h);
  Kokkos::deep_copy(wt, wt_h);
  Kokkos::deep_copy(map_wt, mw);
  Kokkos::deep_copy(map_w3, m3);
  const Kokkos::View<const int**> cmap_wt = map_wt, cmap_w3 = map_w3;

  // cap_diffusion_coeff on cell 1 only: visc = min(visc, cap) at every level of that column.
  smag::cap_diffusion_coeff_kernel{}(psy::Column{1, nl}, psy::inout<>{visc, cmap_wt, 1}, psy::in<>{cap, cmap_wt, 1});
  const auto v = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), visc);
  for (int k = 0; k < nlev; ++k) {
    CHECK(v(0 * nlev + k) == 1.0 + k);  // cell 0 untouched
    CHECK(v(1 * nlev + k) == std::min(11.0 + k, 13.0));
  }

  // sample_wtheta_to_w3 on cell 0: the mean of the Wtheta values below and above each layer.
  smag::sample_wtheta_to_w3_kernel{}(psy::Column{0, nl}, psy::out<>{w3, cmap_w3, 0}, psy::in<>{wt, cmap_wt, 0});
  const auto w = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), w3);
  for (int k = 0; k < nl; ++k) CHECK(w(k) == 0.5 * ((1.0 + k) + (2.0 + k)));
  for (int k = 0; k < nl; ++k) CHECK(w(nl + k) == 0.0);  // cell 1 untouched
}
