// Tests of psy::invoke itself: the halo rules read from kernel metadata (checked against what PSyclone generated for
// the Fortran), rules the converted kernels do not exercise, and invoke's run-time behaviour on a real mesh: loops,
// colouring, halo exchanges, dirty/clean marks, reductions and the argument checks. Built into unit_tests (one
// process) and mpi_tests (run under mpirun with 1, 2 and 6 processes).
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

#include "applications/gungho_model/semi_implicit_kernels.hpp"
#include "applications/gungho_model/smagorinsky_kernels.hpp"
#include "applications/gungho_model/transport_kernels.hpp"
#include "applications/simple_diffusion/simple_diffusion.hpp"
#include "components/driver/coordinates.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/function_space.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/operator.hpp"
#include "infrastructure/parallel.hpp"
#include "infrastructure/quadrature.hpp"
#include "components/science/builtins.hpp"
#include "components/science/columnwise.hpp"
#include "components/science/fem_kernels.hpp"
#include "components/science/intergrid.hpp"
#include "components/science/kernels.hpp"
#include "components/science/operators.hpp"

using namespace lfric;
using Catch::Matchers::ContainsSubstring;
namespace smag = gungho_model::smag;
namespace tk = gungho_model::transport_kernels;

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
using psy::GH_READWRITE;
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
  Config config{};
  Meshes m;
  FunctionSpaceCollection spaces;
};

MeshSet& mesh_set(const int depth, const int layers = nlayers) {
  static std::map<int, MeshSet> sets;
  static bool hooked = false;
  if (!hooked) {
    hooked = true;
    Kokkos::push_finalize_hook([] { sets.clear(); });
  }
  MeshSet& set = sets[depth * 1000 + layers];
  Meshes& m = set.m;
  if (!m.prime) {
    Config& config = set.config;
    const std::string mesh_file = LFRIC_TEST_MESH;
    config.base_mesh.file_prefix = mesh_file.substr(0, mesh_file.size() - 3);  // drop ".nc"
    config.base_mesh.prime_mesh_name = "C24";
    config.base_mesh.geometry = Geometry::Spherical;
    config.base_mesh.topology = Topology::Periodic;
    config.extrusion.domain_height = 1000.0;
    config.extrusion.number_of_layers = layers;
    config.planet.scaled_radius = 50000.0;
    config.partitioning.generate_inner_halos = true;
    config.finite_element.element_order_h = 0;
    config.finite_element.element_order_v = 0;
    config.finite_element.coord_order = 1;
    config.finite_element.coord_order_nonprime = 1;
    config.finite_element.coord_space = CoordSpace::Wchi;
    config.finite_element.coord_system = CoordSystem::XYZ;
    Logger::instance().set_level(LogLevel::Warning);
    m = init_mesh(config, depth);
  }
  return set;
}

std::shared_ptr<const FunctionSpace> space(const FsKind kind, const int depth = halo_depth, const int layers = nlayers) {
  MeshSet& set = mesh_set(depth, layers);
  const bool chi = kind == FsKind::Wchi;
  return set.spaces.get_fs(set.m.prime, chi ? 1 : 0, chi ? 1 : 0, kind);
}

// A fresh set of coordinate fields (chi clean, panel_id dirty, as init_fem leaves them) on the test mesh.
Coordinates make_coordinates(const int depth = halo_depth) {
  MeshSet& set = mesh_set(depth);
  return init_fem(set.config, set.m, set.spaces);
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

// The Fortran kernels named W2 that the algorithms pass W2H (or W2V) fields (w3_to_w2_average_kernel,
// consistent_dispersion_kernel): the same body as any_w2_kernel, with and without w2_parts.
struct w2_label_kernel {
  static constexpr const char* name = "w2_label";
  static constexpr bool w2_parts = true;
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2), field(GH_REAL, GH_READ, W3));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& f, const psy::in<>&) const {
    for (int df = 0; df < f.ndf(); ++df)
      for (int k = 0; k < col.nlayers; ++k) f(df, k) = f(df, k) + 1.0;
  }
};
struct w2_label_plain_kernel {
  static constexpr const char* name = "w2_label_plain";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2), field(GH_REAL, GH_READ, W3));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& f, const psy::in<>&) const {
    for (int df = 0; df < f.ndf(); ++df)
      for (int k = 0; k < col.nlayers; ++k) f(df, k) = f(df, k) + 1.0;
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

// A cell kernel writing a field under ANY_DISCONTINUOUS_SPACE, as LFRic's split_w2_field_kernel does with a W2H field.
struct write_any_disc_cell_kernel {
  static constexpr const char* name = "write_any_disc_cell";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& f) const {
    for (int df = 0; df < f.ndf(); ++df)
      for (int k = 0; k < col.nlayers; ++k) f(df, k) = 5.0;
  }
};

// A metadata space the port has no function space for.
struct trace_space_kernel {
  static constexpr const char* name = "trace_space";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, psy::W2trace));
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

// A DOF kernel on field vectors: as PSyclone's loop passes them, one value per component (convert_cart2sphere_vector).
struct vector_dof_kernel {
  static constexpr const char* name = "vector_dof";
  static constexpr auto meta_args = psy::args(psy::field_vector<3>(GH_REAL, GH_READWRITE, ANY_SPACE(1)),
                                              psy::field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(1)),
                                              psy::scalar(GH_REAL, GH_READ));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(r_def& a, r_def& b, r_def& c, const r_def x, const r_def y, const r_def z,
                               const r_def s) const {
    a = a + s * x;
    b = b - y;
    c = c * z;
  }
};

// A cell kernel writing a field vector through psy::out_vector.
struct write_vector_kernel {
  static constexpr const char* name = "write_vector";
  static constexpr auto meta_args = psy::args(psy::field_vector<3>(GH_REAL, GH_WRITE, W3));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_vector<3>& v) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int i = 0; i < 3; ++i) v(i, 0, k) = 10.0 * (i + 1) + k;
  }
};

// An evaluator updating two spaces: basis functions of W2 at the nodes of each, W3's first (the order of the
// updated arguments), basis before diff-basis.
// (W2's diff basis is its divergence: one component. Reading component 1 read past the array, which made this
// kernel's output depend on whatever the heap held.)
struct multi_target_probe_kernel {
  static constexpr const char* name = "multi_target_probe";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3), field(GH_REAL, GH_WRITE, Wtheta),
                                              field(GH_REAL, GH_READ, W2));
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_EVALUATOR;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& a, const psy::out<>& b, const psy::in<>&,
                               const psy::Basis& basis_on_w3, const psy::Basis& basis_on_wt,
                               const psy::Basis& diff_on_w3, const psy::Basis& diff_on_wt) const {
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < a.ndf(); ++df) a(df, k) = basis_on_w3(0, 2, df) + 1000.0 * diff_on_w3(0, 3, df);
      for (int df = 0; df < b.ndf(); ++df) b(df, k) = basis_on_wt(0, 2, df) + 1000.0 * diff_on_wt(0, 3, df);
    }
  }
};

// gh_evaluator_targets names the target (Wtheta) although the kernel updates a W3 field; two targets come in the order given.
struct explicit_targets_kernel {
  static constexpr const char* name = "explicit_targets";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3), field(GH_REAL, GH_READ, W2),
                                              field(GH_REAL, GH_READ, Wtheta));
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, psy::GH_BASIS));
  static constexpr auto gh_shape = psy::GH_EVALUATOR;
  static constexpr auto gh_evaluator_targets = psy::spaces(Wtheta, W3);
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& a, const psy::in<>&, const psy::in<>&,
                               const psy::Basis& on_wt, const psy::Basis& on_w3) const {
    for (int k = 0; k < col.nlayers; ++k)
      a(0, k) = 1000.0 * on_wt.extent(2) + 100.0 * on_w3.extent(2) + on_w3(0, 1, 0);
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

TEST_CASE("Built-ins inc_a_plus_X and inc_aX_times_Y compute LFRic's expressions in LFRic's order") {
  const auto fs = space(FsKind::Wtheta);
  const Field x(fs, "x"), y(fs, "y");
  fill(x, 3.0);
  fill(y, 5.0);
  const auto x0 = host(x), y0 = host(y);
  const r_def a = 0.1;
  builtins::inc_a_plus_X(a, x);
  const auto plus = host(x);
  builtins::inc_aX_times_Y(a, x, y);
  const auto times = host(x);
  const int n = fs->last_dof_annexed();
  int wrong = 0;
  for (int df = 0; df < n; ++df) {
    const r_def p = a + x0[df];
    wrong += plus[df] != p;
    wrong += times[df] != a * p * y0[df];  // (a x) y, as PSyclone writes it; not a (x y)
  }
  CHECK(wrong == 0);
  CHECK(x.is_dirty(1));
  CHECK(builtins::inc_aX_times_Y_kernel<r_def>::meta_args.size() == 3);
}

TEST_CASE("invoke: a DOF kernel takes each component of a field vector as its own value") {
  using F = FieldT<r_def>;
  using V = std::array<F, 3>;
  STATIC_REQUIRE((psy::detail::signature_ok<vector_dof_kernel, V, V, r_def>()));
  const auto fs = space(FsKind::W3);
  const V a{Field(fs, "a1"), Field(fs, "a2"), Field(fs, "a3")}, p{Field(fs, "p1"), Field(fs, "p2"), Field(fs, "p3")};
  for (int i = 0; i < 3; ++i) {
    fill(a[i], 100.0 * (i + 1));
    fill(p[i], 2.0 + i);
  }
  const auto a0 = host(a[0]), a1 = host(a[1]), a2 = host(a[2]);
  const auto p0 = host(p[0]), p1 = host(p[1]), p2 = host(p[2]);
  for (const Field& f : a) f.set_clean(halo_depth);
  psy::invoke(vector_dof_kernel{}, a, p, 0.25);
  const auto h0 = host(a[0]), h1 = host(a[1]), h2 = host(a[2]);
  int wrong = 0, untouched = 0;
  for (int df = 0; df < fs->undf(); ++df) {
    if (df < fs->last_dof_annexed()) {  // owned and annexed dofs are computed, as PSyclone's DOF loop does
      wrong += h0[df] != a0[df] + 0.25 * p0[df];
      wrong += h1[df] != a1[df] - p1[df];
      wrong += h2[df] != a2[df] * p2[df];
    } else {
      untouched += h0[df] == a0[df] && h1[df] == a1[df] && h2[df] == a2[df];
    }
  }
  CHECK(wrong == 0);
  CHECK(untouched == fs->undf() - fs->last_dof_annexed());
  for (const Field& f : a) CHECK(f.is_dirty(1));  // every component updated is marked
  for (const Field& f : p) CHECK(f.is_dirty(1));  // the read vector is not exchanged for a depth-0 loop
}

TEST_CASE("invoke: a cell kernel writes a field vector through psy::out_vector") {
  const auto fs = space(FsKind::W3);
  const std::array<Field, 3> v{Field(fs, "v1"), Field(fs, "v2"), Field(fs, "v3")};
  psy::invoke(write_vector_kernel{}, v);
  int wrong = 0;
  for (int i = 0; i < 3; ++i) {
    const auto h = host(v[i]);
    for (int cell = 0; cell < fs->mesh().last_edge_cell(); ++cell)
      for (int k = 0; k < fs->nlayers(); ++k) wrong += h[fs->dofmap_host(cell, 0) + k] != 10.0 * (i + 1) + k;
  }
  CHECK(wrong == 0);
}

TEST_CASE("invoke: evaluator kernels with scalar arguments (the equation-of-state samplers)") {
  namespace sik = gungho_model::sik;
  const auto w3 = space(FsKind::W3), wt = space(FsKind::Wtheta);
  const Field rhs(w3, "rhs"), exner(w3, "exner"), rho(w3, "rho"), theta(wt, "theta"), gas(wt, "gas");
  const auto set = [](const Field& f, const r_def base, const r_def step) {
    auto h = Kokkos::create_mirror_view(f.data());
    for (int df = 0; df < f.fs().undf(); ++df) h(df) = base + step * (df % 97);
    Kokkos::deep_copy(f.data(), h);
  };
  set(exner, 0.9, 0.001);
  set(rho, 1.1, 0.002);
  set(theta, 300.0, 0.5);
  set(gas, 1.0, 0.0001);
  set(rhs, 7.0, 0.0);
  for (const Field* f : {&exner, &rho, &theta, &gas}) f->set_clean(halo_depth);
  const r_def kappa = 0.2857142857, rd = 287.05, p_zero = 100000.0;

  const auto b3 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), psy::detail::evaluator_basis(*w3, *w3, false));
  const auto bt = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), psy::detail::evaluator_basis(*wt, *w3, false));
  const auto ex = host(exner), rh = host(rho), th = host(theta), mg = host(gas);

  psy::invoke(sik::rhs_sample_eos_kernel{}, rhs, exner, rho, theta, gas, kappa, rd, p_zero);
  const auto got = host(rhs);
  int wrong = 0, checked = 0;
  for (int cell = 0; cell < w3->mesh().last_edge_cell(); ++cell)
    for (int k = 0; k < w3->nlayers(); ++k)
      for (int df = 0; df < w3->ndf(); ++df) {
        r_def tvd = 0.0, e = 0.0, r = 0.0;
        for (int dft = 0; dft < wt->ndf(); ++dft) {
          const int i = wt->dofmap_host(cell, dft) + k;
          tvd = tvd + (th[i] * mg[i]) * bt(0, dft, df);
        }
        for (int d3 = 0; d3 < w3->ndf(); ++d3) {
          const int i = w3->dofmap_host(cell, d3) + k;
          e = e + ex[i] * b3(0, d3, df);
          r = r + rh[i] * b3(0, d3, df);
        }
        const r_def want = 0.0 - (1.0 - (p_zero / rd * std::pow(e, (1.0 - kappa) / kappa)) / (r * tvd));
        wrong += got[w3->dofmap_host(cell, df) + k] != want;
        ++checked;
      }
  CHECK(checked > 0);
  CHECK(wrong == 0);

  // The pressure sampler touches layers level_bot..level_top only.
  set(exner, 5.0, 0.0);
  psy::invoke(sik::sample_eos_pressure_kernel{rd, p_zero, kappa}, exner, rho, theta, gas, 1, 2);
  const auto pr = host(exner);
  wrong = 0;
  int outside = 0;
  for (int cell = 0; cell < w3->mesh().last_edge_cell(); ++cell)
    for (int k = 0; k < w3->nlayers(); ++k) {
      const int i = w3->dofmap_host(cell, 0) + k;
      if (k < 1 || k > 2) {
        outside += pr[i] == 5.0;
        continue;
      }
      r_def tvd = 0.0;
      for (int dft = 0; dft < wt->ndf(); ++dft) {
        const int j = wt->dofmap_host(cell, dft) + k;
        tvd = tvd + (th[j] * mg[j]) * bt(0, dft, 0);
      }
      const r_def rc = rh[i] * b3(0, 0, 0);
      wrong += pr[i] != std::pow(rd * rc * tvd / p_zero, kappa / (1.0 - kappa));
    }
  CHECK(wrong == 0);
  CHECK(outside == 2 * w3->mesh().last_edge_cell());
}

TEST_CASE("invoke: evaluator kernels get basis functions at the nodes of every target space") {
  namespace d = psy::detail;
  STATIC_REQUIRE((d::n_basis_args<multi_target_probe_kernel>() == 4));
  STATIC_REQUIRE((d::n_basis_args<explicit_targets_kernel>() == 2));
  STATIC_REQUIRE(psy::kernel_evaluator_targets<multi_target_probe_kernel>().n == 2);
  STATIC_REQUIRE(psy::kernel_evaluator_targets<explicit_targets_kernel>().space[0] == psy::Wtheta);
  const auto w2 = space(FsKind::W2), w3 = space(FsKind::W3), wt = space(FsKind::Wtheta);
  const auto at = [](const FunctionSpace& src, const FunctionSpace& target, const bool diff) {
    return Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), d::evaluator_basis(src, target, diff));
  };
  SECTION("two updated spaces") {
    const Field a(w3, "a"), b(wt, "b"), in(w2, "in");
    fill(in, 1.0);
    psy::invoke(multi_target_probe_kernel{}, a, b, in);
    const auto b3 = at(*w2, *w3, false), d3 = at(*w2, *w3, true), bt = at(*w2, *wt, false), dt = at(*w2, *wt, true);
    const auto ah = host(a), bh = host(b);
    int wrong = 0;
    for (int cell = 0; cell < w3->mesh().last_edge_cell(); ++cell)
      for (int k = 0; k < nlayers; ++k) {
        for (int df = 0; df < w3->ndf(); ++df)
          wrong += ah[w3->dofmap_host(cell, df) + k] != b3(0, 2, df) + 1000.0 * d3(0, 3, df);
        for (int df = 0; df < wt->ndf(); ++df) {
          const bool bad = bh[wt->dofmap_host(cell, df) + k] != bt(0, 2, df) + 1000.0 * dt(0, 3, df);
          if (bad && wrong == 0)
            UNSCOPED_INFO("first wrong: Wtheta cell " << cell << " k " << k << " df " << df << " got "
                          << bh[wt->dofmap_host(cell, df) + k] << " want " << bt(0, 2, df) + 1000.0 * dt(0, 3, df)
                          << " map " << wt->dofmap_host(cell, 0) << "," << wt->dofmap_host(cell, 1));
          wrong += bad;
        }
      }
    CHECK(wrong == 0);
  }
  SECTION("gh_evaluator_targets") {
    const Field a(w3, "a"), in(w2, "in"), th(wt, "th");
    fill(in, 1.0);
    fill(th, 1.0);
    psy::invoke(explicit_targets_kernel{}, a, in, th);
    const auto on_w3 = at(*w2, *w3, false);
    const auto ah = host(a);
    int wrong = 0;
    for (int cell = 0; cell < w3->mesh().last_edge_cell(); ++cell)
      for (int k = 0; k < nlayers; ++k)
        wrong += ah[w3->dofmap_host(cell, 0) + k] != 1000.0 * wt->ndf() + 100.0 * w3->ndf() + on_w3(0, 1, 0);
    CHECK(wrong == 0);
  }
  SECTION("basis arrays are computed once per pair of spaces") {
    const auto first = d::evaluator_basis(*w2, *w3, false);
    const auto again = d::evaluator_basis(*w2, *w3, false);
    CHECK(first.data() == again.data());
    CHECK(d::evaluator_basis(*w2, *wt, false).data() != first.data());
    CHECK(d::evaluator_basis(*w2, *w3, true).data() != first.data());
  }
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
  SECTION("ANY_DISCONTINUOUS_SPACE accepts any space, and one label is one space") {
    const Field w3_a(w3, "w3_a"), w3_b(w3, "w3_b"), theta(wtheta, "theta"), cont(w2, "cont"), cont2(w2, "cont2");
    CHECK_NOTHROW(psy::invoke(copy_discontinuous_kernel{}, w3_a, w3_b));
    CHECK_NOTHROW(psy::invoke(copy_discontinuous_kernel{}, cont, cont2));  // LFRic's convention (split_w2_field_kernel)
    CHECK_THROWS_WITH(psy::invoke(copy_discontinuous_kernel{}, w3_a, theta),
                      ContainsSubstring("argument 2") && ContainsSubstring("argument 1") &&
                          ContainsSubstring("Wtheta") && ContainsSubstring("W3"));
    CHECK_THROWS_WITH(psy::invoke(copy_discontinuous_kernel{}, cont, w3_b),
                      ContainsSubstring("argument 2") && ContainsSubstring("argument 1") &&
                          ContainsSubstring("W3") && ContainsSubstring("W2"));
  }
  SECTION("a continuous field under ANY_DISCONTINUOUS_SPACE is written over owned cells, uncoloured, and set dirty") {
    const Field out(w2h, "out");
    out.set_clean(halo_depth);
    psy::invoke(write_any_disc_cell_kernel{}, out);
    CHECK(out.is_dirty(1));  // owned cells only: dirty at every depth
    CHECK(out.is_dirty(halo_depth));
    CHECK(loop_depth<write_any_disc_cell_kernel>() == 0);
    CHECK_FALSE(psy::writes_shared_dofs<write_any_disc_cell_kernel>());
    const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace{}, out.data());
    CHECK(h(0) == 5.0);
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
    CHECK_THROWS_WITH(psy::invoke(trace_space_kernel{}, a), ContainsSubstring("trace_space") &&
                                                                 ContainsSubstring("W2trace") &&
                                                                 ContainsSubstring("no function space"));
    CHECK_NOTHROW(psy::invoke(any_w2_kernel{}, Field(w2, "ok")));
  }
}

TEST_CASE("invoke: a kernel that declares w2_parts takes W2H and W2V fields under its W2 label") {
  const auto w2 = space(FsKind::W2), w2h = space(FsKind::W2H), w2v = space(FsKind::W2V), w3 = space(FsKind::W3),
             wtheta = space(FsKind::Wtheta);
  const Field in(w3, "in");
  fill(in, 0.0);
  in.set_clean(halo_depth);
  SECTION("without the flag a W2 label accepts W2 only") {
    const Field ok(w2, "ok"), bad_h(w2h, "bad_h"), bad_v(w2v, "bad_v");
    CHECK_NOTHROW(psy::invoke(w2_label_plain_kernel{}, ok, in));
    CHECK_THROWS_WITH(psy::invoke(w2_label_plain_kernel{}, bad_h, in),
                      ContainsSubstring("w2_label_plain") && ContainsSubstring("argument 1") &&
                          ContainsSubstring("expects a field on W2") && ContainsSubstring("W2H"));
    CHECK_THROWS_WITH(psy::invoke(w2_label_plain_kernel{}, bad_v, in), ContainsSubstring("W2V"));
  }
  SECTION("with the flag, W2, W2H and W2V are accepted and the kernel sees the field's own ndf and dofmap") {
    for (const auto& fs : {w2, w2h, w2v}) {
      const Field got(fs, "got"), expected(fs, "expected");
      psy::invoke(w2_label_kernel{}, got, in);
      psy::invoke(any_w2_kernel{}, expected);  // ANY_W2: the same loop, bound and colouring (INC on a continuous space)
      const auto a = host(got), b = host(expected);
      REQUIRE(a.size() == b.size());
      int differ = 0;
      for (std::size_t i = 0; i < a.size(); ++i) differ += a[i] != b[i];
      CHECK(differ == 0);
      for (int df = 0; df < fs->last_dof_owned(); ++df) REQUIRE(a[df] >= 1.0);
      CHECK(got.is_dirty(1));
    }
    const Field h(w2h, "h");
    psy::invoke(w2_label_kernel{}, h, in);
    CHECK(h.fs().ndf() == 4);
  }
  SECTION("the flag does not loosen the other arguments or the other spaces") {
    const Field out(w2h, "out"), wrong_in(wtheta, "wrong_in"), wrong_out(w3, "wrong_out");
    CHECK_THROWS_WITH(psy::invoke(w2_label_kernel{}, out, wrong_in),
                      ContainsSubstring("argument 2") && ContainsSubstring("expects a field on W3"));
    CHECK_THROWS_WITH(psy::invoke(w2_label_kernel{}, wrong_out, in),
                      ContainsSubstring("argument 1") && ContainsSubstring("expects a field on W2"));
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
  lfric::View<r_def*> visc("visc", 2 * nlev), cap("cap", 2 * nlev), wt("wt", 2 * nlev), w3("w3", 2 * nl);
  lfric::View<int**> map_wt("map_wt", 2, 2), map_w3("map_w3", 2, 1);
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
  const lfric::View<const int**> cmap_wt = map_wt, cmap_w3 = map_w3;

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

// ============================================================================
// Operators and quadrature (components/science/fem_kernels.hpp)
// ============================================================================

namespace {

using Op = Operator;
using FieldVec = std::array<Field, 3>;
using kernels::QuadratureViews;
using psy::ANY_W2;
using psy::operator_;
namespace fk = lfric::kernels;

using mm_w2_kernel = fk::compute_mass_matrix_w2_kernel;
using mm_w1_kernel = fk::compute_mass_matrix_w1_kernel;
using mm_scalar_kernel = fk::compute_mass_matrix_w_scalar_kernel<r_def>;
using curl_kernel = fk::compute_curl_operator_kernel;
using div_kernel = fk::compute_div_operator_kernel;
using invert_kernel = fk::invert_local_operator_kernel;
using x_times_y_kernel = fk::operator_x_times_y_kernel<r_def>;
using matvec_kernel = fk::matrix_vector_kernel<r_def>;
using tmatvec_kernel = fk::transpose_matrix_vector_kernel<r_def>;
using dgmatvec_kernel = fk::dg_matrix_vector_kernel<r_def>;
using enforce_kernel = fk::enforce_bc_kernel<r_def>;
using diag_kernel = fk::mm_diagonal_kernel<r_def>;

// An operator on one cell's dofs and a quadrature rule, for the rule tables.
using WriteOperator =
    Synthetic<psy::args(operator_(GH_REAL, GH_WRITE, W3, W2), field(GH_REAL, GH_READ, ANY_SPACE(1)))>;
// A written operator decides the loop, whatever else is updated and wherever it stands in the argument list.
using IncThenWriteOperator =
    Synthetic<psy::args(field(GH_REAL, GH_INC, W2), operator_(GH_REAL, GH_WRITE, W3, W2))>;
// Operators only read: the field rules apply (an INC field: depth 1, coloured; a discontinuous GH_WRITE: depth 0).
using ReadOperatorInc = Synthetic<psy::args(field(GH_REAL, GH_INC, W2), field(GH_REAL, GH_READ, W3),
                                            operator_(GH_REAL, GH_READ, W2, W3))>;
using ReadOperatorWriteDisc = Synthetic<psy::args(field(GH_REAL, GH_WRITE, W3), field(GH_REAL, GH_READ, W2),
                                                  operator_(GH_REAL, GH_READ, W3, W2))>;
// nlayers comes from the first field or operator, scalars do not count.
using ScalarThenOperator = Synthetic<psy::args(psy::scalar(psy::GH_INTEGER, GH_READ),
                                               operator_(GH_REAL, GH_READ, W3, W2), field(GH_REAL, GH_WRITE, W3))>;
using FieldThenOperator = Synthetic<psy::args(field(GH_REAL, GH_READ, W3), field(GH_REAL, GH_INC, W2),
                                              operator_(GH_REAL, GH_READ, W2, W3))>;

}  // namespace

// The expectations are read from the PSy layer PSyclone generated for each kernel's Fortran: the loop's upper bound,
// the halo exchanges before it and the set_dirty / set_clean after (none for an operator). Operators have no halo
// state, so their entries read 0 and clean -1.
TEST_CASE("Rule tables: operator kernels agree with the PSy layer PSyclone generated") {
  // compute_mass_matrix_w2, compute_mass_matrix_w1 and the scalar one: invoke_compute_w2_mass_matrix_fe,
  // invoke_compute_w1_mass_matrix_fe, invoke_compute_scalar_mass_matrix_fe in
  //   lfric_apps/applications/lfric_atm/working/algorithm/sci_fem_constants_mod_psy.f90
  // loop0_stop = mesh%get_last_halo_cell(1) (the mesh is mm_op_proxy%fs_from's); a depth-1 halo_exchange, if dirty, of
  // chi(1), chi(2), chi(3) and panel_id, in that order; nothing after (operators have no dirty flags); no colouring.
  STATIC_REQUIRE((loop_depth<mm_w2_kernel>() == 1));
  STATIC_REQUIRE((read_depths<mm_w2_kernel>(0) == Depths<3>{0, 1, 1}));
  STATIC_REQUIRE((clean_depths<mm_w2_kernel>() == Depths<3>{-1, -1, -1}));
  STATIC_REQUIRE((iteration_arg<mm_w2_kernel>() == 0));
  STATIC_REQUIRE_FALSE(psy::writes_shared_dofs<mm_w2_kernel>());
  STATIC_REQUIRE((loop_depth<mm_w1_kernel>() == 1));
  STATIC_REQUIRE((read_depths<mm_w1_kernel>(0) == Depths<3>{0, 1, 1}));
  STATIC_REQUIRE((clean_depths<mm_w1_kernel>() == Depths<3>{-1, -1, -1}));
  STATIC_REQUIRE((iteration_arg<mm_w1_kernel>() == 0));
  STATIC_REQUIRE_FALSE(psy::writes_shared_dofs<mm_w1_kernel>());
  STATIC_REQUIRE((loop_depth<mm_scalar_kernel>() == 1));
  STATIC_REQUIRE((read_depths<mm_scalar_kernel>(0) == Depths<4>{0, 1, 1, 0}));  // extended_mesh: a scalar
  STATIC_REQUIRE((clean_depths<mm_scalar_kernel>() == Depths<4>{-1, -1, -1, -1}));
  STATIC_REQUIRE((iteration_arg<mm_scalar_kernel>() == 0));
  STATIC_REQUIRE_FALSE(psy::writes_shared_dofs<mm_scalar_kernel>());

  // compute_curl_operator: invoke_calculate_curl_fe in
  //   lfric_apps/applications/gravity_wave/working/algorithm/sci_fem_constants_mod_psy.f90
  // get_last_halo_cell(1) (curl_proxy%fs_from's mesh), exchanges of chi(1..3) and panel_id to depth 1, nothing after.
  STATIC_REQUIRE((loop_depth<curl_kernel>() == 1));
  STATIC_REQUIRE((read_depths<curl_kernel>(0) == Depths<3>{0, 1, 1}));
  STATIC_REQUIRE((clean_depths<curl_kernel>() == Depths<3>{-1, -1, -1}));
  STATIC_REQUIRE((iteration_arg<curl_kernel>() == 0));

  // compute_div_operator: invoke_20 in
  //   lfric_apps/applications/lfric_atm/working/algorithm/sci_fem_constants_mod_psy.f90
  // (fused there with operator_x_times_y into one loop): get_last_halo_cell(1) of div_proxy%fs_from's mesh, the same
  // four exchanges to depth 1, nothing after.
  STATIC_REQUIRE((loop_depth<div_kernel>() == 1));
  STATIC_REQUIRE((read_depths<div_kernel>(0) == Depths<3>{0, 1, 1}));
  STATIC_REQUIRE((clean_depths<div_kernel>() == Depths<3>{-1, -1, -1}));
  STATIC_REQUIRE((iteration_arg<div_kernel>() == 0));
  STATIC_REQUIRE((loop_depth<fk::compute_div_operator_w2_family_kernel>() == 1));

  // invert_local_operator: invoke_create_inv_mass_matrix_fe in
  //   lfric_apps/applications/gravity_wave/working/algorithm/sci_fem_constants_mod_psy.f90
  // get_last_halo_cell(1) of mm_inv_proxy%fs_from's mesh; no exchange (operators only); nothing after.
  STATIC_REQUIRE((loop_depth<invert_kernel>() == 1));
  STATIC_REQUIRE((read_depths<invert_kernel>(0) == Depths<2>{0, 0}));
  STATIC_REQUIRE((clean_depths<invert_kernel>() == Depths<2>{-1, -1}));
  STATIC_REQUIRE((iteration_arg<invert_kernel>() == 0));

  // operator_x_times_y: invoke_20 in the same file: the same loop (get_last_halo_cell(1)), no exchange, nothing after.
  STATIC_REQUIRE((loop_depth<x_times_y_kernel>() == 1));
  STATIC_REQUIRE((read_depths<x_times_y_kernel>(0) == Depths<3>{0, 0, 0}));
  STATIC_REQUIRE((clean_depths<x_times_y_kernel>() == Depths<3>{-1, -1, -1}));
  STATIC_REQUIRE((iteration_arg<x_times_y_kernel>() == 0));

  // matrix_vector and transpose_matrix_vector (GH_INC): invoke_1 (loops 2 and 3), in
  //   lfric_apps/applications/gravity_wave/working/algorithm/gravity_wave_alg_mod_psy.f90
  // and invoke_6 of gw_mixed_schur_precon_alg_mod_psy.f90 (matrix_vector): get_last_halo_cell(1); halo_exchange(depth=1)
  // of x if dirty, none for the INC lhs; after: set_dirty() of lhs only. Coloured when threaded.
  STATIC_REQUIRE((loop_depth<matvec_kernel>() == 1));
  STATIC_REQUIRE((read_depths<matvec_kernel>(0) == Depths<3>{0, 1, 0}));
  STATIC_REQUIRE((clean_depths<matvec_kernel>() == Depths<3>{0, -1, -1}));
  STATIC_REQUIRE((iteration_arg<matvec_kernel>() == 0));
  STATIC_REQUIRE(psy::writes_shared_dofs<matvec_kernel>());
  STATIC_REQUIRE((loop_depth<tmatvec_kernel>() == 1));
  STATIC_REQUIRE((read_depths<tmatvec_kernel>(0) == Depths<3>{0, 1, 0}));
  STATIC_REQUIRE((clean_depths<tmatvec_kernel>() == Depths<3>{0, -1, -1}));
  STATIC_REQUIRE((iteration_arg<tmatvec_kernel>() == 0));
  STATIC_REQUIRE(psy::writes_shared_dofs<tmatvec_kernel>());

  // dg_matrix_vector (GH_WRITE on a discontinuous space): loops 4 and 5 of the same invoke_1:
  // get_last_edge_cell(); no exchange of x (read at its annexed dofs only); set_dirty() of lhs, no set_clean.
  STATIC_REQUIRE((loop_depth<dgmatvec_kernel>() == 0));
  STATIC_REQUIRE((read_depths<dgmatvec_kernel>(0) == Depths<3>{0, 0, 0}));
  STATIC_REQUIRE((clean_depths<dgmatvec_kernel>() == Depths<3>{0, -1, -1}));
  STATIC_REQUIRE((iteration_arg<dgmatvec_kernel>() == 0));
  STATIC_REQUIRE_FALSE(psy::writes_shared_dofs<dgmatvec_kernel>());

  // enforce_bc: invoke_6 (loop 4) of
  //   lfric_apps/applications/gravity_wave/working/algorithm/gw_mixed_schur_precon_alg_mod_psy.f90
  // get_last_halo_cell(1) (GH_INC); no exchange; set_dirty() only; boundary_dofs passed after map.
  STATIC_REQUIRE((loop_depth<enforce_kernel>() == 1));
  STATIC_REQUIRE((read_depths<enforce_kernel>(0) == Depths<1>{0}));
  STATIC_REQUIRE((clean_depths<enforce_kernel>() == Depths<1>{0}));
  STATIC_REQUIRE((iteration_arg<enforce_kernel>() == 0));
  STATIC_REQUIRE(psy::detail::applies_bcs<enforce_kernel>());
  STATIC_REQUIRE((psy::detail::bc_arg<enforce_kernel>() == 0));

  // mm_diagonal: invoke_8 (loop 1) of
  //   lfric_apps/applications/lfric_atm/working/algorithm/sci_fem_constants_mod_psy.f90
  // get_last_halo_cell(1); no exchange; set_dirty() of the INC field only.
  STATIC_REQUIRE((loop_depth<diag_kernel>() == 1));
  STATIC_REQUIRE((read_depths<diag_kernel>(0) == Depths<2>{0, 0}));
  STATIC_REQUIRE((clean_depths<diag_kernel>() == Depths<2>{0, -1}));
  STATIC_REQUIRE((iteration_arg<diag_kernel>() == 0));
  STATIC_REQUIRE(psy::writes_shared_dofs<diag_kernel>());

  // The other kernels are not boundary-condition kernels, and names are matched as PSyclone's bc_kern_regex does.
  STATIC_REQUIRE_FALSE(psy::detail::applies_bcs<matvec_kernel>());
  STATIC_REQUIRE_FALSE(psy::detail::applies_bcs<multiplicity_kernel>());
  STATIC_REQUIRE(psy::detail::names_enforce_bc("enforce_bc"));
  STATIC_REQUIRE(psy::detail::names_enforce_bc("enforce_bc_2"));
  STATIC_REQUIRE_FALSE(psy::detail::names_enforce_bc("enforce_bc_"));
  STATIC_REQUIRE_FALSE(psy::detail::names_enforce_bc("enforce_bc_x"));
  STATIC_REQUIRE_FALSE(psy::detail::names_enforce_bc("enforce_bcs"));
  STATIC_REQUIRE_FALSE(psy::detail::names_enforce_bc("my_enforce_bc"));
  STATIC_REQUIRE_FALSE(psy::detail::names_enforce_bc("enforce"));
}

TEST_CASE("Rule tables: operators in metadata the converted kernels do not exercise") {
  // A written operator: depth-1 loop, not coloured, the fields it reads need halo depth 1, no marks.
  STATIC_REQUIRE((loop_depth<WriteOperator>() == 1));
  STATIC_REQUIRE((read_depths<WriteOperator>(0) == Depths<2>{0, 1}));
  STATIC_REQUIRE((clean_depths<WriteOperator>() == Depths<2>{-1, -1}));
  STATIC_REQUIRE_FALSE(psy::writes_shared_dofs<WriteOperator>());
  STATIC_REQUIRE(psy::writes_operator<WriteOperator>());
  // ... and it is the iteration-space argument even when a continuous field is also updated, before it.
  STATIC_REQUIRE((iteration_arg<IncThenWriteOperator>() == 1));
  STATIC_REQUIRE((loop_depth<IncThenWriteOperator>() == 1));
  STATIC_REQUIRE(psy::writes_shared_dofs<IncThenWriteOperator>());  // the field is still coloured
  // A read operator changes nothing: the field rules decide.
  STATIC_REQUIRE((loop_depth<ReadOperatorInc>() == 1));
  STATIC_REQUIRE((read_depths<ReadOperatorInc>(0) == Depths<3>{0, 1, 0}));
  STATIC_REQUIRE((iteration_arg<ReadOperatorInc>() == 0));
  STATIC_REQUIRE_FALSE(psy::writes_operator<ReadOperatorInc>());
  STATIC_REQUIRE((loop_depth<ReadOperatorWriteDisc>() == 0));
  STATIC_REQUIRE((read_depths<ReadOperatorWriteDisc>(0) == Depths<3>{0, 0, 0}));
  STATIC_REQUIRE((clean_depths<ReadOperatorWriteDisc>() == Depths<3>{0, -1, -1}));
  // nlayers: the first field or operator, scalars do not count (PSyclone's first_field_or_operator).
  namespace d = psy::detail;
  STATIC_REQUIRE((d::first_field_or_operator<ScalarThenOperator>() == 1));
  STATIC_REQUIRE((d::first_field_or_operator<FieldThenOperator>() == 0));
  STATIC_REQUIRE((d::first_field_or_operator<matvec_kernel>() == 0));
  STATIC_REQUIRE((d::first_field_or_operator<mm_w2_kernel>() == 0));  // the operator
  // ... which is not always the iteration-space argument (the generated code takes nlayers from the first field).
  STATIC_REQUIRE((iteration_arg<ScalarThenOperator>() == 2));
  STATIC_REQUIRE((iteration_arg<FieldThenOperator>() == 1));
}

namespace {

// --- kernels written for these tests ---------------------------------------------------------------------------

// Writes an operator with the in accessor.
struct wrong_operator_accessor_kernel {
  static constexpr const char* name = "wrong_operator_accessor";
  static constexpr auto meta_args = psy::args(operator_(GH_REAL, GH_WRITE, W3, W3));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column&, const psy::in_operator<>&) const {}
};
// Wants a quadrature rule and does not take it.
struct missing_quadrature_kernel {
  static constexpr const char* name = "missing_quadrature";
  static constexpr auto meta_args = psy::args(operator_(GH_REAL, GH_WRITE, W3, W3));
  static constexpr auto meta_funcs = psy::funcs(psy::func(W3, psy::GH_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column&, const psy::out_operator<>&, const psy::Basis&) const {}
};
// A boundary-condition kernel that does not take boundary_dofs.
struct enforce_bc_without_dofs_kernel {
  static constexpr const char* name = "enforce_bc";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, ANY_SPACE(1)));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column&, const psy::inout<>&) const {}
};
// A GH_QUADRATURE_FACE kernel (not supported yet): only its shape is looked at.
struct face_quadrature_kernel {
  static constexpr const char* name = "face_quadrature";
  static constexpr auto meta_args = psy::args(operator_(GH_REAL, GH_WRITE, W3, W3));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_FACE;
  static constexpr auto operates_on = psy::CELL_COLUMN;
};

// Writes the number of layers it is given into the first dof of each column of the field it updates.
struct nlayers_probe_kernel {
  static constexpr const char* name = "nlayers_probe";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_READ, W3), field(GH_REAL, GH_WRITE, Wtheta));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::in<>&, const psy::out<>& o) const {
    o(0, 0) = static_cast<r_def>(col.nlayers);
  }
};
// The same with an operator first.
struct nlayers_probe_operator_kernel {
  static constexpr const char* name = "nlayers_probe_operator";
  static constexpr auto meta_args =
      psy::args(operator_(GH_REAL, GH_READ, W3, W3), field(GH_REAL, GH_WRITE, Wtheta));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::in_operator<>&, const psy::out<>& o) const {
    o(0, 0) = static_cast<r_def>(col.nlayers);
  }
};
// Reads every argument kind an operator kernel is given, to see invoke hand them over: the rule's weights and the
// operator's shape, written into the operator.
struct shape_probe_kernel {
  static constexpr const char* name = "shape_probe";
  static constexpr auto meta_args = psy::args(operator_(GH_REAL, GH_WRITE, W3, W2));
  static constexpr auto meta_funcs = psy::funcs(psy::func(W3, psy::GH_BASIS), psy::func(W2, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<>& m, const psy::Basis& basis_w3,
                               const psy::Basis& diff_basis_w2, const psy::Quadrature& qr) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int i = 0; i < m.ndf_to(); ++i)
        for (int j = 0; j < m.ndf_from(); ++j) {
          r_def sum = 0.0;
          for (int qp2 = 0; qp2 < qr.nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < qr.nqp_h; ++qp1) {
              const int p = qp1 + qp2 * qr.nqp_h;
              sum = sum + qr.wqp_h(qp1) * qr.wqp_v(qp2) * basis_w3(0, i, p) * diff_basis_w2(0, j, p);
            }
          m(k, i, j) = sum + 1000.0 * k + 1.0e6 * qr.nqp_h + 1.0e8 * qr.nqp_v;
        }
  }
};

}  // namespace

TEST_CASE("Compile-time diagnostics: operators, quadrature and boundary dofs") {
  namespace d = psy::detail;
  using F = Field;
  using V = FieldVec;
  using OpF = OperatorT<float>;
  using FF = FieldT<float>;
  // The converted kernels fit their metadata for the argument types the algorithms pass.
  STATIC_REQUIRE((d::signature_ok<mm_w2_kernel, Op, V, F>()));
  STATIC_REQUIRE((d::signature_ok<mm_w1_kernel, Op, V, F>()));
  STATIC_REQUIRE((d::signature_ok<mm_scalar_kernel, Op, V, F, bool>()));
  STATIC_REQUIRE((d::signature_ok<fk::compute_mass_matrix_w_scalar_kernel<float>, OpF, V, F, bool>()));
  STATIC_REQUIRE((d::signature_ok<curl_kernel, Op, V, F>()));
  STATIC_REQUIRE((d::signature_ok<div_kernel, Op, V, F>()));
  STATIC_REQUIRE((d::signature_ok<invert_kernel, Op, Op>()));
  STATIC_REQUIRE((d::signature_ok<x_times_y_kernel, Op, Op, Op>()));
  STATIC_REQUIRE((d::signature_ok<matvec_kernel, F, F, Op>()));
  STATIC_REQUIRE((d::signature_ok<fk::matrix_vector_kernel<float>, FF, FF, OpF>()));
  STATIC_REQUIRE((d::signature_ok<tmatvec_kernel, F, F, Op>()));
  STATIC_REQUIRE((d::signature_ok<dgmatvec_kernel, F, F, Op>()));
  STATIC_REQUIRE((d::signature_ok<enforce_kernel, F>()));
  STATIC_REQUIRE((d::signature_ok<diag_kernel, F, Op>()));
  // ... and the wrong signatures are not: an operator of another precision, the read accessor on a written operator,
  // a missing quadrature rule, missing boundary_dofs.
  STATIC_REQUIRE_FALSE((d::signature_ok<matvec_kernel, F, F, OpF>()));
  STATIC_REQUIRE_FALSE((d::signature_ok<mm_w2_kernel, OpF, V, F>()));
  STATIC_REQUIRE_FALSE((d::signature_ok<wrong_operator_accessor_kernel, Op>()));
  STATIC_REQUIRE_FALSE((d::signature_ok<missing_quadrature_kernel, Op>()));
  STATIC_REQUIRE_FALSE((d::signature_ok<enforce_bc_without_dofs_kernel, F>()));
  // The other checks.
  STATIC_REQUIRE(d::has_quadrature<mm_w2_kernel>());
  STATIC_REQUIRE_FALSE(d::has_quadrature<matvec_kernel>());
  STATIC_REQUIRE((d::n_basis_args<mm_w2_kernel>() == 3));    // basis_w2, basis_chi, diff_basis_chi
  STATIC_REQUIRE((d::n_basis_args<curl_kernel>() == 4));
  STATIC_REQUIRE((d::n_basis_args<mm_w1_kernel>() == 3));
  STATIC_REQUIRE((d::n_basis_args<div_kernel>() == 4));
  STATIC_REQUIRE((d::n_basis_args<matvec_kernel>() == 0));
  // A multi-space check does not apply to quadrature kernels, whose basis functions are not tied to a target.
  STATIC_REQUIRE(d::updates_one_space<mm_w2_kernel>());
  STATIC_REQUIRE(d::QuadratureRule<QuadratureViews>);
  STATIC_REQUIRE_FALSE(d::QuadratureRule<d::NoQuadrature>);
  STATIC_REQUIRE(d::is_operator<Op>::value);
  STATIC_REQUIRE(d::is_operator<OperatorT<float>>::value);
  STATIC_REQUIRE_FALSE(d::is_operator<Field>::value);
}

// ============================================================================
// invoke on a real mesh: operators
// ============================================================================

namespace {

std::shared_ptr<const FunctionSpace> sp(const FsKind k, const int layers = nlayers) { return space(k, halo_depth, layers); }

// Fills each operator entry with a value that tells the cell, layer and entry apart.
template <class Real>
void fill_operator(const OperatorT<Real>& op, const Real scale = 1) {
  const auto m = op.matrix();
  auto h = Kokkos::create_mirror_view(m);
  for (std::size_t ik = 0; ik < h.extent(0); ++ik)
    for (std::size_t i = 0; i < h.extent(1); ++i)
      for (std::size_t j = 0; j < h.extent(2); ++j)
        h(ik, i, j) = scale * static_cast<Real>(0.25 + 0.01 * i - 0.003 * j + 1.0e-4 * (ik % 97) + (i == j ? 2.0 : 0.0));
  Kokkos::deep_copy(m, h);
}

// The number of entries of two operators that differ (bit for bit).
template <class Real>
std::size_t differences(const OperatorT<Real>& a, const OperatorT<Real>& b) {
  const auto ha = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), a.matrix());
  const auto hb = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), b.matrix());
  REQUIRE(ha.extent(0) == hb.extent(0));
  std::size_t n = 0;
  for (std::size_t ik = 0; ik < ha.extent(0); ++ik)
    for (std::size_t i = 0; i < ha.extent(1); ++i)
      for (std::size_t j = 0; j < ha.extent(2); ++j) n += ha(ik, i, j) != hb(ik, i, j);
  return n;
}

// How many entries of an operator are not zero.
template <class Real>
std::size_t nonzeros(const OperatorT<Real>& a) {
  const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), a.matrix());
  std::size_t n = 0;
  for (std::size_t ik = 0; ik < h.extent(0); ++ik)
    for (std::size_t i = 0; i < h.extent(1); ++i)
      for (std::size_t j = 0; j < h.extent(2); ++j) n += h(ik, i, j) != 0;
  return n;
}

// The accessors and basis arrays by which a kernel is called column by column, built by hand.
struct ByHand {
  const Coordinates& c;
  const QuadratureViews& q;
  lfric::View<const r_def***> basis_chi, diff_basis_chi;
  ByHand(const Coordinates& coords, const QuadratureViews& qr)
      : c(coords),
        q(qr),
        basis_chi(coords.chi[0].fs().basis_at(qr.points, false)),
        diff_basis_chi(coords.chi[0].fs().basis_at(qr.points, true)) {}
  psy::in_vector<3> chi(const int cell) const {
    psy::in_vector<3> v{{}, c.chi[0].fs().dofmap(), cell};
    for (int i = 0; i < 3; ++i) v.data[i] = c.chi[i].data();
    return v;
  }
  psy::in<> panel_id(const int cell) const { return psy::in<>{c.panel_id.data(), c.panel_id.fs().dofmap(), cell}; }
  static psy::Quadrature rule_of(const QuadratureViews& q) {
    return psy::Quadrature{q.nqp_h, q.nqp_v, q.wqp_h, q.wqp_v};
  }
  psy::Quadrature rule() const { return rule_of(q); }
};

template <class Real>
psy::out_operator<Real> out_op(const OperatorT<Real>& op, const int cell) {
  return psy::out_operator<Real>{op.matrix(), cell, op.fs_from().nlayers()};
}
template <class Real>
psy::in_operator<Real> in_op(const OperatorT<Real>& op, const int cell) {
  return psy::in_operator<Real>{op.matrix(), cell, op.fs_from().nlayers()};
}

}  // namespace

TEST_CASE("invoke: an operator built through invoke equals the kernel called column by column") {
  const auto w3 = sp(FsKind::W3), w2 = sp(FsKind::W2), w1 = sp(FsKind::W1), wt = sp(FsKind::Wtheta);
  const QuadratureViews q(QuadratureXYoZ(2, 2, 2));
  const int nl = w2->nlayers();
  const int ncells = w2->mesh().last_halo_cell(1);  // owned cells and the depth-1 halo

  SECTION("W2 mass matrix: ANY_W2 and chi on a quadrature rule") {
    const Coordinates c = make_coordinates();
    const ByHand h(c, q);
    const Op mm(w2, w2, "mm"), ref(w2, w2, "ref");
    REQUIRE(c.panel_id.is_dirty(1));
    ops::compute_mass_matrix_w2(mm, c, q);
    CHECK_FALSE(c.panel_id.is_dirty(1));  // invoke exchanged what the kernel reads: panel_id to depth 1
    const psy::Basis basis = w2->basis_at(q.points, false);
    for (int cell = 0; cell < ncells; ++cell)
      mm_w2_kernel{c.transform}(psy::Column{cell, nl}, out_op(ref, cell), h.chi(cell), h.panel_id(cell), basis,
                                h.basis_chi, h.diff_basis_chi, h.rule());
    CHECK(differences(mm, ref) == 0);
    CHECK(nonzeros(mm) > 0);
    // Cells beyond the depth-1 halo were not computed.
    const auto m = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), mm.matrix());
    for (int cell = ncells; cell < w2->mesh().ncells_2d(); ++cell)
      for (int i = 0; i < w2->ndf(); ++i) REQUIRE(m(cell * nl, i, i) == 0.0);
  }

  SECTION("W1 mass matrix: chi's basis before the operator's") {
    const Coordinates c = make_coordinates();
    const ByHand h(c, q);
    const Op mm(w1, w1, "mm"), ref(w1, w1, "ref");
    ops::compute_mass_matrix_w1(mm, c, q);
    const psy::Basis basis = w1->basis_at(q.points, false);
    for (int cell = 0; cell < ncells; ++cell)
      mm_w1_kernel{c.transform}(psy::Column{cell, nl}, out_op(ref, cell), h.chi(cell), h.panel_id(cell), h.basis_chi,
                                h.diff_basis_chi, basis, h.rule());
    CHECK(differences(mm, ref) == 0);
    CHECK(nonzeros(mm) > 0);
  }

  SECTION("scalar mass matrix: a logical scalar, with and without extended_mesh, in both precisions") {
    const Coordinates c = make_coordinates();
    const ByHand h(c, q);
    const psy::Basis basis = wt->basis_at(q.points, false);
    for (const bool extended : {false, true}) {
      const Op mm(wt, wt, "mm"), ref(wt, wt, "ref");
      ops::compute_mass_matrix_w_scalar(mm, c, q, extended);
      for (int cell = 0; cell < ncells; ++cell)
        mm_scalar_kernel{c.transform}(psy::Column{cell, nl}, out_op(ref, cell), h.chi(cell), h.panel_id(cell), extended,
                                      basis, h.basis_chi, h.diff_basis_chi, h.rule());
      CHECK(differences(mm, ref) == 0);
      CHECK(nonzeros(mm) > 0);

      const OperatorT<float> mm32(wt, wt, "mm32"), ref32(wt, wt, "ref32");
      ops::compute_mass_matrix_w_scalar(mm32, c, q, extended);
      for (int cell = 0; cell < ncells; ++cell)
        fk::compute_mass_matrix_w_scalar_kernel<float>{c.transform}(psy::Column{cell, nl}, out_op(ref32, cell),
                                                                    h.chi(cell), h.panel_id(cell), extended, basis,
                                                                    h.basis_chi, h.diff_basis_chi, h.rule());
      CHECK(differences(mm32, ref32) == 0);
    }
  }

  SECTION("curl: two spaces of the operator, W2 and W1, each with its own basis") {
    const Coordinates c = make_coordinates();
    const ByHand h(c, q);
    const Op curl(w2, w1, "curl"), ref(w2, w1, "ref");
    ops::compute_curl_operator(curl, c, q);
    const psy::Basis basis_w2 = w2->basis_at(q.points, false), diff_basis_w1 = w1->basis_at(q.points, true);
    for (int cell = 0; cell < ncells; ++cell)
      curl_kernel{c.transform}(psy::Column{cell, nl}, out_op(ref, cell), h.chi(cell), h.panel_id(cell), basis_w2,
                               diff_basis_w1, h.basis_chi, h.diff_basis_chi, h.rule());
    CHECK(differences(curl, ref) == 0);
    CHECK(nonzeros(curl) > 0);
  }

  SECTION("divergence: W3 to W2, and to the W2 family") {
    const Coordinates c = make_coordinates();
    const ByHand h(c, q);
    const psy::Basis basis_w3 = w3->basis_at(q.points, false);
    for (const FsKind from : {FsKind::W2, FsKind::W2H, FsKind::W2V}) {
      const auto fs_from = sp(from);
      const Op div(w3, fs_from, "div"), ref(w3, fs_from, "ref");
      ops::compute_div_operator(div, c, q);
      const psy::Basis diff_basis = fs_from->basis_at(q.points, true);
      for (int cell = 0; cell < ncells; ++cell)
        div_kernel{}(psy::Column{cell, nl}, out_op(ref, cell), h.chi(cell), h.panel_id(cell), basis_w3, diff_basis,
                     h.basis_chi, h.diff_basis_chi, h.rule());
      CHECK(differences(div, ref) == 0);
      CHECK(nonzeros(div) > 0);
    }
  }

  SECTION("a quadrature rule and the basis functions arrive in the Fortran's order") {
    const Op m(w3, w2, "m"), ref(w3, w2, "ref");
    psy::invoke(shape_probe_kernel{}, m, q);
    const psy::Basis basis_w3 = w3->basis_at(q.points, false), diff_basis_w2 = w2->basis_at(q.points, true);
    for (int cell = 0; cell < ncells; ++cell)
      shape_probe_kernel{}(psy::Column{cell, nl}, out_op(ref, cell), basis_w3, diff_basis_w2, ByHand::rule_of(q));
    CHECK(differences(m, ref) == 0);
    const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), m.matrix());
    CHECK(h(2, 0, 0) == Catch::Approx(1.0e6 * q.nqp_h + 1.0e8 * q.nqp_v + 1000.0 * 2).margin(100.0));  // layer 2, cell 0
  }
}

TEST_CASE("invoke: kernels that read an operator follow the field rules") {
  const auto w3 = sp(FsKind::W3), w2 = sp(FsKind::W2), wt = sp(FsKind::Wtheta);
  const ReferenceOrder order(true);  // cell order, as the unthreaded Fortran: the same bits as a hand loop
  const int nl = w2->nlayers();
  const auto wrap = [](const Field& f, const int cell) { return psy::in<>{f.data(), f.fs().dofmap(), cell}; };
  const auto wrap_out = [](const Field& f, const int cell) { return psy::inout<>{f.data(), f.fs().dofmap(), cell}; };

  SECTION("matrix_vector: lhs += op x, x exchanged to depth 1, lhs left dirty") {
    const Op op(w2, w3, "op");
    fill_operator(op);
    const Field lhs(w2, "lhs"), ref(w2, "ref"), x(w3, "x");
    fill(x, -1.0);
    fill(lhs, 0.0);
    fill(ref, 0.0);
    lhs.set_clean(halo_depth);
    ops::matrix_vector(lhs, x, op);
    CHECK_FALSE(x.is_dirty(1));  // read to the loop's depth, 1
    CHECK(x.is_dirty(2));
    CHECK(lhs.is_dirty(1));  // an INC loop into the halo: nothing clean
    for (int cell = 0; cell < w2->mesh().last_halo_cell(1); ++cell)
      matvec_kernel{}(psy::Column{cell, nl}, wrap_out(ref, cell), wrap(x, cell), in_op(op, cell));
    CHECK(host(lhs) == host(ref));
  }

  SECTION("transpose_matrix_vector: lhs += op^T x") {
    const Op op(w3, w2, "op");  // maps lhs's space (W2) to x's (W3)
    fill_operator(op);
    const Field lhs(w2, "lhs"), ref(w2, "ref"), x(w3, "x");
    fill(x, -1.0);
    fill(lhs, 1.0);
    fill(ref, 1.0);
    ops::transpose_matrix_vector(lhs, x, op);
    for (int cell = 0; cell < w2->mesh().last_halo_cell(1); ++cell)
      tmatvec_kernel{}(psy::Column{cell, nl}, wrap_out(ref, cell), wrap(x, cell), in_op(op, cell));
    CHECK(host(lhs) == host(ref));
    CHECK_FALSE(x.is_dirty(1));
  }

  SECTION("dg_matrix_vector: lhs = op x over the owned cells only, x not exchanged") {
    const Op op(wt, w2, "op");
    fill_operator(op);
    const Field lhs(wt, "lhs"), ref(wt, "ref"), x(w2, "x");
    fill(x, -1.0);
    fill(lhs, 5.0);
    fill(ref, 5.0);
    ops::dg_matrix_vector(lhs, x, op);
    CHECK(x.is_dirty(1));  // read at depth 0: annexed dofs only
    CHECK(lhs.is_dirty(1));
    for (int cell = 0; cell < w2->mesh().last_edge_cell(); ++cell)
      dgmatvec_kernel{}(psy::Column{cell, nl}, psy::out<>{ref.data(), ref.fs().dofmap(), cell}, wrap(x, cell),
                        in_op(op, cell));
    CHECK(host(lhs) == host(ref));
    // dofs of halo cells only (past the annexed dofs) were not touched; one rank has no halo cells
    const auto l = host(lhs);
    if (wt->undf() > wt->last_dof_annexed()) {
      CHECK(w2->mesh().last_halo_cell(1) > w2->mesh().last_edge_cell());
      for (int df = wt->last_dof_annexed(); df < wt->undf(); ++df) CHECK(l[df] == 5.0);
    }
  }

  SECTION("mm_diagonal: field += the diagonal of each cell's matrix") {
    const Op op(w3, w3, "op");
    fill_operator(op);
    const Field f(w3, "f"), ref(w3, "ref");
    fill(f, 0.0);
    fill(ref, 0.0);
    ops::mm_diagonal(f, op);
    for (int cell = 0; cell < w3->mesh().last_halo_cell(1); ++cell)
      diag_kernel{}(psy::Column{cell, nl}, wrap_out(ref, cell), in_op(op, cell));
    CHECK(host(f) == host(ref));
    CHECK(f.is_dirty(1));
  }

  SECTION("single precision") {
    const OperatorT<float> op(w2, w3, "op32");
    fill_operator<float>(op);
    const FieldT<float> lhs(w2, "lhs32"), x(w3, "x32");
    ops::matrix_vector(lhs, x, op);
    CHECK(lhs.is_dirty(1));
    CHECK_FALSE(x.is_dirty(1));
  }
}

TEST_CASE("invoke: operators are combined without halo exchanges") {
  const auto wt = sp(FsKind::Wtheta), w2 = sp(FsKind::W2), w3 = sp(FsKind::W3);
  const int nl = wt->nlayers();
  SECTION("operator_x_times_y: x y per cell") {
    const Op x(wt, w2, "x"), y(w2, w3, "y"), xy(wt, w3, "xy"), ref(wt, w3, "ref");
    fill_operator(x);
    fill_operator(y, 0.5);
    ops::operator_x_times_y(xy, x, y);
    for (int cell = 0; cell < wt->mesh().last_halo_cell(1); ++cell)
      x_times_y_kernel{}(psy::Column{cell, nl}, out_op(ref, cell), in_op(x, cell), in_op(y, cell));
    CHECK(differences(xy, ref) == 0);
    CHECK(nonzeros(xy) > 0);
  }
  SECTION("invert_local_operator: the inverse times the matrix is the identity") {
    const Op m(wt, wt, "m"), inv(wt, wt, "inv"), ref(wt, wt, "ref");
    fill_operator(m);
    ops::invert_local_operator(inv, m);
    for (int cell = 0; cell < wt->mesh().last_halo_cell(1); ++cell)
      invert_kernel{}(psy::Column{cell, nl}, out_op(ref, cell), in_op(m, cell));
    CHECK(differences(inv, ref) == 0);
    const auto a = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), m.matrix());
    const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), inv.matrix());
    for (int ik : {0, 5, 17})
      for (int i = 0; i < wt->ndf(); ++i)
        for (int j = 0; j < wt->ndf(); ++j) {
          r_def s = 0.0;
          for (int l = 0; l < wt->ndf(); ++l) s += a(ik, i, l) * b(ik, l, j);
          REQUIRE(s == Catch::Approx(i == j ? 1.0 : 0.0).margin(1e-12));
        }
  }
}

TEST_CASE("invoke: the boundary-condition kernel is given boundary_dofs") {
  const auto w2 = sp(FsKind::W2), w3 = sp(FsKind::W3);
  const int nl = w2->nlayers();
  const ReferenceOrder order(true);
  const Field f(w2, "f"), ref(w2, "ref");
  Kokkos::deep_copy(f.data(), 1.0);
  Kokkos::deep_copy(ref.data(), 1.0);
  ops::enforce_bc(f);
  CHECK(f.is_dirty(1));

  // By hand: the space's own boundary dofs, (df, bottom/top), 0 on the boundary.
  lfric::View<int**> bd("bd", w2->ndf(), 2);
  auto bdh = Kokkos::create_mirror_view(bd);
  int on_boundary = 0;
  for (int df = 0; df < w2->ndf(); ++df)
    for (int side = 0; side < 2; ++side) {
      bdh(df, side) = w2->dof_on_vert_boundary(df, side);
      on_boundary += bdh(df, side) == 0;
    }
  Kokkos::deep_copy(bd, bdh);
  REQUIRE(on_boundary > 0);
  const psy::BoundaryDofs cbd = bd;
  for (int cell = 0; cell < w2->mesh().last_halo_cell(1); ++cell)
    enforce_kernel{}(psy::Column{cell, nl}, psy::inout<>{ref.data(), ref.fs().dofmap(), cell}, cbd);
  const auto a = host(f), b = host(ref);
  CHECK(a == b);
  CHECK(std::count(a.begin(), a.end(), 0.0) > 0);
  CHECK(std::count(a.begin(), a.end(), 1.0) > 0);
  // W3 has no dof on a vertical boundary that way: only the bottom and top values of a layer-0 dof are zeroed when the
  // space says so. Whatever it says, the kernel multiplies by it.
  const Field g(w3, "g");
  Kokkos::deep_copy(g.data(), 3.0);
  ops::enforce_bc(g);
  for (int df = 0; df < w3->ndf(); ++df) {
    const auto v = host(g);
    CHECK(v[w3->dofmap_host(0, df)] == (w3->dof_on_vert_boundary(df, 0) == 0 ? 0.0 : 3.0));
  }
}

TEST_CASE("invoke: operator arguments on the wrong spaces throw before anything runs") {
  const auto w3 = sp(FsKind::W3), w2 = sp(FsKind::W2), w2h = sp(FsKind::W2H), wt = sp(FsKind::Wtheta);
  const QuadratureViews q(QuadratureXYoZ(2, 2, 2));
  const Coordinates c = make_coordinates();
  SECTION("a fixed space: the operator's from space must be W2") {
    const Op wrong(w3, w3, "wrong");
    CHECK_THROWS_WITH(psy::invoke(div_kernel{}, wrong, c.chi, c.panel_id, q),
                      ContainsSubstring("compute_div_operator") && ContainsSubstring("argument 1") &&
                          ContainsSubstring("operator with from space W2") && ContainsSubstring("W3"));
    CHECK(nonzeros(wrong) == 0);  // nothing ran
    CHECK(c.panel_id.is_dirty(1));  // nothing was exchanged
    const Op wrong_to(w2, w2, "wrong_to");
    CHECK_THROWS_WITH(psy::invoke(div_kernel{}, wrong_to, c.chi, c.panel_id, q),
                      ContainsSubstring("argument 1") && ContainsSubstring("operator with to space W3"));
    // The W2 family is accepted by the ANY_W2 variant, W3 is not.
    const Op family(w3, w2h, "family");
    CHECK_NOTHROW(psy::invoke(fk::compute_div_operator_w2_family_kernel{}, family, c.chi, c.panel_id, q));
    CHECK_THROWS_WITH(psy::invoke(fk::compute_div_operator_w2_family_kernel{}, wrong, c.chi, c.panel_id, q),
                      ContainsSubstring("expects an operator with from space ANY_W2"));
  }
  SECTION("ANY_W2 on both spaces of an operator means one space") {
    const Op mixed(w2, w2h, "mixed");
    CHECK_THROWS_WITH(psy::invoke(mm_w2_kernel{c.transform}, mixed, c.chi, c.panel_id, q),
                      ContainsSubstring("argument 1") && ContainsSubstring("from space ANY_W2") &&
                          ContainsSubstring("the space of argument 1 (to space)"));
    const Op fine(w2h, w2h, "fine");
    CHECK_NOTHROW(psy::invoke(mm_w2_kernel{c.transform}, fine, c.chi, c.panel_id, q));
  }
  SECTION("a label shared by fields and operators: the spaces must agree") {
    const Field lhs(w3, "lhs"), x(w3, "x");
    const Op op(w2, w3, "op");  // maps to W2, but lhs is on W3
    CHECK_THROWS_WITH(psy::invoke(matvec_kernel{}, lhs, x, op),
                      ContainsSubstring("matrix_vector") && ContainsSubstring("argument 3") &&
                          ContainsSubstring("to space ANY_SPACE(1)") && ContainsSubstring("argument 1"));
    const Op ok(w3, w3, "ok");
    CHECK_NOTHROW(psy::invoke(matvec_kernel{}, lhs, x, ok));
  }
  SECTION("one operator's two spaces sharing a label") {
    const Op a(w3, w2, "a"), b(w3, w2, "b");
    CHECK_THROWS_WITH(psy::invoke(invert_kernel{}, a, b),
                      ContainsSubstring("invert_local_operator") && ContainsSubstring("argument 1") &&
                          ContainsSubstring("from space ANY_SPACE(1)") &&
                          ContainsSubstring("the space of argument 1 (to space)"));
  }
  SECTION("x_times_y: the inner space of x and y") {
    const Op xy(wt, w3, "xy"), x(wt, w2, "x"), y(w3, w3, "y");  // y's to space is not x's from space
    CHECK_THROWS_WITH(psy::invoke(x_times_y_kernel{}, xy, x, y),
                      ContainsSubstring("argument 3") && ContainsSubstring("to space ANY_SPACE(3)") &&
                          ContainsSubstring("argument 2 (from space)"));
  }
}

TEST_CASE("invoke: nlayers comes from the first field or operator, as PSyclone generates it") {
  // The first argument is on a mesh of three layers, the one the kernel updates on a mesh of four: PSyclone's
  // generated code passes nlayers_<first field or operator>, here 3.
  const auto w3_3 = sp(FsKind::W3, 3), wt_4 = sp(FsKind::Wtheta, nlayers);
  REQUIRE(w3_3->nlayers() == 3);
  REQUIRE(wt_4->nlayers() == nlayers);
  REQUIRE(w3_3->mesh().ncells_2d() == wt_4->mesh().ncells_2d());
  const auto stored = [&](const Field& o, const int cell) {
    const auto h = host(o);
    return h[wt_4->dofmap_host(cell, 0)];
  };
  SECTION("a field first") {
    const Field in(w3_3, "in"), out(wt_4, "out");
    psy::invoke(nlayers_probe_kernel{}, in, out);
    for (int cell = 0; cell < wt_4->mesh().last_edge_cell(); ++cell) REQUIRE(stored(out, cell) == 3.0);
  }
  SECTION("an operator first, and its from space's layers") {
    const Op op(w3_3, w3_3, "op");
    const Field out(wt_4, "out");
    psy::invoke(nlayers_probe_operator_kernel{}, op, out);
    for (int cell = 0; cell < wt_4->mesh().last_edge_cell(); ++cell) REQUIRE(stored(out, cell) == 3.0);
  }
  SECTION("the same kernel on one mesh") {
    const Field in(sp(FsKind::W3), "in"), out(wt_4, "out");
    psy::invoke(nlayers_probe_kernel{}, in, out);
    for (int cell = 0; cell < wt_4->mesh().last_edge_cell(); ++cell) REQUIRE(stored(out, cell) == nlayers);
  }
}

// ============================================================================
// Face and edge quadrature, mesh properties, reference-element properties
// ============================================================================

namespace {

using psy::ADJACENT_FACE;
using psy::CELL_COLUMN;
using psy::GH_BASIS;
using psy::GH_QUADRATURE_EDGE;
using psy::GH_QUADRATURE_FACE;
using psy::NORMALS_TO_FACES;
using psy::NORMALS_TO_HORIZONTAL_FACES;
using psy::NORMALS_TO_VERTICAL_FACES;
using psy::OUTWARD_NORMALS_TO_FACES;
using psy::OUTWARD_NORMALS_TO_HORIZONTAL_FACES;
using psy::OUTWARD_NORMALS_TO_VERTICAL_FACES;

// GH_WRITE on W3, with the basis of W3 on the faces of the cell, the outward horizontal normals, the vertical normals,
// adjacent_face and a face rule: every kind of extra argument. It writes a checksum of what it was given.
struct face_probe_kernel {
  static constexpr const char* name = "face_probe";
  static constexpr auto meta_args = psy::args(psy::field(GH_REAL, GH_WRITE, W3));
  static constexpr auto meta_funcs = psy::funcs(psy::func(W3, GH_BASIS));
  static constexpr auto meta_mesh = psy::mesh_properties(ADJACENT_FACE);
  static constexpr auto meta_reference_element =
      psy::reference_element_properties(OUTWARD_NORMALS_TO_HORIZONTAL_FACES, NORMALS_TO_VERTICAL_FACES);
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr auto gh_shape = GH_QUADRATURE_FACE;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& a, const psy::FaceBasis& basis,
                               const int nfaces_re_h, const int nfaces_re_v, const psy::ReferenceNormals& out_h,
                               const psy::ReferenceNormals& norm_v, const psy::AdjacentFaces& adj,
                               const psy::FaceQuadrature& qr) const {
    for (int k = 0; k < col.nlayers; ++k) {
      r_def sum = 0.0;
      for (int face = 0; face < nfaces_re_h; ++face)
        for (int qp = 0; qp < qr.nqp_f; ++qp) sum = sum + qr.wqp_f(qp, face) * basis(0, 0, qp, face);
      a(0, k) = sum + 1.0e3 * (adj(0) + 4 * adj(1) + 16 * adj(2) + 64 * adj(3)) + out_h(0, 0) + 2.0 * out_h(1, 3) +
                4.0 * norm_v(2, 1) + 0.01 * nfaces_re_v + 0.001 * qr.nfaces + k;
    }
  }
};

// The same with only adjacent_face (which brings nfaces_re_h with it) and an edge rule.
struct edge_probe_kernel {
  static constexpr const char* name = "edge_probe";
  static constexpr auto meta_args = psy::args(psy::field(GH_REAL, GH_WRITE, W3));
  static constexpr auto meta_funcs = psy::funcs(psy::func(W3, GH_BASIS));
  static constexpr auto meta_mesh = psy::mesh_properties(ADJACENT_FACE);
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr auto gh_shape = GH_QUADRATURE_EDGE;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& a, const psy::FaceBasis& basis,
                               const int nfaces_re_h, const psy::AdjacentFaces& adj,
                               const psy::EdgeQuadrature& qr) const {
    for (int k = 0; k < col.nlayers; ++k) {
      r_def sum = 0.0;
      for (int edge = 0; edge < qr.nedges; ++edge)
        for (int qp = 0; qp < qr.nqp_e; ++qp) sum = sum + qr.wqp_e(qp, edge) * basis(0, 0, qp, edge);
      a(0, k) = sum + nfaces_re_h * (adj(0) + 4 * adj(2));
    }
  }
};

// Two quadrature shapes: for each meta_funcs entry its basis on each rule, then its diff-basis on each rule, then
// the rules in gh_shape order (PSyclone's KernCallArgList.basis, diff_basis, quad_rule).
struct two_rules_probe_kernel {
  static constexpr const char* name = "two_rules_probe";
  static constexpr auto meta_args = psy::args(psy::field(GH_REAL, GH_WRITE, W3), psy::field(GH_REAL, GH_READ, psy::W0));
  static constexpr auto meta_funcs = psy::funcs(psy::func(W3, psy::GH_BASIS), psy::func(psy::W0, psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr auto gh_shape = psy::shapes(psy::GH_QUADRATURE_XYoZ, psy::GH_QUADRATURE_FACE);
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& a, const psy::in<>&,
                               const psy::Basis& b3, const psy::FaceBasis& b3_face, const psy::Basis& b0,
                               const psy::FaceBasis& b0_face, const psy::Basis& d0, const psy::FaceBasis& d0_face,
                               const psy::Quadrature& qr, const psy::FaceQuadrature& qrf) const {
    for (int k = 0; k < col.nlayers; ++k)
      a(0, k) = b3(0, 0, 1) + 10.0 * b3_face(0, 0, 0, 2) + 100.0 * b0(0, 3, 2) + 1000.0 * b0_face(0, 5, 1, 3) +
                1.0e4 * d0(2, 6, 0) + 1.0e5 * d0_face(1, 7, 1, 1) + 1.0e6 * qr.nqp_h + 1.0e7 * qrf.nfaces +
                1.0e8 * qrf.wqp_f(1, 2) + 1.0e9 * qr.wqp_v(0);
  }
};

// A field vector read through a CROSS or REGION stencil.
template <psy::StencilShape Shape>
struct vector_stencil_probe_kernel {
  static constexpr const char* name = "vector_stencil_probe";
  static constexpr auto meta_args = psy::args(psy::field(GH_REAL, GH_WRITE, W3),
                                              psy::field_vector<3>(GH_REAL, GH_READ, W3, psy::STENCIL(Shape)));
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& a,
                               const psy::in_stencil_vector<3>& v) const {
    for (int k = 0; k < col.nlayers; ++k) {
      r_def sum = 0.0;
      for (int s = 0; s < v.size(); ++s)
        for (int c = 0; c < 3; ++c) sum = sum + (c + 1) * (s + 1) * v(c, s, 0, k);
      a(0, k) = sum + 1.0e6 * v.size();
    }
  }
};

// All six properties, vertical first, to pin the order of the arguments.
struct all_properties_kernel {
  static constexpr const char* name = "all_properties";
  static constexpr auto meta_args = psy::args(psy::field(GH_REAL, GH_WRITE, W3));
  static constexpr auto meta_mesh = psy::mesh_properties(ADJACENT_FACE);
  static constexpr auto meta_reference_element = psy::reference_element_properties(
      OUTWARD_NORMALS_TO_VERTICAL_FACES, NORMALS_TO_FACES, NORMALS_TO_HORIZONTAL_FACES, OUTWARD_NORMALS_TO_FACES,
      OUTWARD_NORMALS_TO_HORIZONTAL_FACES, NORMALS_TO_VERTICAL_FACES);
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& a, const int nfaces_re_v,
                               const int nfaces_re, const int nfaces_re_h, const psy::ReferenceNormals& out_v,
                               const psy::ReferenceNormals& n_all, const psy::ReferenceNormals& n_h,
                               const psy::ReferenceNormals& out_all, const psy::ReferenceNormals& out_h,
                               const psy::ReferenceNormals& n_v, const psy::AdjacentFaces& adj) const {
    for (int k = 0; k < col.nlayers; ++k)
      a(0, k) = nfaces_re_v + 10 * nfaces_re + 100 * nfaces_re_h + 1000 * out_v(2, 0) + 2000 * n_all(0, 2) +
                3000 * n_h(1, 3) + 4000 * out_all(2, 4) + 5000 * out_h(0, 0) + 6000 * n_v(2, 1) + 7000 * adj(1);
  }
};

// Only adjacent_face and nothing else: nfaces_re_h must come before it.
struct adjacent_only_kernel {
  static constexpr const char* name = "adjacent_only";
  static constexpr auto meta_args = psy::args(psy::field(GH_REAL, GH_WRITE, W3));
  static constexpr auto meta_mesh = psy::mesh_properties(ADJACENT_FACE);
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& a, const int nfaces_re_h,
                               const psy::AdjacentFaces& adj) const {
    for (int k = 0; k < col.nlayers; ++k) a(0, k) = 10 * nfaces_re_h + adj(2);
  }
};

}  // namespace

TEST_CASE("Rule tables: the order of the extra kernel arguments follows PSyclone") {
  namespace d = psy::detail;
  using K = d::ExtraKind;
  constexpr auto face = d::extra_kinds<face_probe_kernel>();
  STATIC_REQUIRE(face.n == 6);
  STATIC_REQUIRE(face.kind[0] == K::NFacesH);
  STATIC_REQUIRE(face.kind[1] == K::NFacesV);
  STATIC_REQUIRE(face.kind[2] == K::OutNormalsH);
  STATIC_REQUIRE(face.kind[3] == K::NormalsV);
  STATIC_REQUIRE(face.kind[4] == K::AdjacentFace);  // no second nfaces_re_h: the horizontal normals gave it
  STATIC_REQUIRE(face.kind[5] == K::QuadFace);
  constexpr auto adj = d::extra_kinds<adjacent_only_kernel>();
  STATIC_REQUIRE(adj.n == 2);
  STATIC_REQUIRE(adj.kind[0] == K::NFacesH);
  STATIC_REQUIRE(adj.kind[1] == K::AdjacentFace);
  constexpr auto all = d::extra_kinds<all_properties_kernel>();
  STATIC_REQUIRE(all.n == 10);
  STATIC_REQUIRE(all.kind[0] == K::NFacesV);
  STATIC_REQUIRE(all.kind[1] == K::NFaces);
  STATIC_REQUIRE(all.kind[2] == K::NFacesH);
  STATIC_REQUIRE(all.kind[3] == K::OutNormalsV);
  STATIC_REQUIRE(all.kind[9] == K::AdjacentFace);
  STATIC_REQUIRE(d::n_extras<edge_probe_kernel>() == 3);  // nfaces_re_h, adjacent_face, the edge rule
}

TEST_CASE("invoke: a face quadrature kernel gets its basis, weights, normals and adjacent faces") {
  const auto w3 = space(FsKind::W3);
  const Mesh& mesh = w3->mesh();
  const QuadratureFace qf(2, 2);
  const Field out(w3, "out");
  Kokkos::deep_copy(out.data(), -1.0);
  psy::invoke(face_probe_kernel{}, out, qf);
  // Discontinuous, owned cells only, no colouring, marked dirty.
  CHECK(out.is_dirty(1));

  // The same, computed on the host.
  std::vector<r_def> basis_w3(4 * qf.np);  // (face, point)
  for (int face = 0; face < 4; ++face) {
    const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), w3->basis_at(qf.points[face], false));
    for (int p = 0; p < qf.np; ++p) basis_w3[face * qf.np + p] = b(0, 0, p);
  }
  const auto got = host(out);
  int checked = 0;
  for (int cell = 0; cell < mesh.last_edge_cell(); ++cell) {
    int adj[4];
    for (int face = 0; face < 4; ++face) {
      const int next = mesh.cell_next(face, cell);
      adj[face] = (face + 2) % 4;
      for (int nf = 0; nf < 4; ++nf)
        if (next >= 0 && mesh.cell_next(nf, next) == cell) adj[face] = nf;
    }
    r_def sum = 0.0;
    for (int face = 0; face < 4; ++face)
      for (int qp = 0; qp < qf.np; ++qp) sum = sum + qf.weights[face][qp] * basis_w3[face * qf.np + qp];
    for (int k = 0; k < w3->nlayers(); ++k) {
      const r_def expected = sum + 1.0e3 * (adj[0] + 4 * adj[1] + 16 * adj[2] + 64 * adj[3]) + (-1.0) + 2.0 * 1.0 +
                             4.0 * 1.0 + 0.01 * 2 + 0.001 * 4 + k;
      CHECK(got[w3->dofmap_host(cell, 0) + k] == Catch::Approx(expected).epsilon(1e-13));
      ++checked;
    }
  }
  CHECK(checked > 0);
  // The horizontal faces are not all opposite pairs somewhere on a cubed sphere's panel edges... but every face
  // number is a face number.
  for (int cell = 0; cell < mesh.last_edge_cell(); ++cell) {
    const auto v = got[w3->dofmap_host(cell, 0)];
    CHECK(std::isfinite(v));
  }
}

TEST_CASE("invoke: an edge quadrature kernel gets its basis and weights per edge") {
  const auto w3 = space(FsKind::W3);
  const Mesh& mesh = w3->mesh();
  // quadrature_edge_type(3, horizontal_edges = .true., vertical_edges = .false.): eight edges, the four bottom ones
  // then the four top ones, three points each
  const QuadratureFace qe = QuadratureFace::horizontal_edges(3);
  const int nedges = static_cast<int>(qe.points.size());
  REQUIRE(nedges == 8);
  for (int e = 0; e < 4; ++e)
    for (int p = 0; p < qe.np; ++p) {
      CHECK(qe.points[e][p][2] == 0.0);
      CHECK(qe.points[e + 4][p][2] == 1.0);
      CHECK(qe.points[e + 4][p][0] == qe.points[e][p][0]);
      CHECK(qe.points[e + 4][p][1] == qe.points[e][p][1]);
    }
  // the W edge runs along y at x = 0, the S edge along x at y = 0
  CHECK(qe.points[0][0][0] == 0.0);
  CHECK(qe.points[1][0][1] == 0.0);
  const Field out(w3, "out");
  psy::invoke(edge_probe_kernel{}, out, qe);
  std::vector<r_def> basis_w3(nedges * qe.np);
  for (int e = 0; e < nedges; ++e) {
    const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), w3->basis_at(qe.points[e], false));
    for (int p = 0; p < qe.np; ++p) basis_w3[e * qe.np + p] = b(0, 0, p);
  }
  r_def sum = 0.0;
  for (int e = 0; e < nedges; ++e)
    for (int p = 0; p < qe.np; ++p) sum = sum + qe.weights[e][p] * basis_w3[e * qe.np + p];
  const auto got = host(out);
  for (int cell = 0; cell < mesh.last_edge_cell(); ++cell) {
    const int n0 = mesh.cell_next(0, cell), n2 = mesh.cell_next(2, cell);
    int a0 = 2, a2 = 0;
    for (int nf = 0; nf < 4; ++nf) {
      if (n0 >= 0 && mesh.cell_next(nf, n0) == cell) a0 = nf;
      if (n2 >= 0 && mesh.cell_next(nf, n2) == cell) a2 = nf;
    }
    CHECK(got[w3->dofmap_host(cell, 0)] == Catch::Approx(sum + 4 * (a0 + 4 * a2)).epsilon(1e-13));
  }
}

// The port-only LITE_CELL_STENCIL (psykal_lite's cell_stencil) and an operator read at the cells it names:
// components 0..4 get the stencil's cells, component 5 the sum of the operator's (0, 0) entry over them.
struct lite_cell_stencil_probe_kernel {
  static constexpr const char* name = "lite_cell_stencil_probe";
  static constexpr auto meta_args = psy::args(psy::field_vector<6>(GH_REAL, GH_WRITE, W3),
                                              psy::operator_(GH_REAL, GH_READ, W3, W3));
  static constexpr auto meta_mesh = psy::mesh_properties(psy::LITE_CELL_STENCIL);
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_vector<6>& a, const psy::in_operator<>& op,
                               const psy::LiteCellStencil& cells) const {
    for (int k = 0; k < col.nlayers; ++k) {
      r_def sum = 0.0;
      for (int e = 0; e < cells.size(); ++e) {
        a(e, 0, k) = cells(e);
        if (cells(e) >= 0) sum = sum + op.at_cell(cells(e), k, 0, 0);
      }
      a(5, 0, k) = sum;
    }
  }
};

TEST_CASE("invoke: LITE_CELL_STENCIL gives psykal_lite's cell_stencil, and operators can be read at its cells") {
  const auto w3 = space(FsKind::W3);
  const Mesh& mesh = w3->mesh();
  std::array<Field, 6> out;
  for (auto& f : out) f = Field(w3, "out");
  const Operator op(w3, w3, "op");
  fill_operator(op);
  psy::invoke(lite_cell_stencil_probe_kernel{}, out, op);
  const auto m = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), op.matrix());
  std::array<std::vector<r_def>, 6> got;
  for (int i = 0; i < 6; ++i) got[i] = host(out[i]);
  const int nl = w3->nlayers();
  for (int cell = 0; cell < mesh.last_edge_cell(); ++cell) {
    std::vector<int> cells = {cell};
    for (int face = 0; face < 4; ++face)
      if (mesh.cell_next(face, cell) >= 0) cells.push_back(mesh.cell_next(face, cell));
    for (int k = 0; k < nl; ++k) {
      const std::size_t i = static_cast<std::size_t>(w3->dofmap_host(cell, 0) + k);
      r_def sum = 0.0;
      for (int e = 0; e < 5; ++e) {
        const int expect = e < static_cast<int>(cells.size()) ? cells[e] : -1;
        REQUIRE(got[e][i] == expect);
        if (expect >= 0) sum = sum + m(expect * nl + k, 0, 0);
      }
      REQUIRE(got[5][i] == sum);
    }
  }
}

TEST_CASE("invoke: reference-element properties and adjacent_face arrive in PSyclone's order") {
  const auto w3 = space(FsKind::W3);
  const Mesh& mesh = w3->mesh();
  const Field out(w3, "out"), only(w3, "only");
  psy::invoke(all_properties_kernel{}, out);
  psy::invoke(adjacent_only_kernel{}, only);
  const auto got = host(out), got2 = host(only);
  for (int cell = 0; cell < mesh.last_edge_cell(); ++cell) {
    const int next1 = mesh.cell_next(1, cell), next2 = mesh.cell_next(2, cell);
    int a1 = 3, a2 = 0;
    for (int nf = 0; nf < 4; ++nf) {
      if (next1 >= 0 && mesh.cell_next(nf, next1) == cell) a1 = nf;
      if (next2 >= 0 && mesh.cell_next(nf, next2) == cell) a2 = nf;
    }
    // nfaces_re_v 2, nfaces_re 6, nfaces_re_h 4; outward vertical normal of the bottom face (0, 0, -1) -> z = -1;
    // normals_to_faces(0, E) = 1; normals_to_horizontal_faces(1, N) = -1; outward_normals_to_faces(2, B) = -1;
    // outward_normals_to_horizontal_faces(0, W) = -1; normals_to_vertical_faces(2, T) = 1.
    const r_def expected = 2 + 60 + 400 + 1000 * -1.0 + 2000 * 1.0 + 3000 * -1.0 + 4000 * -1.0 + 5000 * -1.0 +
                           6000 * 1.0 + 7000 * a1;
    CHECK(got[w3->dofmap_host(cell, 0)] == expected);
    CHECK(got2[w3->dofmap_host(cell, 0)] == 40 + a2);
  }
}

// ============================================================================
// Inter-grid kernels
// ============================================================================

TEST_CASE("invoke: inter-grid kernels loop over the coarse cells and reach the fine field through the cell map") {
  const auto w3 = space(FsKind::W3);
  const Mesh& mesh = w3->mesh();
  const int ncoarse = mesh.last_edge_cell();
  // A map of 2 x 2 fine cells under each coarse cell. Both "meshes" are the test mesh here: the map only has to be a
  // map. Fine cells under different coarse cells overlap, which only reading allows.
  MeshMap map;
  map.ncpc_x = 2;
  map.ncpc_y = 2;
  lfric::View<int***> cm("cell_map", mesh.ncells_2d_with_ghost(), 2, 2);
  auto cmh = Kokkos::create_mirror_view(cm);
  for (int c = 0; c < mesh.ncells_2d_with_ghost(); ++c)
    for (int x = 0; x < 2; ++x)
      for (int y = 0; y < 2; ++y) cmh(c, x, y) = (c * 4 + x + 2 * y) % ncoarse;
  Kokkos::deep_copy(cm, cmh);
  map.cell_map = cm;
  // One fine cell under each coarse cell, all different: prolongation writes in parallel.
  MeshMap map1;
  map1.ncpc_x = 1;
  map1.ncpc_y = 1;
  lfric::View<int***> cm1("cell_map1", mesh.ncells_2d_with_ghost(), 1, 1);
  auto cm1h = Kokkos::create_mirror_view(cm1);
  for (int c = 0; c < mesh.ncells_2d_with_ghost(); ++c) cm1h(c, 0, 0) = c;
  Kokkos::deep_copy(cm1, cm1h);
  map1.cell_map = cm1;

  const Field coarse(w3, "coarse"), fine(w3, "fine"), mask(w3, "mask");
  const auto fill_with = [&](const Field& f, const r_def base) {
    auto h = Kokkos::create_mirror_view(f.data());
    for (int df = 0; df < f.fs().undf(); ++df) h(df) = base + 0.37 * (df % 101) + 1.0e-3 * (df % 7);
    Kokkos::deep_copy(f.data(), h);
  };
  fill_with(fine, 1.5);
  fill_with(coarse, -3.0);
  {
    auto h = Kokkos::create_mirror_view(mask.data());
    for (int df = 0; df < w3->undf(); ++df) h(df) = (df / 4) % 3 == 0 ? 0.0 : 1.0;
    Kokkos::deep_copy(mask.data(), h);
  }
  const int nl = w3->nlayers();
  const auto at = [&](const std::vector<r_def>& v, const int cell, const int k) { return v[w3->dofmap_host(cell, 0) + k]; };

  SECTION("restriction") {
    coarse.set_clean(halo_depth);
    const auto f = host(fine);
    ops::restrict_scalar_unweighted(coarse, fine, map);
    CHECK(coarse.is_dirty(1));  // owned cells only: set_dirty, nothing exchanged
    const auto got = host(coarse);
    const r_def denom = 1.0 / static_cast<r_def>(4);
    for (int c = 0; c < ncoarse; ++c)
      for (int k = 0; k < nl; ++k) {
        r_def v = 0.0;
        for (int y = 0; y < 2; ++y)
          for (int x = 0; x < 2; ++x) {
            const r_def share = at(f, cmh(c, x, y), k) * denom;
            v = v + share;
          }
        CHECK(at(got, c, k) == v);
      }
  }
  SECTION("masked restriction") {
    const auto f = host(fine), m = host(mask);
    ops::restrict_scalar_masked(coarse, fine, mask, map);
    const auto got = host(coarse);
    for (int c = 0; c < ncoarse; ++c) {
      r_def nz = 0.0;
      for (int y = 0; y < 2; ++y)
        for (int x = 0; x < 2; ++x) nz = nz + at(m, cmh(c, x, y), 0);
      const r_def denom = nz > 0.5 ? 1.0 / nz : 1.0;
      for (int k = 0; k < nl; ++k) {
        r_def v = 0.0;
        for (int y = 0; y < 2; ++y)
          for (int x = 0; x < 2; ++x) v = v + at(m, cmh(c, x, y), 0) * at(f, cmh(c, x, y), k) * denom;
        CHECK(at(got, c, k) == v);
      }
    }
  }
  SECTION("prolongation") {
    auto want = host(fine);
    const auto cv = host(coarse);
    for (int c = 0; c < ncoarse; ++c)
      for (int y = 0; y < 1; ++y)
        for (int x = 0; x < 1; ++x)
          for (int k = 0; k < nl; ++k)
            want[w3->dofmap_host(c, 0) + k] = want[w3->dofmap_host(c, 0) + k] + at(cv, c, k);
    ops::prolong_scalar_unweighted(fine, coarse, map1);
    CHECK(fine.is_dirty(1));
    CHECK(host(fine) == want);
  }
  SECTION("masked prolongation") {
    auto want = host(fine);
    const auto cv = host(coarse), m = host(mask);
    for (int c = 0; c < ncoarse; ++c)
      for (int y = 0; y < 1; ++y)
        for (int x = 0; x < 1; ++x)
          for (int k = 0; k < nl; ++k)
            want[w3->dofmap_host(c, 0) + k] =
                want[w3->dofmap_host(c, 0) + k] + at(m, c, 0) * at(cv, c, k);
    ops::prolong_scalar_masked(fine, coarse, mask, map1);
    CHECK(host(fine) == want);
  }
}

// ============================================================================
// Multidata fields: ndata values per dof (the Fortran's reconstruction and coefficient fields)
// ============================================================================

namespace {

std::shared_ptr<const FunctionSpace> md_space(const FsKind kind, const int ndata, const bool ndata_first,
                                              const bool twod = false) {
  MeshSet& set = mesh_set(halo_depth);
  return set.spaces.get_fs(twod ? set.m.twod : set.m.prime, 0, 0, kind, ndata, ndata_first);
}

}  // namespace

TEST_CASE("multidata function spaces: counts, dofmaps and global ids of the two layouts") {
  const auto w3 = space(FsKind::W3), wtheta = space(FsKind::Wtheta);
  const int nl = nlayers;
  SECTION("layer first: a column of nl layers holds ndata runs of nl values") {
    for (const auto& [base, nd, layers] : {std::tuple{w3, 6, nl}, std::tuple{wtheta, 4, nl + 1}}) {
      const auto md = md_space(base->kind(), nd, false);
      CHECK(md->ndata() == nd);
      CHECK_FALSE(md->ndata_first());
      CHECK(md->undf() == nd * base->undf());
      CHECK(md->last_dof_owned() == nd * base->last_dof_owned());
      CHECK(md->last_dof_annexed() == nd * base->last_dof_annexed());
      for (int d = 1; d <= halo_depth; ++d) CHECK(md->last_dof_halo(d) == nd * base->last_dof_halo(d));
      const Mesh& mesh = base->mesh();
      for (int cell = 0; cell < mesh.ncells_2d_with_ghost(); ++cell)
        for (int df = 0; df < base->ndf(); ++df) CHECK(md->dofmap_host(cell, df) == nd * base->dofmap_host(cell, df));
      // value d of layer k of base dof i is at (i - k) * nd + d * layers + k, with the global id gid(i) * nd + d
      const auto& gb = base->global_dof_id();
      const auto& gm = md->global_dof_id();
      std::set<std::int64_t> seen;
      for (int i = 0; i < base->last_dof_owned(); ++i) {
        const int k = i % layers;
        for (int d = 0; d < nd; ++d) {
          const int m = (i - k) * nd + d * layers + k;
          REQUIRE(gm[m] == gb[i] * nd + d);
          CHECK(seen.insert(gm[m]).second);
        }
      }
      CHECK(static_cast<int>(seen.size()) == nd * base->last_dof_owned());
    }
  }
  SECTION("ndata first: the values of a dof are adjacent") {
    const auto md = md_space(FsKind::W3, 3, true);
    CHECK(md->ndata_first());
    CHECK(md->undf() == 3 * w3->undf());
    for (int cell = 0; cell < w3->mesh().ncells_2d_with_ghost(); ++cell)
      CHECK(md->dofmap_host(cell, 0) == 3 * w3->dofmap_host(cell, 0));
    for (int i = 0; i < w3->last_dof_owned(); ++i)
      for (int d = 0; d < 3; ++d) CHECK(md->global_dof_id()[3 * i + d] == w3->global_dof_id()[i] * 3 + d);
    // on the 2D mesh, where the Fortran keeps its horizontal coefficients
    const auto twod = md_space(FsKind::W3, 12, true, true);
    CHECK(twod->nlayers() == 1);
    CHECK(twod->undf() == 12 * twod->mesh().ncells_2d());
  }
  SECTION("the collection caches by ndata and layout; one value per dof is the base space") {
    MeshSet& set = mesh_set(halo_depth);
    CHECK(md_space(FsKind::W3, 6, false) == md_space(FsKind::W3, 6, false));
    CHECK(md_space(FsKind::W3, 6, false) != md_space(FsKind::W3, 6, true));
    CHECK(md_space(FsKind::W3, 6, false) != md_space(FsKind::W3, 4, false));
    CHECK(set.spaces.get_fs(set.m.prime, 0, 0, FsKind::W3, 1, false) == w3);
    CHECK(w3->ndata() == 1);
    CHECK_THROWS_AS(md_space(FsKind::W2, 4, false), std::runtime_error);
  }
}

TEST_CASE("multidata fields: the halo exchange moves every value of a dof") {
  for (const auto& md : {md_space(FsKind::W3, 6, false), md_space(FsKind::Wtheta, 4, false), md_space(FsKind::W3, 3, true)}) {
    const Field f(md, "md");
    fill(f, -1.0);
    f.set_dirty();
    f.halo_exchange(halo_depth);
    CHECK_FALSE(f.is_dirty(halo_depth));
    const auto h = host(f);
    REQUIRE(static_cast<int>(h.size()) == md->undf());
    for (int df = 0; df < md->last_dof_halo(halo_depth); ++df) {
      REQUIRE(md->global_dof_id()[df] >= 0);
      REQUIRE(h[df] == value_of(md->global_dof_id()[df]));
    }
  }
}

TEST_CASE("invoke: horizontal and vertical mass flux read the multidata reconstruction, exchanged like a field") {
  const auto w2 = space(FsKind::W2), w3 = space(FsKind::W3);
  const auto md6 = md_space(FsKind::W3, 6, false);
  const Mesh& mesh = w3->mesh();
  const int nl = nlayers;
  const Field wind(w2, "wind"), recon(md6, "recon"), flux(w2, "flux");
  fill(recon, 0.0);
  fill(wind, 0.0);
  {
    // signs of both kinds, from the dof's global id so that every process agrees
    auto h = Kokkos::create_mirror_view(wind.data());
    for (int df = 0; df < w2->undf(); ++df) {
      const std::int64_t g = w2->global_dof_id()[df];
      h(df) = g < 0 ? 0.0 : ((g % 3) - 1) * 0.37 + 0.01 * (g % 7);
    }
    Kokkos::deep_copy(wind.data(), h);
    auto r = Kokkos::create_mirror_view(recon.data());
    for (int df = 0; df < md6->undf(); ++df) r(df) = 1.0 + 0.001 * (df % 997);
    Kokkos::deep_copy(recon.data(), r);
  }
  recon.set_dirty();
  wind.set_clean(halo_depth);
  fill(flux, 5.0);

  SECTION("horizontal: INC to halo 1, the reconstruction exchanged to depth 1 first") {
    psy::invoke(tk::horizontal_mass_flux_kernel{}, flux, wind, recon);
    CHECK_FALSE(recon.is_dirty(1));
    CHECK(flux.is_dirty(1));
    const auto w = host(wind), r = host(recon), got = host(flux);
    std::vector<r_def> want = host(flux);  // the INC adds to what is there: recompute from the start value
    for (int df = 0; df < w2->undf(); ++df) want[df] = df < w2->last_dof_owned() ? value_of(w2->global_dof_id()[df]) : 5.0;
    const r_def v_dot_n[4] = {-1.0, 1.0, 1.0, -1.0};
    for (int cell = 0; cell < mesh.last_halo_cell(1); ++cell)
      for (int df = 0; df < 4; ++df)
        for (int k = 0; k < nl; ++k) {
          const int i = w2->dofmap_host(cell, df) + k;
          if (w[i] * v_dot_n[df] > 0.0) want[i] = want[i] + r[md6->dofmap_host(cell, 0) + df * nl + k] * w[i];
        }
    int differ = 0;
    for (int df = 0; df < w2->last_dof_owned(); ++df) differ += got[df] != want[df];
    CHECK(differ == 0);
  }
  SECTION("vertical: owned cells, no exchange, the two vertical faces behind the four horizontal ones") {
    psy::invoke(tk::vertical_mass_flux_kernel{}, flux, wind, recon);
    CHECK(recon.is_dirty(1));  // vertical_mass_flux reads the cell's own column only
    CHECK(flux.is_dirty(1));
    const auto w = host(wind), r = host(recon), got = host(flux);
    std::vector<r_def> want = host(flux);
    for (int cell = 0; cell < mesh.last_edge_cell(); ++cell) {
      const int base = w2->dofmap_host(cell, 4), md = md6->dofmap_host(cell, 0);
      want[base] = 0.0;
      for (int k = 1; k <= nl - 1; ++k) {
        const r_def wgt = 0.5 - std::copysign(0.5, w[base + k]);
        want[base + k] = w[base + k] * (wgt * r[md + 4 * nl + k] + (1.0 - wgt) * r[md + 5 * nl + k - 1]);
      }
      want[base + nl] = 0.0;
    }
    int differ = 0;
    for (int cell = 0; cell < mesh.last_edge_cell(); ++cell)
      for (int k = 0; k <= nl; ++k) {
        const int i = w2->dofmap_host(cell, 4) + k;
        differ += got[i] != want[i];
      }
    CHECK(differ == 0);
    // the horizontal faces are not touched
    for (int cell = 0; cell < mesh.last_edge_cell(); ++cell)
      for (int df = 0; df < 4; ++df) {
        const int i = w2->dofmap_host(cell, df);
        if (i < w2->last_dof_owned()) CHECK(got[i] == value_of(w2->global_dof_id()[i]));
      }
  }
}

TEST_CASE("invoke: poly1d_reconstruction and poly1d_vert_w3_reconstruction write a multidata reconstruction") {
  const auto w3 = space(FsKind::W3), wtheta = space(FsKind::Wtheta);
  const Mesh& mesh = w3->mesh();
  const int nl = nlayers;
  SECTION("horizontal: four faces from the line of cells through the cell, coefficients on the 2D mesh") {
    const auto md4 = md_space(FsKind::W3, 4, false);
    const auto cfs = md_space(FsKind::W3, 12, true, true);
    const Field tracer(w3, "tracer"), recon(md4, "recon"), coeff(cfs, "coeff");
    fill(tracer, 0.0);
    tracer.set_dirty();
    {
      auto h = Kokkos::create_mirror_view(coeff.data());
      for (int i = 0; i < cfs->undf(); ++i) h(i) = 0.25 * (1 + i % 12) + 1.0e-3 * (i / 12);
      Kokkos::deep_copy(coeff.data(), h);
    }
    fill(recon, 9.0);
    psy::invoke(tk::poly1d_reconstruction_kernel{}, recon, psy::stencil(tracer, 1), coeff, 2);
    CHECK(recon.is_dirty(1));
    CHECK_FALSE(tracer.is_dirty(1));
    const StencilDofmap& st = w3->stencil_cross(1);
    const auto smap = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), st.dofmap);
    const auto ssize = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), st.local_size);
    const auto t = host(tracer), c = host(coeff), got = host(recon);
    const int line[4][3] = {{0, 1, 3}, {0, 2, 4}, {0, 1, 3}, {0, 2, 4}};  // centre and the two cells on the line
    int checked = 0, differ = 0;
    for (int cell = 0; cell < mesh.last_edge_cell(); ++cell) {
      if (ssize(cell) < 5) continue;
      for (int f = 0; f < 4; ++f)
        for (int k = 0; k < nl; ++k) {
          r_def v = 0.0;
          for (int p = 0; p < 3; ++p) v = v + t[smap(cell, line[f][p], 0) + k] * c[cfs->dofmap_host(cell, 0) + p + f * 3];
          differ += got[md4->dofmap_host(cell, 0) + f * nl + k] != v;
          ++checked;
        }
    }
    CHECK(checked > 0);
    CHECK(differ == 0);
  }
  SECTION("vertical: bottom and top faces, placed behind the four horizontal ones") {
    const int global_order = 1, ndata = 2 * (global_order + 1);
    const auto md6 = md_space(FsKind::W3, 6, false);
    const auto cfs = md_space(FsKind::Wtheta, ndata, true);
    const Field tracer(w3, "tracer"), recon(md6, "recon"), coeff(cfs, "coeff");
    fill(tracer, 0.0);
    tracer.set_clean(halo_depth);
    {
      auto h = Kokkos::create_mirror_view(coeff.data());
      for (int i = 0; i < cfs->undf(); ++i) h(i) = 0.5 + 0.0625 * (i % ndata) + 1.0e-4 * (i / ndata);
      Kokkos::deep_copy(coeff.data(), h);
    }
    fill(recon, 7.0);
    psy::invoke(tk::poly1d_vert_w3_reconstruction_kernel{4}, recon, tracer, coeff, ndata, global_order, false);
    CHECK(recon.is_dirty(1));
    const auto t = host(tracer), c = host(coeff), got = host(recon), before = [&] {
      std::vector<r_def> v(md6->undf());
      for (int df = 0; df < md6->undf(); ++df) v[df] = df < md6->last_dof_owned() ? value_of(md6->global_dof_id()[df]) : 7.0;
      return v;
    }();
    const int order = std::min(global_order, nl - 1), use_upwind = (order + 1) % 2, half = (order + 1) / 2;
    int differ = 0;
    for (int cell = 0; cell < mesh.last_edge_cell(); ++cell) {
      const int md = md6->dofmap_host(cell, 0), ij = w3->dofmap_host(cell, 0), ic = cfs->dofmap_host(cell, 0);
      for (int f = 0; f < 2; ++f)
        for (int k = 0; k < nl; ++k) {
          int first = std::max(0, k - half + f * (1 - use_upwind));
          if (first + order > nl - 1) first = nl - 1 - order;
          r_def v = 0.0;
          for (int p = 0; p <= order; ++p) v = v + c[ic + p + f * (global_order + 1) + k * ndata] * t[ij + first + p];
          differ += got[md + (4 + f) * nl + k] != v;
        }
      // the four horizontal faces keep what they held
      for (int i = 0; i < 4 * nl; ++i) differ += got[md + i] != before[md + i];
    }
    CHECK(differ == 0);
  }
}

// ---------------------------------------------------------------------------
// HALO_CELL_COLUMN and OWNED_AND_HALO_CELL_COLUMN kernels (the algorithm gives the halo depth of the loop)
// ---------------------------------------------------------------------------

namespace {

// out = in + per-cell data, on the halo cells only.
struct halo_copy_kernel {
  static constexpr const char* name = "halo_copy";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),
                                              field(psy::GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(2)));
  static constexpr auto operates_on = psy::HALO_CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& o, const psy::in<>& i,
                               const psy::in<int>& tag) const {
    for (int k = 0; k < col.nlayers; ++k) o(0, k) = i(0, k) + tag(0, 0);
  }
};

// The same on the owned cells as well.
struct owned_and_halo_copy_kernel {
  static constexpr const char* name = "owned_and_halo_copy";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)));
  static constexpr auto operates_on = psy::OWNED_AND_HALO_CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& o, const psy::in<>& i) const {
    for (int k = 0; k < col.nlayers; ++k) o(0, k) = 2.0 * i(0, k);
  }
};

// Counts the cells of the four branches of a stencil deeper than the halo.
template <bool Clipped>
struct deep_stencil_kernel {
  static constexpr const char* name = "deep_stencil";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),
                                              field(GH_REAL, GH_READ, W3, STENCIL(psy::CROSS2D)));
  static constexpr auto operates_on = psy::HALO_CELL_COLUMN;
  static constexpr bool stencil_clipped_at_halo = Clipped;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& o, const psy::in_stencil2d<>& s) const {
    for (int k = 0; k < col.nlayers; ++k) o(0, k) = s.size(0) + s.size(1) + s.size(2) + s.size(3);
  }
};

}  // namespace

TEST_CASE("invoke: a HALO_CELL_COLUMN kernel loops over the halo cells to the depth the algorithm gives") {
  const auto w3 = space(FsKind::W3);
  const Mesh& mesh = w3->mesh();
  const int nl = nlayers;
  // one integer per cell, valid in the halo by construction (never exchanged)
  lfric::View<int*> tag("tag", w3->undf());
  {
    auto h = Kokkos::create_mirror_view(tag);
    for (int cell = 0; cell < mesh.last_halo_cell(halo_depth); ++cell) h(w3->dofmap_host(cell, 0)) = 1000;
    Kokkos::deep_copy(tag, h);
  }
  for (int depth = 0; depth <= halo_depth; ++depth) {
    const Field in(w3, "in"), out(w3, "out");
    fill(in, -1.0);
    in.set_dirty();
    fill(out, -7.0);
    {
      auto h = Kokkos::create_mirror_view(out.data());
      Kokkos::deep_copy(h, -7.0);
      Kokkos::deep_copy(out.data(), h);
    }
    out.set_clean(halo_depth);
    psy::invoke(halo_copy_kernel{}, out, in, psy::read_only(tag, *w3, halo_depth), psy::halo_depth(depth));
    // what it reads is exchanged to the loop's depth, and no further
    if (depth > 0) CHECK_FALSE(in.is_dirty(depth));
    if (depth < halo_depth && mesh.last_halo_cell(halo_depth) > mesh.last_edge_cell()) CHECK(in.is_dirty(depth + 1));
    // what it writes is clean to that depth and dirty beyond
    if (depth > 0) CHECK_FALSE(out.is_dirty(depth));
    if (depth < halo_depth) CHECK(out.is_dirty(depth + 1));
    const auto got = host(out);
    int differ = 0;
    const int last = depth == 0 ? mesh.last_edge_cell() : mesh.last_halo_cell(depth);
    for (int cell = 0; cell < mesh.last_halo_cell(halo_depth); ++cell)
      for (int k = 0; k < nl; ++k) {
        const int i = w3->dofmap_host(cell, 0) + k;
        const bool written = cell >= mesh.last_edge_cell() && cell < last;
        const r_def want = written ? value_of(w3->global_dof_id()[i]) + 1000.0 : -7.0;
        differ += got[i] != want;
      }
    CHECK(differ == 0);
  }

  SECTION("read-only data is refused where it is not valid as far as the loop goes") {
    const Field in(w3, "in"), out(w3, "out");
    fill(in, 0.0);
    CHECK_THROWS_WITH(psy::invoke(halo_copy_kernel{}, out, in, psy::read_only(tag, *w3), psy::halo_depth(1)),
                      ContainsSubstring("read-only argument would need a halo exchange"));
    CHECK_THROWS_WITH(psy::invoke(halo_copy_kernel{}, out, in, psy::read_only(tag, *w3, halo_depth),
                                  psy::halo_depth(halo_depth + 1)),
                      ContainsSubstring("halo depth"));
  }
}

namespace {

// Each cell claims the dofs of its faces that no earlier cell has claimed: the result depends on the order of the cells.
template <psy::OperatesOn On>
struct claim_kernel {
  static constexpr const char* name = "claim";
  static constexpr auto meta_args = psy::args(field(psy::GH_INTEGER, GH_WRITE, psy::W2H));
  static constexpr auto operates_on = On;
  static constexpr bool sequential = true;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<int>& owner) const {
    for (int df = 0; df < owner.ndf(); ++df)
      if (owner(df, 0) == 0) owner(df, 0) = col.cell + 1;
  }
};

}  // namespace

TEST_CASE("invoke: a sequential kernel runs in cell order on every backend, also over the halo") {
  const auto w2h = space(FsKind::W2H);
  const Mesh& mesh = w2h->mesh();
  for (const bool reference_order : {true, false}) {
    const ReferenceOrder order(reference_order);
    lfric::FieldT<int> owner(w2h, "owner");
    Kokkos::deep_copy(owner.data(), 0);
    std::vector<int> want(w2h->undf(), 0);
    const auto claim = [&](const int first, const int last) {
      for (int cell = first; cell < last; ++cell)
        for (int df = 0; df < w2h->ndf(); ++df) {
          int& v = want[w2h->dofmap_host(cell, df)];
          if (v == 0) v = cell + 1;
        }
    };
    psy::invoke(claim_kernel<psy::CELL_COLUMN>{}, owner);
    claim(0, mesh.last_edge_cell());
    for (int depth = 1; depth <= halo_depth; ++depth) {
      psy::invoke(claim_kernel<psy::HALO_CELL_COLUMN>{}, owner, psy::halo_depth(depth));
      claim(mesh.last_edge_cell(), mesh.last_halo_cell(depth));
    }
    const auto got = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), owner.data());
    int differ = 0;
    for (int df = 0; df < w2h->undf(); ++df) differ += got(df) != want[df];
    CHECK(differ == 0);
  }
}

TEST_CASE("invoke: an OWNED_AND_HALO_CELL_COLUMN kernel loops over the owned and the halo cells") {
  const auto w3 = space(FsKind::W3);
  const Mesh& mesh = w3->mesh();
  for (int depth = 0; depth <= halo_depth; ++depth) {
    const Field in(w3, "in"), out(w3, "out");
    fill(in, -1.0);
    in.set_dirty();
    {
      auto h = Kokkos::create_mirror_view(out.data());
      Kokkos::deep_copy(h, -7.0);
      Kokkos::deep_copy(out.data(), h);
    }
    psy::invoke(owned_and_halo_copy_kernel{}, out, in, psy::halo_depth(depth));
    if (depth > 0) CHECK_FALSE(out.is_dirty(depth));
    if (depth < halo_depth) CHECK(out.is_dirty(depth + 1));
    const auto got = host(out);
    int differ = 0;
    const int last = depth == 0 ? mesh.last_edge_cell() : mesh.last_halo_cell(depth);
    for (int cell = 0; cell < mesh.last_halo_cell(halo_depth); ++cell)
      for (int k = 0; k < nlayers; ++k) {
        const int i = w3->dofmap_host(cell, 0) + k;
        const r_def want = cell < last ? 2.0 * value_of(w3->global_dof_id()[i]) : -7.0;
        differ += got[i] != want;
      }
    CHECK(differ == 0);
  }
}

TEST_CASE("invoke: a stencil deeper than the halo is taken only by a kernel that declares it clipped") {
  const auto w3 = space(FsKind::W3);
  const Mesh& mesh = w3->mesh();
  const Field in(w3, "in"), out(w3, "out");
  fill(in, -1.0);
  in.set_dirty();
  const int extent = halo_depth + 2;
  CHECK_THROWS_WITH(psy::invoke(deep_stencil_kernel<false>{}, out, psy::stencil(in, extent), psy::halo_depth(1)),
                    ContainsSubstring("needs halo depth"));
  CHECK(in.is_dirty(1));  // refused before any exchange
  psy::invoke(deep_stencil_kernel<true>{}, out, psy::stencil(in, extent), psy::halo_depth(1));
  CHECK_FALSE(in.is_dirty(halo_depth));  // exchanged to the whole halo
  // every branch holds the cell itself and stops at the edge of the halo
  const auto got = host(out);
  int bad = 0;
  for (int cell = mesh.last_edge_cell(); cell < mesh.last_halo_cell(1); ++cell) {
    const r_def n = got[w3->dofmap_host(cell, 0)];
    bad += n < 4.0 || n > 4.0 * (extent + 1);
  }
  CHECK(bad == 0);
}

// ---------------------------------------------------------------------------
// A field vector read through a CROSS2D stencil (psy::in_stencil2d_vector)
// ---------------------------------------------------------------------------

namespace {

// out = the sum over the two components of the cell and its first neighbour on every branch that has one.
struct vector_stencil2d_kernel {
  static constexpr const char* name = "vector_stencil2d";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, W3), psy::field_vector<2>(GH_REAL, GH_READ, W3, STENCIL(psy::CROSS2D)));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& o,
                               const psy::in_stencil2d_vector<2>& v) const {
    for (int k = 0; k < col.nlayers; ++k) {
      r_def sum = 0.0;
      for (int c = 0; c < 2; ++c) {
        sum = sum + v(c, 0, 0, 0, k);
        for (int branch = 0; branch < 4; ++branch)
          if (v.size(branch) > 1) sum = sum + v(c, branch, 1, 0, k) + v.data[c](v.index(branch, 1, 0) + k);
      }
      o(0, k) = sum;
    }
  }
};

}  // namespace

TEST_CASE("invoke: a field vector read through a CROSS2D stencil has every component exchanged and shares one map") {
  const auto w3 = space(FsKind::W3);
  const Mesh& mesh = w3->mesh();
  const std::array<Field, 2> v = {Field(w3, "v1"), Field(w3, "v2")};
  const Field out(w3, "out");
  fill(v[0], -1.0);
  fill(v[1], -1.0);
  builtins::inc_a_times_X(3.0, v[1]);  // the components differ
  v[0].set_dirty();
  v[1].set_dirty();
  psy::invoke(vector_stencil2d_kernel{}, out, psy::stencil(v, 1));
  CHECK_FALSE(v[0].is_dirty(1));
  CHECK_FALSE(v[1].is_dirty(1));
  if (halo_depth > 1) CHECK(v[1].is_dirty(2));
  const Stencil2D& st = w3->stencil_cross2d(1);
  const auto map = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), st.dofmap);
  const auto size = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), st.size);
  const auto a = host(v[0]), b = host(v[1]), got = host(out);
  int differ = 0;
  for (int cell = 0; cell < mesh.last_edge_cell(); ++cell)
    for (int k = 0; k < nlayers; ++k) {
      r_def want = 0.0;
      for (const auto* f : {&a, &b}) {
        want = want + (*f)[w3->dofmap_host(cell, 0) + k];
        for (int branch = 0; branch < 4; ++branch)
          if (size(cell, branch) > 1) want = want + (*f)[map(cell, branch, 1, 0) + k] + (*f)[map(cell, branch, 1, 0) + k];
      }
      differ += got[w3->dofmap_host(cell, 0) + k] != want;
    }
  CHECK(differ == 0);
}

// ---------------------------------------------------------------------------
// The broken W2 spaces (LFRic's W2broken and W2Hbroken): every cell holds its own face values
// ---------------------------------------------------------------------------

TEST_CASE("broken W2 spaces: no dof is shared between cells, and a halo exchange brings each cell's own values") {
  for (const FsKind kind : {FsKind::W2Broken, FsKind::W2HBroken}) {
    const auto fs = space(kind);
    const Mesh& mesh = fs->mesh();
    const int ndf = kind == FsKind::W2Broken ? 6 : 4;
    REQUIRE(fs->ndf() == ndf);
    // each dof of a cell has its own column of nlayers values, and no two cells share one
    std::set<int> seen;
    int shared = 0, badly_spaced = 0;
    const int ncells = mesh.last_halo_cell(halo_depth);
    for (int cell = 0; cell < ncells; ++cell)
      for (int df = 0; df < ndf; ++df) {
        shared += !seen.insert(fs->dofmap_host(cell, df)).second;
        if (df > 0) badly_spaced += fs->dofmap_host(cell, df) - fs->dofmap_host(cell, df - 1) != nlayers;
      }
    CHECK(shared == 0);
    CHECK(badly_spaced == 0);
    CHECK(fs->last_dof_owned() == mesh.last_edge_cell() * ndf * nlayers);

    const Field f(fs, "broken");
    fill(f, -1.0);
    f.set_dirty();
    f.halo_exchange(halo_depth);
    const auto h = host(f);
    int wrong = 0;
    for (int cell = 0; cell < ncells; ++cell)
      for (int df = 0; df < ndf; ++df)
        for (int k = 0; k < nlayers; ++k) {
          const int i = fs->dofmap_host(cell, df) + k;
          wrong += fs->global_dof_id()[i] < 0 || h[i] != value_of(fs->global_dof_id()[i]);
        }
    CHECK(wrong == 0);
  }
}

TEST_CASE("invoke: W2 fields assembled from broken ones (assemble_w2h_from_w2hb, average_w2b_to_w2)") {
  namespace sik = gungho_model::sik;
  const auto w2 = space(FsKind::W2), w2h = space(FsKind::W2H);
  const auto w2b = space(FsKind::W2Broken), w2hb = space(FsKind::W2HBroken);

  SECTION("every side face of the cubed sphere gets its two cells' values, the halo cell's by exchange") {
    const Field broken(w2hb, "broken"), sum(w2h, "sum");
    builtins::setval_c(broken, 1.0);
    {
      // spoil the halo: only an exchange can make the halo cells' values right
      auto h = Kokkos::create_mirror_view(broken.data());
      Kokkos::deep_copy(h, broken.data());
      for (int df = w2hb->last_dof_owned(); df < w2hb->undf(); ++df) h(df) = -100.0;
      Kokkos::deep_copy(broken.data(), h);
    }
    broken.set_dirty();
    builtins::setval_c(sum, 0.0);
    psy::invoke(sik::assemble_w2h_from_w2hb_kernel<r_def>{}, sum, broken);
    CHECK_FALSE(broken.is_dirty(1));
    CHECK(sum.is_dirty(1));
    const auto got = host(sum);
    int wrong = 0;
    for (int df = 0; df < w2h->last_dof_owned(); ++df) wrong += got[df] != 2.0;
    CHECK(wrong == 0);
  }
  SECTION("a W2 field is refused where the metadata says W2broken, and W2Hbroken needs the kernel's say-so") {
    const Field plain(w2, "plain"), u(w2, "u"), rm(w2, "rm"), part(w2hb, "part");
    builtins::setval_c(plain, 1.0);
    builtins::setval_c(part, 1.0);
    builtins::setval_c(rm, 0.5);
    builtins::setval_c(u, 0.0);
    CHECK_THROWS_WITH(psy::invoke(kernels::average_w2b_to_w2_kernel{}, u, plain, rm),
                      ContainsSubstring("expects a field on W2broken"));
    CHECK_THROWS_WITH(psy::invoke(kernels::average_w2b_to_w2_kernel{}, u, part, rm),
                      ContainsSubstring("expects a field on W2broken"));
  }
  SECTION("the mean of the cells' values on side faces, of the two layers' on the faces between them") {
    const Field broken(w2b, "broken"), u(w2, "u"), rm(w2, "rm");
    builtins::setval_c(broken, 3.0);
    broken.set_dirty();
    builtins::setval_c(rm, 0.5);
    builtins::setval_c(u, 0.0);
    psy::invoke(kernels::average_w2b_to_w2_kernel{}, u, broken, rm);
    CHECK_FALSE(broken.is_dirty(1));
    const auto got = host(u);
    int wrong = 0;
    for (int df = 0; df < w2->last_dof_owned(); ++df) wrong += got[df] != 3.0;
    CHECK(wrong == 0);
  }
}

TEST_CASE("invoke: restrict_masked_w2 writes a W2 field under its W2broken label") {
  const auto w2 = space(FsKind::W2);
  const Mesh& mesh = w2->mesh();
  // One fine cell under each coarse cell, itself: every coarse face is then the fine face, times mask over mask.
  MeshMap map;
  map.ncpc_x = 1;
  map.ncpc_y = 1;
  lfric::View<int***> cm("cell_map", mesh.ncells_2d_with_ghost(), 1, 1);
  auto cmh = Kokkos::create_mirror_view(cm);
  for (int c = 0; c < mesh.ncells_2d_with_ghost(); ++c) cmh(c, 0, 0) = c;
  Kokkos::deep_copy(cm, cmh);
  map.cell_map = cm;

  const Field fine(w2, "fine"), mask(w2, "mask"), coarse(w2, "coarse");
  fill(fine, 0.0);
  fine.set_dirty();
  builtins::setval_c(mask, 0.5);
  builtins::setval_c(coarse, -7.0);
  psy::invoke(kernels::restrict_masked_w2_kernel{}, coarse, fine, mask, map);
  CHECK(coarse.is_dirty(1));
  const auto f = host(fine), got = host(coarse);
  int wrong = 0;
  for (int cell = 0; cell < mesh.last_edge_cell(); ++cell) {
    for (int df = 0; df < 4; ++df)
      for (int k = 0; k < nlayers; ++k) wrong += got[w2->dofmap_host(cell, df) + k] != 0.5 * f[w2->dofmap_host(cell, df) + k] * 2.0;
    // the bottom face's column runs to the lid: nlayers + 1 values, the last one the top face's
    for (int k = 0; k <= nlayers; ++k) wrong += got[w2->dofmap_host(cell, 4) + k] != 0.5 * f[w2->dofmap_host(cell, 4) + k] * 2.0;
  }
  CHECK(wrong == 0);
}

TEST_CASE("invoke: a kernel with two quadrature shapes gets basis arrays on both rules, in PSyclone's order") {
  const auto w3 = space(FsKind::W3), w0 = space(FsKind::W0);
  const Field out(w3, "out"), in(w0, "in");
  builtins::setval_c(in, 1.0);
  const QuadratureXYoZ rule(3, 3, 2);
  const kernels::QuadratureViews qr(rule);
  const QuadratureFace qrf(2, 1);
  psy::invoke(two_rules_probe_kernel{}, out, in, qr, qrf);
  const auto h = [](const auto& v) { return Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), v); };
  const auto b3 = h(w3->basis_at(qr.points, false)), b0 = h(w0->basis_at(qr.points, false)),
             d0 = h(w0->basis_at(qr.points, true));
  const auto b3f = h(w3->basis_at(qrf.points[2], false)), b0f = h(w0->basis_at(qrf.points[3], false)),
             d0f = h(w0->basis_at(qrf.points[1], true));
  const auto wv = h(qr.wqp_v);
  const r_def expected = b3(0, 0, 1) + 10.0 * b3f(0, 0, 0) + 100.0 * b0(0, 3, 2) + 1000.0 * b0f(0, 5, 1) +
                         1.0e4 * d0(2, 6, 0) + 1.0e5 * d0f(1, 7, 1) + 1.0e6 * qr.nqp_h + 1.0e7 * 4 +
                         1.0e8 * qrf.weights[2][1] + 1.0e9 * wv(0);
  const auto got = host(out);
  int wrong = 0;
  for (int cell = 0; cell < w3->mesh().last_edge_cell(); ++cell)
    for (int k = 0; k < nlayers; ++k) wrong += got[w3->dofmap_host(cell, 0) + k] != expected;
  CHECK(wrong == 0);
}

TEST_CASE("invoke: a field vector read through a CROSS or REGION stencil") {
  const auto w3 = space(FsKind::W3);
  const Mesh& mesh = w3->mesh();
  std::array<Field, 3> v{Field(w3, "v1"), Field(w3, "v2"), Field(w3, "v3")};
  for (int c = 0; c < 3; ++c) {
    fill(v[c], -1.0e9);  // owned values from the global ids; the halo spoiled until the exchange
    builtins::inc_a_times_X(r_def(c + 1), v[c]);
    v[c].set_dirty();
  }
  const auto check = [&](const auto kernel, const StencilDofmap& st) {
    const Field out(w3, "out");
    psy::invoke(kernel, out, psy::stencil(v, 1));
    for (const Field& f : v) CHECK_FALSE(f.is_dirty(1));
    const auto map = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), st.dofmap);
    const auto size = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), st.local_size);
    std::array<std::vector<r_def>, 3> hv{host(v[0]), host(v[1]), host(v[2])};
    const auto got = host(out);
    int wrong = 0;
    for (int cell = 0; cell < mesh.last_edge_cell(); ++cell)
      for (int k = 0; k < nlayers; ++k) {
        r_def sum = 0.0;
        for (int s = 0; s < size(cell); ++s)
          for (int c = 0; c < 3; ++c) sum = sum + (c + 1) * (s + 1) * hv[c][map(cell, s, 0) + k];
        wrong += got[w3->dofmap_host(cell, 0) + k] != sum + 1.0e6 * size(cell);
      }
    CHECK(wrong == 0);
  };
  SECTION("CROSS") { check(vector_stencil_probe_kernel<psy::CROSS>{}, w3->stencil_cross(1)); }
  SECTION("REGION") { check(vector_stencil_probe_kernel<psy::REGION>{}, w3->stencil_region(1)); }
}

// ============================================================================
// Column-assembled (CMA) operators
// ============================================================================

TEST_CASE("invoke: GH_COLUMNWISE_OPERATOR kernels assemble, multiply and add column matrices") {
  const auto w3 = space(FsKind::W3);
  const Mesh& mesh = w3->mesh();
  const int nl = w3->nlayers();
  const SolverOperator op(w3, w3, "op");
  fill_operator(op);
  const ColumnwiseOperator a(w3, w3, "a");
  ops::columnwise_op_asm(op, a);
  const ColumnwiseOperator prod = a.product(a, "prod");
  {
    const auto m = prod.view().matrix;
    Kokkos::deep_copy(m, r_solver(0));
  }
  ops::columnwise_op_mul(a, a, prod);
  const ColumnwiseOperator sum = prod.sum(a, "sum");
  ops::columnwise_op_scaledadd(prod, a, sum, r_solver(2), r_solver(-1));
  // W3 at lowest order: one dof per cell, so each column matrix is diagonal, entry k the operator's (k, 0, 0).
  const auto lma = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), op.matrix());
  const auto ha = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), a.view().matrix);
  const auto hp = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), prod.view().matrix);
  const auto hs = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), sum.view().matrix);
  REQUIRE(a.view().bandwidth == 1);
  REQUIRE(a.view().nrow == nl);
  // Assembled out to the depth-1 halo, as PSyclone computes operators.
  for (int cell = 0; cell < mesh.last_halo_cell(1); ++cell)
    for (int k = 0; k < nl; ++k) {
      const r_solver d = lma(cell * nl + k, 0, 0);
      REQUIRE(ha(cell, k, 0) == d);
      REQUIRE(hp(cell, k, 0) == d * d);
      REQUIRE(hs(cell, k, 0) == r_solver(2) * (d * d) + r_solver(-1) * d);
    }
}

// ---------------------------------------------------------------------------
// GH_SCALAR_ARRAY (psy::scalar_array)
// ---------------------------------------------------------------------------

namespace {

// out(k) = in(k) * weights(k) for the first weights.size() layers, as the nudging kernels read their vertical weights.
struct scalar_array_kernel {
  static constexpr const char* name = "scalar_array";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3), field(GH_REAL, GH_READ, W3),
                                              psy::scalar_array(GH_REAL, GH_READ), psy::scalar(psy::GH_INTEGER, GH_READ));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column&, const psy::out<>& o, const psy::in<>& a,
                               const psy::ScalarArray<r_def>& w, const int skip) const {
    for (int k = skip; k < w.size(); ++k) o(0, k) = a(0, k) * w(k);
  }
};

}  // namespace

TEST_CASE("invoke: a GH_SCALAR_ARRAY reaches the kernel as its values and its extent") {
  const auto w3 = space(FsKind::W3);
  const Mesh& mesh = w3->mesh();
  const int nl = nlayers;
  const Field in(w3, "in"), out(w3, "out");
  fill(in, 3.0);
  std::vector<r_def> w(nl - 1);
  for (std::size_t k = 0; k < w.size(); ++k) w[k] = 0.25 * static_cast<r_def>(k + 1);
  psy::invoke(scalar_array_kernel{}, out, in, psy::scalar_array(w), 1);
  const auto got = host(out);
  const auto src = host(in);
  int differ = 0;
  for (int cell = 0; cell < mesh.last_edge_cell(); ++cell)
    for (int k = 0; k < nl; ++k) {
      const int i = w3->dofmap_host(cell, 0) + k;
      const r_def want = (k >= 1 && k < nl - 1) ? src[i] * w[static_cast<std::size_t>(k)] : 0.0;
      differ += got[i] != want;
    }
  CHECK(differ == 0);
  CHECK(out.is_dirty(1));  // the halo of what a cell kernel wrote is dirty
}
