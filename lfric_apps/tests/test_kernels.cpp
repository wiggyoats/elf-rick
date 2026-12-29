// Kernel tests on hand-built columns, in the spirit of LFRic's pFUnit kernel tests.
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <Kokkos_Core.hpp>

#include "applications/simple_diffusion/simple_diffusion.hpp"
#include "components/science/kernels.hpp"
#include "infrastructure/kernel.hpp"

using lfric::r_def;

TEST_CASE("matrix_invert_3x3 inverts a matrix") {
  const r_def A[3][3] = {{2.0, 1.0, 0.0}, {0.0, 3.0, 1.0}, {1.0, 0.0, 4.0}};
  r_def Ainv[3][3];
  lfric::kernels::matrix_invert_3x3(A, Ainv);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      r_def s = 0.0;
      for (int k = 0; k < 3; ++k) s += A[i][k] * Ainv[k][j];
      CHECK(s == Catch::Approx(i == j ? 1.0 : 0.0).margin(1e-14));
    }
}

// The column arrays of column_scratch.hpp, in the default form (fixed-length local arrays) and with
// LFRIC_DYNAMIC_COLUMN_SCRATCH (taken from the column's scratch): a function that holds two arrays and calls another with its own.
namespace {
r_def inner_sum(const lfric::psy::Column& col) {
  LFRIC_COLUMN_SCRATCH(col);
  LFRIC_COLUMN_ARRAY2(r_def, a, column_levels, 3);
  for (int k = 0; k < col.nlayers; ++k)
    for (int i = 0; i < 3; ++i) a[k][i] = 100.0 * k + i;
  r_def s = 0.0;
  for (int k = 0; k < col.nlayers; ++k) s += a[k][2] - a[k][0];
  return s;
}
}  // namespace
TEST_CASE("column arrays keep their values across a call that takes its own") {
  for (const int nlayers : {5, 85, 300}) {
    const lfric::psy::Column col{0, nlayers};
    LFRIC_COLUMN_SCRATCH(col);
    if (nlayers + 1 > column_levels) continue;  // longer than the fixed arrays of this build (128 layers on CUDA without column scratch)
    LFRIC_COLUMN_ARRAY(int, level, column_levels);
    LFRIC_COLUMN_ARRAY(r_def, x, column_levels);
    for (int k = 0; k <= nlayers; ++k) {
      level[k] = k;
      x[k] = 0.5 * k;
    }
    for (int call = 0; call < 3; ++call) CHECK(inner_sum(col) == 2.0 * nlayers);
    bool same = true;
    for (int k = 0; k <= nlayers; ++k) same = same && level[k] == k && x[k] == 0.5 * k;
    CHECK(same);
  }
  CHECK(lfric::column_array_bytes<float>(5) == 32);  // rounded up to 16 bytes
}

TEST_CASE("multiplicity_code counts the cells that touch each dof") {
  // Two cells, one layer, sharing dof 1.
  lfric::View<int**> map("map", 2, 2);
  lfric::View<r_def*> field("field", 3);
  auto map_h = Kokkos::create_mirror_view(map);
  map_h(0, 0) = 0; map_h(0, 1) = 1; map_h(1, 0) = 1; map_h(1, 1) = 2;
  Kokkos::deep_copy(map, map_h);
  const lfric::kernels::Dofmap cmap = map;
  for (int cell = 0; cell < 2; ++cell) lfric::kernels::multiplicity_code(cell, 1, field, 2, cmap);
  const auto f = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), field);
  CHECK(f(0) == 1.0);
  CHECK(f(1) == 2.0);
  CHECK(f(2) == 1.0);
}

TEST_CASE("tracer_tutorial_diff_kernel takes a second difference in x") {
  // Three columns in a row (west, centre, east) with 4 layers. Wtheta has
  // one column of nlayers+1 values per cell; W2 holds dx on the centre
  // cell's west and east faces.
  const int nlayers = 4, nlev = nlayers + 1;
  const r_def dx = 50.0, visc = 3.0;
  lfric::View<r_def*> theta("theta", 3 * nlev), inc("inc", 3 * nlev), visc_h("visc", 3 * nlev);
  lfric::View<r_def*> dx_w2("dx", 6 * nlayers);
  lfric::View<int**> map_wt("map_wt", 3, 2), map_w2("map_w2", 3, 6);
  lfric::View<int***> stencil("stencil", 3, 5, 2);

  auto theta_h = Kokkos::create_mirror_view(theta);
  auto wt_h = Kokkos::create_mirror_view(map_wt);
  auto w2_h = Kokkos::create_mirror_view(map_w2);
  auto st_h = Kokkos::create_mirror_view(stencil);
  const int centre = 1, west = 0, east = 2;
  for (int cell = 0; cell < 3; ++cell) {
    wt_h(cell, 0) = cell * nlev;
    wt_h(cell, 1) = cell * nlev + 1;
    for (int f = 0; f < 6; ++f) w2_h(cell, f) = f * nlayers;
    // theta = x^2 with x = cell index * dx, so d2theta/dx2 = 2 everywhere.
    for (int k = 0; k < nlev; ++k) theta_h(cell * nlev + k) = (cell * dx) * (cell * dx);
  }
  const int order[5] = {centre, west, centre /*S, unused*/, east, centre /*N, unused*/};
  for (int i = 0; i < 5; ++i)
    for (int df = 0; df < 2; ++df) st_h(centre, i, df) = wt_h(order[i], df);
  Kokkos::deep_copy(theta, theta_h);
  Kokkos::deep_copy(map_wt, wt_h);
  Kokkos::deep_copy(map_w2, w2_h);
  Kokkos::deep_copy(stencil, st_h);
  Kokkos::deep_copy(visc_h, visc);
  Kokkos::deep_copy(dx_w2, dx);
  Kokkos::deep_copy(inc, -99.0);

  const lfric::View<const int***> cstencil = stencil;
  const lfric::kernels::Dofmap cwt = map_wt, cw2 = map_w2;
  namespace psy = lfric::psy;
  const simple_diffusion::tracer_tutorial_diff_kernel kernel;
  const auto run = [&](const int stencil_size) {
    kernel(psy::Column{centre, nlayers}, psy::out<>{inc, cwt, centre},
           psy::in_stencil<>{theta, cstencil, centre, stencil_size}, psy::in<>{visc_h, cwt, centre},
           psy::in<>{dx_w2, cw2, centre});
  };
  run(5);

  const auto inc_h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), inc);
  CHECK(inc_h(centre * nlev) == 0.0);            // bottom boundary
  CHECK(inc_h(centre * nlev + nlayers) == 0.0);  // top boundary
  for (int k = 1; k < nlayers; ++k) CHECK(inc_h(centre * nlev + k) == Catch::Approx(visc * 2.0));
  CHECK(inc_h(west * nlev + 1) == -99.0);        // other columns untouched

  // With an incomplete stencil the kernel zeroes the column.
  run(3);
  const auto inc2 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), inc);
  for (int k = 0; k <= nlayers; ++k) CHECK(inc2(centre * nlev + k) == 0.0);
}
