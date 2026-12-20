#include <type_traits>
// The pieces added for gravity_wave: the W2V and W2H spaces, column-assembled
// operators and their tridiagonal solve, mixed-precision built-ins, the
// gfortran MATMUL summation rule and list-valued namelist entries.
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <fstream>
#include <memory>
#include <vector>

#include "infrastructure/columnwise_operator.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/function_space.hpp"
#include "infrastructure/global_mesh.hpp"
#include "infrastructure/mesh.hpp"
#include "infrastructure/namelist.hpp"
#include "components/science/builtins.hpp"
#include "components/science/columnwise.hpp"
#include "components/science/coordinates.hpp"
#include "components/science/solver.hpp"

using namespace lfric;

namespace {

constexpr int nlayers = 10;

std::shared_ptr<const Mesh> c24_mesh() {
  static std::shared_ptr<const Mesh> mesh;
  if (!mesh) {
    const GlobalMesh global = GlobalMesh::read_ugrid(LFRIC_TEST_MESH, "C24");
    const Partition partition = Partition::cubedsphere_serial(global, 1);
    const auto local = std::make_shared<const LocalMesh>(global, partition, std::vector<int>(global.ncells, 0));
    mesh = std::make_shared<const Mesh>(local, UniformExtrusion{50000.0, 1000.0, nlayers, ExtrusionId::Prime}, "C24");
    Kokkos::push_finalize_hook([] { mesh.reset(); });
  }
  return mesh;
}

std::shared_ptr<const FunctionSpace> space(const FsKind kind) {
  return std::make_shared<const FunctionSpace>(c24_mesh(), 0, 0, kind);
}

}  // namespace

TEST_CASE("W2V and W2H are the vertical and horizontal parts of W2") {
  const auto mesh = c24_mesh();
  const auto w2 = space(FsKind::W2), w2v = space(FsKind::W2V), w2h = space(FsKind::W2H);
  CHECK(w2v->ndf() == 2);
  CHECK(w2h->ndf() == 4);
  CHECK(w2v->undf() == mesh->ncells_2d() * (nlayers + 1));
  CHECK(w2h->undf() == mesh->nedges_2d() * nlayers);
  CHECK(w2v->undf() + w2h->undf() == w2->undf());

  // W2V has one dof on each of a cell's bottom and top faces and none inside,
  // so its columns share no dofs: what a columnwise operator needs.
  CHECK(w2v->ndof_face_v() == 1);
  CHECK(w2v->ndof_interior() == 0);
  CHECK(w2h->ndof_face_v() == 0);

  // W2V's basis functions point up; W2H's are horizontal.
  const std::vector<std::array<r_def, 3>> centre = {{0.5, 0.5, 0.5}};
  const auto bv = w2v->basis_at(centre, false), bh = w2h->basis_at(centre, false);
  for (int df = 0; df < 2; ++df) {
    CHECK(bv(0, df, 0) == 0.0);
    CHECK(bv(1, df, 0) == 0.0);
    CHECK(std::fabs(bv(2, df, 0)) == Catch::Approx(0.5));
  }
  for (int df = 0; df < 4; ++df) CHECK(bh(2, df, 0) == 0.0);
}

TEST_CASE("Columnwise operators have the band their spaces imply") {
  const auto w3 = space(FsKind::W3), w2v = space(FsKind::W2V);
  const ColumnwiseOperator mass(w3, w3), div(w3, w2v), grad(w2v, w3);

  // W3 to W3 couples a cell only to itself.
  CHECK(mass.view().bandwidth == 1);
  CHECK(mass.view().nrow == nlayers);
  CHECK(mass.view().ncol == nlayers);
  // The vertical divergence of a cell uses its bottom and top faces.
  CHECK(div.view().bandwidth == 2);
  CHECK(div.view().nrow == nlayers);
  CHECK(div.view().ncol == nlayers + 1);
  CHECK(grad.view().nrow == nlayers + 1);

  // div grad couples a cell to the cells below and above: tridiagonal.
  const ColumnwiseOperator laplacian = div.product(grad);
  CHECK(laplacian.view().bandwidth == 3);
  CHECK(laplacian.view().nrow == nlayers);
  CHECK(laplacian.view().ncol == nlayers);
  for (int i = 1; i <= nlayers; ++i) {
    CHECK(laplacian.view().j_minus(i) == i - 1);
    CHECK(laplacian.view().j_plus(i) == i + 1);
  }
  // A sum takes the wider band of the two.
  CHECK(mass.sum(laplacian).view().bandwidth == 3);
  CHECK_THROWS(mass.product(grad));  // spaces do not chain
}

TEST_CASE("The tridiagonal column solve inverts its operator") {
  const auto w3 = space(FsKind::W3);
  const ColumnwiseOperator a(w3, w3, 1, 1, 1, 1);  // bands: below, diagonal, above
  REQUIRE(a.view().bandwidth == 3);
  const auto m = a.view().matrix;
  const int ncell = static_cast<int>(m.extent(0));
  Kokkos::parallel_for(
      "fill", Kokkos::RangePolicy<>(0, ncell), KOKKOS_LAMBDA(const int cell) {
        for (int i = 0; i < nlayers; ++i) {
          m(cell, i, 0) = i > 0 ? r_solver(-1.0 - 0.01 * (cell % 7)) : r_solver(0);
          m(cell, i, 1) = r_solver(4.0 + 0.1 * i);
          m(cell, i, 2) = i < nlayers - 1 ? r_solver(-1.5) : r_solver(0);
        }
      });
  Kokkos::fence();

  const SolverField x(w3), y(w3);
  const auto xd = x.data(), yd = y.data();
  Kokkos::parallel_for(
      "rhs", Kokkos::RangePolicy<>(0, w3->undf()), KOKKOS_LAMBDA(const int df) { xd(df) = r_solver(1 + df % 13); });
  Kokkos::fence();
  ops::ColumnwiseSolveWork work;
  ops::columnwise_op_appinv(y, x, a, work);

  // Multiply back: A y should return x.
  const auto map = w3->dofmap();
  r_solver worst = 0;
  Kokkos::parallel_reduce(
      "check", Kokkos::RangePolicy<>(0, ncell),
      KOKKOS_LAMBDA(const int cell, r_solver& err) {
        for (int i = 0; i < nlayers; ++i) {
          const int dof = map(cell, 0) + i;
          r_solver ay = m(cell, i, 1) * yd(dof);
          if (i > 0) ay += m(cell, i, 0) * yd(dof - 1);
          if (i < nlayers - 1) ay += m(cell, i, 2) * yd(dof + 1);
          const r_solver e = Kokkos::fabs(ay - xd(dof));
          if (e > err) err = e;
        }
      },
      Kokkos::Max<r_solver>(worst));
  CHECK(worst < 1.0e-4f);
}

TEST_CASE("Solver-precision dot products add 32-bit products in 64 bits") {
  if (!std::is_same_v<r_solver, float>) return;  // a 64-bit solver build (LFRIC_R_SOLVER_PRECISION_64)
  const auto w3 = space(FsKind::W3);
  const SolverField x(w3), y(w3);
  builtins::setval_c(x, 0.1);
  builtins::setval_c(y, 3.0);
  // Each product is 0.1f * 3.0f rounded to 32 bits; the sum of n of them is
  // then exact in 64 bits for this n.
  const float product = 0.1f * 3.0f;
  const r_def expected = static_cast<r_def>(product) * w3->undf();
  CHECK(builtins::X_innerproduct_Y(x, y, true) == expected);

  builtins::setval_X(y, x);
  CHECK(builtins::X_innerproduct_X(y, true) == static_cast<r_def>(0.1f * 0.1f) * w3->undf());
}

TEST_CASE("MATMUL of a transposed matrix follows the measured gfortran rule") {
  // Six terms where the order of addition decides the answer.
  const double big = 1.0e16;
  const double a[6] = {big, 1.0, -big, 1.0, 1.0, 1.0};
  const auto ones = [](int) { return 1.0; };
  // Double precision: even and odd terms are summed separately.
  //   (big - big) + 1 = 1, and 1 + 1 + 1 = 3: total 4.
  CHECK(coords::matmul_transposed_dot<double>(6, [&](int i) { return a[i]; }, ones) == 4.0);
  // Two terms are summed in order, with fused multiply-adds.
  CHECK(coords::matmul_transposed_dot<double>(2, [&](int i) { return a[i]; }, ones) == big);

  // Single precision: six terms are summed in order, so the first 1 is lost
  // against 1e8 before it cancels.
  const float bigf = 1.0e8f;
  const float af[6] = {bigf, 1.0f, -bigf, 1.0f, 1.0f, 1.0f};
  const auto onesf = [](int) { return 1.0f; };
  CHECK(coords::matmul_transposed_dot<float>(6, [&](int i) { return af[i]; }, onesf) == 3.0f);
}

TEST_CASE("Namelist values can be lists") {
  const char* path = "test_list.nml";
  {
    std::ofstream out(path);
    out << "&multigrid\n multigrid_chain_nitems = 4\n chain_mesh_tags = 'C16','C8','C4', 'C2'\n"
           " smooth_relaxation = 0.8\n/\n"
           "&mesh\n names='a',\n      'b'\n count=2,\n/\n";
  }
  const NamelistFile nml(path);
  const auto tags = nml.get_string_list("multigrid", "chain_mesh_tags");
  REQUIRE(tags.size() == 4);
  CHECK(tags[0] == "C16");
  CHECK(tags[3] == "C2");
  CHECK(nml.get_int("multigrid", "multigrid_chain_nitems") == 4);
  CHECK(nml.get_real("multigrid", "smooth_relaxation") == 0.8);
  // A list continued on the next line.
  const auto names = nml.get_string_list("mesh", "names");
  REQUIRE(names.size() == 2);
  CHECK(names[1] == "b");
  CHECK(nml.get_int("mesh", "count") == 2);
}

#include "support/gfortran_matmul.hpp"

TEST_CASE("Matrix products follow the measured gfortran rule for the two shapes transport uses") {
  // Element (4, 4) of a (6 x 9)(9 x 6) product lies in the leftover row and
  // column: products are added in pairs (0,2), (1,3), ... so +big and -big
  // two apart cancel before the small terms are lost.
  const double big = 1.0e16;
  gfortran::Matrix a(6, std::vector<double>(9, 0.0)), b(9, std::vector<double>(6, 0.0));
  for (int l = 0; l < 9; ++l) {
    a[4][l] = 1.0;
    b[l][4] = 1.0;
  }
  a[4][0] = big;
  a[4][2] = -big;
  CHECK(gfortran::matmul(a, b)[4][4] == 7.0);
  // The same row against a column inside the block of four: four lanes, so
  // the 1.0 terms at 4 and 6 are lost against +big and -big in their lanes.
  for (int l = 0; l < 9; ++l) b[l][0] = 1.0;
  CHECK(gfortran::matmul(a, b)[4][0] == 5.0);
  // Shapes that were not measured are refused.
  CHECK_THROWS(gfortran::matmul(gfortran::Matrix(3, std::vector<double>(3)), gfortran::Matrix(3, std::vector<double>(3))));
}

namespace {

// y = (2 x1, 4 x2): two fields with different scalings.
struct TwoScalings : LinearOperatorT<r_solver> {
  void apply(const SolverFieldVector& x, const SolverFieldVector& y) override {
    builtins::a_times_X(y[0], 2.0, x[0]);
    builtins::a_times_X(y[1], 4.0, x[1]);
  }
};
struct Identity : PreconditionerT<r_solver> {
  void apply(const SolverFieldVector& x, const SolverFieldVector& y) override { y.copy(x); }
};

}  // namespace

TEST_CASE("Block GCR solves a two-field system and judges each field on its own") {
  const auto w3 = space(FsKind::W3);
  const SolverFieldVector x({SolverField(w3), SolverField(w3)}), b({SolverField(w3), SolverField(w3)});
  builtins::setval_c(b[0], 6.0);
  builtins::setval_c(b[1], 1.0e-3);  // much smaller than the first field
  TwoScalings op;
  Identity prec;
  BlockGCRT<r_solver> solver(op, prec, 4, 1.0e-5, 1.0e-12, 10, true, true);
  solver.apply(x, b);
  r_solver lo, hi;
  builtins::field_min_max(x[0], lo, hi);
  CHECK(lo == Catch::Approx(3.0).epsilon(1.0e-5));
  CHECK(hi == Catch::Approx(3.0).epsilon(1.0e-5));
  // A solver judging the whole vector's norm would stop before the small
  // field was solved; block GCR does not.
  builtins::field_min_max(x[1], lo, hi);
  CHECK(lo == Catch::Approx(2.5e-4).epsilon(1.0e-4));
  CHECK(hi == Catch::Approx(2.5e-4).epsilon(1.0e-4));
}
