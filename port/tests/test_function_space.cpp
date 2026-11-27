// Mesh, dofmap, basis-function and stencil properties on the C24 cubed sphere.
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <map>
#include <memory>

#include "infrastructure/function_space.hpp"
#include "infrastructure/global_mesh.hpp"
#include "infrastructure/mesh.hpp"
#include "infrastructure/reference_element.hpp"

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
    // The mesh holds Kokkos views, which must be released before Kokkos shuts down.
    Kokkos::push_finalize_hook([] { mesh.reset(); });
  }
  return mesh;
}

}  // namespace

TEST_CASE("The C24 mesh is read and extruded") {
  const auto mesh = c24_mesh();
  CHECK(mesh->ncells_2d() == 6 * 24 * 24);
  CHECK(mesh->nverts_2d() == 6 * 24 * 24 + 2);
  CHECK(mesh->nedges_2d() == 2 * 6 * 24 * 24);
  CHECK(mesh->last_edge_cell() == mesh->ncells_2d());
  CHECK(mesh->last_halo_cell(1) == mesh->ncells_2d());
  for (const r_def dz : mesh->dz()) CHECK(dz == Catch::Approx(100.0));

  // Every vertex of the bottom layer sits on the sphere of the base radius.
  std::vector<r_def> coords;
  mesh->get_column_coords(100, coords);
  for (int v = 0; v < 4; ++v) {
    const r_def* p = &coords[v * 3];
    CHECK(std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) == Catch::Approx(50000.0));
  }

  // Neighbour links are mutual: if b is next to a, a is next to b.
  for (int cell = 0; cell < mesh->ncells_2d(); ++cell)
    for (int face = 0; face < 4; ++face) {
      const int next = mesh->cell_next(face, cell);
      REQUIRE(next >= 0);
      bool mutual = false;
      for (int f = 0; f < 4; ++f) mutual = mutual || mesh->cell_next(f, next) == cell;
      REQUIRE(mutual);
    }
}

TEST_CASE("Colouring never puts cells that share a vertex in one colour") {
  const auto mesh = c24_mesh();
  int total = 0;
  for (int colour = 0; colour < mesh->ncolours(); ++colour) {
    const auto cells = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), mesh->cells_in_colour(colour));
    std::map<int, int> vertex_owner;
    for (std::size_t i = 0; i < cells.extent(0); ++i) {
      for (int v = 0; v < 4; ++v) REQUIRE(vertex_owner.emplace(mesh->vert_on_cell(v, cells(i)), cells(i)).second);
      ++total;
    }
  }
  CHECK(total == mesh->ncells_2d());
}

TEST_CASE("Dof counts follow the finite-element definitions") {
  const auto mesh = c24_mesh();
  const int ncells = mesh->ncells_2d(), nedges = mesh->nedges_2d();
  const FunctionSpace w2(mesh, 0, 0, FsKind::W2), w3(mesh, 0, 0, FsKind::W3), wtheta(mesh, 0, 0, FsKind::Wtheta),
      wchi(mesh, 1, 1, FsKind::Wchi);
  CHECK(w2.ndf() == 6);
  CHECK(w3.ndf() == 1);
  CHECK(wtheta.ndf() == 2);
  CHECK(wchi.ndf() == 8);
  CHECK(w2.undf() == nedges * nlayers + ncells * (nlayers + 1));
  CHECK(w3.undf() == ncells * nlayers);
  CHECK(wtheta.undf() == ncells * (nlayers + 1));
  CHECK(wchi.undf() == 8 * ncells * nlayers);
  for (const FunctionSpace* fs : {&w2, &w3, &wtheta, &wchi}) {
    CHECK(fs->last_dof_owned() == fs->undf());
    CHECK(fs->last_dof_annexed() == fs->undf());
    CHECK(fs->last_dof_halo(1) == fs->undf());
  }
}

TEST_CASE("W2 dofs on a shared face are shared by exactly the two cells") {
  const auto mesh = c24_mesh();
  const FunctionSpace w2(mesh, 0, 0, FsKind::W2);
  std::map<int, int> uses;
  for (int cell = 0; cell < mesh->ncells_2d(); ++cell) {
    for (int df = 0; df < 4; ++df) ++uses[w2.dofmap_host(cell, df)];
    // The top face shares its column with the bottom face, one level up.
    CHECK(w2.dofmap_host(cell, ref::T) == w2.dofmap_host(cell, ref::B) + 1);
    // The dof on each horizontal face is the neighbour's dof on the same face.
    for (int face = 0; face < 4; ++face) {
      const int next = mesh->cell_next(face, cell);
      bool found = false;
      for (int f = 0; f < 4; ++f) found = found || w2.dofmap_host(next, f) == w2.dofmap_host(cell, face);
      REQUIRE(found);
    }
  }
  for (const auto& [dof, count] : uses) REQUIRE(count == 2);
}

TEST_CASE("Dofmaps number columns in cell order") {
  const auto mesh = c24_mesh();
  const FunctionSpace w3(mesh, 0, 0, FsKind::W3), wtheta(mesh, 0, 0, FsKind::Wtheta);
  for (int cell = 0; cell < mesh->ncells_2d(); ++cell) {
    CHECK(w3.dofmap_host(cell, 0) == cell * nlayers);
    CHECK(wtheta.dofmap_host(cell, 0) == cell * (nlayers + 1));
    CHECK(wtheta.dofmap_host(cell, 1) == cell * (nlayers + 1) + 1);
  }
}

TEST_CASE("Nodal points and basis functions") {
  const auto mesh = c24_mesh();
  const FunctionSpace w2(mesh, 0, 0, FsKind::W2), wtheta(mesh, 0, 0, FsKind::Wtheta), wchi(mesh, 1, 1, FsKind::Wchi);

  // W2 nodes are the face centres, in W, S, E, N, B, T order.
  const std::array<r_def, 3> face_centres[6] = {{0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}, {1.0, 0.5, 0.5},
                                                {0.5, 1.0, 0.5}, {0.5, 0.5, 0.0}, {0.5, 0.5, 1.0}};
  for (int df = 0; df < 6; ++df) CHECK(w2.nodal_coords(df) == face_centres[df]);
  CHECK(wtheta.nodal_coords(0) == std::array<r_def, 3>{0.5, 0.5, 0.0});
  CHECK(wtheta.nodal_coords(1) == std::array<r_def, 3>{0.5, 0.5, 1.0});

  // Each basis function is 1 at its own node and 0 at the others.
  for (int i = 0; i < wchi.ndf(); ++i)
    for (int j = 0; j < wchi.ndf(); ++j)
      CHECK(wchi.evaluate_basis(i, wchi.nodal_coords(j))[0] == Catch::Approx(i == j ? 1.0 : 0.0).margin(1e-14));
  for (int i = 0; i < 6; ++i) {
    const auto v = w2.evaluate_basis(i, w2.nodal_coords(i));
    CHECK(std::fabs(v[0]) + std::fabs(v[1]) + std::fabs(v[2]) == Catch::Approx(1.0));
  }

  // Trilinear coordinate basis: values sum to one, derivatives to zero.
  const std::array<r_def, 3> xi = {0.3, 0.6, 0.9};
  r_def sum = 0.0, dsum[3] = {0.0, 0.0, 0.0};
  for (int df = 0; df < wchi.ndf(); ++df) {
    sum += wchi.evaluate_basis(df, xi)[0];
    const auto d = wchi.evaluate_diff_basis(df, xi);
    for (int a = 0; a < 3; ++a) dsum[a] += d[a];
  }
  CHECK(sum == Catch::Approx(1.0));
  for (const r_def d : dsum) CHECK(d == Catch::Approx(0.0).margin(1e-14));
}

TEST_CASE("Cross stencils list the cell then its W, S, E, N neighbours") {
  const auto mesh = c24_mesh();
  const FunctionSpace wtheta(mesh, 0, 0, FsKind::Wtheta);
  const StencilDofmap& st = wtheta.stencil_cross(1);
  REQUIRE(st.size == 5);
  const auto map = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), st.dofmap);
  const auto size = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), st.local_size);
  for (int cell = 0; cell < mesh->ncells_2d(); ++cell) {
    REQUIRE(size(cell) == 5);
    REQUIRE(map(cell, 0, 0) == wtheta.dofmap_host(cell, 0));
    for (int face = 0; face < 4; ++face)
      REQUIRE(map(cell, face + 1, 0) == wtheta.dofmap_host(mesh->cell_next(face, cell), 0));
  }
  CHECK_THROWS(wtheta.stencil_cross(2));
}
