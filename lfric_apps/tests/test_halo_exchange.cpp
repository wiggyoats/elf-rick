// Distributed meshes, dof ownership and halo exchange. Run under mpirun with
// 1, 2 and 6 processes.
#include <catch2/catch_test_macros.hpp>

#include <cstdint>
#include <string>

#include "components/driver/coordinates.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/function_space.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/parallel.hpp"
#include "components/science/builtins.hpp"

using namespace lfric;

namespace {

constexpr int nlayers = 10;

const Meshes& meshes() {
  static Meshes m;
  if (!m.prime) {
    Config config{};
    std::string mesh_file = LFRIC_TEST_MESH;
    config.base_mesh.file_prefix = mesh_file.substr(0, mesh_file.size() - 3);  // drop ".nc"
    config.base_mesh.prime_mesh_name = "C24";
    config.base_mesh.geometry = Geometry::Spherical;
    config.base_mesh.topology = Topology::Periodic;
    config.extrusion.domain_height = 1000.0;
    config.extrusion.number_of_layers = nlayers;
    config.planet.scaled_radius = 50000.0;
    config.partitioning.generate_inner_halos = true;
    Logger::instance().set_level(LogLevel::Warning);
    m = init_mesh(config, 1);
    Kokkos::push_finalize_hook([] { m = Meshes{}; });
  }
  return m;
}

// A value that identifies a dof on every process.
r_def value_of(std::int64_t global_id) { return static_cast<r_def>(global_id) + 0.5; }

void check_space(const std::shared_ptr<const FunctionSpace>& fs, const long expected_global_dofs) {
  // Every dof has exactly one owner.
  long owned = fs->last_dof_owned(), total = 0;
  MPI_Allreduce(&owned, &total, 1, MPI_LONG, MPI_SUM, parallel::comm());
  CHECK(total == expected_global_dofs);
  CHECK(fs->last_dof_owned() <= fs->last_dof_annexed());
  CHECK(fs->last_dof_annexed() <= fs->last_dof_halo(1));
  CHECK(fs->undf() == fs->last_dof_halo(1));

  // Owned dofs carry their global id; halo dofs start wrong.
  const Field field(fs);
  auto host = Kokkos::create_mirror_view(field.data());
  const auto& gid = fs->global_dof_id();
  for (int df = 0; df < fs->undf(); ++df) {
    REQUIRE(gid[df] >= 0);
    host(df) = df < fs->last_dof_owned() ? value_of(gid[df]) : -1.0;
  }
  Kokkos::deep_copy(field.data(), host);

  CHECK(field.is_dirty(1));
  field.halo_exchange(1);
  CHECK_FALSE(field.is_dirty(1));

  Kokkos::deep_copy(host, field.data());
  int wrong = 0;
  for (int df = 0; df < fs->undf(); ++df) wrong += host(df) != value_of(gid[df]);
  CHECK(wrong == 0);

  field.set_dirty();
  CHECK(field.is_dirty(1));
}

}  // namespace

TEST_CASE("Each process holds its share of the mesh") {
  const Mesh& mesh = *meshes().prime;
  long owned = mesh.last_edge_cell(), total = 0;
  MPI_Allreduce(&owned, &total, 1, MPI_LONG, MPI_SUM, parallel::comm());
  CHECK(total == 6 * 24 * 24);
  for (int cell = 0; cell < mesh.ncells_2d_with_ghost(); ++cell)
    REQUIRE(mesh.is_cell_owned(cell) == (cell < mesh.last_edge_cell()));
  if (parallel::size() > 1) {
    CHECK(mesh.last_halo_cell(1) > mesh.last_edge_cell());
    CHECK(mesh.num_cells_ghost() > 0);
  } else {
    CHECK(mesh.last_halo_cell(1) == mesh.last_edge_cell());
  }
}

TEST_CASE("Halo exchange fills every halo dof with its owner's value") {
  const long ncells = 6 * 24 * 24, nedges = 2 * ncells;
  FunctionSpaceCollection spaces;
  SECTION("W3") { check_space(spaces.get_fs(meshes().prime, 0, 0, FsKind::W3), ncells * nlayers); }
  SECTION("Wtheta") { check_space(spaces.get_fs(meshes().prime, 0, 0, FsKind::Wtheta), ncells * (nlayers + 1)); }
  SECTION("W2") { check_space(spaces.get_fs(meshes().prime, 0, 0, FsKind::W2), nedges * nlayers + ncells * (nlayers + 1)); }
  SECTION("Wchi") { check_space(spaces.get_fs(meshes().prime, 1, 1, FsKind::Wchi), 8 * ncells * nlayers); }
  SECTION("W3 on the 2D mesh") { check_space(spaces.get_fs(meshes().twod, 0, 0, FsKind::W3), ncells); }
}

TEST_CASE("Global reductions combine the processes' owned dofs") {
  FunctionSpaceCollection spaces;
  const auto fs = spaces.get_fs(meshes().prime, 0, 0, FsKind::Wtheta);
  const Field field(fs);
  builtins::setval_c(field, 2.0);
  CHECK_FALSE(field.is_dirty(1));  // setval_c writes the halo too
  const r_def expected = 4.0 * 6 * 24 * 24 * (nlayers + 1);
  CHECK(builtins::X_innerproduct_X(field, true) == expected);
  CHECK(builtins::X_innerproduct_X(field, false) == expected);
  r_def lo, hi;
  builtins::field_min_max(field, lo, hi);
  CHECK(lo == 2.0);
  CHECK(hi == 2.0);
}
