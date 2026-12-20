// The parallel cubed-sphere partitioner. Partitions are computed for every
// rank in one process; no MPI is involved.
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <algorithm>
#include <numeric>
#include <set>
#include <vector>

#include "infrastructure/global_mesh.hpp"

using namespace lfric;

namespace {
const GlobalMesh& c24() {
  static const GlobalMesh mesh = GlobalMesh::read_ugrid(LFRIC_TEST_MESH, "C24");
  return mesh;
}
int num_owned(const Partition& p) {
  return std::accumulate(p.num_inner.begin(), p.num_inner.end(), 0) + p.num_edge;
}
}  // namespace

TEST_CASE("Global mesh connectivity") {
  const GlobalMesh& g = c24();
  int corners = 0;
  for (int v = 0; v < g.nverts; ++v) {
    const auto& cells = g.cell_on_vert[v];
    const int count = static_cast<int>(std::count_if(cells.begin(), cells.end(), [](int c) { return c >= 0; }));
    REQUIRE((count == 3 || count == 4));
    corners += count == 3;
    REQUIRE(g.vert_cell_owner[v] == *std::max_element(cells.begin(), cells.end()));
  }
  CHECK(corners == 8);  // the corners of the cube
  // Walking east then back west returns to the start, within a panel.
  CHECK(g.get_cell_id(g.get_cell_id(100, 5, 3), -5, 0) == g.get_cell_id(100, 0, 3));
}

TEST_CASE("Partitions cover the sphere exactly once") {
  const int total_ranks = GENERATE(2, 3, 6, 12, 24, 54);
  const GlobalMesh& g = c24();
  std::vector<int> owner(g.ncells, -1);
  for (int rank = 0; rank < total_ranks; ++rank) {
    const Partition p = Partition::cubedsphere(g, rank, total_ranks, 1, true);
    CHECK(num_owned(p) == g.ncells / total_ranks);
    for (int i = 0; i < num_owned(p); ++i) {
      REQUIRE(owner[p.global_cell_id[i]] == -1);
      owner[p.global_cell_id[i]] = rank;
    }
  }
  CHECK(std::count(owner.begin(), owner.end(), -1) == 0);
}

TEST_CASE("Partition sections are sorted and halos ring the owned cells") {
  const int total_ranks = GENERATE(2, 6, 24);
  const GlobalMesh& g = c24();
  const int rank = total_ranks - 1;
  const Partition p = Partition::cubedsphere(g, rank, total_ranks, 1, true);

  const int owned = num_owned(p), halo = p.num_halo[0], ghost = p.num_ghost;
  REQUIRE(static_cast<int>(p.global_cell_id.size()) == owned + halo + ghost);
  CHECK(halo > 0);
  CHECK(ghost > 0);
  const auto begin = p.global_cell_id.begin();
  const int inner = p.num_inner[0];
  CHECK(std::is_sorted(begin, begin + inner));
  CHECK(std::is_sorted(begin + inner, begin + owned));
  CHECK(std::is_sorted(begin + owned, begin + owned + halo));
  CHECK(std::is_sorted(begin + owned + halo, p.global_cell_id.end()));
  CHECK(std::set<int>(begin, p.global_cell_id.end()).size() == p.global_cell_id.size());

  auto touches = [&](int a, const std::set<int>& others) {
    for (int v = 0; v < 4; ++v)
      for (int c : g.cell_on_vert[g.vert_on_cell[a][v]])
        if (c >= 0 && others.count(c)) return true;
    return false;
  };
  const std::set<int> owned_set(begin, begin + owned), edge_set(begin + inner, begin + owned),
      halo_set(begin + owned, begin + owned + halo);
  // Halo cells touch an edge cell; ghost cells touch a halo cell but no owned cell;
  // inner cells touch no halo cell.
  for (int i = owned; i < owned + halo; ++i) REQUIRE(touches(p.global_cell_id[i], edge_set));
  for (int i = owned + halo; i < owned + halo + ghost; ++i) {
    REQUIRE(touches(p.global_cell_id[i], halo_set));
    REQUIRE_FALSE(touches(p.global_cell_id[i], owned_set));
  }
  for (int i = 0; i < inner; ++i) REQUIRE_FALSE(touches(p.global_cell_id[i], halo_set));
}

TEST_CASE("Unsupported rank counts are rejected") {
  CHECK_THROWS(Partition::cubedsphere(c24(), 0, 5, 1, true));
  CHECK_THROWS(Partition::cubedsphere(c24(), 0, 4, 1, true));
}
