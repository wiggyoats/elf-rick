#include "infrastructure/mesh.hpp"

#include <cmath>
#include <set>

namespace lfric {
namespace {

int mesh_id_counter = 0;

// Port of coord_transform_mod::llr2xyz
void llr2xyz(r_def longitude, r_def latitude, r_def radius, r_def& x, r_def& y, r_def& z) {
  const r_def sin_long = std::sin(longitude);
  const r_def cos_long = std::cos(longitude);
  const r_def sin_latitude = std::sin(latitude);
  const r_def cos_latitude = std::cos(latitude);
  x = radius * cos_long * cos_latitude;
  y = radius * sin_long * cos_latitude;
  z = radius * sin_latitude;
}

}  // namespace

std::vector<r_def>& specified_eta_values() {
  static std::vector<r_def> v;
  return v;
}

Mesh::Mesh(std::shared_ptr<const LocalMesh> local_mesh, const UniformExtrusion& extrusion, std::string name,
           const int local_rank, const int total_ranks)
    : id_(++mesh_id_counter),
      local_rank_(local_rank),
      name_(std::move(name)),
      local_mesh_(std::move(local_mesh)),
      extrusion_id_(extrusion.id),
      nlayers_(extrusion.number_of_layers),
      ncells_2d_(local_mesh_->ncells),
      ncells_2d_with_ghost_(local_mesh_->ncells + local_mesh_->num_ghost),
      nverts_2d_(local_mesh_->nverts),
      nedges_2d_(local_mesh_->nedges),
      domain_base_height_(extrusion.atmosphere_bottom),
      domain_depth_(extrusion.atmosphere_top) {
  // uniform_extrude (or dcmip_extrude) and set_dz
  eta_.resize(nlayers_ + 1);
  // dcmip_func: eta = (sqrt(15 eta_uni^2 + 1) - 1) / (sqrt(16) - 1)
  // um_L70_50t_20s_80km_extrude: the UM's 70-level set (50 in the troposphere,
  // 20 in the stratosphere, top at 80 km).
  static const r_def um_l70_50t_20s_80km[71] = {
      0.0000000, 0.0002500, 0.0006667, 0.0012500, 0.0020000, 0.0029167, 0.0040000, 0.0052500, 0.0066667,
      0.0082500, 0.0100000, 0.0119167, 0.0140000, 0.0162500, 0.0186667, 0.0212500, 0.0240000, 0.0269167,
      0.0300000, 0.0332500, 0.0366667, 0.0402500, 0.0440000, 0.0479167, 0.0520000, 0.0562500, 0.0606667,
      0.0652500, 0.0700000, 0.0749167, 0.0800000, 0.0852500, 0.0906668, 0.0962505, 0.1020017, 0.1079213,
      0.1140113, 0.1202745, 0.1267154, 0.1333406, 0.1401592, 0.1471838, 0.1544313, 0.1619238, 0.1696895,
      0.1777643, 0.1861929, 0.1950307, 0.2043451, 0.2142178, 0.2247466, 0.2360480, 0.2482597, 0.2615432,
      0.2760868, 0.2921094, 0.3098631, 0.3296378, 0.3517651, 0.3766222, 0.4046373, 0.4362943, 0.4721379,
      0.5127798, 0.5589045, 0.6112759, 0.6707432, 0.7382500, 0.8148403, 0.9016668, 1.0000000};
  // um_L85_50t_35s_85km_extrude: the UM's 85-level set (50 in the troposphere,
  // 35 in the stratosphere, top at 85 km).
  static const r_def um_l85_50t_35s_85km[86] = {
      0.0000000E+00, 0.2352941E-03, 0.6274510E-03, 0.1176471E-02, 0.1882353E-02, 0.2745098E-02,
      0.3764706E-02, 0.4941176E-02, 0.6274510E-02, 0.7764705E-02, 0.9411764E-02, 0.1121569E-01,
      0.1317647E-01, 0.1529412E-01, 0.1756863E-01, 0.2000000E-01, 0.2258823E-01, 0.2533333E-01,
      0.2823529E-01, 0.3129411E-01, 0.3450980E-01, 0.3788235E-01, 0.4141176E-01, 0.4509804E-01,
      0.4894118E-01, 0.5294117E-01, 0.5709804E-01, 0.6141176E-01, 0.6588235E-01, 0.7050980E-01,
      0.7529411E-01, 0.8023529E-01, 0.8533333E-01, 0.9058823E-01, 0.9600001E-01, 0.1015687E+00,
      0.1072942E+00, 0.1131767E+00, 0.1192161E+00, 0.1254127E+00, 0.1317666E+00, 0.1382781E+00,
      0.1449476E+00, 0.1517757E+00, 0.1587633E+00, 0.1659115E+00, 0.1732221E+00, 0.1806969E+00,
      0.1883390E+00, 0.1961518E+00, 0.2041400E+00, 0.2123093E+00, 0.2206671E+00, 0.2292222E+00,
      0.2379856E+00, 0.2469709E+00, 0.2561942E+00, 0.2656752E+00, 0.2754372E+00, 0.2855080E+00,
      0.2959203E+00, 0.3067128E+00, 0.3179307E+00, 0.3296266E+00, 0.3418615E+00, 0.3547061E+00,
      0.3682416E+00, 0.3825613E+00, 0.3977717E+00, 0.4139944E+00, 0.4313675E+00, 0.4500474E+00,
      0.4702109E+00, 0.4920571E+00, 0.5158098E+00, 0.5417201E+00, 0.5700686E+00, 0.6011688E+00,
      0.6353697E+00, 0.6730590E+00, 0.7146671E+00, 0.7606701E+00, 0.8115944E+00, 0.8680208E+00,
      0.9305884E+00, 0.1000000E+01};
  // um_L70_61t_9s_40km_extrude: the UM's 70-level set (61 in the troposphere, 9 in the stratosphere, top at 40 km).
  static const r_def um_l70_61t_9s_40km[71] = {
      0.0000000E+00, 0.1250000E-03, 0.5416666E-03, 0.1125000E-02, 0.1875000E-02, 0.2791667E-02,
      0.3875000E-02, 0.5125000E-02, 0.6541667E-02, 0.8125000E-02, 0.9875000E-02, 0.1179167E-01,
      0.1387500E-01, 0.1612500E-01, 0.1854167E-01, 0.2112500E-01, 0.2387500E-01, 0.2679167E-01,
      0.2987500E-01, 0.3312500E-01, 0.3654167E-01, 0.4012500E-01, 0.4387500E-01, 0.4779167E-01,
      0.5187500E-01, 0.5612501E-01, 0.6054167E-01, 0.6512500E-01, 0.6987500E-01, 0.7479167E-01,
      0.7987500E-01, 0.8512500E-01, 0.9054167E-01, 0.9612500E-01, 0.1018750E+00, 0.1077917E+00,
      0.1138750E+00, 0.1201250E+00, 0.1265417E+00, 0.1331250E+00, 0.1398750E+00, 0.1467917E+00,
      0.1538752E+00, 0.1611287E+00, 0.1685623E+00, 0.1761954E+00, 0.1840590E+00, 0.1921980E+00,
      0.2006732E+00, 0.2095645E+00, 0.2189729E+00, 0.2290236E+00, 0.2398690E+00, 0.2516917E+00,
      0.2647077E+00, 0.2791699E+00, 0.2953717E+00, 0.3136506E+00, 0.3343919E+00, 0.3580330E+00,
      0.3850676E+00, 0.4160496E+00, 0.4515977E+00, 0.4924007E+00, 0.5392213E+00, 0.5929016E+00,
      0.6543679E+00, 0.7246365E+00, 0.8048183E+00, 0.8961251E+00, 0.1000000E+01};
  const auto base_eta = [&](const int k, const int n) {
    if (extrusion.eta_profile == EtaProfile::UmL85_50t_35s_85km) {
      if (n != 85) throw std::runtime_error("Extrusion L85_50t_35s_85km reqires 85 levels");
      return um_l85_50t_35s_85km[k];
    }
    if (extrusion.eta_profile == EtaProfile::UmL70_61t_9s_40km) {
      if (n != 70) throw std::runtime_error("Extrusion L70_61t_9s_40km reqires 70 levels");
      return um_l70_61t_9s_40km[k];
    }
    if (extrusion.eta_profile == EtaProfile::UmL70_50t_20s_80km) {
      if (n != 70) throw std::runtime_error("Extrusion L70_50t_20s_80km reqires 70 levels");
      return um_l70_50t_20s_80km[k];
    }
    if (extrusion.eta_profile == EtaProfile::Specified) {
      const auto& v = specified_eta_values();
      if (static_cast<int>(v.size()) < n - 1) throw std::runtime_error("extrusion: fewer eta_values than number_of_layers - 1");
      if (k == 0) return static_cast<r_def>(0.0);
      if (k == n) return static_cast<r_def>(1.0);
      return v[k - 1];
    }
    const r_def eta_uni = static_cast<r_def>(k) / static_cast<r_def>(n);
    if (extrusion.eta_profile != EtaProfile::Dcmip) return eta_uni;
    constexpr r_def phi_flatten = 15.0;
    return (std::sqrt(phi_flatten * (eta_uni * eta_uni) + 1.0) - 1.0) / (std::sqrt(phi_flatten + 1.0) - 1.0);
  };
  if (extrusion_id_ == ExtrusionId::Shifted) {
    // shifted_extrude, from the levels of the extrusion it shifts
    const int nbase = nlayers_ - 1;
    std::vector<r_def> eta_old(nbase + 1);
    for (int k = 0; k <= nbase; ++k) eta_old[k] = base_eta(k, nbase);
    eta_[0] = 0.0;
    for (int k = 1; k <= nlayers_ - 1; ++k) eta_[k] = 0.5 * (eta_old[k] + eta_old[k - 1]);
    eta_[nlayers_] = 1.0;
  } else {
    for (int k = 0; k <= nlayers_; ++k) eta_[k] = base_eta(k, nlayers_);
  }
  dz_.resize(nlayers_);
  const r_def depth = domain_depth_ - 0.0;
  for (int k = 0; k < nlayers_; ++k) dz_[k] = (eta_[k + 1] - eta_[k]) * depth;

  cell_next_ = local_mesh_->cell_next;
  extrude();
  build_connectivity();
  build_ownership(total_ranks);
  build_colouring();
}

// Which rank owns each vertex and edge of each cell (from mesh_constructor).
// Entities whose owning cell is not held locally get a rank no process has.
void Mesh::build_ownership(const int total_ranks) {
  const int n = ncells_2d_with_ghost_;
  const int nobody = total_ranks + 1;
  vertex_ownership_.resize(n);
  edge_ownership_.resize(n);
  vert_cell_owner_.resize(n);
  edge_cell_owner_.resize(n);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < 4; ++j) {
      const int vert_cell = local_mesh_->vert_cell_owner[local_mesh_->vert_on_cell[i][j]];
      vert_cell_owner_[i][j] = vert_cell;
      vertex_ownership_[i][j] = vert_cell >= 0 ? local_mesh_->cell_owner[vert_cell] : nobody;
      const int edge_cell = local_mesh_->edge_cell_owner[local_mesh_->edge_on_cell[i][j]];
      edge_cell_owner_[i][j] = edge_cell;
      edge_ownership_[i][j] = edge_cell >= 0 ? local_mesh_->cell_owner[edge_cell] : nobody;
    }
}

// Port of mesh_extruder: vertex connectivity and coordinates for every level.
void Mesh::extrude() {
  vert_on_cell_.resize(ncells_2d_with_ghost_);
  for (int i = 0; i < ncells_2d_with_ghost_; ++i)
    for (int v = 0; v < 4; ++v) {
      vert_on_cell_[i][v] = local_mesh_->vert_on_cell[i][v];
      vert_on_cell_[i][v + 4] = local_mesh_->vert_on_cell[i][v] + nverts_2d_;
    }

  const bool ll = local_mesh_->ll_coords;
  vertex_coords_.resize(static_cast<std::size_t>(nverts_2d_) * (nlayers_ + 1));
  for (int j = 0; j < nverts_2d_; ++j) {
    const r_def c1 = local_mesh_->vert_coords[j][0];
    const r_def c2 = local_mesh_->vert_coords[j][1];
    r_def base = domain_base_height_;
    if (ll && base < 1.0e-10) base = 1.0;
    vertex_coords_[j] = {c1, c2, base};
    r_def height = 0.0;  // sum(dz(1:k))
    for (int k = 1; k <= nlayers_; ++k) {
      height += dz_[k - 1];
      vertex_coords_[j + static_cast<std::size_t>(k) * nverts_2d_] = {c1, c2, base + height};
    }
  }
  if (ll) {
    for (auto& v : vertex_coords_) {
      const r_def lon = v[0], lat = v[1], r = v[2];
      llr2xyz(lon, lat, r, v[0], v[1], v[2]);
    }
  }
}

// Port of mesh_connectivity: number the faces and edges of the bottom layer
// so that entities shared between cells have the same id.
void Mesh::build_connectivity() {
  const int n = ncells_2d_with_ghost_;
  std::array<int, 6> no_faces;
  no_faces.fill(-1);
  std::array<int, 12> no_edges;
  no_edges.fill(-1);
  face_on_cell_.assign(n, no_faces);
  edge_on_cell_.assign(n, no_edges);

  int face_id = 0;
  for (int cell = 0; cell < n; ++cell) {
    for (int face = 0; face < ref::n_faces_h; ++face) {
      if (face_on_cell_[cell][face] != -1) continue;
      face_on_cell_[cell][face] = face_id;
      const int nbr = cell_next_[cell][face];
      if (nbr >= 0)
        for (int face_nbr = 0; face_nbr < ref::n_faces_h; ++face_nbr)
          if (cell_next_[nbr][face_nbr] == cell) face_on_cell_[nbr][face_nbr] = face_id;
      ++face_id;
    }
    for (int face = ref::n_faces_h; face < ref::n_faces; ++face) face_on_cell_[cell][face] = face_id++;
  }

  int edge_id = 0;
  const int nedges_h = ref::n_edges_2d, nverts_h = ref::n_verts_2d;
  for (int cell = 0; cell < n; ++cell) {
    // Horizontal edges on the bottom and top faces
    for (int edge = 0; edge < nedges_h; ++edge) {
      if (edge_on_cell_[cell][edge] != -1) continue;
      edge_on_cell_[cell][edge] = edge_id;
      edge_on_cell_[cell][edge + nedges_h + nverts_h] = edge_id + 1;
      const int nbr = cell_next_[cell][edge];
      if (nbr >= 0)
        for (int edge_nbr = 0; edge_nbr < nedges_h; ++edge_nbr)
          if (cell_next_[nbr][edge_nbr] == cell) {
            edge_on_cell_[nbr][edge_nbr] = edge_id;
            edge_on_cell_[nbr][edge_nbr + nedges_h + nverts_h] = edge_id + 1;
          }
      edge_id += 2;
    }
    // Vertical edges, one above each 2D vertex
    for (int edge = nedges_h; edge < nedges_h + nverts_h; ++edge) {
      if (edge_on_cell_[cell][edge] != -1) continue;
      edge_on_cell_[cell][edge] = edge_id;
      const int vert = vert_on_cell_[cell][edge - nedges_h];
      for (int face = 0; face < ref::n_faces_h; ++face) {
        const int nbr = cell_next_[cell][face];
        if (nbr < 0) continue;
        for (int vert_nbr = 0; vert_nbr < nverts_h; ++vert_nbr) {
          if (vert_on_cell_[nbr][vert_nbr] != vert) continue;
          edge_on_cell_[nbr][vert_nbr + nedges_h] = edge_id;
          for (int face_nbr = 0; face_nbr < ref::n_faces_h; ++face_nbr) {
            const int nbr_nbr = cell_next_[nbr][face_nbr];
            if (nbr_nbr < 0) continue;
            for (int vert_nbr_nbr = 0; vert_nbr_nbr < nverts_h; ++vert_nbr_nbr)
              if (vert_on_cell_[nbr_nbr][vert_nbr_nbr] == vert)
                edge_on_cell_[nbr_nbr][vert_nbr_nbr + nedges_h] = edge_id;
          }
        }
      }
      ++edge_id;
    }
  }
}

void Mesh::build_colouring() {
  // Cells conflict if they share a vertex. Greedy colouring in cell order.
  std::vector<std::vector<int>> cells_on_vert(nverts_2d_);
  for (int cell = 0; cell < ncells_2d_; ++cell)
    for (int v = 0; v < 4; ++v) cells_on_vert[vert_on_cell_[cell][v]].push_back(cell);

  std::vector<int> colour(ncells_2d_, -1);
  std::vector<std::vector<int>> by_colour;
  for (int cell = 0; cell < ncells_2d_; ++cell) {
    std::set<int> used;
    for (int v = 0; v < 4; ++v)
      for (int other : cells_on_vert[vert_on_cell_[cell][v]])
        if (colour[other] >= 0) used.insert(colour[other]);
    int c = 0;
    while (used.count(c)) ++c;
    colour[cell] = c;
    if (c >= static_cast<int>(by_colour.size())) by_colour.resize(c + 1);
    by_colour[c].push_back(cell);
  }

  cells_in_colour_.clear();
  for (std::size_t c = 0; c < by_colour.size(); ++c) {
    Kokkos::View<int*> cells("cells_in_colour", by_colour[c].size());
    auto host = Kokkos::create_mirror_view(cells);
    for (std::size_t i = 0; i < by_colour[c].size(); ++i) host(i) = by_colour[c][i];
    Kokkos::deep_copy(cells, host);
    cells_in_colour_.push_back(cells);
  }
}

void Mesh::get_column_coords(int cell, std::vector<r_def>& coords) const {
  coords.resize(static_cast<std::size_t>(nlayers_) * 8 * 3);
  for (int k = 0; k < nlayers_; ++k)
    for (int v = 0; v < 8; ++v) {
      const auto& xyz = vertex_coords_[vert_on_cell_[cell][v] + static_cast<std::size_t>(k) * nverts_2d_];
      for (int a = 0; a < 3; ++a) coords[(static_cast<std::size_t>(k) * 8 + v) * 3 + a] = xyz[a];
    }
}

}  // namespace lfric
