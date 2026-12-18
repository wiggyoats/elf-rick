// The parts of lfric_xios_read_mod that do not depend on XIOS itself: read_field_generic's inverse_format_field and
// post_read, over the backend's recv.
#include <Kokkos_Core.hpp>

#include <cfloat>
#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

#include "infrastructure/constants.hpp"
#include "infrastructure/parallel.hpp"
#include "io/output.hpp"

namespace lfric::io {

namespace {

// function_space%get_levels for the lowest-order spaces read: the levels of dofs in a column.
int levels_of(const FunctionSpace& fs) {
  switch (fs.kind()) {
    case FsKind::W0:
    case FsKind::Wtheta:
    case FsKind::W2V:
      return fs.nlayers() + 1;
    case FsKind::W3:
    case FsKind::W2H:
      return fs.nlayers();
    default:
      throw std::runtime_error("io: reading a field of this function space is not ported");
  }
}

// is_fs_horizontally_continuous
bool horizontally_continuous(const FsKind k) {
  return k == FsKind::W0 || k == FsKind::W1 || k == FsKind::W2 || k == FsKind::W2H || k == FsKind::Wchi;
}

// inverse_format_field for real64 data: the (m, n) matrix XIOS gives (m levels times ndata, each holding the n columns)
// transposed into n columns of m values; then LARGE_REAL_NEGATIVE (-huge) is LFRic's missing-data marker.
void inverse_format(const std::vector<double>& xios_data, double* out, const int m, const int n) {
  for (int i = 0; i < m; ++i)
    for (int j = 0; j < n; ++j) out[static_cast<std::size_t>(j) * m + i] = xios_data[static_cast<std::size_t>(i) * n + j];
  const std::size_t mn = static_cast<std::size_t>(m) * n;
  for (std::size_t i = 0; i < mn; ++i)
    if (out[i] == -DBL_MAX) out[i] = RMDI;
}

}  // namespace

void Output::read_field(const std::string& id, const Field& field) {
  const FunctionSpace& fs = field.fs();
  if (fs.ndata() != 1 && !fs.ndata_first())
    throw std::runtime_error("io: reading the layer-first multidata field " + id + " is not ported");
  const int undf = fs.last_dof_owned();
  const int vdim = fs.ndata() * levels_of(fs);
  const int hdim = undf / vdim;
  if (hdim * vdim != undf) throw std::runtime_error("assertion failed for field " + id + ": hdim*vdim must equal undf");
  const std::vector<double> data = recv(id, undf);
  auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), field.data());
  inverse_format(data, h.data(), vdim, hdim);
  Kokkos::deep_copy(field.data(), h);
  // post_read
  field.set_dirty();
  if (horizontally_continuous(fs.kind())) field.halo_exchange(1);
}

void Output::read_columns(const std::string& id, double* values, const int vdim, const int hdim) {
  const std::vector<double> data = recv(id, vdim * hdim);
  inverse_format(data, values, vdim, hdim);
}

void dump_read_values(const std::string& tag, const std::string& name, const double* values, const std::size_t n) {
  static const char* dir = std::getenv("LFRIC_READ_DUMP");
  if (dir == nullptr) return;
  const std::string path = std::string(dir) + "/" + tag + "." + std::to_string(parallel::rank()) + ".txt";
  std::FILE* f = std::fopen(path.c_str(), "a");
  if (f == nullptr) throw std::runtime_error("io: cannot open " + path);
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t bits;
    std::memcpy(&bits, values + i, sizeof bits);
    std::fprintf(f, "%s %zu %016" PRIx64 "\n", name.c_str(), i, bits);
  }
  std::fclose(f);
}

void dump_read_field(const std::string& tag, const std::string& name, const Field& field) {
  if (std::getenv("LFRIC_READ_DUMP") == nullptr) return;
  const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), field.data());
  dump_read_values(tag, name, h.data(), static_cast<std::size_t>(field.fs().last_dof_owned()));
}

}  // namespace lfric::io
