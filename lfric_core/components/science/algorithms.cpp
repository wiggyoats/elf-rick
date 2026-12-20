#include "components/science/algorithms.hpp"

#include <fstream>
#include <stdexcept>

#include "support/fortran_format.hpp"
#include "infrastructure/parallel.hpp"
#include "infrastructure/psy.hpp"
#include "components/science/builtins.hpp"

namespace lfric {

void assign_field_random_range(Field& field, const r_def range_min, const r_def range_max, GfortranRandom& rng) {
  if (range_max <= range_min) log_event("assign_field_random_range: range_min must be below range_max", LogLevel::Error);
  const FunctionSpace& fs = field.fs();
  const r_def diff = range_max - range_min;

  // assign_field_random_kernel: one batch of ndf random numbers per layer,
  // cell after cell. The draw order defines the result, so this loop is
  // sequential on the host.
  const int ndf = fs.ndf();
  const int nlayers = fs.nlayers();
  const int ncells = fs.mesh().last_halo_cell(1);
  auto host = Kokkos::create_mirror_view(field.data());
  Kokkos::deep_copy(host, field.data());
  std::vector<r_def> random_values(ndf);
  for (int cell = 0; cell < ncells; ++cell)
    for (int k = 0; k < nlayers; ++k) {
      for (int df = 0; df < ndf; ++df) random_values[df] = rng.next();
      for (int df = 0; df < ndf; ++df) host(fs.dofmap_host(cell, df) + k) = random_values[df] * diff;
    }
  Kokkos::deep_copy(field.data(), host);
  field.set_dirty();

  Field shift(field.fs_ptr());
  builtins::setval_c(shift, range_min);
  builtins::inc_X_plus_Y(field, shift);
}

r_def checksum_alg(const std::string& model_name, const Field& field, const std::string& name) {
  // A regression checksum should not change with the number of threads, so
  // it is summed in dof order whenever the data is reachable from the host.
  const r_def checksum = builtins::X_innerproduct_X(field, psy::host_accessible);
  if (parallel::rank() == 0) {
    const std::string filename = model_name + "-checksums.txt";
    std::ofstream out(filename);
    if (!out) log_event("Unable to open checksum file", LogLevel::Error);
    out << "Inner product checksum " << name << " = " << fortran_z16(checksum) << "\n";
  }
  return checksum;
}

void checksum_alg(const std::string& model_name, const std::vector<std::pair<Field, std::string>>& fields) {
  std::vector<r_def> checksums;
  for (const auto& f : fields) checksums.push_back(builtins::X_innerproduct_X(f.first, psy::host_accessible));
  if (parallel::rank() != 0) return;
  std::ofstream out(model_name + "-checksums.txt");
  if (!out) log_event("Unable to open checksum file", LogLevel::Error);
  for (std::size_t i = 0; i < fields.size(); ++i)
    out << "Inner product checksum " << fields[i].second << " = " << fortran_z16(checksums[i]) << "\n";
}

}  // namespace lfric
