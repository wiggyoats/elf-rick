// Kernel-argument captures from the Fortran lfric_atm (reference/kcap): the
// reader, the registry of ported physics kernels, and what a kernel's test
// runner is given. tests/kcap_main.cpp runs a ported kernel on the captured
// inputs of a call and compares every argument with the captured outputs,
// bit for bit.
//
// Conventions for ported physics kernels (lfric_apps interfaces/*/kernel):
// - <kernel>_code takes the Fortran kernel's arguments in the same order, as
//   raw pointers to the field data (Fortran element 1 is index 0) and the
//   dofmaps unchanged (1-based dof numbers, as in the Fortran), so
//   field(map(1) + k) in Fortran is field[map[0] + k - 1] in C++.
// - The runner, registered with LFRIC_KCAP_KERNEL, takes the arrays from the
//   record by their recorded names (the manifest's "name") and calls the
//   kernel; per-cell kernels loop cell = kcap_loop_start .. kcap_loop_stop and
//   pass map + (cell - 1) * ndf.
#pragma once

#include <array>
#include <cstdint>
#include <cstring>
#include <functional>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::kcap {

enum Type : int32_t { R8 = 1, R4 = 2, I4 = 3, I8 = 4, L4 = 5 };

struct Array {
  std::string name;
  int32_t type = 0, rank = 0;
  std::array<int32_t, 3> shape{1, 1, 1};
  std::vector<unsigned char> bytes;
  // An array held by reference (Record::put_r8_ref): the values stay in the caller's memory (bytes is empty).
  unsigned char* ext = nullptr;
  std::size_t ext_bytes = 0;

  std::size_t count() const { return std::size_t(shape[0]) * shape[1] * shape[2]; }
  std::size_t elem_size() const { return (type == R8 || type == I8) ? 8 : 4; }
  unsigned char* data() { return ext ? ext : bytes.data(); }
  const unsigned char* data() const { return ext ? ext : bytes.data(); }
  std::size_t size_bytes() const { return ext ? ext_bytes : bytes.size(); }
  double* r8() { check(R8); return reinterpret_cast<double*>(data()); }
  float* r4() { check(R4); return reinterpret_cast<float*>(data()); }
  int32_t* i4() { check(I4); return reinterpret_cast<int32_t*>(data()); }
  int64_t* i8() { check(I8); return reinterpret_cast<int64_t*>(data()); }
  // Logicals are stored as int32 0/1.
  int32_t* l4() { check(L4); return reinterpret_cast<int32_t*>(data()); }

 private:
  void check(int32_t t) const {
    if (type != t) throw std::runtime_error("kcap: argument " + name + " has another type");
  }
};

// One captured call: every argument the PSy layer passed, by recorded name.
struct Record {
  std::vector<Array> args;

  bool has(const std::string& name) const;
  Array& get(const std::string& name);
  double* r8(const std::string& name) { return get(name).r8(); }
  int32_t* i4(const std::string& name) { return get(name).i4(); }
  double r8s(const std::string& name) { return *get(name).r8(); }
  int32_t i4s(const std::string& name) { return *get(name).i4(); }
  bool l4s(const std::string& name) { return *get(name).l4() != 0; }

  // Building a record from the port's own arrays (the integration calls a
  // kernel's registered runner on such a record): put copies the values in,
  // take copies an argument's values back out after the call.
  // shape: the Fortran array's extents when a runner needs them (e.g. a map
  // (ndf, ncells)); default 1-D.
  void put_r8(const std::string& name, const double* p, std::size_t n, std::array<int32_t, 3> shape = {0, 0, 0});
  void put_r8(const std::string& name, double x) { put_r8(name, &x, 1); }
  // As put_r8, but the record refers to the caller's array instead of copying it (the kernel then reads and writes it
  // in place, and take_r8 into the same array does nothing). The array must stay alive and must not be named twice in
  // one record. Used for the kernels that run on the device, with the field data in managed memory.
  void put_r8_ref(const std::string& name, double* p, std::size_t n);
  void put_i4(const std::string& name, const int32_t* p, std::size_t n, std::array<int32_t, 3> shape = {0, 0, 0});
  void put_i4(const std::string& name, int32_t x) { put_i4(name, &x, 1); }
  void put_l4(const std::string& name, bool x);
  void take_r8(const std::string& name, double* p) const;
  void take_i4(const std::string& name, int32_t* p) const;
};

// Writes a record in the capture format (reference/kcap/kcap_mod.f90).
void write(const std::string& path, const Record& r);

Record read(const std::string& path);

// One argument of the call as the manifest lists it.
struct Arg {
  std::string expr;  // the Fortran actual argument
  std::string name;  // the recorded name (empty for a literal)
  bool literal = false;
};

// What a runner is given besides the record: the case's configuration
// namelist (configuration.nml) and the call site's argument list, for the
// literal arguments (Arg::expr, e.g. "0.0_r_def").
struct Context {
  const NamelistFile& config;
  std::string key;
  std::vector<Arg> args;
  std::string dir;  // the directory of the captures (kcap_tests; empty in the model)
};

using Runner = std::function<void(Record&, const Context&)>;

std::map<std::string, Runner>& registry();

// Calls the registered runner of a kernel on a record the integration built,
// as call site <key> (the Fortran capture's key, e.g. "pc2_homogeneous.2").
// With LFRIC_KCAP_DIR set, calls (of the kernels in LFRIC_KCAP_KERNELS, default all) whose count is in LFRIC_KCAP_CALLS (default
// 1,2,3,36,72) are also written there as <key>_<n>_in.bin / _out.bin, and
// their order to <dir>/sequence.txt, for reference/kcap/compare_captures.py.
// args: the call site's argument list; by default the Fortran's, from the
// table generated from reference/kcap/manifest.json (site_args).
void call(const std::string& key, Record& rec, const NamelistFile& config);
// Defined by the application that holds the call-site table (lfric_apps:
// interfaces/physics_schemes_interface/kcap/kcap_sites.cpp, from its reference/kcap/manifest.json).
const std::vector<Arg>& site_args(const std::string& key);

struct Registrar {
  Registrar(const char* kernel, Runner r) { registry()[kernel] = std::move(r); }
};

// Kernels with a device runner (support/device_physics.hpp): the integration can give them its field arrays by
// reference. A kernel marks itself with LFRIC_KCAP_DEVICE_KERNEL("name") next to its LFRIC_KCAP_KERNEL.
std::set<std::string>& device_kernels();
struct DeviceRegistrar {
  explicit DeviceRegistrar(const char* kernel) { device_kernels().insert(kernel); }
};
// Whether call site <key> (e.g. "pc2_checks.2") is of a kernel with a device runner.
bool is_device_kernel(const std::string& key);

}  // namespace lfric::kcap

#define LFRIC_KCAP_CONCAT2(a, b) a##b
#define LFRIC_KCAP_CONCAT(a, b) LFRIC_KCAP_CONCAT2(a, b)
// Registers the runner for a kernel (the name without _code, e.g.
// "pc2_checks"); it is used for every call site of that kernel.
#define LFRIC_KCAP_DEVICE_KERNEL(kernel) \
  static ::lfric::kcap::DeviceRegistrar LFRIC_KCAP_CONCAT(kcap_device_registrar_, __LINE__)(kernel)
#define LFRIC_KCAP_KERNEL(kernel, runner) \
  static ::lfric::kcap::Registrar LFRIC_KCAP_CONCAT(kcap_registrar_, __LINE__)(kernel, runner)
