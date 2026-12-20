// Runs ported physics kernels on calls captured from the Fortran lfric_atm
// (reference/kcap) and compares every argument with the Fortran's values
// after the call, bit for bit.
//
// usage: kcap_tests --dir <capture dir> --config <configuration.nml>
//                   [--kernel <name>]... [--verbose]
//
// The capture directory holds <key>_<n>_in.bin / _out.bin for call n of each
// call site <key> (the kernel name, with .<site> when the kernel is called from
// several places) and <key>.args, the site's argument list. Without --kernel
// every registered kernel with captures is run. Exit status 0 only if every
// call run matches; with --kernel, also only if each named kernel had calls.
#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <tuple>
#include <sstream>

#include <Kokkos_Core.hpp>

#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/cderived_mod.hpp"
#include "science/physics_schemes/um/modules/extrusion_config_mod.hpp"

namespace fs = std::filesystem;
using namespace lfric;

namespace {

std::vector<kcap::Arg> read_args(const fs::path& p) {
  std::vector<kcap::Arg> out;
  std::ifstream in(p);
  std::string line;
  while (std::getline(in, line)) {
    kcap::Arg a;
    if (line.rfind("L|", 0) == 0) {
      a.literal = true;
      a.expr = line.substr(2);
    } else if (line.rfind("A|", 0) == 0) {
      auto bar = line.find('|', 2);
      a.name = line.substr(2, bar - 2);
      a.expr = line.substr(bar + 1);
    } else {
      continue;
    }
    out.push_back(a);
  }
  return out;
}

std::string show(const kcap::Array& a, std::size_t i) {
  char buf[128];
  const unsigned char* p = a.bytes.data() + i * a.elem_size();
  switch (a.type) {
    case kcap::R8: {
      double v;
      uint64_t u;
      std::memcpy(&v, p, 8);
      std::memcpy(&u, p, 8);
      std::snprintf(buf, sizeof buf, "%.17g (%016llX)", v, (unsigned long long)u);
      break;
    }
    case kcap::R4: {
      float v;
      uint32_t u;
      std::memcpy(&v, p, 4);
      std::memcpy(&u, p, 4);
      std::snprintf(buf, sizeof buf, "%.9g (%08X)", v, u);
      break;
    }
    case kcap::I8: {
      int64_t v;
      std::memcpy(&v, p, 8);
      std::snprintf(buf, sizeof buf, "%lld", (long long)v);
      break;
    }
    default: {
      int32_t v;
      std::memcpy(&v, p, 4);
      std::snprintf(buf, sizeof buf, "%d", v);
    }
  }
  return buf;
}

// Compares the arrays after the port's call with the Fortran's; prints the
// differences. Returns the number of arguments that differ.
int compare(const kcap::Record& before, const kcap::Record& port, const kcap::Record& fortran, bool verbose) {
  int bad = 0;
  for (const auto& f : fortran.args) {
    const kcap::Array* p = nullptr;
    for (const auto& a : port.args)
      if (a.name == f.name) p = &a;
    if (!p || p->type != f.type || p->bytes.size() != f.bytes.size()) {
      std::cout << "    " << f.name << ": missing or different shape in the port's record\n";
      ++bad;
      continue;
    }
    const kcap::Array* b = nullptr;
    for (const auto& a : before.args)
      if (a.name == f.name) b = &a;
    const std::size_t es = f.elem_size(), n = f.count();
    std::size_t ndiff = 0;
    std::vector<std::size_t> first;
    for (std::size_t i = 0; i < n; ++i) {
      if (std::memcmp(p->bytes.data() + i * es, f.bytes.data() + i * es, es) != 0) {
        if (first.size() < 4) first.push_back(i);
        ++ndiff;
      }
    }
    if (ndiff) {
      ++bad;
      std::cout << "    " << f.name << ": " << ndiff << " of " << n << " values differ\n";
      for (auto i : first) {
        std::cout << "      [" << i + 1 << "] fortran " << show(f, i) << "  port " << show(*p, i);
        if (b) std::cout << "  before " << show(*b, i);
        std::cout << "\n";
      }
    } else if (verbose) {
      std::cout << "    " << f.name << ": identical\n";
    }
  }
  return bad;
}

}  // namespace

int main(int argc, char** argv) {
  std::string dir, config;
  std::set<std::string> kernels;
  bool verbose = false;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    if (a == "--dir" && i + 1 < argc) dir = argv[++i];
    else if (a == "--config" && i + 1 < argc) config = argv[++i];
    else if (a == "--kernel" && i + 1 < argc) kernels.insert(argv[++i]);
    else if (a == "--verbose") verbose = true;
    else {
      std::cerr << "usage: kcap_tests --dir D --config C [--kernel K]... [--verbose]\n";
      return 2;
    }
  }
  if (dir.empty() || config.empty()) {
    std::cerr << "kcap_tests: --dir and --config are required\n";
    return 2;
  }
  // (the threaded kernels dispatch on the host execution space)
  Kokkos::ScopeGuard kokkos(argc, argv);
  NamelistFile nml(config);

  // cderived_mod::delta_lambda is process state the model sets from the mesh (um_domain_init, called by
  // bl_exp): the sum of delta_at_wtheta over the owned dofs of all ranks, over their number. A kernel run on
  // its own on a non-planar mesh takes it from the bl_exp delta fields captured (first call of each rank).
  if (nml.get_string("base_mesh", "geometry") != "planar") {
    double sum_delta = 0.0, sum_ones = 0.0;
    std::vector<std::string> files;
    for (const auto& e : fs::directory_iterator(dir)) {
      const std::string f = e.path().filename().string();
      if (f.rfind("bl_exp_1", 0) == 0 && f.size() > 7 && f.compare(f.size() - 7, 7, "_in.bin") == 0) files.push_back(f);
    }
    std::sort(files.begin(), files.end());  // _r0, _r1, ... in rank order
    for (const auto& f : files) {
      kcap::Record br = kcap::read((fs::path(dir) / f).string());
      if (!br.has("delta_data")) continue;
      kcap::Array& d = br.get("delta_data");
      const double* dd = d.r8();
      const std::size_t owned = std::min<std::size_t>(
          d.count(), std::size_t(br.i4s("ncell_2d_no_halos")) * std::size_t(br.i4s("nlayers_theta") + 1));
      double ls = 0.0, lo = 0.0;
      for (std::size_t i = 0; i < owned; ++i) { ls += dd[i]; lo += 1.0; }
      sum_delta += ls;
      sum_ones += lo;
    }
    if (sum_ones > 0.0) {
      physics::extrusion_config_mod::init_planet_radius(nml);
      physics::cderived_mod::delta_lambda = sum_delta / (sum_ones * physics::extrusion_config_mod::planet_radius);
      physics::cderived_mod::delta_phi = physics::cderived_mod::delta_lambda;
    }
  }

  // Captured calls: (key, n)
  // Under MPI the capture names carry the rank: <key>_<n>_r<rank>_in.bin (rtag = "_r<rank>", else empty).
  std::vector<std::tuple<std::string, int, std::string>> calls;
  for (const auto& e : fs::directory_iterator(dir)) {
    const std::string f = e.path().filename().string();
    const std::string suf = "_in.bin";
    if (f.size() <= suf.size() || f.compare(f.size() - suf.size(), suf.size(), suf) != 0) continue;
    std::string stem = f.substr(0, f.size() - suf.size());
    std::string rtag;
    {
      const auto r = stem.rfind("_r");
      if (r != std::string::npos && r + 2 < stem.size() &&
          stem.find_first_not_of("0123456789", r + 2) == std::string::npos) {
        rtag = stem.substr(r);
        stem = stem.substr(0, r);
      }
    }
    const auto us = stem.rfind('_');
    calls.emplace_back(stem.substr(0, us), std::stoi(stem.substr(us + 1)), rtag);
  }
  std::sort(calls.begin(), calls.end());

  int ran = 0, failed = 0;
  std::map<std::string, int> ran_per_kernel;
  for (const auto& [key, n, rtag] : calls) {
    const std::string kernel = key.substr(0, key.find('.'));
    if (!kernels.empty() && !kernels.count(kernel)) continue;
    auto it = kcap::registry().find(kernel);
    if (it == kcap::registry().end()) continue;
    const std::string base = (fs::path(dir) / (key + "_" + std::to_string(n) + rtag)).string();
    if (!fs::exists(base + "_out.bin")) continue;
    kcap::Context ctx{nml, key, read_args(fs::path(dir) / (key + ".args")), dir};
    kcap::Record before = kcap::read(base + "_in.bin");
    kcap::Record rec = before;
    kcap::Record fortran = kcap::read(base + "_out.bin");
    int bad = 0;
    try {
      it->second(rec, ctx);
      bad = compare(before, rec, fortran, verbose);
    } catch (const std::exception& e) {
      std::cout << "    exception: " << e.what() << "\n";
      bad = 1;
    }
    std::cout << (bad ? "FAIL " : "ok   ") << key << " call " << n << rtag << "\n";
    ++ran;
    ++ran_per_kernel[kernel];
    if (bad) ++failed;
  }
  for (const auto& k : kernels) {
    if (!ran_per_kernel.count(k)) {
      std::cout << "FAIL " << k << ": no captured calls (or no runner registered)\n";
      ++failed;
    }
  }
  std::cout << ran << " calls run, " << failed << " failed\n";
  return failed ? 1 : 0;
}
