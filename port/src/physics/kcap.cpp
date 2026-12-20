#include "physics/kcap.hpp"

#include <algorithm>
#include <cstdlib>
#include <fstream>

namespace lfric::kcap {

bool Record::has(const std::string& name) const {
  for (const auto& a : args)
    if (a.name == name) return true;
  return false;
}

Array& Record::get(const std::string& name) {
  for (auto& a : args)
    if (a.name == name) return a;
  throw std::runtime_error("kcap: no argument " + name + " in the record");
}

Record read(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("kcap: cannot open " + path);
  char magic[8];
  int32_t nargs = 0;
  in.read(magic, 8);
  in.read(reinterpret_cast<char*>(&nargs), 4);
  if (std::memcmp(magic, "KCAP0001", 8) != 0 || nargs < 0)
    throw std::runtime_error("kcap: not a complete capture: " + path);
  Record r;
  for (int32_t i = 0; i < nargs; ++i) {
    Array a;
    char name[48];
    in.read(name, 48);
    std::string n(name, 48);
    n.erase(n.find_last_not_of(' ') + 1);
    a.name = n;
    in.read(reinterpret_cast<char*>(&a.type), 4);
    in.read(reinterpret_cast<char*>(&a.rank), 4);
    in.read(reinterpret_cast<char*>(a.shape.data()), 12);
    a.bytes.resize(a.count() * a.elem_size());
    in.read(reinterpret_cast<char*>(a.bytes.data()), std::streamsize(a.bytes.size()));
    if (!in) throw std::runtime_error("kcap: truncated record " + path);
    r.args.push_back(std::move(a));
  }
  return r;
}

void Record::put_r8(const std::string& name, const double* p, std::size_t n, std::array<int32_t, 3> shape) {
  Array a;
  a.name = name;
  a.type = R8;
  a.rank = n == 1 ? 0 : 1;
  a.shape = {int32_t(n), 1, 1};
  if (shape[0] > 0) {
    a.shape = {shape[0], shape[1] > 0 ? shape[1] : 1, shape[2] > 0 ? shape[2] : 1};
    a.rank = shape[2] > 0 ? 3 : shape[1] > 0 ? 2 : 1;
    if (a.count() != n) throw std::runtime_error("kcap: shape of " + name + " does not match its size");
  }
  a.bytes.resize(n * 8);
  std::memcpy(a.bytes.data(), p, n * 8);
  for (auto& x : args)
    if (x.name == name) {
      x = std::move(a);
      return;
    }
  args.push_back(std::move(a));
}

void Record::put_r8_ref(const std::string& name, double* p, std::size_t n) {
  Array a;
  a.name = name;
  a.type = R8;
  a.rank = n == 1 ? 0 : 1;
  a.shape = {int32_t(n), 1, 1};
  a.ext = reinterpret_cast<unsigned char*>(p);
  a.ext_bytes = n * 8;
  for (auto& x : args)
    if (x.name == name) {
      x = std::move(a);
      return;
    }
  args.push_back(std::move(a));
}

void Record::put_i4(const std::string& name, const int32_t* p, std::size_t n, std::array<int32_t, 3> shape) {
  Array a;
  a.name = name;
  a.type = I4;
  a.rank = n == 1 ? 0 : 1;
  a.shape = {int32_t(n), 1, 1};
  if (shape[0] > 0) {
    a.shape = {shape[0], shape[1] > 0 ? shape[1] : 1, shape[2] > 0 ? shape[2] : 1};
    a.rank = shape[2] > 0 ? 3 : shape[1] > 0 ? 2 : 1;
    if (a.count() != n) throw std::runtime_error("kcap: shape of " + name + " does not match its size");
  }
  a.bytes.resize(n * 4);
  std::memcpy(a.bytes.data(), p, n * 4);
  for (auto& x : args)
    if (x.name == name) {
      x = std::move(a);
      return;
    }
  args.push_back(std::move(a));
}

void Record::put_l4(const std::string& name, bool x) {
  const int32_t v = x ? 1 : 0;
  put_i4(name, &v, 1);
  get(name).type = L4;
}

void Record::take_r8(const std::string& name, double* p) const {
  for (const auto& a : args)
    if (a.name == name) {
      if (a.type != R8) throw std::runtime_error("kcap: argument " + name + " is not real64");
      if (a.ext == reinterpret_cast<const unsigned char*>(p)) return;  // held by reference: already there
      std::memcpy(p, a.data(), a.size_bytes());
      return;
    }
  throw std::runtime_error("kcap: no argument " + name + " in the record");
}

void Record::take_i4(const std::string& name, int32_t* p) const {
  for (const auto& a : args)
    if (a.name == name) {
      if (a.type != I4 && a.type != L4) throw std::runtime_error("kcap: argument " + name + " is not int32");
      std::memcpy(p, a.bytes.data(), a.bytes.size());
      return;
    }
  throw std::runtime_error("kcap: no argument " + name + " in the record");
}

void write(const std::string& path, const Record& r) {
  std::ofstream out(path, std::ios::binary);
  if (!out) throw std::runtime_error("kcap: cannot write " + path);
  const int32_t n = int32_t(r.args.size());
  out.write("KCAP0001", 8);
  out.write(reinterpret_cast<const char*>(&n), 4);
  for (const auto& a : r.args) {
    char name[48];
    std::memset(name, ' ', 48);
    std::memcpy(name, a.name.data(), std::min<std::size_t>(48, a.name.size()));
    out.write(name, 48);
    out.write(reinterpret_cast<const char*>(&a.type), 4);
    out.write(reinterpret_cast<const char*>(&a.rank), 4);
    out.write(reinterpret_cast<const char*>(a.shape.data()), 12);
    out.write(reinterpret_cast<const char*>(a.data()), std::streamsize(a.size_bytes()));
  }
}

namespace {
std::map<std::string, int>& call_counts() {
  static std::map<std::string, int> c;
  return c;
}
// '_r<rank>' when the job has more than one rank (Open MPI or PMI environment), as the Fortran capture names its
// files; else ''
const std::string& rank_tag() {
  static const std::string tag = [] {
    const char* sz = std::getenv("OMPI_COMM_WORLD_SIZE");
    if (!sz) sz = std::getenv("PMI_SIZE");
    const char* rk = std::getenv("OMPI_COMM_WORLD_RANK");
    if (!rk) rk = std::getenv("PMI_RANK");
    if (!sz || !rk || std::atoi(sz) <= 1) return std::string();
    return "_r" + std::to_string(std::atoi(rk));
  }();
  return tag;
}
bool wanted(int n) {
  const char* e = std::getenv("LFRIC_KCAP_CALLS");
  const std::string list = std::string(",") + (e ? e : "1,2,3,36,72") + ",";
  return list.find("," + std::to_string(n) + ",") != std::string::npos;
}
}  // namespace

namespace {
struct SiteArg {
  const char* key;
  int literal;
  const char* name;
  const char* expr;
};
const SiteArg site_table[] = {
#include "physics/kcap_sites.inc"
};
}  // namespace

const std::vector<Arg>& site_args(const std::string& key) {
  static std::map<std::string, std::vector<Arg>> m;
  if (m.empty())
    for (const auto& s : site_table) m[s.key].push_back(Arg{s.expr, s.name, s.literal != 0});
  auto it = m.find(key);
  if (it == m.end()) throw std::runtime_error("kcap: no call site " + key + " in kcap_sites.inc");
  return it->second;
}

void call(const std::string& key, Record& rec, const NamelistFile& config) {
  const std::vector<Arg>& args = site_args(key);
  const std::string kernel = key.substr(0, key.find('.'));
  auto it = registry().find(kernel);
  if (it == registry().end()) throw std::runtime_error("kcap: no ported kernel " + kernel);
  const int n = ++call_counts()[key];
  const char* dir = std::getenv("LFRIC_KCAP_DIR");
  // LFRIC_KCAP_KERNELS (comma-separated kernel names, default every kernel) limits which kernels are captured
  const char* kl = std::getenv("LFRIC_KCAP_KERNELS");
  const bool cap = dir && wanted(n) && (!kl || (std::string(",") + kl + ",").find("," + kernel + ",") != std::string::npos);
  const std::string base = cap ? std::string(dir) + "/" + key + "_" + std::to_string(n) + rank_tag() : "";
  if (cap) {
    write(base + "_in.bin", rec);
    if (rank_tag().empty() || rank_tag() == "_r0")
      std::ofstream(std::string(dir) + "/sequence.txt", std::ios::app) << key << " " << n << "\n";
  }
  Context ctx{config, key, args};
  it->second(rec, ctx);
  if (cap) write(base + "_out.bin", rec);
}

std::set<std::string>& device_kernels() {
  static std::set<std::string> s;
  return s;
}

bool is_device_kernel(const std::string& key) { return device_kernels().count(key.substr(0, key.find('.'))) > 0; }

std::map<std::string, Runner>& registry() {
  static std::map<std::string, Runner> r;
  return r;
}

}  // namespace lfric::kcap
