#include "physics/kcap.hpp"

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

std::map<std::string, Runner>& registry() {
  static std::map<std::string, Runner> r;
  return r;
}

}  // namespace lfric::kcap
