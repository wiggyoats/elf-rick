// A small reader for Fortran namelist files (the subset LFRic configurations
// use: scalar strings, logicals, integers and reals).
#pragma once

#include <map>
#include <optional>
#include <string>
#include <vector>

namespace lfric {

class NamelistFile {
 public:
  explicit NamelistFile(const std::string& path);

  bool has_group(const std::string& group) const { return groups_.count(group) > 0; }
  const std::string& path() const { return path_; }
  // Groups that appear several times (e.g. &jules_pftparm, one per plant
  // functional type): how many times, and occurrence n (0-based, file order)
  // on its own. The plain getters see each key's last value.
  int group_count(const std::string& group) const;
  NamelistFile instance(const std::string& group, int n) const;
  std::optional<std::string> raw(const std::string& group, const std::string& key) const;

  std::string get_string(const std::string& group, const std::string& key) const;
  // A comma-separated list of values, e.g. chain_mesh_tags = 'C16','C8'.
  std::vector<std::string> get_string_list(const std::string& group, const std::string& key) const;
  double get_real(const std::string& group, const std::string& key) const;
  // A list of reals, expanding Fortran repeat counts (5*0.1).
  std::vector<double> get_real_list(const std::string& group, const std::string& key) const;
  int get_int(const std::string& group, const std::string& key) const;
  // A list of integers, expanding Fortran repeat counts (3*2).
  std::vector<int> get_int_list(const std::string& group, const std::string& key) const;
  bool get_logical(const std::string& group, const std::string& key) const;

  std::string get_string(const std::string& group, const std::string& key, const std::string& fallback) const;
  bool get_logical(const std::string& group, const std::string& key, bool fallback) const;

 private:
  NamelistFile() = default;
  std::string require(const std::string& group, const std::string& key) const;
  std::string path_;
  std::map<std::string, std::map<std::string, std::string>> groups_;
  std::map<std::string, std::vector<std::map<std::string, std::string>>> instances_;
};

}  // namespace lfric
