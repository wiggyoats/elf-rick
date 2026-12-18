#include "infrastructure/namelist.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <functional>
#include <sstream>
#include <stdexcept>

namespace lfric {
namespace {

std::string trim(const std::string& s) {
  const auto b = s.find_first_not_of(" \t\r\n");
  if (b == std::string::npos) return "";
  const auto e = s.find_last_not_of(" \t\r\n");
  return s.substr(b, e - b + 1);
}

std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
  return s;
}

// Remove '!' comments, respecting quoted strings.
std::string strip_comments(const std::string& text) {
  std::string out;
  char quote = 0;
  bool in_comment = false;
  for (char c : text) {
    if (in_comment) {
      if (c == '\n') {
        in_comment = false;
        out += c;
      }
      continue;
    }
    if (quote) {
      if (c == quote) quote = 0;
      out += c;
    } else if (c == '\'' || c == '"') {
      quote = c;
      out += c;
    } else if (c == '!') {
      in_comment = true;
    } else {
      out += c;
    }
  }
  return out;
}

}  // namespace

NamelistFile::NamelistFile(const std::string& path) : path_(path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("Cannot open namelist file: " + path);
  std::stringstream ss;
  ss << in.rdbuf();
  const std::string text = strip_comments(ss.str());

  std::size_t pos = 0;
  while ((pos = text.find('&', pos)) != std::string::npos) {
    std::size_t name_end = pos + 1;
    while (name_end < text.size() && (std::isalnum(static_cast<unsigned char>(text[name_end])) || text[name_end] == '_'))
      ++name_end;
    const std::string group = lower(text.substr(pos + 1, name_end - pos - 1));

    // Split the group body into "key = value" items. Items are separated by
    // commas or newlines; the group ends at an unquoted '/'.
    // This occurrence's items; merged into groups_ (a repeated group's later
    // values win, key by key) and kept in instances_ in file order.
    std::map<std::string, std::string> entries;
    std::string item;
    char quote = 0;
    std::size_t i = name_end;
    // An item with no '=' continues the list of values of the key before it.
    std::string last_key;
    // Where a second "name =" starts in an item whose items were separated
    // by white space only, as Fortran allows ("a=.true. b=.false."): the
    // position of the white space before it, or npos.
    const auto next_key = [](const std::string& it) {
      const auto first_eq = it.find('=');
      if (first_eq == std::string::npos) return std::string::npos;
      char q = 0;
      for (std::size_t j = first_eq + 1; j < it.size(); ++j) {
        const char ch = it[j];
        if (q) {
          if (ch == q) q = 0;
        } else if (ch == '\'' || ch == '"') {
          q = ch;
        } else if (ch == ' ' || ch == '\t' || ch == '\r') {
          std::size_t k = j;
          while (k < it.size() && (it[k] == ' ' || it[k] == '\t' || it[k] == '\r')) ++k;
          const std::size_t name_start = k;
          if (k < it.size() && (std::isalpha(static_cast<unsigned char>(it[k])) || it[k] == '_')) {
            while (k < it.size() && (std::isalnum(static_cast<unsigned char>(it[k])) || it[k] == '_')) ++k;
            if (k < it.size() && it[k] == '(') {
              const auto close = it.find(')', k);
              if (close == std::string::npos) continue;
              k = close + 1;
            }
            while (k < it.size() && (it[k] == ' ' || it[k] == '\t')) ++k;
            if (k < it.size() && it[k] == '=' && (k + 1 >= it.size() || it[k + 1] != '=')) return name_start;
          }
          j = name_start > j ? name_start - 1 : j;
        }
      }
      return std::string::npos;
    };
    std::function<void()> flush;
    flush = [&] {
      const auto split_at = next_key(item);
      if (split_at != std::string::npos) {
        const std::string rest = item.substr(split_at);
        item.erase(split_at);
        flush();
        item = rest;
        flush();
        return;
      }
      const auto eq = item.find('=');
      if (eq != std::string::npos) {
        last_key = lower(trim(item.substr(0, eq)));
        entries[last_key] = trim(item.substr(eq + 1));
      } else if (!trim(item).empty() && !last_key.empty()) {
        entries[last_key] += "," + trim(item);
      }
      item.clear();
    };
    for (; i < text.size(); ++i) {
      const char c = text[i];
      if (quote) {
        if (c == quote) quote = 0;
        item += c;
      } else if (c == '\'' || c == '"') {
        quote = c;
        item += c;
      } else if (c == ',' || c == '\n') {
        flush();
      } else if (c == '/') {
        break;
      } else {
        item += c;
      }
    }
    flush();
    for (const auto& [k, v] : entries) groups_[group][k] = v;
    instances_[group].push_back(entries);
    pos = i;
  }
}

int NamelistFile::group_count(const std::string& group) const {
  const auto g = instances_.find(group);
  return g == instances_.end() ? 0 : static_cast<int>(g->second.size());
}

NamelistFile NamelistFile::instance(const std::string& group, const int n) const {
  const auto g = instances_.find(group);
  if (g == instances_.end() || n < 0 || n >= static_cast<int>(g->second.size()))
    throw std::runtime_error("Namelist group &" + group + " occurrence " + std::to_string(n + 1) + " not in " + path_);
  NamelistFile one;
  one.path_ = path_;
  one.groups_[group] = g->second[n];
  one.instances_[group] = {g->second[n]};
  return one;
}

std::optional<std::string> NamelistFile::raw(const std::string& group, const std::string& key) const {
  const auto g = groups_.find(group);
  if (g == groups_.end()) return std::nullopt;
  const auto k = g->second.find(key);
  if (k == g->second.end()) return std::nullopt;
  return k->second;
}

std::string NamelistFile::require(const std::string& group, const std::string& key) const {
  const auto value = raw(group, key);
  if (!value) throw std::runtime_error("Missing '" + key + "' in namelist &" + group + " (" + path_ + ")");
  return *value;
}

static std::string unquote(const std::string& v) {
  if (v.size() >= 2 && (v.front() == '\'' || v.front() == '"') && v.back() == v.front())
    return v.substr(1, v.size() - 2);
  return v;
}

std::string NamelistFile::get_string(const std::string& group, const std::string& key) const {
  return unquote(require(group, key));
}

std::vector<std::string> NamelistFile::get_string_list(const std::string& group, const std::string& key) const {
  const std::string value = require(group, key);
  std::vector<std::string> out;
  std::string item;
  char quote = 0;
  for (const char c : value) {
    if (quote) {
      if (c == quote) quote = 0;
      item += c;
    } else if (c == '\'' || c == '"') {
      quote = c;
      item += c;
    } else if (c == ',') {
      out.push_back(unquote(trim(item)));
      item.clear();
    } else {
      item += c;
    }
  }
  if (!trim(item).empty()) out.push_back(unquote(trim(item)));
  return out;
}

double NamelistFile::get_real(const std::string& group, const std::string& key) const {
  std::string v = unquote(require(group, key));
  std::replace(v.begin(), v.end(), 'd', 'e');  // Fortran double-precision exponents
  std::replace(v.begin(), v.end(), 'D', 'e');
  return std::stod(v);
}

std::vector<int> NamelistFile::get_int_list(const std::string& group, const std::string& key) const {
  std::vector<int> out;
  for (std::string v : get_string_list(group, key)) {
    int repeat = 1;
    const auto star = v.find('*');
    if (star != std::string::npos) {
      repeat = std::stoi(v.substr(0, star));
      v = v.substr(star + 1);
    }
    const int x = std::stoi(v);
    for (int i = 0; i < repeat; ++i) out.push_back(x);
  }
  return out;
}

std::vector<double> NamelistFile::get_real_list(const std::string& group, const std::string& key) const {
  std::vector<double> out;
  for (std::string v : get_string_list(group, key)) {
    std::replace(v.begin(), v.end(), 'd', 'e');
    std::replace(v.begin(), v.end(), 'D', 'e');
    int repeat = 1;
    const auto star = v.find('*');
    if (star != std::string::npos) {
      repeat = std::stoi(v.substr(0, star));
      v = v.substr(star + 1);
    }
    const double x = std::stod(v);
    for (int i = 0; i < repeat; ++i) out.push_back(x);
  }
  return out;
}

int NamelistFile::get_int(const std::string& group, const std::string& key) const {
  return std::stoi(unquote(require(group, key)));
}

static bool parse_logical(const std::string& raw_value) {
  const std::string v = lower(raw_value);
  if (v == ".true." || v == "t" || v == "true") return true;
  if (v == ".false." || v == "f" || v == "false") return false;
  throw std::runtime_error("Not a logical value: " + raw_value);
}

bool NamelistFile::get_logical(const std::string& group, const std::string& key) const {
  return parse_logical(require(group, key));
}

std::string NamelistFile::get_string(const std::string& group, const std::string& key,
                                     const std::string& fallback) const {
  const auto value = raw(group, key);
  return value ? unquote(*value) : fallback;
}

bool NamelistFile::get_logical(const std::string& group, const std::string& key, bool fallback) const {
  const auto value = raw(group, key);
  return value ? parse_logical(*value) : fallback;
}

}  // namespace lfric
