// Fortran sequential formatted file input for the SOCRATES spectral-file reader (read_spectrum): the units and
// the READ statements it uses (list-directed and the edit descriptors X, /, A, I, F/E/D), plus the character
// helpers (blank-padded comparison, substrings, TRIM, SCAN, INDEX).
// Record semantics follow gfortran: a READ statement starts in the current record, each "/" moves to the next
// record, and the statement ends by advancing past the record it is in.
#pragma once

#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <string>
#include <vector>

#include "physics/socrates/frt.hpp"

namespace lfric::physics {

// ---- characters
inline std::string frt_rtrim(const std::string& s) {
  std::size_t n = s.size();
  while (n > 0 && s[n - 1] == ' ') --n;
  return s.substr(0, n);
}
inline bool fseq(const std::string& a, const std::string& b) {  // Fortran == on strings: the shorter is blank-padded
  const std::size_t n = std::max(a.size(), b.size());
  for (std::size_t i = 0; i < n; ++i) {
    const char ca = i < a.size() ? a[i] : ' ', cb = i < b.size() ? b[i] : ' ';
    if (ca != cb) return false;
  }
  return true;
}
inline std::string fsub(const std::string& s, int lo, int hi) {  // s(lo:hi), 1-based, blank-padded beyond the end
  std::string r;
  for (int i = lo; i <= hi; ++i) r.push_back(i >= 1 && std::size_t(i) <= s.size() ? s[std::size_t(i - 1)] : ' ');
  return r;
}
inline std::string fsub_from(const std::string& s, int lo) { return fsub(s, lo, int(s.size())); }
inline std::string ftrim(const std::string& s) { return frt_rtrim(s); }
inline int flen_trim(const std::string& s) { return int(frt_rtrim(s).size()); }
inline int fscan(const std::string& s, const std::string& set, bool back = false) {
  if (!back) {
    for (std::size_t i = 0; i < s.size(); ++i) if (set.find(s[i]) != std::string::npos) return int(i + 1);
  } else {
    for (std::size_t i = s.size(); i > 0; --i) if (set.find(s[i - 1]) != std::string::npos) return int(i);
  }
  return 0;
}
inline int findex(const std::string& s, const std::string& sub) {
  const auto p = s.find(sub);
  return p == std::string::npos ? 0 : int(p + 1);
}
inline std::string fpad(const std::string& s, int n) {  // assignment to a character(len=n) variable
  std::string r = s.substr(0, std::size_t(n));
  r.resize(std::size_t(n), ' ');
  return r;
}

// ---- units
struct FUnit {
  std::vector<std::string> rec;
  std::size_t pos = 0;
  bool open = false;
};
inline std::map<int, FUnit>& funits() {
  static std::map<int, FUnit> m;
  return m;
}
inline int fio_new_unit() {
  static int next = 60;
  return next++;
}
inline bool fio_exists(const std::string& file) {
  std::ifstream f(frt_rtrim(file));
  return f.good();
}
// returns iostat (0 = ok)
inline int fio_open(int unit, const std::string& file) {
  std::ifstream f(frt_rtrim(file));
  if (!f.good()) return 2;
  FUnit u;
  std::string line;
  while (std::getline(f, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    u.rec.push_back(line);
  }
  u.open = true;
  funits()[unit] = std::move(u);
  return 0;
}
inline void fio_close(int unit) { funits().erase(unit); }
inline void fio_rewind(int unit) { funits().at(unit).pos = 0; }
inline void fio_backspace(int unit) {
  auto& u = funits().at(unit);
  if (u.pos > 0) --u.pos;
}

// ---- one READ statement
class FRead {
 public:
  // external unit
  explicit FRead(int unit, const std::string& fmt = "*") : u_(&funits().at(unit)), list_(fmt == "*") {
    if (!list_) parse_fmt(fmt);
    start();
  }
  // internal (character) unit
  explicit FRead(const std::string& internal, const std::string& fmt) : list_(fmt == "*") {
    own_.rec.push_back(internal);
    u_ = &own_;
    if (!list_) parse_fmt(fmt);
    start();
  }

  template <class T>
  void get(T& x) {
    if (err_) return;
    if (list_) get_ld(x);
    else get_fmt(x);
  }
  // end of the statement: returns iostat (0 ok, -1 end of file, >0 error)
  int finish() {
    if (!list_ && !err_) run_ctl(true);  // trailing X and / descriptors
    if (!err_) ++u_->pos;
    return err_;
  }

 private:
  struct Tok { char k; int n; int w; };  // k: 'X' skip n, '/' n, 'A' w, 'I' w, 'F' w
  FUnit own_;
  FUnit* u_;
  bool list_;
  std::vector<Tok> toks_;
  std::size_t ti_ = 0;
  std::string cur_;
  std::size_t col_ = 0;
  bool have_ = false;
  int err_ = 0;

  void start() { load(); }
  void load() {
    if (u_->pos >= u_->rec.size()) { err_ = -1; have_ = false; return; }
    cur_ = u_->rec[u_->pos];
    col_ = 0;
    have_ = true;
  }
  void next_record() {
    ++u_->pos;
    load();
  }

  void parse_fmt(const std::string& f) {
    std::string s;
    for (char c : f) if (c != ' ') s.push_back(char(std::tolower(c)));
    if (s.size() >= 2 && s.front() == '(' && s.back() == ')') s = s.substr(1, s.size() - 2);
    // format reversion restarts at the last top-level group (with its repeat count), if there is one
    std::size_t cut = std::string::npos;
    {
      int depth = 0;
      for (std::size_t k = 0; k < s.size(); ++k) {
        if (s[k] == '(') { if (depth == 0) cut = k; ++depth; }
        else if (s[k] == ')') --depth;
      }
      if (cut != std::string::npos)
        while (cut > 0 && std::isdigit((unsigned char)s[cut - 1])) --cut;
    }
    if (cut == std::string::npos) {
      parse_part(s);
      revert_ = 0;
    } else {
      parse_part(s.substr(0, cut));
      revert_ = toks_.size();
      parse_part(s.substr(cut));
    }
  }
  std::size_t revert_ = 0;

  void parse_part(std::string s) {
    // expand repeated groups: n(...) -> (...) written n times
    for (;;) {
      std::size_t open = std::string::npos;
      for (std::size_t k = 0; k < s.size(); ++k) if (s[k] == '(') { open = k; break; }
      if (open == std::string::npos) break;
      std::size_t close = open + 1;
      int depth = 1;
      while (close < s.size() && depth > 0) { if (s[close] == '(') ++depth; else if (s[close] == ')') --depth; if (depth > 0) ++close; }
      std::size_t ds = open;
      while (ds > 0 && std::isdigit((unsigned char)s[ds - 1])) --ds;
      const int rep = ds < open ? std::atoi(s.substr(ds, open - ds).c_str()) : 1;
      const std::string inner = s.substr(open + 1, close - open - 1);
      std::string ex;
      for (int q = 0; q < rep; ++q) ex += (q ? "," : "") + inner;
      s = s.substr(0, ds) + ex + s.substr(close + 1);
    }
    std::size_t i = 0;
    auto num = [&]() { int n = 0; bool any = false; while (i < s.size() && std::isdigit((unsigned char)s[i])) { n = n * 10 + (s[i] - '0'); ++i; any = true; } return any ? n : -1; };
    while (i < s.size()) {
      if (s[i] == ',') { ++i; continue; }
      if (s[i] == '/') { toks_.push_back({'/', 1, 0}); ++i; continue; }
      if (s[i] == ':') { toks_.push_back({':', 0, 0}); ++i; continue; }
      if (s[i] == 't' && i + 1 < s.size() && std::isdigit((unsigned char)s[i + 1])) {
        ++i;
        int n = num();
        toks_.push_back({'T', n, 0});
        continue;
      }
      int n = num();
      if (i >= s.size()) break;
      char c = s[i++];
      if (c == 'x') { toks_.push_back({'X', n < 0 ? 1 : n, 0}); continue; }
      if (c == 'p') continue;  // scale factor (ignored on input without exponent)
      if (c == '/') { for (int k = 0; k < (n < 0 ? 1 : n); ++k) toks_.push_back({'/', 1, 0}); continue; }
      if (c == 'a' || c == 'i' || c == 'f' || c == 'e' || c == 'd' || c == 'g') {
        int w = num();
        if (i < s.size() && s[i] == '.') { ++i; num(); }
        if (i < s.size() && s[i] == 'e') { ++i; num(); }
        char k = c == 'a' ? 'A' : c == 'i' ? 'I' : 'F';
        for (int r = 0; r < (n < 0 ? 1 : n); ++r) toks_.push_back({k, 1, w});
        continue;
      }
      throw std::runtime_error("fio: unsupported format descriptor '" + std::string(1, c) + "'");
    }
  }

  // process X and / tokens up to the next data descriptor; at the end of the statement (final) also those after it
  void run_ctl(bool final) {
    while (ti_ < toks_.size() && (toks_[ti_].k == 'X' || toks_[ti_].k == '/' || toks_[ti_].k == 'T' || toks_[ti_].k == ':')) {
      const Tok t = toks_[ti_++];
      if (t.k == ':') { if (final) { ti_ = toks_.size(); return; } continue; }
      if (t.k == 'X') col_ += std::size_t(t.n);
      else if (t.k == 'T') col_ = std::size_t(t.n - 1);
      else next_record();
      if (err_) return;
    }
    (void)final;
  }
  const Tok* next_data() {
    run_ctl(false);
    if (ti_ >= toks_.size()) {
      // format exhausted with items left: reuse it from the start on a new record
      bool any = false;
      for (auto& t : toks_) if (t.k == 'A' || t.k == 'I' || t.k == 'F') any = true;
      if (!any) { err_ = 1; return nullptr; }
      next_record();
      ti_ = revert_;
      run_ctl(false);
    }
    return &toks_[ti_++];
  }
  std::string field(int w) {
    std::string r;
    for (int k = 0; k < w; ++k) r.push_back(col_ + std::size_t(k) < cur_.size() ? cur_[col_ + std::size_t(k)] : ' ');
    col_ += std::size_t(w);
    return r;
  }

  void get_fmt(std::string& x) {
    const Tok* t = next_data();
    if (!t || err_) return;
    if (t->k != 'A') { err_ = 1; return; }
    x = t->w < 0 ? fsub_from(cur_, int(col_) + 1) : field(t->w);
    if (t->w < 0) col_ = cur_.size();
  }
  void get_fmt(int& x) {
    const Tok* t = next_data();
    if (!t || err_) return;
    if (t->k != 'I') { err_ = 1; return; }
    std::string f = frt_rtrim(field(t->w));
    char* e = nullptr;
    long v = std::strtol(f.c_str(), &e, 10);
    if (e == f.c_str() && !f.empty()) { err_ = 1; return; }
    x = int(v);
  }
  void get_fmt(double& x) {
    const Tok* t = next_data();
    if (!t || err_) return;
    std::string f = frt_rtrim(field(t->w));
    for (auto& c : f) if (c == 'd' || c == 'D') c = 'e';
    x = std::strtod(f.c_str(), nullptr);
  }
  void get_fmt(lg&) { err_ = 1; }

  // list-directed: tokens separated by blanks, commas or slashes; may continue on the next records
  bool token(std::string& out) {
    for (;;) {
      if (!have_) { if (!err_) err_ = -1; return false; }
      while (col_ < cur_.size() && (cur_[col_] == ' ' || cur_[col_] == '\t' || cur_[col_] == ',')) ++col_;
      if (col_ >= cur_.size()) {
        next_record();
        if (err_) return false;
        continue;
      }
      break;
    }
    std::size_t b = col_;
    if (cur_[b] == '\'' || cur_[b] == '"') {
      const char q = cur_[b];
      std::size_t e = b + 1;
      while (e < cur_.size() && cur_[e] != q) ++e;
      out = cur_.substr(b + 1, e - b - 1);
      col_ = e < cur_.size() ? e + 1 : e;
      return true;
    }
    std::size_t e = b;
    while (e < cur_.size() && cur_[e] != ' ' && cur_[e] != '\t' && cur_[e] != ',') ++e;
    out = cur_.substr(b, e - b);
    col_ = e;
    return true;
  }
  void get_ld(int& x) {
    std::string t;
    if (!token(t)) return;
    char* e = nullptr;
    long v = std::strtol(t.c_str(), &e, 10);
    if (e == t.c_str() || *e != '\0') { err_ = 1; return; }
    x = int(v);
  }
  void get_ld(double& x) {
    std::string t;
    if (!token(t)) return;
    for (auto& c : t) if (c == 'd' || c == 'D') c = 'e';
    char* e = nullptr;
    double v = std::strtod(t.c_str(), &e);
    if (e == t.c_str() || *e != '\0') { err_ = 1; return; }
    x = v;
  }
  void get_ld(std::string& x) {
    std::string t;
    if (!token(t)) return;
    x = t;
  }
  void get_ld(lg& x) {
    std::string t;
    if (!token(t)) return;
    std::string u;
    for (char c : t) u.push_back(char(std::tolower(c)));
    if (u == "t" || u == ".true." || u == ".t.") x = 1;
    else if (u == "f" || u == ".false." || u == ".f.") x = 0;
    else err_ = 1;
  }
};

}  // namespace lfric::physics
