// The diagnostics a run asks for: see diagnostic_requests.hpp.
#include "applications/gungho_model/diagnostic_requests.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>

#include "infrastructure/log.hpp"

namespace gungho_model {

namespace {

// One tag of an XML file, with the text up to the next one. The files are plain: no CDATA or entities matter here.
struct Tag {
  std::string name, text;
  std::map<std::string, std::string> attributes;
  bool closing = false, self_closing = false;
  std::string get(const std::string& key) const {
    const auto it = attributes.find(key);
    return it == attributes.end() ? "" : it->second;
  }
  bool disabled() const {
    std::string v = get("enabled");
    for (char& c : v) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return v == ".false." || v == "false";
  }
};

std::vector<Tag> read_tags(const std::string& path) {
  std::ifstream in(path);
  std::vector<Tag> tags;
  if (!in) return tags;  // (XIOS reports a missing file itself)
  std::stringstream ss;
  ss << in.rdbuf();
  const std::string s = ss.str();
  std::size_t i = 0;
  while ((i = s.find('<', i)) != std::string::npos) {
    if (s.compare(i, 4, "<!--") == 0) {
      i = s.find("-->", i + 4);
      if (i == std::string::npos) break;
      i += 3;
      continue;
    }
    if (i + 1 < s.size() && (s[i + 1] == '?' || s[i + 1] == '!')) {
      i = s.find('>', i);
      if (i == std::string::npos) break;
      continue;
    }
    Tag t;
    ++i;
    if (i < s.size() && s[i] == '/') t.closing = true, ++i;
    while (i < s.size() && !std::isspace(static_cast<unsigned char>(s[i])) && s[i] != '>' && s[i] != '/') t.name += s[i++];
    while (i < s.size() && s[i] != '>') {
      if (s[i] == '/') {
        t.self_closing = true;
        ++i;
      } else if (std::isspace(static_cast<unsigned char>(s[i]))) {
        ++i;
      } else {
        std::string key, value;
        while (i < s.size() && s[i] != '=' && s[i] != '>' && s[i] != '/' && !std::isspace(static_cast<unsigned char>(s[i]))) key += s[i++];
        while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
        if (i < s.size() && s[i] == '=') {
          ++i;
          while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
          if (i < s.size() && (s[i] == '"' || s[i] == '\'')) {
            const char quote = s[i++];
            while (i < s.size() && s[i] != quote) value += s[i++];
            if (i < s.size()) ++i;
          }
        }
        if (key.empty()) ++i;  // (a stray '=')
        else t.attributes[key] = value;
      }
    }
    if (i < s.size()) t.text = s.substr(i + 1, s.find('<', i) - i - 1);
    tags.push_back(std::move(t));
  }
  return tags;
}

// An XIOS duration of one unit ("6h", "1ts", "10mi", "1d"), in seconds; negative when it is something else
double duration(const std::string& text, const double dt) {
  std::size_t n = 0;
  while (n < text.size() && (std::isdigit(static_cast<unsigned char>(text[n])) || text[n] == '.')) ++n;
  if (n == 0) return -1.0;
  const double value = std::stod(text.substr(0, n));
  const std::string unit = text.substr(n);
  if (unit == "ts") return value * dt;
  if (unit == "s") return value;
  if (unit == "mi") return value * 60.0;
  if (unit == "h") return value * 3600.0;
  if (unit == "d") return value * 86400.0;
  if (unit == "mo") return value * 86400.0 * 30.0;  // (only compared with the length of a run)
  if (unit == "y") return value * 86400.0 * 360.0;
  return -1.0;
}

// The fields an XIOS expression names ("$DT * convection__conv_rain"): its identifiers, without variables ($) and the e of a number
std::vector<std::string> operands(const std::string& text) {
  std::vector<std::string> out;
  for (std::size_t i = 0; i < text.size();) {
    const auto word = [&](const std::size_t k) { return std::isalnum(static_cast<unsigned char>(text[k])) || text[k] == '_'; };
    if (!word(i) && text[i] != '$') {
      ++i;
      continue;
    }
    const std::size_t from = i++;
    while (i < text.size() && word(i)) ++i;
    if (std::isalpha(static_cast<unsigned char>(text[from]))) out.push_back(text.substr(from, i - from));
  }
  return out;
}

// The sampling attributes a field takes from its group unless it has its own
struct Sampling {
  std::string operation, freq_op, freq_offset;
  bool enabled = true;
  Sampling inner(const Tag& t) const {
    Sampling s = *this;
    if (!t.get("operation").empty()) s.operation = t.get("operation");
    if (!t.get("freq_op").empty()) s.freq_op = t.get("freq_op");
    if (!t.get("freq_offset").empty()) s.freq_offset = t.get("freq_offset");
    if (t.disabled()) s.enabled = false;
    return s;
  }
};

struct Reader {
  std::string dir;
  const lfric::Config::Io& io;
  double dt;
  std::vector<DiagnosticFile> files;
  std::map<std::string, std::vector<std::string>> made_of;  // field definitions: id -> its field_ref, or the operands of its expression

  void read(const std::string& path, const int depth) {
    if (depth > 8) throw std::runtime_error("diagnostics: the XML files include one another: " + path);
    DiagnosticFile* file = nullptr;
    std::vector<Sampling> group;
    for (const Tag& t : read_tags(path)) {
      if (!t.closing && t.name.size() > 11 && t.name.compare(t.name.size() - 11, 11, "_definition") == 0 && !t.get("src").empty()) {
        const std::string src = t.get("src");
        read(src[0] == '/' ? src : dir + src, depth + 1);
        continue;
      }
      if (t.name == "file") {
        file = nullptr;
        group.clear();
        if (t.closing || t.self_closing || t.disabled() || t.get("mode") == "read") continue;
        double period = duration(t.get("output_freq"), dt);
        // (register_diagnostics_file gives the main file the namelist's frequency)
        if (t.get("id") == "lfric_diag" && active(t.get("id"))) period = io.diagnostic_frequency * dt;
        if (period <= 0.0) continue;
        files.push_back({t.get("id"), period, {}});
        file = &files.back();
        group.push_back({});
      } else if (t.name == "field_group" && file) {
        if (t.closing) {
          if (group.size() > 1) group.pop_back();
        } else if (!t.self_closing) {
          group.push_back(group.back().inner(t));
        }
      } else if (t.name == "field" && !t.closing) {
        const std::string id = t.get("id"), ref = t.get("field_ref");
        if (!file) {
          std::vector<std::string> from = operands(t.self_closing ? "" : t.text);
          if (from.empty() && !ref.empty()) from = {ref};
          if (!id.empty() && !from.empty()) made_of[id] = from;
          continue;
        }
        const Sampling s = group.back().inner(t);
        if (!s.enabled || (ref.empty() && id.empty())) continue;
        // An operation over time takes a sample every freq_op (by default every step); instant and once at the output times. The first sample is
        // freq_offset after the first step, by default the last step of the first interval.
        const bool over_time = s.operation == "average" || s.operation == "maximum" || s.operation == "minimum" || s.operation == "accumulate";
        double period = duration(s.freq_op, dt);
        if (!over_time) period = file->period;
        else if (period <= 0.0) period = dt;
        const double offset = over_time && !s.freq_offset.empty() ? std::max(0.0, duration(s.freq_offset, dt)) : period - dt;
        file->fields.push_back({ref.empty() ? id : ref, {}, period, offset});
      }
    }
  }

  void sent_for(const std::string& id, std::vector<std::string>& out, const int depth) const {
    const auto it = made_of.find(id);
    if (it == made_of.end() || depth > 16) {
      if (std::find(out.begin(), out.end(), id) == out.end()) out.push_back(id);
      return;
    }
    for (const std::string& from : it->second) sent_for(from, out, depth + 1);
  }

  bool active(const std::string& id) const {
    return io.write_diag && std::find(io.diag_active_files.begin(), io.diag_active_files.end(), id) != io.diag_active_files.end();
  }
};

}  // namespace

bool RequestedDiagnostic::at(const double time, const double dt) const {
  const double since = time - dt - offset;
  return since >= 0.0 && std::fmod(since, period) == 0.0;
}

bool RequestedDiagnostic::needs(const std::string& diagnostic) const { return std::find(sent.begin(), sent.end(), diagnostic) != sent.end(); }

std::vector<DiagnosticFile> read_diagnostic_files(const std::string& config_path, const lfric::Config::Io& io, const double dt) {
  const auto slash = config_path.find_last_of('/');
  Reader r{slash == std::string::npos ? "" : config_path.substr(0, slash + 1), io, dt, {}, {}};
  r.read(r.dir + "iodef.xml", 0);
  for (DiagnosticFile& f : r.files)
    for (RequestedDiagnostic& d : f.fields) r.sent_for(d.id, d.sent, 0);
  return std::move(r.files);
}

const std::vector<PortedDiagnostic>& ported_diagnostics() {
  static const std::vector<PortedDiagnostic> table = {
#include "applications/gungho_model/diagnostic_table.inc"
  };
  return table;
}

bool diagnostic_ported(const std::string& id, const lfric::NamelistFile& nml, const bool um_physics) {
  // not sent by the Fortran either: the mixing ratios of a dry run
  static const std::set<std::string> mixing_ratios = {"m_v", "m_cl", "m_r", "m_s", "m_g", "m_ci"};
  if (mixing_ratios.count(id.rfind("init_", 0) == 0 ? id.substr(5) : id) && nml.get_string("formulation", "moisture_formulation", "dry") == "dry") return true;
  // the GLOMAP climatology's own fields on the aerosol mesh: their XIOS grid is the prime mesh's
  const bool aerosol_mesh = nml.get_string("section_choice", "aerosol", "none") == "um" && nml.get_logical("multires_coupling", "coarse_rad_aerosol", false);
  bool ported = false;
  for (const PortedDiagnostic& p : ported_diagnostics()) {
    if (id != p.id) continue;
    const std::string site = p.site;
    if (site == "glomap_prime_mesh" && aerosol_mesh) return false;
    // (Schemes that replace one another, such as the convection's, send some ids in common: the table has the sites of each, so that an id with
    // a site is written by the scheme in use or, as in the Fortran, by none.)
    if ((site == "derived" || site == "external_forcing") && !um_physics) continue;  // (the idealised physics alone: its derived fields are not written)
    ported = true;
  }
  return ported;
}

bool diagnostic_unverified(const std::string& id, const lfric::NamelistFile& nml) {
  static const struct { const char *id, *cv_scheme; } table[] = {
#include "applications/gungho_model/unverified_diagnostics.inc"
  };
  for (const auto& u : table)
    if (id == u.id && (!*u.cv_scheme || nml.get_string("convection", "cv_scheme", "gregory_rowntree") == u.cv_scheme)) return true;
  return false;
}

void refuse_unported_diagnostics(const std::string& config_path, const lfric::Config& config, const double dt, const bool um_physics) {
  const lfric::Config::Io& io = config.io;
  if (!io.write_diag || !io.use_xios_io) return;
  const lfric::NamelistFile nml(config_path);
  const double run = (config.time.timestep_end - config.time.timestep_start + 1) * dt;
  std::set<std::string> missing, unverified;
  for (const DiagnosticFile& f : read_diagnostic_files(config_path, io, dt)) {
    const bool active = std::find(io.diag_active_files.begin(), io.diag_active_files.end(), f.id) != io.diag_active_files.end();
    if (!active && f.period > run) continue;
    for (const RequestedDiagnostic& d : f.fields)
      for (const std::string& sent : d.sent) {
        if (sent.rfind("init_", 0) == 0 && !io.write_initial) continue;  // (sent at the initialisation step only)
        const std::string name = d.id + (sent == d.id ? "" : " (needs " + sent + ")") + " in " + f.id;
        if (!diagnostic_ported(sent, nml, um_physics)) missing.insert(name);
        else if (diagnostic_unverified(sent, nml)) unverified.insert(name);
      }
  }
  if (missing.empty()) {
    if (unverified.empty()) return;
    std::string names;
    for (const std::string& u : unverified) names += "\n  " + u;
    const char* const allowed = std::getenv("LFRIC_UNVERIFIED");
    if (!allowed || std::string(allowed) != "1")
      throw std::runtime_error("the output files ask for " + std::to_string(unverified.size()) +
                               " diagnostics whose code has not been compared with the Fortran (LFRIC_UNVERIFIED=1 writes them all the same; or take them "
                               "out of the files or set write_diag=.false.):" + names);
    lfric::log_event("LFRIC_UNVERIFIED=1: diagnostics not compared with the Fortran:" + names, lfric::LogLevel::Warning);
    return;
  }
  std::string message = "the output files ask for " + std::to_string(missing.size()) +
                        " diagnostics that the port does not write (DIAGNOSTIC_AUDIT.md); take them out of the files or set write_diag=.false.:";
  for (const std::string& m : missing) message += "\n  " + m;
  throw std::runtime_error(message);
}

}  // namespace gungho_model
