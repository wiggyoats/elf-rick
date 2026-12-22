// Which diagnostics a run asks for, and which of them the port writes.
//
// The diagnostic files are read from the XML as XIOS reads it (iodef.xml beside the configuration and the files its definitions name with
// src), because the port has to know, before the run, every field that a file would lack. A field the port does not write is refused by name
// at the start (refuse_unported_diagnostics): XIOS would write the file without values for it and say nothing.
#pragma once

#include <map>
#include <string>
#include <vector>

#include "infrastructure/config.hpp"
#include "infrastructure/namelist.hpp"

namespace gungho_model {

struct RequestedDiagnostic {
  std::string id;                 // the field in the file
  std::vector<std::string> sent;  // the fields the model sends for it: `id`, or those its definition refers to or computes it from
  double period;                  // seconds between the samples
  double offset;                  // from the first step to the first sample (XIOS freq_offset)
  bool needs(const std::string& diagnostic) const;
  bool at(double time, double dt) const;  // whether it is sampled at a model time (seconds since the start, at the end of a step)
};

struct DiagnosticFile {
  std::string id;
  double period;  // output_freq, seconds
  std::vector<RequestedDiagnostic> fields;
};

// The output files that are enabled in the XML of the configuration at config_path (the main diagnostic file, when it is active, with the
// output frequency &io diagnostic_frequency gives it).
std::vector<DiagnosticFile> read_diagnostic_files(const std::string& config_path, const lfric::Config::Io& io, double dt);

// A diagnostic the port writes: table in diagnostic_table.inc
struct PortedDiagnostic {
  const char* id;
  const char* site;   // where it is written: the Fortran's output routine, by a short name
  const char* field;  // the field of the physics store that is written as it is, or "" for a diagnostic with code of its own
};
const std::vector<PortedDiagnostic>& ported_diagnostics();

// Whether the port writes the diagnostic wherever the Fortran, with this configuration, sends it
bool diagnostic_ported(const std::string& id, const lfric::NamelistFile& nml, bool um_physics);

// Whether the diagnostic's values come from code that has not been compared with the Fortran: table in unverified_diagnostics.inc
bool diagnostic_unverified(const std::string& id, const lfric::NamelistFile& nml);

// Stops with the names of the diagnostics that a file of this run asks for and the port does not write, or writes from code that has not been
// compared with the Fortran (LFRIC_UNVERIFIED=1 lets these through, with a warning). The files are those of &io
// diag_active_files, and any other enabled file whose first output falls within the run.
void refuse_unported_diagnostics(const std::string& config_path, const lfric::Config& config, double dt, bool um_physics);

}  // namespace gungho_model
