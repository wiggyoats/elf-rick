// Model output behind a thin interface. The model asks whether a
// diagnostic is wanted this step and hands over fields; what happens to
// them (today XIOS, writing UGRID NetCDF as LFRic does) is the backend's
// business. Another backend (ADIOS2, plain NetCDF) can be added without
// touching the science code.
#pragma once

#include <map>
#include <memory>
#include <utility>
#include <string>
#include <vector>

#include "components/driver/coordinates.hpp"
#include "infrastructure/field.hpp"

namespace lfric::io {

class Output {
 public:
  virtual ~Output() = default;
  // Moves the output clock to a model time step (1 is the first).
  virtual void advance(int timestep) = 0;
  // Whether a field with this id is written at the current step
  // (diagnostic_to_be_sampled).
  virtual bool is_active(const std::string& id) = 0;
  // Whether an enabled output file takes this field at the current step, whatever diag_always_on_sampling says (a field that
  // the model computes and writes but no file lists is dropped by XIOS).
  virtual bool in_output_file(const std::string& id) { return is_active(id); }
  // Writes the owned values of a field, level by level.
  virtual void write(const std::string& id, const Field& field) = 0;
  // Writes a field of the physics store that has no lfric::Field: `values` holds hdim owned columns of vdim values each (the
  // column's block as the Fortran field holds it: ndata times the levels), as write_field_generic sends them.
  virtual void write_columns(const std::string& id, const double* values, int vdim, int hdim) = 0;
  // An io_value (checkpoint_write_r_def_value / _integer_value): `n` values of a field on an axis, sent as a (1, n) array.
  virtual void write_values(const std::string& id, const double* values, int n) = 0;
  // Flushes and closes everything.
  virtual void finalise() = 0;

  // Reading (lfric_xios_read_mod). The files are registered with the context before its definition closes
  // (XiosSetup::read_files); the reads come after.
  // xios_recv_field of a rank-1 array of n values: the rank's own part of the field, as XIOS lays it out.
  virtual std::vector<double> recv(const std::string& id, int n) = 0;
  // read_field_generic: the owned dofs of `field`, level by level in the file, put back into column order
  // (inverse_format_field, the missing-data marker to RMDI), then post_read: dirty halos, and a depth-1 halo
  // exchange for a horizontally continuous space.
  void read_field(const std::string& id, const Field& field);
  // read_field_generic for a field of the physics store: `values` gets hdim owned columns of vdim values each.
  void read_columns(const std::string& id, double* values, int vdim, int hdim);
  // XIOS's view of the definitions: whether an id names a field, a domain's local size, an axis's global size, a
  // field's axis_ref (empty if none).
  virtual bool field_valid(const std::string& id) = 0;
  virtual int domain_ni(const std::string& id) = 0;
  virtual int axis_n_glo(const std::string& id) = 0;
  virtual std::vector<double> axis_values(const std::string& id) = 0;  // get_axis_dimension and get_axis_values (lfric_xios_diag_mod)
  virtual std::string field_axis_ref(const std::string& id) = 0;
  virtual bool on_legacy_domain(const std::string& id) = 0;  // its domain_ref is one of the "legacy_" ones

  // A file read in an XIOS context of its own, as iau_multifile_io does: the context `context_id` is initialised (a step
  // calendar starting at zero at the model clock's step `clock_step`, the prime mesh's domains and vertical axes), the
  // file `file_id` registered at `path` with the given fields (each made in code on its space's grid, operation once),
  // the definition closed (which reads every field into its Field, read_field_generic), the context finalised, and the
  // main context made current again.
  struct ContextField {
    std::string id;
    const Field* field;
  };
  virtual void read_in_context(const std::string& context_id, const std::string& file_id, const std::string& path,
                               int clock_step, const std::vector<ContextField>& fields) = 0;
};

// What the XIOS backend needs to set itself up: a port of the arguments of
// lfric_xios_context%initialise and of the &time and &io namelists.
struct XiosSetup {
  std::string client_id;     // the model name, as passed to xios_initialize
  std::string context_id;    // the XIOS context in iodef.xml
  std::string calendar_type, calendar_origin, calendar_start;  // &time
  double seconds_per_step = 0.0;
  int first_step = 1;                        // the model clock's first step
  std::string file_convention = "UGRID";     // &io file_convention
  std::string file_version = "vn3.2_dev";    // LFRic's file format version string
  // Register the XML's file lfric_initial under that name (init_gungho_files, unless a checkpoint is read).
  bool initial_file = false;
  // The diagnostic files to register (&io diag_active_files), each written
  // every diagnostic_frequency steps.
  std::vector<std::string> diag_files;
  std::string diag_main_file = "lfric_diag";
  int diagnostic_frequency = 1;
  bool diag_always_on_sampling = false;
  // Set before the context definition closes (lfric_atm's
  // sync_multidata_field_dimensions and sync_time_dimensions): the sizes of
  // the multidata axes, and the begin and size of the surface-tile zoom axes.
  // Ids not in the XML are skipped, as the Fortran tolerates missing axes.
  std::vector<std::pair<std::string, int>> axis_dimensions;
  // The checkpoint files written (gungho_setup_io's files and the persistor's fields): each is an XIOS file `id` (the
  // checkpoint's stem name's last part and its step) named `path` (.nc), output every `step` steps, and holds a copy of
  // the dictionary field of each name in `fields`, in order, with the id `id_name`. Written by write().
  struct CheckpointFile {
    std::string id, path;
    int step = 0;
    std::vector<std::string> fields;
  };
  std::vector<CheckpointFile> checkpoint_files;
  struct ZoomAxis {
    std::string id;
    int begin = 0, n = 0;
  };
  std::vector<ZoomAxis> zoom_axes;
  // The files read (init_gungho_files' FILE_MODE_READ entries, in its order): an XIOS file `id` of the XML named `path`
  // (without .nc), with the frequency `freq_ts` in steps if the model sets one (else the XML's), its fields in the group
  // `field_group_id` (empty: `id` + "_field_group"), and the CF convention if `cf` (else the XML's, else UGRID).
  struct ReadFile {
    std::string id, path;
    int freq_ts = -999;
    std::string field_group_id;
    bool cf = false;
  };
  std::vector<ReadFile> read_files;
  // The other meshes whose domains a file is read on (init_xios_mesh of a mesh that is not the prime mesh), by mesh name.
  struct ExtraMesh {
    std::string name;
    const Meshes* meshes = nullptr;
    const Coordinates* coordinates = nullptr;
  };
  std::vector<ExtraMesh> extra_meshes;
  // The persistor's restart fields (add_field with mode RESTARTING): a copy "restart_<name>" of each dictionary field, in
  // the file lfric_checkpoint_read.
  std::vector<std::string> restart_fields;
  // The checkpoint fields, written and read, that are on a legacy domain (handle_legacy_fields): name to domain.
  std::map<std::string, std::string> legacy_checkpoint_fields;
};

// True when the port was built with XIOS.
bool have_xios();

// Initialises XIOS and a context with the mesh's UGRID domains and the
// vertical axes, and registers the files (ports of lfric_xios_initialise,
// init_xios_calendar, init_xios_dimensions and setup_xios_files).
std::unique_ptr<Output> make_xios_output(const XiosSetup& setup, const Meshes& meshes,
                                         FunctionSpaceCollection& spaces, const Coordinates& coordinates);

}  // namespace lfric::io
