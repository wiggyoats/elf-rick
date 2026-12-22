// The fields of lfric_atm's physics, held as plain host arrays laid out per
// column as the Fortran lays them out on one process (1-based dofmaps: cell
// c, level k of a W3 field is value (c - 1) * nlayers + k), and the machinery
// that calls the ported physics kernels (interfaces/*/kernel) on them.
//
// A Fortran field collection's fields are held by name. A kernel call site
// (kcap::site_args) is filled from the store by the names the Fortran
// algorithm passes (atm_sites.inc, generated from the algorithms' .x90 by
// tools/gen_atm_sites.py); an algorithm that passes a field under another
// name (a dummy argument) gives an alias for the call.
#pragma once

#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

#include "infrastructure/field.hpp"
#include "infrastructure/function_space.hpp"
#include "infrastructure/namelist.hpp"
#include "support/kcap.hpp"
#include "support/resident.hpp"

namespace gungho_model::atm {

// A scalar argument of a kernel call.
struct Sc {
  enum Kind { Real, Int, Bool } kind = Real;
  double d = 0.0;
  std::int32_t i = 0;
  bool b = false;
  Sc() = default;
  Sc(double x) : kind(Real), d(x) {}
  Sc(int x) : kind(Int), i(x) {}
  Sc(bool x) : kind(Bool), b(x) {}
};

inline constexpr std::uint64_t snan_bits = 0x7ff4000000000000ULL;  // the reference build's fill for reals
inline constexpr std::int32_t imdi = -2147483647;                  // ... and for integers

struct Fld {
  std::string name;
  bool is_int = false;
  bool empty = false;  // an empty field holds a single value
  std::shared_ptr<const lfric::FunctionSpace> fs;  // the model's space (3D or 2D mesh); null for an empty field
  int ndata = 1;       // values per dof (multidata fields)
  int ndf = 1;         // dofs of a cell the kernel sees (1 W3, 2 Wtheta, 6 W2, 12 W1)
  int nlay = 1;        // layers a kernel's nlayers argument gives (1 for a 2D field)
  lfric::physics::resident::ResidentArray r;  // managed memory on a CUDA build (device physics kernels); its accessors keep track of
                                              // the side that has the current values when LFRIC_RESIDENT is set (support/resident.hpp)
  std::vector<std::int32_t> i;
  std::size_t count() const { return is_int ? i.size() : r.size(); }
};

using Alias = std::map<std::string, std::string>;  // the Fortran actual argument -> the store's name

class Store {
 public:
  int ncells = 0;    // cells of the column mesh (owned and halo: the kernels' maps cover them all)
  int nowned = 0;    // the owned cells (last_edge_cell): where the PSy loops of the physics kernels stop
  int nhalo1 = 0;    // the cells to halo depth 1 (last_halo_cell(1))
  int nlayers = 0;   // layers of the model
  bool rad = false;  // the run has radiation (its band fields are allocated; layouts are a variant)
  // which variant of a field that is empty in some configurations the run has: 1 allocated, 0 empty, -1 as the first row
  std::function<int(const std::string&)> allocated;
  int nst = 11;      // surface tiles of the run (the layouts recorded for another number are not used)
  std::function<int(const std::string&)> axis_size;  // the run's size of a multidata axis (0: unknown)
  // The model's function space of a kind on its 3D or 2D (surface) mesh.
  std::function<std::shared_ptr<const lfric::FunctionSpace>(lfric::FsKind, bool twod)> get_space;
  const lfric::NamelistFile* config = nullptr;

  // Creates a field as the Fortran did for BOMEX (layout_table), filled with
  // the reference build's unset values.
  Fld& create(const std::string& name);
  // Puts a field made by hand into the store (named by its name).
  Fld& add(Fld f);
  // A new field with another's layout (copy_field_properties), unset.
  Fld& create_like(const std::string& name, const Fld& like);
  // A new real field on the 2D mesh with ndata values per cell (rad_tile_alg's albedos).
  Fld& create_2d(const std::string& name, int ndata);
  bool has(const std::string& name) const { return f_.count(name) > 0; }
  Fld& operator[](const std::string& name);
  void erase(const std::string& name) { f_.erase(name); }
  // Brings the field's halo cells up to date to depth 1 (halo_exchange; a no-op on one process).
  void halo_exchange(const std::string& name);

  // LFRIC_RESIDENT=check: compares both copies of every field (at the start of each step's physics and at the end of the run), so that
  // an unannounced write is found even if nothing reads the field again.
  void check_residency() const;

  // Sets every value (setval_c).
  static void setval(Fld& f, double v);
  static void setval(Fld& f, std::int32_t v);

  // Calls the kernel at call site `key`. Arguments of the call are the
  // Fortran actual arguments of the invoke (atm_sites.inc), found in the
  // store by their names (or `alias`), plus the scalars `sc` by the recorded
  // name. Per-cell kernels loop cells loop_start..loop_stop (default the owned cells).
  // The UM orographic drag kernel over the columns where sd_orog is above zero, one segment of one column each (the
  // PSy-lite loop of psykal_lite_phys_mod); the fields are named as the kernel's arguments.
  void orographic_drag(const std::map<std::string, std::string>& names, int gw_segment);
  void call(const std::string& key, const std::map<std::string, Sc>& sc = {}, const Alias& alias = {},
            int loop_stop = -1);

 private:
  std::map<std::string, Fld> f_;

  // The cells' dofmaps as the kernels get them (1-based, cell after cell), kept from the first call that needs each one.
  // A map is a function of the field's function space, its dofs per cell, its values per dof and the number of cells, and
  // of nothing else (fortran_map in atm_fields.cpp); those are the key. A FunctionSpace never changes its dofmap once it
  // is constructed (its set-up functions are private and only the constructor calls them), and an entry holds the space, so
  // its address, which is in the key, cannot come to belong to another one. A second mesh has its own spaces, and here
  // its own Store too. The entries live as long as the fields, which hold the same spaces.
  struct CellMap {
    std::shared_ptr<const lfric::FunctionSpace> fs;
    std::vector<std::int32_t> map;
    int stencil_size = 1;  // the cells of a cell's stencil in the map (the depth-1 region stencil)
  };
  using CellMapKey = std::tuple<const lfric::FunctionSpace*, int, int, int, bool>;  // space, ndf, ndata, ncells, stencil
  std::map<CellMapKey, CellMap> cell_maps_;
  const CellMap& cell_map(const Fld& f);
  const CellMap& stencil_map(const Fld& f);
};

double real_unset();

// The builtins the algorithms invoke, on whole fields (values in order).
void setval_X(Fld& x, const Fld& y);                  // x = y
void inc_X_plus_Y(Fld& x, const Fld& y);              // x = x + y
void X_plus_Y(Fld& z, const Fld& x, const Fld& y);    // z = x + y
void X_minus_Y(Fld& z, const Fld& x, const Fld& y);   // z = x - y
void X_times_Y(Fld& z, const Fld& x, const Fld& y);   // z = x * y
void X_divideby_Y(Fld& z, const Fld& x, const Fld& y);  // z = x / y
void inc_X_minus_bY(Fld& x, double b, const Fld& y);  // x = x - b y
void inc_a_times_X(double a, Fld& x);                 // x = a x
void inc_X_divideby_Y(Fld& x, const Fld& y);          // x = x / y
// enforce_lower_bound_kernel with the bound 0 on a single-valued 3D field: the whole columns of the owned cells, as the PSy loop
// (`if (x < 0) x = 0`, as the kernel: a NaN or a negative zero stays)
void clip_negative(Fld& f, int nowned);

// Values of the model's fields (the port's lfric::Field) in the store's
// layout: the cells' columns in order (a W2 field value for value).
void import_field(Fld& f, const lfric::Field& p, int ncells);
void export_field(const Fld& f, const lfric::Field& p, int ncells);

}  // namespace gungho_model::atm
