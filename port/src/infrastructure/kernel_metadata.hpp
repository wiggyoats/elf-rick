// Kernel metadata: the C++ form of LFRic's kernel argument metadata
// (meta_args, meta_funcs, gh_shape, operates_on), as described in the
// PSyclone "LFRic API" documentation.
//
// A kernel is a functor. It declares, as constexpr data, what each argument
// is, how it is accessed and on which function space it lives, and it has an
// operator() for one column (or one dof). psy::invoke (invoke.hpp) reads the
// metadata at compile time and supplies everything PSyclone's generated PSy
// layer would: loop bounds, colouring, halo exchanges, halo dirty/clean
// marks, dofmaps, stencil dofmaps and basis functions.
//
//   struct tracer_tutorial_diff_kernel {
//     static constexpr const char* name = "tracer_tutorial_diff";
//     static constexpr auto meta_args = psy::args(
//         psy::field(GH_REAL, GH_WRITE, Wtheta),
//         psy::field(GH_REAL, GH_READ, Wtheta, STENCIL(CROSS)),
//         psy::field(GH_REAL, GH_READ, Wtheta),
//         psy::field(GH_REAL, GH_READ, W2));
//     static constexpr auto operates_on = CELL_COLUMN;
//     LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& theta_inc,
//                                  const psy::in_stencil<>& theta_n, const psy::in<>& visc_h,
//                                  const psy::in<>& dx_at_w2) const;
//   };
//
// The names follow the Fortran (GH_REAL, GH_READ, ANY_SPACE(1), STENCIL(CROSS),
// ...) so a kernel's metadata can be checked line by line against its Fortran.
// What a kernel sees (the accessors, LFRIC_KERNEL) is in kernel.hpp.
#pragma once

#include <array>
#include <cstddef>

namespace lfric::psy {

// --- the data type of an argument (LFRic's GH_REAL, GH_INTEGER, GH_LOGICAL) -------------------

enum class DataType { Real, Integer, Logical };
inline constexpr DataType GH_REAL = DataType::Real, GH_INTEGER = DataType::Integer, GH_LOGICAL = DataType::Logical;

// --- argument access (LFRic's GH_READ ... GH_MAX) ------------------------------------------

enum class Access { Read, Write, ReadWrite, Inc, ReadInc, Sum, Min, Max };

inline constexpr Access GH_READ = Access::Read;
inline constexpr Access GH_WRITE = Access::Write;
inline constexpr Access GH_READWRITE = Access::ReadWrite;
inline constexpr Access GH_INC = Access::Inc;
inline constexpr Access GH_READINC = Access::ReadInc;
inline constexpr Access GH_SUM = Access::Sum;
inline constexpr Access GH_MIN = Access::Min;
inline constexpr Access GH_MAX = Access::Max;

constexpr bool is_reduction(Access a) { return a == Access::Sum || a == Access::Min || a == Access::Max; }
constexpr bool writes(Access a) { return a != Access::Read && !is_reduction(a); }
constexpr bool reads(Access a) {
  return a == Access::Read || a == Access::ReadWrite || a == Access::Inc || a == Access::ReadInc;
}

// --- function spaces as kernel metadata names them --------------------------------------------

struct SpaceId {
  enum Name { W0, W1, W2, W2H, W2V, W2broken, W2trace, W2Htrace, W2Vtrace, W3, Wtheta, Wchi, AnyW2,
              AnySpace, AnyDiscontinuousSpace };
  Name name;
  int n = 0;  // the number of ANY_SPACE_n / ANY_DISCONTINUOUS_SPACE_n
  constexpr bool operator==(const SpaceId&) const = default;
};

inline constexpr SpaceId W0{SpaceId::W0}, W1{SpaceId::W1}, W2{SpaceId::W2}, W2H{SpaceId::W2H}, W2V{SpaceId::W2V},
    W2broken{SpaceId::W2broken}, W2trace{SpaceId::W2trace}, W2Htrace{SpaceId::W2Htrace},
    W2Vtrace{SpaceId::W2Vtrace}, W3{SpaceId::W3}, Wtheta{SpaceId::Wtheta}, Wchi{SpaceId::Wchi},
    ANY_W2{SpaceId::AnyW2};
constexpr SpaceId ANY_SPACE(int n) { return {SpaceId::AnySpace, n}; }
constexpr SpaceId ANY_DISCONTINUOUS_SPACE(int n) { return {SpaceId::AnyDiscontinuousSpace, n}; }

// PSyclone's classes of space (LFRicConstants): a discontinuous space has no
// dof shared between cells. ANY_SPACE_n might be continuous, so it is treated
// as such (is_any_space tells it from a named continuous space where PSyclone
// does: iteration_space_arg); Wchi is read-only and treated as continuous.
constexpr bool is_discontinuous(SpaceId s) {
  switch (s.name) {
    case SpaceId::W3: case SpaceId::Wtheta: case SpaceId::W2V: case SpaceId::W2Vtrace: case SpaceId::W2broken:
    case SpaceId::AnyDiscontinuousSpace:
      return true;
    default:
      return false;
  }
}

constexpr bool is_any_space(SpaceId s) { return s.name == SpaceId::AnySpace; }

// --- stencils -----------------------------------------------------------------------------

enum class StencilShape { None, Cross, Cross2D, Region, X1D, Y1D };
inline constexpr StencilShape CROSS = StencilShape::Cross, CROSS2D = StencilShape::Cross2D,
                              REGION = StencilShape::Region, X1D = StencilShape::X1D, Y1D = StencilShape::Y1D;

struct Stencil {
  StencilShape shape = StencilShape::None;
  int extent = 0;  // 0: the algorithm gives the depth (psy::stencil(field, depth))
  constexpr bool operator==(const Stencil&) const = default;
};
constexpr Stencil STENCIL(StencilShape shape, int extent = 0) { return {shape, extent}; }

// --- one argument's metadata (LFRic's arg_type) ------------------------------------------------

enum class ArgType { Field, Operator, ColumnwiseOperator, Scalar };

// mesh_arg = GH_COARSE / GH_FINE: which of the two meshes of an inter-grid kernel a field is on.
enum class MeshArg { None, Coarse, Fine };
inline constexpr MeshArg GH_COARSE = MeshArg::Coarse, GH_FINE = MeshArg::Fine;

struct Arg {
  ArgType type;
  DataType data_type;
  Access access;
  SpaceId space{SpaceId::AnySpace, 0};     // fields; operators: the "to" space
  SpaceId from_space{SpaceId::AnySpace, 0};  // operators: the "from" space
  Stencil stencil{};
  int vector_size = 1;  // GH_FIELD*3
  MeshArg mesh = MeshArg::None;  // inter-grid kernels: the mesh the field is on
  bool array = false;            // GH_SCALAR_ARRAY: a scalar that is a rank-1 array (passed as psy::scalar_array)
};

// arg_type(GH_FIELD, data_type, access, space [, STENCIL(...)])
constexpr Arg field(DataType d, Access a, SpaceId s, Stencil st = {}) { return {ArgType::Field, d, a, s, s, st, 1}; }
// arg_type(GH_FIELD, data_type, access, space, mesh_arg = GH_COARSE or GH_FINE)
constexpr Arg field(DataType d, Access a, SpaceId s, MeshArg m) {
  Arg r{ArgType::Field, d, a, s, s, {}, 1};
  r.mesh = m;
  return r;
}
// arg_type(GH_FIELD, data_type, access, space, STENCIL(...), mesh_arg = GH_COARSE): a coarse field read through a stencil
constexpr Arg field(DataType d, Access a, SpaceId s, Stencil st, MeshArg m) {
  Arg r{ArgType::Field, d, a, s, s, st, 1};
  r.mesh = m;
  return r;
}
// arg_type(GH_FIELD*n, data_type, access, space [, STENCIL(...)])
template <int N>
constexpr Arg field_vector(DataType d, Access a, SpaceId s, Stencil st = {}) {
  return {ArgType::Field, d, a, s, s, st, N};
}
// arg_type(GH_OPERATOR, data_type, access, to_space, from_space)
constexpr Arg operator_(DataType d, Access a, SpaceId to, SpaceId from) {
  return {ArgType::Operator, d, a, to, from, {}, 1};
}
// arg_type(GH_COLUMNWISE_OPERATOR, data_type, access, to_space, from_space)
constexpr Arg columnwise_operator(DataType d, Access a, SpaceId to, SpaceId from) {
  return {ArgType::ColumnwiseOperator, d, a, to, from, {}, 1};
}
// arg_type(GH_SCALAR, data_type, access)
constexpr Arg scalar(DataType d, Access a) { return {ArgType::Scalar, d, a, {}, {}, {}, 1}; }
// arg_type(GH_SCALAR_ARRAY, data_type, access, 1): a rank-1 array of scalars, GH_READ only (PSyclone passes its
// extent as a separate integer argument, which the kernel sees as ScalarArray::size())
constexpr Arg scalar_array(DataType d, Access a) {
  Arg r{ArgType::Scalar, d, a, {}, {}, {}, 1};
  r.array = true;
  return r;
}

template <class... A>
constexpr auto args(A... a) {
  return std::array<Arg, sizeof...(A)>{a...};
}

// --- basis functions (LFRic's func_type, gh_shape) -------------------------------------------

struct Func {
  SpaceId space;
  bool basis = false;
  bool diff_basis = false;
};
enum class FuncKind { Basis, DiffBasis };
inline constexpr FuncKind GH_BASIS = FuncKind::Basis, GH_DIFF_BASIS = FuncKind::DiffBasis;

constexpr Func func(SpaceId s, FuncKind a) { return {s, a == FuncKind::Basis, a == FuncKind::DiffBasis}; }
constexpr Func func(SpaceId s, FuncKind a, FuncKind b) {
  return {s, a == FuncKind::Basis || b == FuncKind::Basis, a == FuncKind::DiffBasis || b == FuncKind::DiffBasis};
}
template <class... F>
constexpr auto funcs(F... f) {
  return std::array<Func, sizeof...(F)>{f...};
}

// gh_evaluator_targets = (/ Wtheta, ... /): the spaces whose nodal points an evaluator kernel is given basis
// functions at, as a kernel member `static constexpr auto gh_evaluator_targets = psy::spaces(Wtheta);`.
template <class... S>
constexpr auto spaces(S... s) {
  return std::array<SpaceId, sizeof...(S)>{s...};
}

// Where basis functions are evaluated. GH_EVALUATOR: at the nodal points of
// the space of the argument the kernel writes.
enum class Shape { None, Evaluator, QuadratureXYoZ, QuadratureFace, QuadratureEdge };
inline constexpr Shape GH_EVALUATOR = Shape::Evaluator, GH_QUADRATURE_XYoZ = Shape::QuadratureXYoZ,
                       GH_QUADRATURE_FACE = Shape::QuadratureFace, GH_QUADRATURE_EDGE = Shape::QuadratureEdge;

// gh_shape(2) = (/ GH_QUADRATURE_XYoZ, GH_QUADRATURE_face /): a kernel given basis functions on two quadrature
// rules, as `static constexpr auto gh_shape = psy::shapes(GH_QUADRATURE_XYoZ, GH_QUADRATURE_FACE);`.
struct Shapes {
  int n = 0;
  Shape s[2]{Shape::None, Shape::None};
  constexpr bool has(const Shape x) const {
    for (int i = 0; i < n; ++i)
      if (s[i] == x) return true;
    return false;
  }
};
constexpr Shapes shapes(const Shape a, const Shape b) { return Shapes{2, {a, b}}; }

// --- mesh and reference-element properties (LFRic's meta_mesh, meta_reference_element) -------------

// meta_mesh = mesh_data_type(adjacent_face): for each horizontal face of the cell, the face of the
// neighbouring cell that it is (zero-based here).
//
// LITE_CELL_STENCIL is not PSyclone's: it is the `cell_stencil` that psykal_lite_mod's hand-written invokes of the
// Helmholtz operator kernels build (the cell, then each horizontal neighbour that exists, in face order W, S, E, N,
// packed to the front; zero-based, -1 past the last), for kernels that read operators at their neighbours.
enum class MeshProperty { AdjacentFace, LiteCellStencil };
inline constexpr MeshProperty ADJACENT_FACE = MeshProperty::AdjacentFace;
inline constexpr MeshProperty LITE_CELL_STENCIL = MeshProperty::LiteCellStencil;

template <class... P>
constexpr auto mesh_properties(P... p) {
  return std::array<MeshProperty, sizeof...(P)>{p...};
}

// meta_reference_element = reference_element_data_type(outward_normals_to_horizontal_faces, ...): the unit normals
// of the faces of the reference cell.
enum class RefElementProperty {
  NormalsToHorizontalFaces, NormalsToVerticalFaces, NormalsToFaces,
  OutwardNormalsToHorizontalFaces, OutwardNormalsToVerticalFaces, OutwardNormalsToFaces
};
inline constexpr RefElementProperty NORMALS_TO_HORIZONTAL_FACES = RefElementProperty::NormalsToHorizontalFaces,
                                    NORMALS_TO_VERTICAL_FACES = RefElementProperty::NormalsToVerticalFaces,
                                    NORMALS_TO_FACES = RefElementProperty::NormalsToFaces,
                                    OUTWARD_NORMALS_TO_HORIZONTAL_FACES =
                                        RefElementProperty::OutwardNormalsToHorizontalFaces,
                                    OUTWARD_NORMALS_TO_VERTICAL_FACES =
                                        RefElementProperty::OutwardNormalsToVerticalFaces,
                                    OUTWARD_NORMALS_TO_FACES = RefElementProperty::OutwardNormalsToFaces;

template <class... P>
constexpr auto reference_element_properties(P... p) {
  return std::array<RefElementProperty, sizeof...(P)>{p...};
}

// --- what the kernel operates on ---------------------------------------------------------------

// HALO_CELL_COLUMN and OWNED_AND_HALO_CELL_COLUMN kernels loop over the halo cells (or the owned and the halo
// cells) out to a depth the algorithm gives as the last argument of the invoke, psy::halo_depth(n).
enum class OperatesOn { CellColumn, Dof, Domain, HaloCellColumn, OwnedAndHaloCellColumn };
inline constexpr OperatesOn CELL_COLUMN = OperatesOn::CellColumn, DOF = OperatesOn::Dof, DOMAIN = OperatesOn::Domain,
                            HALO_CELL_COLUMN = OperatesOn::HaloCellColumn,
                            OWNED_AND_HALO_CELL_COLUMN = OperatesOn::OwnedAndHaloCellColumn;

// Kernels called a column at a time.
constexpr bool is_cell_kernel(const OperatesOn on) {
  return on == OperatesOn::CellColumn || on == OperatesOn::HaloCellColumn || on == OperatesOn::OwnedAndHaloCellColumn;
}
// Kernels whose loop reaches a halo depth given by the algorithm.
constexpr bool is_halo_kernel(const OperatesOn on) {
  return on == OperatesOn::HaloCellColumn || on == OperatesOn::OwnedAndHaloCellColumn;
}

// --- reading a kernel's metadata ------------------------------------------------------------------

template <class K>
concept HasFuncs = requires { K::meta_funcs; };

template <class K>
constexpr auto kernel_funcs() {
  if constexpr (HasFuncs<K>)
    return K::meta_funcs;
  else
    return std::array<Func, 0>{};
}

// The spaces at whose nodal points an evaluator kernel is given its basis
// functions, in order (PSyclone's eval_targets): gh_evaluator_targets if the
// kernel has it, else the space of each argument it updates (an operator's
// "to" space), without repeats.
struct EvalTargets {
  std::array<SpaceId, 8> space{};
  int n = 0;
};

template <class K>
constexpr EvalTargets kernel_evaluator_targets() {
  EvalTargets t;
  const auto add = [&t](const SpaceId s) {
    for (int i = 0; i < t.n; ++i)
      if (t.space[i] == s) return;
    t.space[t.n++] = s;
  };
  if constexpr (requires { K::gh_evaluator_targets; }) {
    for (const SpaceId s : K::gh_evaluator_targets) add(s);
  } else {
    for (const Arg& a : K::meta_args)
      if ((a.type == ArgType::Field || a.type == ArgType::Operator) && writes(a.access)) add(a.space);
  }
  return t;
}

// An inter-grid kernel has fields with mesh_arg: it loops over the cells of the coarse mesh and is given the fine
// cells under each (PSyclone's is_intergrid).
template <class K>
constexpr bool is_intergrid() {
  for (const Arg& a : K::meta_args)
    if (a.mesh != MeshArg::None) return true;
  return false;
}

// The first argument on the coarse mesh (the loop's mesh) and the first on the fine mesh.
template <class K>
constexpr int intergrid_arg(const MeshArg which) {
  for (std::size_t i = 0; i < K::meta_args.size(); ++i)
    if (K::meta_args[i].mesh == which) return static_cast<int>(i);
  return -1;
}

// The kernel's shapes, in metadata order: none, one (gh_shape = GH_...) or two (gh_shape = psy::shapes(...)).
template <class K>
constexpr Shapes kernel_shapes() {
  if constexpr (requires { K::gh_shape; }) {
    if constexpr (std::is_same_v<std::remove_cv_t<decltype(K::gh_shape)>, Shapes>)
      return K::gh_shape;
    else
      return Shapes{1, {K::gh_shape, Shape::None}};
  } else {
    return Shapes{};
  }
}

// A kernel's only (or first) shape.
template <class K>
constexpr Shape kernel_shape() {
  return kernel_shapes<K>().s[0];
}

// LFRic's own PSyclone script (psyclone_tools.redundant_computation_setval)
// makes the setval_c built-in compute redundantly into the depth-1 halo; a
// DOF kernel opts into the same with this member.
template <class K>
constexpr int kernel_dof_halo_depth() {
  if constexpr (requires { K::redundant_halo_depth; })
    return K::redundant_halo_depth;
  else
    return 0;
}

// True if every argument the kernel updates has GH_WRITE access
// (PSyclone's all_updates_are_writes).
template <class K>
constexpr bool all_updates_are_writes() {
  for (const Arg& a : K::meta_args)
    if (writes(a.access) && a.access != Access::Write) return false;
  return true;
}

// True if some argument updated in a cell loop lives on a space whose dofs
// neighbouring cells share. Such a loop is coloured when threaded.
template <class K>
constexpr bool writes_shared_dofs() {
  for (const Arg& a : K::meta_args)
    if (a.type == ArgType::Field && writes(a.access) && !is_discontinuous(a.space)) return true;
  return false;
}

template <class K>
constexpr bool writes_operator() {
  for (const Arg& a : K::meta_args)
    if (a.type != ArgType::Field && a.type != ArgType::Scalar && writes(a.access)) return true;
  return false;
}

// The depth of halo a cell loop computes redundantly (PSyclone's
// LFRicLoop.load, distributed memory, no transformations): 0 for owned cells
// (get_last_edge_cell), 1 for get_last_halo_cell(1).
template <class K>
constexpr int cell_loop_halo_depth() {
  if (writes_operator<K>()) return 1;  // operators are always computed out to the L1 halo
  if (!writes_shared_dofs<K>()) return 0;
  return all_updates_are_writes<K>() ? 0 : 1;
}

// The halo depth a cell loop needs clean for argument `a` before it runs
// (PSyclone's HaloReadAccess with COMPUTE_ANNEXED_DOFS = true, so annexed
// dofs are always up to date and never need an exchange). A stencil extent
// given by the algorithm is passed in.
constexpr int read_halo_depth(const Arg& a, int loop_depth, int stencil_extent) {
  if (a.type != ArgType::Field || !reads(a.access)) return 0;
  if (loop_depth > 0) {
    // An incremented field's outermost halo level need not be clean: only
    // its annexed dofs are read, and those are always clean.
    const int depth = loop_depth + stencil_extent;
    if (a.access == Access::Inc && stencil_extent == 0) return depth - 1;
    return depth;
  }
  return stencil_extent;
}

// How many halo levels a loop leaves clean for a field it writes
// (PSyclone's HaloWriteAccess): a continuous field written in a cell loop
// into the halo has its outermost level dirty.
constexpr int written_clean_depth(const Arg& a, OperatesOn on, int loop_depth) {
  const bool dirty_outer = !is_discontinuous(a.space) && is_cell_kernel(on) && loop_depth > 0;
  return dirty_outer ? loop_depth - 1 : loop_depth;
}

}  // namespace lfric::psy
