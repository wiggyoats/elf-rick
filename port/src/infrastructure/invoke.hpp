// psy::invoke: the generated PSy layer, as a template.
//
// An algorithm calls
//
//   psy::invoke(tracer_tutorial_diff_kernel{}, dfield_in, psy::stencil(field_in, 1), visc, dx_at_w2);
//
// and invoke reads the kernel's metadata (kernel_metadata.hpp) at compile time
// to do what PSyclone generates for the same call in the Fortran:
//
//   * the loop: over owned cells (get_last_edge_cell) or out to the depth-1
//     halo (get_last_halo_cell(1)) by PSyclone's rules, or over dofs
//     (get_last_dof_annexed; get_last_dof_owned for reductions);
//   * colouring, when the kernel updates dofs that neighbouring cells share
//     (only when threaded; in reference order such loops run in cell order on
//     one thread, as the unthreaded Fortran does);
//   * a halo exchange, before the loop, of each field it reads further out
//     than the field is known to be clean, in argument order;
//   * set_dirty / set_clean on each field it writes, after the loop;
//   * the column's dofmaps, stencil dofmaps and basis functions, handed to
//     the kernel as column accessors (psy::in, psy::out, psy::in_stencil, ...;
//     kernel.hpp, the one header a kernel author includes).
//
// A kernel that does not fit its metadata is refused at compile time (the
// operator() signature, the evaluator and DOF-halo rules), and arguments that
// do not fit it are refused at run time, once per call, before anything runs
// (function space, halo depth).
//
// PSyclone decides some halo exchanges statically, from what earlier loops in
// the same invoke did; invoke decides them at run time from the fields' halo
// state. The two agree because, with COMPUTE_ANNEXED_DOFS (LFRic's setting),
// every field's annexed dofs are always up to date, and the run-time flags
// record exactly the set_dirty/set_clean calls PSyclone generates. Several
// kernels in one Fortran invoke are therefore several calls to psy::invoke.
#pragma once

#include <Kokkos_Core.hpp>

#include <array>
#include <concepts>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>

#include "infrastructure/constants.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/function_space.hpp"
#include "infrastructure/kernel.hpp"
#include "infrastructure/parallel.hpp"
#include "infrastructure/psy.hpp"

namespace lfric::psy {

// ============================================================================
// What an algorithm passes
// ============================================================================

// A field read through a stencil whose extent the algorithm chooses.
template <class F>
struct StencilArg {
  const F& field;
  int extent;
};
template <class F>
StencilArg<F> stencil(const F& field, const int extent) {
  return {field, extent};
}

// Read-only data on a function space with no halo state of its own (an
// integer field held as a bare view). invoke refuses it where a halo
// exchange would be needed.
template <class Real>
struct ReadOnlyField {
  Kokkos::View<const Real*> view;
  const FunctionSpace* space;
  Kokkos::View<const Real*> data() const { return view; }
  const FunctionSpace& fs() const { return *space; }
};
template <class Real>
ReadOnlyField<Real> read_only(const Kokkos::View<Real*>& view, const FunctionSpace& fs) {
  return {view, &fs};
}

// The result of a GH_SUM / GH_MIN / GH_MAX argument, reduced over all
// processes. ordered = true reduces dof by dof on one thread, as the
// unthreaded Fortran does.
struct Reduction {
  r_def& result;
  bool ordered;
};
inline Reduction reduce(r_def& result, const bool ordered = options().reference_order) { return {result, ordered}; }

// ============================================================================
// Inside invoke
// ============================================================================

namespace detail {

template <class T>
struct is_field : std::false_type {};
template <class R>
struct is_field<FieldT<R>> : std::true_type {};
template <class R>
struct is_field<ReadOnlyField<R>> : std::true_type {};

template <class T>
struct is_stencil_arg : std::false_type {};
template <class F>
struct is_stencil_arg<StencilArg<F>> : std::true_type {};

template <class T>
struct is_field_vector : std::false_type {};
template <class R, std::size_t N>
struct is_field_vector<std::array<FieldT<R>, N>> : std::true_type {};

// The field an argument refers to (through a stencil wrapper, or the first
// component of a vector).
template <class A>
const auto& field_of(const A& a) {
  if constexpr (is_stencil_arg<A>::value)
    return a.field;
  else if constexpr (is_field_vector<A>::value)
    return a[0];
  else
    return a;
}

template <class T>
struct is_read_only : std::false_type {};
template <class R>
struct is_read_only<ReadOnlyField<R>> : std::true_type {};

// The (non-const) value type of the field an argument refers to.
template <class A>
using value_t = typename std::remove_cvref_t<decltype(field_of(std::declval<const A&>()).data())>::non_const_value_type;

// Does a value type fit the metadata's data type (GH_REAL, GH_INTEGER, GH_LOGICAL)?
template <DataType D, class T>
constexpr bool data_type_matches() {
  if constexpr (D == DataType::Real)
    return std::is_floating_point_v<T>;
  else if constexpr (D == DataType::Integer)
    return std::is_integral_v<T>;
  else
    return std::is_same_v<T, bool>;
}

// The extent of an argument's stencil: the algorithm's if it gives one, else the metadata's.
template <Arg M, class A>
int stencil_extent_of(const A& a) {
  if constexpr (M.stencil.shape == StencilShape::None) {
    (void)a;
    return 0;
  } else if constexpr (is_stencil_arg<A>::value) {
    return a.extent;
  } else {
    (void)a;
    return M.stencil.extent;
  }
}

template <class F>
void exchange_one(const F& f, const int depth, const char* kernel) {
  if constexpr (!is_read_only<F>::value) {
    if (f.is_dirty(depth)) f.halo_exchange(depth);
  } else {
    (void)f;
    (void)depth;
    throw std::runtime_error(std::string(kernel) + ": a read-only argument would need a halo exchange");
  }
}

// --- binders: device-copyable, give each argument's accessor for a cell or dof ----------------

template <class Real>
struct FieldBinder {
  Kokkos::View<Real*> data;
  Kokkos::View<const int**> map;
  KOKKOS_INLINE_FUNCTION ColumnField<Real> at(const int cell) const { return {data, map, cell}; }
  KOKKOS_INLINE_FUNCTION Real& dof(const int df) const { return data(df); }
};

template <class Real, int N>
struct VectorBinder {
  Kokkos::Array<Kokkos::View<Real*>, N> data;
  Kokkos::View<const int**> map;
  KOKKOS_INLINE_FUNCTION ColumnFieldVector<Real, N> at(const int cell) const { return {data, map, cell}; }
};

template <class Real>
struct StencilBinder {
  Kokkos::View<Real*> data;
  Kokkos::View<const int***> map;
  Kokkos::View<const int*> sizes;
  KOKKOS_INLINE_FUNCTION ColumnStencil<Real> at(const int cell) const { return {data, map, cell, sizes(cell)}; }
};

template <class Real>
struct Stencil2DBinder {
  Kokkos::View<Real*> data;
  Kokkos::View<const int****> map;
  Kokkos::View<const int**> sizes;
  KOKKOS_INLINE_FUNCTION ColumnStencil2D<Real> at(const int cell) const { return {data, map, sizes, cell}; }
};

template <class T>
struct ScalarBinder {
  T value;
  KOKKOS_INLINE_FUNCTION T at(int) const { return value; }
  KOKKOS_INLINE_FUNCTION T dof(int) const { return value; }
};

struct ReductionBinder {};  // the reduction variable is supplied by the loop

template <Arg M, class A>
auto make_binder(const A& a, [[maybe_unused]] const char* kernel) {
  if constexpr (M.type == ArgType::Scalar) {
    if constexpr (is_reduction(M.access)) {
      static_assert(std::is_same_v<A, Reduction>, "a GH_SUM/GH_MIN/GH_MAX scalar is passed as psy::reduce(result)");
      static_assert(M.data_type == DataType::Real, "reductions are GH_REAL");
      return ReductionBinder{};
    } else {
      static_assert(!is_field<A>::value && !is_stencil_arg<A>::value, "metadata says scalar, but a field was passed");
      static_assert(data_type_matches<M.data_type, A>(),
                    "metadata says GH_REAL, GH_INTEGER or GH_LOGICAL for a scalar, but the argument's type is not "
                    "floating point, integral or bool respectively");
      return ScalarBinder<A>{a};
    }
  } else if constexpr (M.type == ArgType::Field) {
    if constexpr (M.vector_size > 1) {
      static_assert(is_field_vector<A>::value && std::tuple_size_v<A> == M.vector_size,
                    "metadata says GH_FIELD*N: pass a std::array of N fields");
      using R = typename A::value_type::value_type;
      static_assert(data_type_matches<M.data_type, R>(),
                    "the metadata's data type (GH_REAL, GH_INTEGER, GH_LOGICAL) does not fit the field's value type");
      using Real = std::conditional_t<writes(M.access), R, const R>;
      VectorBinder<Real, M.vector_size> b;
      for (int i = 0; i < M.vector_size; ++i) b.data[i] = a[i].data();
      b.map = a[0].fs().dofmap();
      return b;
    } else if constexpr (M.stencil.shape != StencilShape::None) {
      static_assert(M.access == Access::Read, "only GH_READ fields may have a stencil");
      static_assert(is_stencil_arg<A>::value || M.stencil.extent > 0,
                    "metadata gives no stencil extent: pass psy::stencil(field, depth)");
      const auto& f = field_of(a);
      const int extent = stencil_extent_of<M>(a);
      using Real = const typename std::remove_cvref_t<decltype(f.data())>::non_const_value_type;
      static_assert(data_type_matches<M.data_type, std::remove_cv_t<Real>>(),
                    "the metadata's data type (GH_REAL, GH_INTEGER, GH_LOGICAL) does not fit the field's value type");
      if constexpr (M.stencil.shape == StencilShape::Cross2D) {
        const Stencil2D& st = f.fs().stencil_cross2d(extent);
        return Stencil2DBinder<Real>{f.data(), st.dofmap, st.size};
      } else {
        static_assert(M.stencil.shape == StencilShape::Cross || M.stencil.shape == StencilShape::Region,
                      "stencil shape not supported yet");
        const StencilDofmap& st = M.stencil.shape == StencilShape::Cross ? f.fs().stencil_cross(extent)
                                                                         : f.fs().stencil_region(extent);
        return StencilBinder<Real>{f.data(), st.dofmap, st.local_size};
      }
    } else {
      static_assert(is_field<A>::value, "metadata says field: pass a field (or psy::read_only(view, fs))");
      using R = typename std::remove_cvref_t<decltype(a.data())>::non_const_value_type;
      static_assert(data_type_matches<M.data_type, R>(),
                    "the metadata's data type (GH_REAL, GH_INTEGER, GH_LOGICAL) does not fit the field's value type");
      using Real = std::conditional_t<writes(M.access), R, const R>;
      return FieldBinder<Real>{a.data(), a.fs().dofmap()};
    }
  } else {
    static_assert(M.type == ArgType::Field, "operator arguments are not supported by psy::invoke yet");
  }
}

// --- a device-copyable tuple of binders -----------------------------------------------------------

template <std::size_t I, class T>
struct Leaf {
  T value;
};
template <class Seq, class... T>
struct PackImpl;
template <std::size_t... I, class... T>
struct PackImpl<std::index_sequence<I...>, T...> : Leaf<I, T>... {
  explicit PackImpl(const T&... t) : Leaf<I, T>{t}... {}
};
template <class... T>
using Pack = PackImpl<std::index_sequence_for<T...>, T...>;
template <std::size_t I, class T>
KOKKOS_INLINE_FUNCTION const T& leaf(const Leaf<I, T>& l) {
  return l.value;
}

// --- the iteration-space argument -----------------------------------------------------------------

// The argument whose space sets the loop, in the order of PSyclone's
// iteration_space_arg: the first updated field on a continuous named space,
// else the first updated on an ANY_SPACE (assumed continuous, but ranked
// after the named ones), else the first updated on a discontinuous space,
// else (only scalars are updated) the first field. (PSyclone puts a written
// operator before all of these; invoke has no operators yet.)
template <class K>
constexpr int iteration_arg() {
  constexpr auto& M = K::meta_args;
  for (std::size_t i = 0; i < M.size(); ++i)
    if (M[i].type == ArgType::Field && writes(M[i].access) && !is_discontinuous(M[i].space) &&
        !is_any_space(M[i].space))
      return static_cast<int>(i);
  for (std::size_t i = 0; i < M.size(); ++i)
    if (M[i].type == ArgType::Field && writes(M[i].access) && is_any_space(M[i].space)) return static_cast<int>(i);
  for (std::size_t i = 0; i < M.size(); ++i)
    if (M[i].type == ArgType::Field && writes(M[i].access) && is_discontinuous(M[i].space))
      return static_cast<int>(i);
  for (std::size_t i = 0; i < M.size(); ++i)
    if (M[i].type == ArgType::Field) return static_cast<int>(i);
  return -1;
}

template <class K>
constexpr int reduction_arg() {
  constexpr auto& M = K::meta_args;
  for (std::size_t i = 0; i < M.size(); ++i)
    if (M[i].type == ArgType::Scalar && is_reduction(M[i].access)) return static_cast<int>(i);
  return -1;
}

template <std::size_t I, class... A>
const auto& nth(const A&... a) {
  return std::get<I>(std::forward_as_tuple(a...));
}

template <class K>
concept HasName = requires {
  { K::name } -> std::convertible_to<const char*>;
};

template <class K>
const char* kernel_name() {
  return K::name;
}

// --- basis functions on an evaluator --------------------------------------------------------------

// The (func, which) pairs the kernel receives, basis before diff-basis.
template <class K>
constexpr int n_basis_args() {
  int n = 0;
  for (const Func& f : kernel_funcs<K>()) n += (f.basis ? 1 : 0) + (f.diff_basis ? 1 : 0);
  return n;
}

template <class K, std::size_t... I, class... A>
const FunctionSpace& space_named(const SpaceId s, std::index_sequence<I...>, const A&... a) {
  const FunctionSpace* fs = nullptr;
  (
      [&] {
        if (!fs && K::meta_args[I].type == ArgType::Field && K::meta_args[I].space == s) fs = &field_of(a).fs();
      }(),
      ...);
  if (!fs) throw std::runtime_error(std::string(kernel_name<K>()) + ": no argument on a meta_funcs space");
  return *fs;
}

// The basis (or its derivative) of `src` at the nodal points of `target`,
// as PSyclone's generated code evaluates it for GH_EVALUATOR.
inline Kokkos::View<r_def***> evaluator_basis(const FunctionSpace& src, const FunctionSpace& target, const bool diff) {
  const int dim = diff ? src.dim_space_diff() : src.dim_space();
  Kokkos::View<r_def***> b(diff ? "diff_basis" : "basis", dim, src.ndf(), target.ndf());
  auto h = Kokkos::create_mirror_view(b);
  for (int df_nodal = 0; df_nodal < target.ndf(); ++df_nodal)
    for (int df = 0; df < src.ndf(); ++df) {
      const auto v = diff ? src.evaluate_diff_basis(df, target.nodal_coords(df_nodal))
                          : src.evaluate_basis(df, target.nodal_coords(df_nodal));
      for (int d = 0; d < dim; ++d) h(d, df, df_nodal) = v[d];
    }
  Kokkos::deep_copy(b, h);
  return b;
}

template <class K, class... A>
auto basis_args(const FunctionSpace& target, const A&... a) {
  constexpr int n = n_basis_args<K>();
  Kokkos::Array<Basis, (n > 0 ? n : 1)> out;
  if constexpr (n > 0) {
    static_assert(kernel_shape<K>() == Shape::Evaluator, "only GH_EVALUATOR basis functions are supported yet");
    int i = 0;
    for (const Func& f : kernel_funcs<K>()) {
      const FunctionSpace& src = space_named<K>(f.space, std::index_sequence_for<A...>{}, a...);
      if (f.basis) out[i++] = evaluator_basis(src, target, false);
      if (f.diff_basis) out[i++] = evaluator_basis(src, target, true);
    }
  }
  return out;
}

// --- does the kernel's operator() fit its metadata? ---------------------------------------------

// What the kernel is called with for metadata entry M when the algorithm passed
// an argument of type A, as a type to test invocability with (a cell kernel
// gets column accessors; a DOF kernel the dof's value, by reference where it updates it).
template <class K, Arg M, class A>
constexpr auto accessor_type() {
  if constexpr (M.type == ArgType::Scalar) {
    if constexpr (is_reduction(M.access))
      return std::type_identity<r_def&>{};
    else
      return std::type_identity<const A&>{};
  } else if constexpr (M.type == ArgType::Field) {
    using R = value_t<A>;
    using Real = std::conditional_t<writes(M.access), R, const R>;
    if constexpr (K::operates_on == OperatesOn::Dof) {
      return std::type_identity<Real&>{};
    } else if constexpr (M.vector_size > 1) {
      return std::type_identity<const ColumnFieldVector<Real, M.vector_size>&>{};
    } else if constexpr (M.stencil.shape == StencilShape::Cross2D) {
      return std::type_identity<const ColumnStencil2D<const R>&>{};
    } else if constexpr (M.stencil.shape != StencilShape::None) {
      return std::type_identity<const ColumnStencil<const R>&>{};
    } else {
      return std::type_identity<const ColumnField<Real>&>{};
    }
  } else {
    return std::type_identity<int>{};  // operators: refused by make_binder
  }
}

template <class K, std::size_t J>
struct BasisRef {
  using type = const Basis&;
};

template <class K, class Seq, class... A>
struct Signature;
template <class K, std::size_t... I, class... A>
struct Signature<K, std::index_sequence<I...>, A...> {
  template <std::size_t... J>
  static constexpr bool cell_call(std::index_sequence<J...>) {
    return std::is_invocable_v<const K&, const Column&,
                               typename decltype(accessor_type<K, K::meta_args[I], A>())::type...,
                               typename BasisRef<K, J>::type...>;
  }
  static constexpr bool dof_call() {
    return std::is_invocable_v<const K&, typename decltype(accessor_type<K, K::meta_args[I], A>())::type...>;
  }
};

template <class K, class... A>
constexpr bool signature_ok() {
  if constexpr (K::meta_args.size() != sizeof...(A)) {
    return true;  // reported by the argument-count assertion
  } else {
    using Sig = Signature<K, std::index_sequence_for<A...>, A...>;
    if constexpr (K::operates_on == OperatesOn::CellColumn)
      return Sig::cell_call(std::make_index_sequence<n_basis_args<K>()>{});
    else
      return Sig::dof_call();
  }
}

// A kernel with meta_funcs evaluates its basis functions at the nodal points
// of the space it updates, and invoke supports one such space.
template <class K>
constexpr bool updates_one_space() {
  bool seen = false;
  SpaceId first{};
  for (const Arg& m : K::meta_args) {
    if (m.type != ArgType::Field || !writes(m.access)) continue;
    if (seen && !(m.space == first)) return false;
    seen = true;
    first = m.space;
  }
  return true;
}

// A DOF kernel computing redundantly into the halo (redundant_halo_depth) does
// no halo exchange for what it reads, so it may read no field.
template <class K>
constexpr bool reads_a_field() {
  for (const Arg& m : K::meta_args)
    if (m.type == ArgType::Field && reads(m.access)) return true;
  return false;
}

// --- calling the kernel ----------------------------------------------------------------------------

template <class K, class P, class B, std::size_t... I, std::size_t... J>
KOKKOS_INLINE_FUNCTION void call_column(const K& k, const Column& col, const P& pack, const B& basis,
                                        std::index_sequence<I...>, std::index_sequence<J...>) {
  k(col, leaf<I>(pack).at(col.cell)..., basis[J]...);
}

template <class K, class P, std::size_t... I>
KOKKOS_INLINE_FUNCTION void call_dof(const K& k, const int df, const P& pack, std::index_sequence<I...>) {
  k(leaf<I>(pack).dof(df)...);
}

template <class K, class P, std::size_t... I>
KOKKOS_INLINE_FUNCTION void call_dof_reduce(const K& k, const int df, r_def& acc, const P& pack,
                                            std::index_sequence<I...>) {
  constexpr int r = reduction_arg<K>();
  k([&]() -> decltype(auto) {
    if constexpr (static_cast<int>(I) == r)
      return (acc);
    else
      return leaf<I>(pack).dof(df);
  }()...);
}

// --- halo bookkeeping --------------------------------------------------------------------------------

template <class K, std::size_t I, class A>
void exchange_before(const A& a, const int loop_depth) {
  constexpr Arg M = K::meta_args[I];
  if constexpr (M.type == ArgType::Field) {
    const int depth = read_halo_depth(M, loop_depth, stencil_extent_of<M>(a));
    if (depth == 0) return;
    if constexpr (is_field_vector<A>::value) {
      for (const auto& f : a) exchange_one(f, depth, kernel_name<K>());
    } else {
      exchange_one(field_of(a), depth, kernel_name<K>());
    }
  }
}

template <class K, std::size_t I, class A>
void mark_after(const A& a, const int loop_depth) {
  constexpr Arg M = K::meta_args[I];
  if constexpr (M.type == ArgType::Field && writes(M.access)) {
    const int clean = written_clean_depth(M, K::operates_on, loop_depth);
    auto mark = [&](const auto& f) {
      f.set_dirty();
      if (clean > 0) f.set_clean(clean);
    };
    if constexpr (is_field_vector<A>::value)
      for (const auto& f : a) mark(f);
    else
      mark(field_of(a));
  }
}

// --- run-time checks of what the algorithm passed ----------------------------------------------------

inline const char* fs_kind_name(const FsKind k) {
  switch (k) {
    case FsKind::W0: return "W0";
    case FsKind::W1: return "W1";
    case FsKind::W2: return "W2";
    case FsKind::W2V: return "W2V";
    case FsKind::W2H: return "W2H";
    case FsKind::W3: return "W3";
    case FsKind::Wtheta: return "Wtheta";
    case FsKind::Wchi: return "Wchi";
  }
  return "?";
}

inline std::string space_name(const SpaceId s) {
  switch (s.name) {
    case SpaceId::W0: return "W0";
    case SpaceId::W1: return "W1";
    case SpaceId::W2: return "W2";
    case SpaceId::W2H: return "W2H";
    case SpaceId::W2V: return "W2V";
    case SpaceId::W2broken: return "W2broken";
    case SpaceId::W2trace: return "W2trace";
    case SpaceId::W2Htrace: return "W2Htrace";
    case SpaceId::W2Vtrace: return "W2Vtrace";
    case SpaceId::W3: return "W3";
    case SpaceId::Wtheta: return "Wtheta";
    case SpaceId::Wchi: return "Wchi";
    case SpaceId::AnyW2: return "ANY_W2";
    case SpaceId::AnySpace: return "ANY_SPACE(" + std::to_string(s.n) + ")";
    case SpaceId::AnyDiscontinuousSpace: return "ANY_DISCONTINUOUS_SPACE(" + std::to_string(s.n) + ")";
  }
  return "?";
}

inline std::string describe(const FunctionSpace& fs) {
  return std::string(fs_kind_name(fs.kind())) + " (ndf " + std::to_string(fs.ndf()) + ", undf " +
         std::to_string(fs.undf()) + ")";
}

// The port's discontinuous spaces (no dof shared between cells).
inline bool kind_is_discontinuous(const FsKind k) {
  return k == FsKind::W3 || k == FsKind::Wtheta || k == FsKind::W2V;
}

inline bool same_space(const FunctionSpace& a, const FunctionSpace& b) {
  return a.kind() == b.kind() && a.ndf() == b.ndf() && a.undf() == b.undf();
}

// Does a space of kind k satisfy the metadata's space? `known` is false for
// metadata spaces the port has no FsKind for.
inline bool space_accepts(const SpaceId m, const FsKind k, bool& known) {
  known = true;
  switch (m.name) {
    case SpaceId::W0: return k == FsKind::W0;
    case SpaceId::W1: return k == FsKind::W1;
    case SpaceId::W2: return k == FsKind::W2;
    case SpaceId::W2H: return k == FsKind::W2H;
    case SpaceId::W2V: return k == FsKind::W2V;
    case SpaceId::W3: return k == FsKind::W3;
    case SpaceId::Wtheta: return k == FsKind::Wtheta;
    case SpaceId::Wchi: return k == FsKind::Wchi;
    case SpaceId::AnyW2: return k == FsKind::W2 || k == FsKind::W2H || k == FsKind::W2V;
    case SpaceId::AnySpace: return true;
    case SpaceId::AnyDiscontinuousSpace: return kind_is_discontinuous(k);
    case SpaceId::W2broken: case SpaceId::W2trace: case SpaceId::W2Htrace: case SpaceId::W2Vtrace:
      known = false;
      return false;
  }
  known = false;
  return false;
}

[[noreturn]] inline void refuse(const char* kernel, const std::size_t arg, const std::string& what) {
  throw std::runtime_error(std::string(kernel) + ": argument " + std::to_string(arg + 1) + " " + what);
}

// Every field argument is on the space its metadata names, and arguments
// sharing an ANY_SPACE(n) or ANY_DISCONTINUOUS_SPACE(n) label share a space.
// `fs` is null for arguments that are not fields. (Arguments count from 1.)
inline void check_spaces(const char* kernel, const Arg* meta, const FunctionSpace* const* fs, const std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) {
    if (!fs[i]) continue;
    bool known = true;
    if (!space_accepts(meta[i].space, fs[i]->kind(), known)) {
      if (!known)
        refuse(kernel, i,
               "has metadata space " + space_name(meta[i].space) + ", which this port has no function space for");
      refuse(kernel, i,
             "expects a field on " + space_name(meta[i].space) + " but was passed one on " + describe(*fs[i]));
    }
    if (meta[i].space.name != SpaceId::AnySpace && meta[i].space.name != SpaceId::AnyDiscontinuousSpace) continue;
    for (std::size_t j = 0; j < i; ++j) {
      if (!fs[j] || !(meta[j].space == meta[i].space)) continue;
      if (!same_space(*fs[i], *fs[j]))
        refuse(kernel, i, "expects a field on " + space_name(meta[i].space) + ", the space of argument " +
                              std::to_string(j + 1) + " (" + describe(*fs[j]) + "), but was passed one on " +
                              describe(*fs[i]));
      break;  // the first with the label stands for them all
    }
  }
}

// The space of a field argument, after checking that every component of a
// vector is on one space; null for anything else.
template <Arg M, class A>
const FunctionSpace* arg_space(const char* kernel, const std::size_t pos, const A& a) {
  if constexpr (M.type != ArgType::Field) {
    (void)kernel;
    (void)pos;
    (void)a;
    return nullptr;
  } else {
    if constexpr (is_field_vector<A>::value)
      for (std::size_t c = 1; c < a.size(); ++c)
        if (!same_space(a[c].fs(), a[0].fs()))
          refuse(kernel, pos, "is a field vector whose component " + std::to_string(c + 1) + " is on " +
                                  describe(a[c].fs()) + " but component 1 is on " + describe(a[0].fs()));
    return &field_of(a).fs();
  }
}

// The halo depth a field needs (to read it, or to mark it clean after the
// loop) must exist on its mesh: field halo state has one flag per level.
inline void check_halo(const char* kernel, const std::size_t pos, const FunctionSpace& fs, const int depth) {
  if (depth > fs.mesh().halo_depth())
    refuse(kernel, pos, "needs halo depth " + std::to_string(depth) + " but its mesh has halo depth " +
                            std::to_string(fs.mesh().halo_depth()));
}

template <class K, std::size_t I, class A>
void check_field_halo(const char* kernel, const A& a, const int loop_depth) {
  constexpr Arg M = K::meta_args[I];
  if constexpr (M.type == ArgType::Field) {
    int need = writes(M.access) ? loop_depth : 0;
    if constexpr (K::operates_on == OperatesOn::CellColumn) {
      const int read = read_halo_depth(M, loop_depth, stencil_extent_of<M>(a));
      if (read > need) need = read;
    }
    check_halo(kernel, I, field_of(a).fs(), need);
  }
}

// What invoke checks once per call, before the loop and any halo exchange:
// spaces and halo depths. Throws std::runtime_error naming the kernel and the
// argument.
template <class K, std::size_t... I, class... A>
void check_arguments(std::index_sequence<I...>, const A&... a) {
  const char* kernel = kernel_name<K>();
  const std::array<const FunctionSpace*, sizeof...(A)> spaces{arg_space<K::meta_args[I]>(kernel, I, a)...};
  check_spaces(kernel, K::meta_args.data(), spaces.data(), sizeof...(A));

  constexpr int it = iteration_arg<K>();
  if constexpr (it >= 0) {
    constexpr int depth =
        K::operates_on == OperatesOn::CellColumn ? cell_loop_halo_depth<K>() : kernel_dof_halo_depth<K>();
    const Mesh& mesh = spaces[it]->mesh();
    if (depth > mesh.halo_depth())
      throw std::runtime_error(std::string(kernel) + ": the loop runs to halo depth " + std::to_string(depth) +
                               " but the mesh has halo depth " + std::to_string(mesh.halo_depth()));
    (check_field_halo<K, I>(kernel, a, depth), ...);
  }
}

template <class K, std::size_t... I, class... A>
void invoke_cells(const K& k, std::index_sequence<I...> seq, const A&... a) {
  constexpr int it = iteration_arg<K>();
  static_assert(it >= 0, "a CELL_COLUMN kernel needs a field argument");
  static_assert(reduction_arg<K>() < 0, "reductions in CELL_COLUMN kernels are not supported yet");
  const FunctionSpace& fs = field_of(nth<it>(a...)).fs();
  const Mesh& mesh = fs.mesh();
  constexpr int depth = cell_loop_halo_depth<K>();
  const int ncells = depth == 0 ? mesh.last_edge_cell() : mesh.last_halo_cell(depth);

  (exchange_before<K, I>(a, depth), ...);

  const auto basis = basis_args<K>(fs, a...);
  const detail::Pack<decltype(make_binder<K::meta_args[I]>(a, kernel_name<K>()))...> pack(
      make_binder<K::meta_args[I]>(a, kernel_name<K>())...);
  const int nlayers = fs.nlayers();
  const auto body = KOKKOS_LAMBDA(const int cell) {
    call_column(k, Column{cell, nlayers}, pack, basis, std::index_sequence<I...>{},
                std::make_index_sequence<n_basis_args<K>()>{});
  };
  if constexpr (writes_shared_dofs<K>())
    for_each_cell_coloured(kernel_name<K>(), mesh, ncells, body);
  else
    for_each_cell(kernel_name<K>(), ncells, body);

  (mark_after<K, I>(a, depth), ...);
  (void)seq;
}

template <class K, std::size_t... I, class... A>
void invoke_dofs(const K& k, std::index_sequence<I...>, const A&... a) {
  constexpr int it = iteration_arg<K>();
  static_assert(it >= 0, "a DOF kernel needs a field argument");
  static_assert([] {
    for (const Arg& m : K::meta_args)
      if (m.stencil.shape != StencilShape::None || m.vector_size > 1) return false;
    return true;
  }(), "a DOF kernel takes plain fields and scalars");
  const FunctionSpace& fs = field_of(nth<it>(a...)).fs();
  const detail::Pack<decltype(make_binder<K::meta_args[I]>(a, kernel_name<K>()))...> pack(
      make_binder<K::meta_args[I]>(a, kernel_name<K>())...);

  constexpr int r = reduction_arg<K>();
  if constexpr (r >= 0) {
    // Reductions run over owned dofs only, and are combined across processes.
    const Reduction& red = nth<r>(a...);
    constexpr Access acc = K::meta_args[r].access;
    const int n = fs.last_dof_owned();
    r_def result = acc == Access::Sum ? 0.0 : (acc == Access::Min ? std::numeric_limits<r_def>::max()
                                                                   : -std::numeric_limits<r_def>::max());
    if (red.ordered) {
      require_host("Ordered reduction");
      for (int df = 0; df < n; ++df) call_dof_reduce(k, df, result, pack, std::index_sequence<I...>{});
    } else {
      const auto body = KOKKOS_LAMBDA(const int df, r_def& local) {
        call_dof_reduce(k, df, local, pack, std::index_sequence<I...>{});
      };
      if constexpr (acc == Access::Sum)
        Kokkos::parallel_reduce(kernel_name<K>(), Kokkos::RangePolicy<>(0, n), body, result);
      else if constexpr (acc == Access::Min)
        Kokkos::parallel_reduce(kernel_name<K>(), Kokkos::RangePolicy<>(0, n), body, Kokkos::Min<r_def>(result));
      else
        Kokkos::parallel_reduce(kernel_name<K>(), Kokkos::RangePolicy<>(0, n), body, Kokkos::Max<r_def>(result));
    }
    red.result = acc == Access::Sum ? parallel::global_sum(result)
                                    : (acc == Access::Min ? parallel::global_min(result) : parallel::global_max(result));
  } else {
    constexpr int depth = kernel_dof_halo_depth<K>();
    const int n = depth == 0 ? fs.last_dof_annexed() : fs.last_dof_halo(depth);
    for_each_dof(kernel_name<K>(), n, KOKKOS_LAMBDA(const int df) {
      call_dof(k, df, pack, std::index_sequence<I...>{});
    });
    (mark_after<K, I>(a, depth), ...);
  }
}

}  // namespace detail

// Runs kernel `k` over the mesh with the given arguments, in the order of its
// meta_args.
template <class K, class... A>
void invoke(const K& k, const A&... a) {
  static_assert(detail::HasName<K>,
                "psy::invoke: a kernel needs 'static constexpr const char* name' (it labels the Kokkos loop)");
  static_assert(K::meta_args.size() == sizeof...(A), "psy::invoke: the arguments do not match the kernel's meta_args");
  static_assert(detail::signature_ok<K, A...>(),
                "psy::invoke: the kernel's operator() does not match its meta_args: it must take a const psy::Column& "
                "(CELL_COLUMN kernels only), then for each meta_args entry the accessor the metadata implies "
                "(psy::in / psy::out / psy::inout, psy::in_vector<N>, psy::in_stencil, ... of the passed field's value "
                "type, or the scalar), then one psy::Basis per requested basis / diff-basis function; a DOF kernel "
                "takes the dof's value (a reference where it updates it) for each entry");
  static_assert(!HasFuncs<K> || detail::updates_one_space<K>(),
                "psy::invoke: a kernel with meta_funcs (an evaluator) must update fields on one space only; "
                "multi-target evaluators are not supported");
  static_assert(K::operates_on != OperatesOn::Dof || kernel_dof_halo_depth<K>() == 0 || !detail::reads_a_field<K>(),
                "psy::invoke: a DOF kernel with redundant_halo_depth > 0 does no halo exchange, so it may read no "
                "field");
  detail::check_arguments<K>(std::index_sequence_for<A...>{}, a...);
  if constexpr (K::operates_on == OperatesOn::CellColumn)
    detail::invoke_cells(k, std::index_sequence_for<A...>{}, a...);
  else if constexpr (K::operates_on == OperatesOn::Dof)
    detail::invoke_dofs(k, std::index_sequence_for<A...>{}, a...);
  else
    static_assert(K::operates_on != OperatesOn::Domain, "DOMAIN kernels are not supported by psy::invoke yet");
}

}  // namespace lfric::psy
