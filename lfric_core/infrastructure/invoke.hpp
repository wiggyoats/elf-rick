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
//     a HALO_CELL_COLUMN or OWNED_AND_HALO_CELL_COLUMN kernel loops over the halo cells (from the first cell after
//     get_last_edge_cell), or over the owned and the halo cells, out to the depth the algorithm passes last as
//     psy::halo_depth(n); what it reads is exchanged to that depth (plus any stencil extent) and what it writes is
//     left clean to it;
//   * colouring, when the kernel updates dofs that neighbouring cells share
//     (only when threaded; in reference order such loops run in cell order on
//     one thread, as the unthreaded Fortran does); a kernel that declares `sequential` always runs in cell order on
//     one host thread;
//   * a halo exchange, before the loop, of each field it reads further out
//     than the field is known to be clean, in argument order;
//   * set_dirty / set_clean on each field it writes, after the loop;
//   * multidata fields (ndata values per dof, FunctionSpace::ndata): they are fields like any other. Their dofmap
//     entry is the Fortran's map_md(1), so a kernel addresses value i of the column as a(0, i) (layer-first fields:
//     d * nlayers + k; ndata-first: k * ndata + d), the halo exchange moves all ndata values, and the dirty/clean
//     rules are those of the space the metadata names (ANY_DISCONTINUOUS_SPACE_n for the reconstruction fields);
//   * the column's dofmaps, stencil dofmaps and basis functions, handed to
//     the kernel as column accessors (psy::in, psy::out, psy::in_stencil,
//     psy::in_operator, ...; kernel.hpp, the one header a kernel author
//     includes);
//   * for a GH_QUADRATURE_XYoZ kernel, the basis functions of the spaces named
//     in meta_funcs at the points of the quadrature rule the algorithm passes
//     as its last argument, and the rule itself (psy::Quadrature);
//   * for the boundary-condition kernel (named enforce_bc, as PSyclone
//     recognises it by name), the boundary_dofs of its field's space.
//
// A kernel that writes an operator (GH_OPERATOR) is looped over the owned
// cells and the depth-1 halo, never coloured (each cell writes its own matrix);
// operators have no halo exchange and no dirty flags. The loop's mesh and the
// number of layers come from where PSyclone takes them: the mesh from the
// iteration-space argument (an operator's "from" space), nlayers from the
// first field or operator argument.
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

#include <algorithm>
#include <array>
#include <concepts>
#include <functional>
#include <cstddef>
#include <limits>
#include <map>
#include <mutex>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include "infrastructure/columnwise_operator.hpp"
#include "infrastructure/constants.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/function_space.hpp"
#include "infrastructure/kernel.hpp"
#include "infrastructure/operator.hpp"
#include "infrastructure/parallel.hpp"
#include "infrastructure/psy.hpp"
#include "infrastructure/column_pool.hpp"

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
  lfric::View<const Real*> view;
  const FunctionSpace* space;
  int clean_depth = 0;  // the halo depth to which the view holds valid values
  lfric::View<const Real*> data() const { return view; }
  const FunctionSpace& fs() const { return *space; }
};
template <class Real>
ReadOnlyField<Real> read_only(const lfric::View<Real*>& view, const FunctionSpace& fs) {
  return {view, &fs};
}
// The same for data whose halo cells were filled by whoever made it, out to `clean_depth` (set-up data computed for
// the halo cells themselves, never exchanged): a loop may read it that far into the halo.
template <class Real>
ReadOnlyField<Real> read_only(const lfric::View<Real*>& view, const FunctionSpace& fs, const int clean_depth) {
  return {view, &fs, clean_depth};
}

// The argument of a GH_SCALAR_ARRAY: the values (copied to where the kernel runs).
template <class T>
ScalarArray<std::remove_cv_t<T>> scalar_array(const std::vector<T>& values, const std::string& label = "scalar_array") {
  using V = std::remove_cv_t<T>;
  lfric::View<V*> v(label, values.size());
  const auto h = Kokkos::create_mirror_view(v);
  for (std::size_t i = 0; i < values.size(); ++i) h(i) = values[i];
  Kokkos::deep_copy(v, h);
  return ScalarArray<V>{v};
}

// The last argument of the invoke of a HALO_CELL_COLUMN or OWNED_AND_HALO_CELL_COLUMN kernel: how deep into the halo
// its loop runs (the Fortran algorithm passes the depth after the kernel's own arguments).
struct HaloDepth {
  int depth;
};
inline HaloDepth halo_depth(const int depth) { return {depth}; }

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
struct is_operator : std::false_type {};
template <class R>
struct is_operator<OperatorT<R>> : std::true_type {};

template <class T>
struct is_columnwise : std::false_type {};
template <>
struct is_columnwise<ColumnwiseOperator> : std::true_type {};

template <class T>
struct is_stencil_arg : std::false_type {};
template <class F>
struct is_stencil_arg<StencilArg<F>> : std::true_type {};

template <class T>
struct is_field_vector : std::false_type {};
template <class R, std::size_t N>
struct is_field_vector<std::array<FieldT<R>, N>> : std::true_type {};

// A field vector, alone or in a stencil wrapper.
template <class T>
struct is_vector_arg : is_field_vector<T> {};
template <class F>
struct is_vector_arg<StencilArg<F>> : is_field_vector<F> {};
template <class A>
const auto& vector_of(const A& a) {
  if constexpr (is_stencil_arg<A>::value)
    return a.field;
  else
    return a;
}

// The field an argument refers to (through a stencil wrapper, or the first
// component of a vector).
template <class A>
const auto& field_of(const A& a) {
  if constexpr (is_stencil_arg<A>::value)
    return field_of(a.field);
  else if constexpr (is_field_vector<A>::value)
    return a[0];
  else
    return a;
}

template <class T>
struct is_read_only : std::false_type {};
template <class R>
struct is_read_only<ReadOnlyField<R>> : std::true_type {};

// The (non-const) value type of the field or operator an argument refers to.
template <class A>
constexpr auto value_type_of() {
  if constexpr (is_operator<A>::value || is_columnwise<A>::value)
    return std::type_identity<typename A::value_type>{};
  else
    return std::type_identity<
        typename std::remove_cvref_t<decltype(field_of(std::declval<const A&>()).data())>::non_const_value_type>{};
}
template <class A>
using value_t = typename decltype(value_type_of<A>())::type;

// The function space whose mesh and number of layers an argument supplies: a
// field's space, an operator's "from" space (as PSyclone's generated code takes
// them: mm_op_proxy%fs_from%get_mesh(), %get_nlayers()).
template <class A>
const FunctionSpace& arg_fs(const A& a) {
  if constexpr (is_operator<A>::value || is_columnwise<A>::value)
    return a.fs_from();
  else
    return field_of(a).fs();
}

// Does a value type fit the metadata's data type (GH_REAL, GH_INTEGER, GH_LOGICAL)?
template <class A>
struct is_scalar_array : std::false_type {};
template <class T>
struct is_scalar_array<ScalarArray<T>> : std::true_type {};
template <class A>
struct scalar_value {
  using type = A;
};
template <class T>
struct scalar_value<ScalarArray<T>> {
  using type = T;
};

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
    if (depth > f.clean_depth)
      throw std::runtime_error(std::string(kernel) + ": a read-only argument would need a halo exchange");
  }
}

// --- binders: device-copyable, give each argument's accessor for a cell or dof ----------------

template <class Real>
struct FieldBinder {
  lfric::View<Real*> data;
  lfric::View<const int**> map;
  KOKKOS_INLINE_FUNCTION ColumnField<Real> at(const int cell) const { return {data, map, cell}; }
  KOKKOS_INLINE_FUNCTION Real& dof(const int df) const { return data(df); }
  template <class F>
  KOKKOS_INLINE_FUNCTION void dofs(const int df, F&& f) const {
    f(data(df));
  }
};

template <class Real, int N>
struct VectorBinder {
  Kokkos::Array<lfric::View<Real*>, N> data;
  lfric::View<const int**> map;
  KOKKOS_INLINE_FUNCTION ColumnFieldVector<Real, N> at(const int cell) const { return {data, map, cell}; }
  // A DOF kernel is given the dof of each component in turn, as PSyclone's
  // generated loop passes proxy_1_data(df), proxy_2_data(df), proxy_3_data(df).
  template <class F, std::size_t... C>
  KOKKOS_INLINE_FUNCTION void dofs_impl(const int df, F&& f, std::index_sequence<C...>) const {
    f(data[C](df)...);
  }
  template <class F>
  KOKKOS_INLINE_FUNCTION void dofs(const int df, F&& f) const {
    dofs_impl(df, f, std::make_index_sequence<N>{});
  }
};
template <class Real>
struct WholeFieldBinder {
  lfric::View<Real*> data;
  lfric::View<const int**> map;
  KOKKOS_INLINE_FUNCTION WholeField<Real> at(const int) const { return {data, map}; }
};
template <class Real>
struct StencilBinder {
  lfric::View<Real*> data;
  lfric::View<const int***> map;
  lfric::View<const int*> sizes;
  KOKKOS_INLINE_FUNCTION ColumnStencil<Real> at(const int cell) const { return {data, map, cell, sizes(cell)}; }
};

template <class Real>
struct Stencil2DBinder {
  lfric::View<Real*> data;
  lfric::View<const int****> map;
  lfric::View<const int**> sizes;
  KOKKOS_INLINE_FUNCTION ColumnStencil2D<Real> at(const int cell) const { return {data, map, sizes, cell}; }
};

template <class Real, int N>
struct StencilVectorBinder {
  Kokkos::Array<lfric::View<Real*>, N> data;
  lfric::View<const int***> map;
  lfric::View<const int*> sizes;
  KOKKOS_INLINE_FUNCTION ColumnStencilVector<Real, N> at(const int cell) const { return {data, map, cell, sizes(cell)}; }
};

template <class Real, int N>
struct Stencil2DVectorBinder {
  Kokkos::Array<lfric::View<Real*>, N> data;
  lfric::View<const int****> map;
  lfric::View<const int**> sizes;
  KOKKOS_INLINE_FUNCTION ColumnStencil2DVector<Real, N> at(const int cell) const { return {data, map, sizes, cell}; }
};

// A CMA operator: the banded matrices of all columns, with the band and the dofmaps a kernel needs.
template <class Real>
struct ColumnwiseBinder {
  lfric::View<Real***> matrix;
  int nrow, ncol, bandwidth, alpha, beta, gamma_m, gamma_p;
  lfric::View<const int**> banded_to, banded_from;
  lfric::View<const int*> indirection_to, indirection_from;
  KOKKOS_INLINE_FUNCTION ColumnColumnwiseOperator<Real> at(const int cell) const {
    return {matrix, cell, nrow, ncol, bandwidth, alpha, beta, gamma_m, gamma_p,
            banded_to, banded_from, indirection_to, indirection_from};
  }
};

// An LMA operator: the matrices of all cells; at(cell) is that cell's column.
template <class Real>
struct OperatorBinder {
  lfric::View<Real***> data;
  int nlayers;
  KOKKOS_INLINE_FUNCTION ColumnOperator<Real> at(const int cell) const { return {data, cell, nlayers}; }
};

template <class T>
struct ScalarBinder {
  T value;
  KOKKOS_INLINE_FUNCTION T at(int) const { return value; }
  KOKKOS_INLINE_FUNCTION T dof(int) const { return value; }
  template <class F>
  KOKKOS_INLINE_FUNCTION void dofs(int, F&& f) const {
    f(value);
  }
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
      static_assert(M.array == is_scalar_array<A>::value,
                    "GH_SCALAR_ARRAY is passed as psy::scalar_array(values), and GH_SCALAR as a plain value");
      static_assert(!M.array || M.access == Access::Read, "a GH_SCALAR_ARRAY is GH_READ");
      static_assert(data_type_matches<M.data_type, typename scalar_value<A>::type>(),
                    "metadata says GH_REAL, GH_INTEGER or GH_LOGICAL for a scalar, but the argument's type is not "
                    "floating point, integral or bool respectively");
      return ScalarBinder<A>{a};
    }
  } else if constexpr (M.type == ArgType::Field) {
    if constexpr (M.mesh == MeshArg::Fine) {
      static_assert(is_field<A>::value, "metadata says field: pass a field");
      using R = typename std::remove_cvref_t<decltype(a.data())>::non_const_value_type;
      static_assert(data_type_matches<M.data_type, R>(),
                    "the metadata's data type (GH_REAL, GH_INTEGER, GH_LOGICAL) does not fit the field's value type");
      using Real = std::conditional_t<writes(M.access), R, const R>;
      return WholeFieldBinder<Real>{a.data(), a.fs().dofmap()};
    } else if constexpr (M.vector_size > 1 && M.stencil.shape != StencilShape::None) {
      static_assert(M.access == Access::Read, "only GH_READ fields may have a stencil");
      static_assert(M.stencil.shape == StencilShape::Cross2D || M.stencil.shape == StencilShape::Cross ||
                        M.stencil.shape == StencilShape::Region,
                    "a field vector may have a CROSS2D, CROSS or REGION stencil only (so far)");
      static_assert(is_stencil_arg<A>::value && is_vector_arg<A>::value,
                    "metadata says GH_FIELD*N with a stencil: pass psy::stencil(std::array of N fields, depth)");
      const auto& v = vector_of(a);
      static_assert(std::tuple_size_v<std::remove_cvref_t<decltype(v)>> == M.vector_size,
                    "metadata says GH_FIELD*N: pass a std::array of N fields");
      using Real = const value_t<A>;
      static_assert(data_type_matches<M.data_type, std::remove_cv_t<Real>>(),
                    "the metadata's data type (GH_REAL, GH_INTEGER, GH_LOGICAL) does not fit the field's value type");
      if constexpr (M.stencil.shape == StencilShape::Cross2D) {
        const Stencil2D& st = v[0].fs().stencil_cross2d(a.extent);
        Stencil2DVectorBinder<Real, M.vector_size> b;
        for (int i = 0; i < M.vector_size; ++i) b.data[i] = v[i].data();
        b.map = st.dofmap;
        b.sizes = st.size;
        return b;
      } else {
        const StencilDofmap& st = M.stencil.shape == StencilShape::Cross ? v[0].fs().stencil_cross(a.extent)
                                                                         : v[0].fs().stencil_region(a.extent);
        StencilVectorBinder<Real, M.vector_size> b;
        for (int i = 0; i < M.vector_size; ++i) b.data[i] = v[i].data();
        b.map = st.dofmap;
        b.sizes = st.local_size;
        return b;
      }
    } else if constexpr (M.vector_size > 1) {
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
  } else if constexpr (M.type == ArgType::Operator) {
    static_assert(is_operator<A>::value, "metadata says GH_OPERATOR: pass an operator");
    using R = typename A::value_type;
    static_assert(data_type_matches<M.data_type, R>(),
                  "the metadata's data type (GH_REAL, GH_INTEGER, GH_LOGICAL) does not fit the operator's value type");
    using Real = std::conditional_t<writes(M.access), R, const R>;
    return OperatorBinder<Real>{a.matrix(), a.fs_from().nlayers()};
  } else {
    static_assert(M.type == ArgType::ColumnwiseOperator);
    static_assert(is_columnwise<A>::value, "metadata says GH_COLUMNWISE_OPERATOR: pass a ColumnwiseOperator");
    static_assert(data_type_matches<M.data_type, r_solver>(),
                  "the metadata's data type does not fit a columnwise operator (r_solver)");
    using Real = std::conditional_t<writes(M.access), r_solver, const r_solver>;
    const ColumnwiseView& v = a.view();
    return ColumnwiseBinder<Real>{v.matrix,          v.nrow,
                                  v.ncol,            v.bandwidth,
                                  v.alpha,           v.beta,
                                  v.gamma_m,         v.gamma_p,
                                  a.column_banded_dofmap_to(),  a.column_banded_dofmap_from(),
                                  a.indirection_dofmap_to(),    a.indirection_dofmap_from()};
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
// else (only scalars are updated) the first field. A written operator comes
// before all of these (PSyclone computes operators out to the depth-1 halo).
template <class K>
constexpr int iteration_arg() {
  constexpr auto& M = K::meta_args;
  if constexpr (is_intergrid<K>()) return intergrid_arg<K>(MeshArg::Coarse);  // the loop is over the coarse mesh
  for (std::size_t i = 0; i < M.size(); ++i)
    if (M[i].type != ArgType::Field && M[i].type != ArgType::Scalar && writes(M[i].access))
      return static_cast<int>(i);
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

// The argument nlayers comes from: the first field or operator (PSyclone's
// first_field_or_operator).
template <class K>
constexpr int first_field_or_operator() {
  constexpr auto& M = K::meta_args;
  for (std::size_t i = 0; i < M.size(); ++i)
    if (M[i].type != ArgType::Scalar) return static_cast<int>(i);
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

// The basis arrays the kernel receives: for each entry of meta_funcs a basis
// and/or a diff-basis, and for a GH_EVALUATOR one of each for every
// evaluator target (PSyclone: "as many basis functions as there are target
// function spaces").
template <class K>
constexpr int n_basis_args() {
  int n = 0;
  for (const Func& f : kernel_funcs<K>()) n += (f.basis ? 1 : 0) + (f.diff_basis ? 1 : 0);
  if constexpr (kernel_shape<K>() == Shape::Evaluator) n *= kernel_evaluator_targets<K>().n;
  if constexpr (kernel_shapes<K>().n == 2) n *= 2;  // one on each rule
  return n;
}

// The space of the first argument, in metadata order, that is on a meta_funcs
// space (PSyclone's get_arg_on_space_name). An operator is on its "from" space
// first, as in the generated code (mm_op_proxy%fs_from for ANY_W2), then its
// "to" space.
template <class K, std::size_t... I, class... A>
const FunctionSpace& space_named(const SpaceId s, std::index_sequence<I...>, const A&... a) {
  const FunctionSpace* fs = nullptr;
  (
      [&] {
        constexpr Arg M = K::meta_args[I];
        if (fs) return;
        if constexpr (M.type == ArgType::Field) {
          if (M.space == s) fs = &field_of(a).fs();
        } else if constexpr (M.type == ArgType::Operator) {
          if (M.from_space == s)
            fs = &a.fs_from();
          else if (M.space == s)
            fs = &a.fs_to();
        }
      }(),
      ...);
  if (!fs) throw std::runtime_error(std::string(kernel_name<K>()) + ": no argument on a meta_funcs space");
  return *fs;
}

// What the algorithm passes after the arguments for a GH_QUADRATURE_XYoZ
// kernel (as the Fortran passes qr): the number of points and weights in the
// horizontal and the vertical, and the points in kernel order (horizontal
// fastest) for evaluating basis functions. kernels::QuadratureViews is one.
template <class Q>
concept QuadratureRule = requires(const Q& q) {
  { q.nqp_h } -> std::convertible_to<int>;
  { q.nqp_v } -> std::convertible_to<int>;
  { q.wqp_h } -> std::convertible_to<lfric::View<const r_def*>>;
  { q.wqp_v } -> std::convertible_to<lfric::View<const r_def*>>;
  q.points;
};

// Stands in for the rule in a call of a kernel that takes none.
struct NoQuadrature {};

template <class K>
constexpr bool has_quadrature() {
  return kernel_shapes<K>().has(Shape::QuadratureXYoZ);
}

// The rules of a kernel with two quadrature shapes, as the algorithm passes them last (qr, qrf), in the order of
// gh_shape.
template <class Q1, class Q2>
struct RulePair {
  const Q1& first;
  const Q2& second;
};

// Rule r of the call: the one rule, or one of a pair.
template <int R, class Q>
const auto& rule_of(const Q& q) {
  if constexpr (requires { q.first; q.second; }) {
    if constexpr (R == 0)
      return q.first;
    else
      return q.second;
  } else {
    return q;
  }
}

// Basis arrays depend on the elements alone (kind and orders of the spaces,
// and for a quadrature rule its points), not on the mesh, so each is
// computed once and kept: rebuilding them on every invoke call cost more
// than the kernels in a multigrid run. The cache is cleared before Kokkos is
// finalised.
struct BasisKey {
  int src_kind, src_h, src_v;
  int target_kind, target_h, target_v;  // -1 for a quadrature rule
  bool diff;
  std::vector<std::array<r_def, 3>> points;  // the rule's points (empty for an evaluator)
  int rule = 0;  // 0: evaluator or XYoZ rule, 1: face rule, 2: edge rule (points of every face or edge, in turn)
  auto operator<=>(const BasisKey&) const = default;
};

inline lfric::View<r_def***> cached_basis(const BasisKey& key, const std::function<lfric::View<r_def***>()>& make) {
  static std::map<BasisKey, lfric::View<r_def***>> cache;
  static std::mutex mutex;
  static bool hooked = false;
  const std::lock_guard<std::mutex> lock(mutex);
  if (!hooked) {
    hooked = true;
    Kokkos::push_finalize_hook([] {
      const std::lock_guard<std::mutex> l(mutex);
      cache.clear();
    });
  }
  const auto it = cache.find(key);
  if (it != cache.end()) return it->second;
  return cache.emplace(key, make()).first->second;
}

// The basis (or its derivative) of `src` at the nodal points of `target`,
// as PSyclone's generated code evaluates it for GH_EVALUATOR.
inline lfric::View<r_def***> evaluator_basis(const FunctionSpace& src, const FunctionSpace& target, const bool diff) {
  const BasisKey key{static_cast<int>(src.kind()), src.element_order_h(), src.element_order_v(),
                     static_cast<int>(target.kind()), target.element_order_h(), target.element_order_v(), diff, {}};
  return cached_basis(key, [&] {
    const int dim = diff ? src.dim_space_diff() : src.dim_space();
    lfric::View<r_def***> b(diff ? "diff_basis" : "basis", dim, src.ndf(), target.ndf());
    auto h = Kokkos::create_mirror_view(b);
    for (int df_nodal = 0; df_nodal < target.ndf(); ++df_nodal)
      for (int df = 0; df < src.ndf(); ++df) {
        const auto v = diff ? src.evaluate_diff_basis(df, target.nodal_coords(df_nodal))
                            : src.evaluate_basis(df, target.nodal_coords(df_nodal));
        for (int d = 0; d < dim; ++d) h(d, df, df_nodal) = v[d];
      }
    Kokkos::deep_copy(b, h);
    return b;
  });
}

// The basis (or its derivative) of `src` at the points of a quadrature rule,
// (component, df, point), as FunctionSpace::basis_at lays it out.
template <class Q>
lfric::View<r_def***> quadrature_basis(const FunctionSpace& src, const Q& q, const bool diff) {
  const BasisKey key{static_cast<int>(src.kind()), src.element_order_h(), src.element_order_v(), -1, 0, 0, diff,
                     std::vector<std::array<r_def, 3>>(q.points.begin(), q.points.end())};
  return cached_basis(key, [&] { return src.basis_at(q.points, diff); });
}

// The basis (or its derivative) of `src` at the points of a face or edge rule, (component, df, point, face or edge),
// as PSyclone's quadrature_face/edge compute_function lays it out. Cached like the other basis arrays.
template <class Q>
FaceBasis face_quadrature_basis(const FunctionSpace& src, const Q& q, const bool diff, const int rule) {
  static std::map<BasisKey, lfric::View<r_def****>> cache;
  static std::mutex mutex;
  static bool hooked = false;
  BasisKey key{static_cast<int>(src.kind()), src.element_order_h(), src.element_order_v(), -1, static_cast<int>(q.np),
               static_cast<int>(q.points.size()), diff, {}, rule};
  for (const auto& face : q.points) key.points.insert(key.points.end(), face.begin(), face.end());
  const std::lock_guard<std::mutex> lock(mutex);
  if (!hooked) {
    hooked = true;
    Kokkos::push_finalize_hook([] {
      const std::lock_guard<std::mutex> l(mutex);
      cache.clear();
    });
  }
  const auto it = cache.find(key);
  if (it != cache.end()) return it->second;
  const int n = static_cast<int>(q.points.size());
  const int dim = diff ? src.dim_space_diff() : src.dim_space();
  lfric::View<r_def****> out("basis_face", dim, src.ndf(), q.np, n);
  const auto host = Kokkos::create_mirror_view(out);
  for (int f = 0; f < n; ++f) {
    const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), src.basis_at(q.points[f], diff));
    for (int d = 0; d < dim; ++d)
      for (int df = 0; df < src.ndf(); ++df)
        for (int p = 0; p < q.np; ++p) host(d, df, p, f) = b(d, df, p);
  }
  Kokkos::deep_copy(out, host);
  return cache.emplace(key, out).first->second;
}

template <class K>
constexpr bool has_face_quadrature() {
  return kernel_shapes<K>().has(Shape::QuadratureFace);
}
template <class K>
constexpr bool has_edge_quadrature() {
  return kernel_shapes<K>().has(Shape::QuadratureEdge);
}

// The shape basis array J is on. PSyclone (KernCallArgList.basis / diff_basis): for each meta_funcs entry, its basis
// on every rule in turn, then its diff-basis on every rule, so with two rules J alternates between them.
template <class K>
constexpr Shape basis_shape(const std::size_t j) {
  constexpr Shapes s = kernel_shapes<K>();
  return s.n == 2 ? s.s[j % 2] : s.s[0];
}
// The type of basis array J: (component, df, point) for an evaluator or XYoZ rule, with a trailing face or edge
// index for a face or edge rule.
template <class K, std::size_t J>
using BasisOf = std::conditional_t<basis_shape<K>(J) == Shape::QuadratureFace || basis_shape<K>(J) == Shape::QuadratureEdge,
                                   FaceBasis, Basis>;

// The basis arrays of a call: slot J holds array J, in `cell` or `face` by its type.
template <int N>
struct BasisPack {
  Kokkos::Array<Basis, N> cell;
  Kokkos::Array<FaceBasis, N> face;
};
template <class K, std::size_t J, int N>
KOKKOS_INLINE_FUNCTION const BasisOf<K, J>& basis_at(const BasisPack<N>& b) {
  if constexpr (std::is_same_v<BasisOf<K, J>, FaceBasis>)
    return b.face[J];
  else
    return b.cell[J];
}

// The basis arrays of kernel K: for each entry of meta_funcs, in the order
// the kernel lists them, the basis then the diff-basis, each at the nodal points of every evaluator
// target in turn for GH_EVALUATOR, or at the rule's points for
// GH_QUADRATURE_XYoZ, GH_QUADRATURE_FACE or GH_QUADRATURE_EDGE.
template <class K, int R, class Q>
void put_rule_basis(BasisPack<(n_basis_args<K>() > 0 ? n_basis_args<K>() : 1)>& out, int& i, const FunctionSpace& src,
                    const Q& q, const bool diff) {
  constexpr Shape shape = kernel_shapes<K>().s[R];
  const auto& rule = rule_of<R>(q);
  if constexpr (shape == Shape::QuadratureXYoZ)
    out.cell[i++] = quadrature_basis(src, rule, diff);
  else
    out.face[i++] = face_quadrature_basis(src, rule, diff, shape == Shape::QuadratureFace ? 1 : 2);
}

template <class K, class Q, class... A>
auto basis_args(const Q& q, const A&... a) {
  constexpr int n = n_basis_args<K>();
  BasisPack<(n > 0 ? n : 1)> out;
  if constexpr (n > 0) {
    constexpr Shape shape = kernel_shape<K>();
    static_assert(shape != Shape::None, "a kernel with meta_funcs needs a gh_shape");
    static_assert(kernel_shapes<K>().n == 1 || shape != Shape::Evaluator, "an evaluator kernel has one shape");
    constexpr auto funcs = kernel_funcs<K>();
    constexpr EvalTargets targets = kernel_evaluator_targets<K>();
    int i = 0;
    for (const Func& f : funcs) {
      const FunctionSpace& src = space_named<K>(f.space, std::index_sequence_for<A...>{}, a...);
      const auto make = [&](const bool diff) {
        if constexpr (shape == Shape::Evaluator) {
          for (int t = 0; t < targets.n; ++t)
            out.cell[i++] =
                evaluator_basis(src, space_named<K>(targets.space[t], std::index_sequence_for<A...>{}, a...), diff);
        } else {
          put_rule_basis<K, 0>(out, i, src, q, diff);
          if constexpr (kernel_shapes<K>().n == 2) put_rule_basis<K, 1>(out, i, src, q, diff);
        }
      };
      if (f.basis) make(false);
      if (f.diff_basis) make(true);
    }
  }
  return out;
}

// --- the arguments PSyclone adds after the basis functions ---------------------------------------

// PSyclone recognises the boundary-condition kernel by its name, enforce_bc_code
// or enforce_bc_<n>_code (MetadataToArgumentsRules.bc_kern_regex), and passes
// it the boundary_dofs of the space ANY_SPACE_1. The port's kernels are named
// without the _code suffix.
constexpr bool names_enforce_bc(const char* n) {
  const char* const want = "enforce_bc";
  std::size_t i = 0;
  for (; want[i]; ++i)
    if (n[i] != want[i]) return false;
  if (n[i] == 0) return true;
  if (n[i++] != '_' || n[i] == 0) return false;
  for (; n[i]; ++i)
    if (n[i] < '0' || n[i] > '9') return false;
  return true;
}

// enforce_operator_bc_code (MetadataToArgumentsRules._operator_bcs_kernel) gets the boundary_dofs of its one LMA
// operator's "to" space.
constexpr bool names_enforce_operator_bc(const char* n) {
  const char* const want = "enforce_operator_bc";
  std::size_t i = 0;
  for (; want[i]; ++i)
    if (n[i] != want[i]) return false;
  return n[i] == 0;
}

template <class K>
constexpr bool applies_operator_bcs() {
  if constexpr (HasName<K>)
    return names_enforce_operator_bc(K::name);
  else
    return false;
}

template <class K>
constexpr bool applies_bcs() {
  if constexpr (HasName<K>)
    return names_enforce_bc(K::name) || names_enforce_operator_bc(K::name);
  else
    return false;
}

// The first argument on ANY_SPACE(1), whose boundary_dofs the kernel is given.
template <class K>
constexpr int bc_arg() {
  constexpr auto& M = K::meta_args;
  for (std::size_t i = 0; i < M.size(); ++i)
    if (M[i].type == ArgType::Field && M[i].space == ANY_SPACE(1)) return static_cast<int>(i);
  return -1;
}

inline BoundaryDofs boundary_dofs_of(const FunctionSpace& fs) {
  lfric::View<int**> bv("boundary_dofs", fs.ndf(), 2);
  auto host = Kokkos::create_mirror_view(bv);
  for (int df = 0; df < fs.ndf(); ++df)
    for (int side = 0; side < 2; ++side) host(df, side) = fs.dof_on_vert_boundary(df, side);
  Kokkos::deep_copy(bv, host);
  return bv;
}

// --- what a cell kernel gets after its basis functions -----------------------------------------------

// PSyclone's order (arg_ordering.py generate): boundary_dofs, the reference-element properties (the numbers of
// faces they need, then the arrays), the mesh properties (nfaces_re_h again, unless a horizontal normal gave it, then
// adjacent_face), then the quadrature rule.
enum class ExtraKind {
  BoundaryDofs, QuadXYoZ, QuadFace, QuadEdge, NFacesH, NFacesV, NFaces,
  NormalsH, NormalsV, Normals, OutNormalsH, OutNormalsV, OutNormals, AdjacentFace, LiteCellStencil
};

struct ExtraList {
  std::array<ExtraKind, 16> kind{};
  int n = 0;
};

template <class K>
constexpr bool has_reference_element() {
  return requires { K::meta_reference_element; };
}
template <class K>
constexpr bool has_mesh_properties() {
  return requires { K::meta_mesh; };
}

template <class K>
constexpr ExtraList extra_kinds() {
  ExtraList l;
  const auto add = [&l](const ExtraKind k) { l.kind[l.n++] = k; };
  if constexpr (applies_bcs<K>()) add(ExtraKind::BoundaryDofs);
  bool horizontal_normals = false;
  if constexpr (has_reference_element<K>()) {
    // The face counts first, each once, in the order the properties first need them.
    ExtraList counts;
    for (const RefElementProperty p : K::meta_reference_element) {
      ExtraKind c = ExtraKind::NFaces;
      if (p == RefElementProperty::NormalsToHorizontalFaces || p == RefElementProperty::OutwardNormalsToHorizontalFaces)
        c = ExtraKind::NFacesH;
      else if (p == RefElementProperty::NormalsToVerticalFaces ||
               p == RefElementProperty::OutwardNormalsToVerticalFaces)
        c = ExtraKind::NFacesV;
      bool seen = false;
      for (int i = 0; i < counts.n; ++i) seen = seen || counts.kind[i] == c;
      if (!seen) counts.kind[counts.n++] = c;
      if (c == ExtraKind::NFacesH) horizontal_normals = true;
    }
    for (int i = 0; i < counts.n; ++i) add(counts.kind[i]);
    for (const RefElementProperty p : K::meta_reference_element) {
      switch (p) {
        case RefElementProperty::NormalsToHorizontalFaces: add(ExtraKind::NormalsH); break;
        case RefElementProperty::NormalsToVerticalFaces: add(ExtraKind::NormalsV); break;
        case RefElementProperty::NormalsToFaces: add(ExtraKind::Normals); break;
        case RefElementProperty::OutwardNormalsToHorizontalFaces: add(ExtraKind::OutNormalsH); break;
        case RefElementProperty::OutwardNormalsToVerticalFaces: add(ExtraKind::OutNormalsV); break;
        case RefElementProperty::OutwardNormalsToFaces: add(ExtraKind::OutNormals); break;
      }
    }
  }
  if constexpr (has_mesh_properties<K>()) {
    for (const MeshProperty p : K::meta_mesh) {
      if (p == MeshProperty::AdjacentFace) {
        if (!horizontal_normals) add(ExtraKind::NFacesH);
        add(ExtraKind::AdjacentFace);
      }
      if (p == MeshProperty::LiteCellStencil) add(ExtraKind::LiteCellStencil);
    }
  }
  // The rules last, in gh_shape order (KernCallArgList.quad_rule).
  constexpr Shapes shapes = kernel_shapes<K>();
  for (int r = 0; r < shapes.n; ++r) {
    if (shapes.s[r] == Shape::QuadratureXYoZ) add(ExtraKind::QuadXYoZ);
    if (shapes.s[r] == Shape::QuadratureFace) add(ExtraKind::QuadFace);
    if (shapes.s[r] == Shape::QuadratureEdge) add(ExtraKind::QuadEdge);
  }
  return l;
}

template <class K>
constexpr int n_extras() {
  return extra_kinds<K>().n;
}

// Everything the extras can be, filled in for those the kernel asks for.
struct ExtraData {
  BoundaryDofs boundary_dofs;
  Quadrature quadrature;
  FaceQuadrature face_quadrature;
  EdgeQuadrature edge_quadrature;
  int nfaces_h = 4, nfaces_v = 2, nfaces = 6;  // the reference cube
  Kokkos::Array<ReferenceNormals, 6> normals;  // in ExtraKind order from NormalsH
  lfric::View<const int**> adjacent_face;
  lfric::View<const int**> lite_cell_stencil;
  lfric::View<const int***> cell_map;  // inter-grid kernels
  int ncpc_x = 0, ncpc_y = 0, ncell_fine = 0;
};

// The E-th extra argument of kernel K for the column of `cell`.
template <class K, std::size_t E>
KOKKOS_INLINE_FUNCTION decltype(auto) extra_value(const ExtraData& d, const int cell) {
  constexpr ExtraKind kind = extra_kinds<K>().kind[E];
  if constexpr (kind == ExtraKind::BoundaryDofs) return (d.boundary_dofs);
  else if constexpr (kind == ExtraKind::QuadXYoZ) return (d.quadrature);
  else if constexpr (kind == ExtraKind::QuadFace) return (d.face_quadrature);
  else if constexpr (kind == ExtraKind::QuadEdge) return (d.edge_quadrature);
  else if constexpr (kind == ExtraKind::NFacesH) return d.nfaces_h;
  else if constexpr (kind == ExtraKind::NFacesV) return d.nfaces_v;
  else if constexpr (kind == ExtraKind::NFaces) return d.nfaces;
  else if constexpr (kind == ExtraKind::AdjacentFace) return AdjacentFaces{d.adjacent_face, cell};
  else if constexpr (kind == ExtraKind::LiteCellStencil) return LiteCellStencil{d.lite_cell_stencil, cell};
  else return (d.normals[static_cast<int>(kind) - static_cast<int>(ExtraKind::NormalsH)]);
}

template <class K, std::size_t E>
struct ExtraRef {
  using type = decltype(extra_value<K, E>(std::declval<const ExtraData&>(), 0));
};

// The unit normals of the reference cube's faces, as reference_element_mod fills them (W, S, E, N, B, T), and the
// outward ones.
inline constexpr r_def normals_to_faces_table[6][3] = {{1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {1.0, 0.0, 0.0},
                                                       {0.0, -1.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, 0.0, 1.0}};
inline constexpr r_def outward_normals_to_faces_table[6][3] = {{-1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {1.0, 0.0, 0.0},
                                                               {0.0, 1.0, 0.0},  {0.0, 0.0, -1.0}, {0.0, 0.0, 1.0}};

// (component, face) for the faces first..first+n-1 of a table.
inline ReferenceNormals reference_normals(const bool outward, const int first, const int n) {
  lfric::View<r_def**> v("reference_normals", 3, n);
  auto h = Kokkos::create_mirror_view(v);
  for (int f = 0; f < n; ++f)
    for (int d = 0; d < 3; ++d)
      h(d, f) = (outward ? outward_normals_to_faces_table : normals_to_faces_table)[first + f][d];
  Kokkos::deep_copy(v, h);
  return v;
}

// For each cell and horizontal face, which face of the neighbouring cell it is (calc_face_id_in_adjacent_cell,
// zero-based); a face with no neighbour held here gets the opposite face. Kept per mesh.
inline lfric::View<const int**> adjacent_face_of(const Mesh& mesh) {
  static std::map<int, lfric::View<const int**>> cache;
  static std::mutex mutex;
  static bool hooked = false;
  const std::lock_guard<std::mutex> lock(mutex);
  if (!hooked) {
    hooked = true;
    Kokkos::push_finalize_hook([] {
      const std::lock_guard<std::mutex> l(mutex);
      cache.clear();
    });
  }
  const auto it = cache.find(mesh.id());
  if (it != cache.end() && static_cast<int>(it->second.extent(0)) == mesh.ncells_2d_with_ghost()) return it->second;
  const int ncells = mesh.ncells_2d_with_ghost();
  lfric::View<int**> out("adjacent_face", ncells, 4);
  const auto host = Kokkos::create_mirror_view(out);
  for (int cell = 0; cell < ncells; ++cell)
    for (int face = 0; face < 4; ++face) {
      const int next_cell = mesh.cell_next(face, cell);
      host(cell, face) = (face + 2) % 4;
      if (next_cell >= 0)
        for (int next_face = 0; next_face < 4; ++next_face)
          if (mesh.cell_next(next_face, next_cell) == cell) host(cell, face) = next_face;
    }
  Kokkos::deep_copy(out, host);
  const lfric::View<const int**> result = out;
  cache[mesh.id()] = result;
  return result;
}

// psykal_lite's cell_stencil for every cell (see LITE_CELL_STENCIL): the cell, then each neighbour with
// get_cell_next /= 0, packed, -1 past them. Kept per mesh.
inline lfric::View<const int**> lite_cell_stencil_of(const Mesh& mesh) {
  static std::map<int, lfric::View<const int**>> cache;
  static std::mutex mutex;
  static bool hooked = false;
  const std::lock_guard<std::mutex> lock(mutex);
  if (!hooked) {
    hooked = true;
    Kokkos::push_finalize_hook([] {
      const std::lock_guard<std::mutex> l(mutex);
      cache.clear();
    });
  }
  const auto it = cache.find(mesh.id());
  if (it != cache.end() && static_cast<int>(it->second.extent(0)) == mesh.ncells_2d_with_ghost()) return it->second;
  const int ncells = mesh.ncells_2d_with_ghost();
  lfric::View<int**> out("lite_cell_stencil", ncells, 5);  // stencil_size = 1 + nfaces_h * depth, depth 1
  const auto host = Kokkos::create_mirror_view(out);
  for (int cell = 0; cell < ncells; ++cell) {
    for (int e = 0; e < 5; ++e) host(cell, e) = -1;
    host(cell, 0) = cell;
    int j = 0;
    for (int face = 0; face < 4; ++face)
      if (mesh.cell_next(face, cell) >= 0) host(cell, ++j) = mesh.cell_next(face, cell);
  }
  Kokkos::deep_copy(out, host);
  const lfric::View<const int**> result = out;
  cache[mesh.id()] = result;
  return result;
}

// What the algorithm passes after the arguments for a GH_QUADRATURE_FACE or GH_QUADRATURE_EDGE kernel: the number
// of points on each face (edge) and the points and weights of each, as quadrature.hpp's QuadratureFace has them.
template <class Q>
concept FaceRule = requires(const Q& q) {
  { q.np } -> std::convertible_to<int>;
  q.points;
  q.weights;
};

template <class K>
constexpr bool has_rule() {
  return has_quadrature<K>() || has_face_quadrature<K>() || has_edge_quadrature<K>() || is_intergrid<K>();
}

// How many arguments after the kernel's own the call ends with: two rules for a kernel with two quadrature
// shapes, else one rule (or one cell map).
template <class K>
constexpr int n_rule_args() {
  return kernel_shapes<K>().n == 2 ? 2 : 1;
}

// A face or edge rule's weights as the kernel receives them, (point, face or edge).
template <class Q>
lfric::View<r_def**> face_rule_weights(const Q& q) {
  const int n = static_cast<int>(q.weights.size());
  lfric::View<r_def**> w("wqp", q.np, n);
  const auto host = Kokkos::create_mirror_view(w);
  for (int f = 0; f < n; ++f)
    for (int p = 0; p < q.np; ++p) host(p, f) = q.weights[f][p];
  Kokkos::deep_copy(w, host);
  return w;
}

template <class K, int R, class Q>
void put_rule_extras(ExtraData& e, const Q& q) {
  constexpr Shape shape = kernel_shapes<K>().s[R];
  const auto& rule = rule_of<R>(q);
  using Rule = std::remove_cvref_t<decltype(rule)>;
  if constexpr (shape == Shape::QuadratureXYoZ) {
    static_assert(QuadratureRule<Rule>,
                  "a GH_QUADRATURE_XYoZ kernel is called with the quadrature rule last (with two shapes, the rules "
                  "in gh_shape order)");
    e.quadrature = Quadrature{rule.nqp_h, rule.nqp_v, rule.wqp_h, rule.wqp_v};
  } else if constexpr (shape == Shape::QuadratureFace || shape == Shape::QuadratureEdge) {
    static_assert(FaceRule<Rule>, "a GH_QUADRATURE_FACE or GH_QUADRATURE_EDGE kernel is called with the quadrature "
                                  "rule (np, points[face][point], weights[face][point]) last (with two shapes, the "
                                  "rules in gh_shape order)");
    const int n = static_cast<int>(rule.weights.size());
    if constexpr (shape == Shape::QuadratureFace)
      e.face_quadrature = FaceQuadrature{n, rule.np, face_rule_weights(rule)};
    else
      e.edge_quadrature = EdgeQuadrature{n, rule.np, face_rule_weights(rule)};
  }
}

// What the algorithm passes after the arguments of an inter-grid kernel: the map from each coarse cell to the fine
// cells under it (components/driver/coordinates.hpp's MeshMap).
template <class M>
concept InterGridMap = requires(const M& m) {
  { m.ncpc_x } -> std::convertible_to<int>;
  { m.ncpc_y } -> std::convertible_to<int>;
  m.cell_map;
};

template <class K, class Q, class... A>
ExtraData make_extras(const Mesh& mesh, const Q& q, const A&... a) {
  ExtraData e;
  constexpr ExtraList list = extra_kinds<K>();
  if constexpr (applies_operator_bcs<K>()) {
    static_assert(K::meta_args.size() == 1 && K::meta_args[0].type == ArgType::Operator,
                  "enforce_operator_bc has one LMA operator argument");
    e.boundary_dofs = boundary_dofs_of(nth<0>(a...).fs_to());
  } else if constexpr (applies_bcs<K>()) {
    constexpr int b = bc_arg<K>();
    static_assert(b >= 0, "a boundary-condition kernel needs a field on ANY_SPACE(1)");
    e.boundary_dofs = boundary_dofs_of(field_of(nth<b>(a...)).fs());
  }
  if constexpr (kernel_shapes<K>().n >= 1 && kernel_shape<K>() != Shape::Evaluator) put_rule_extras<K, 0>(e, q);
  if constexpr (kernel_shapes<K>().n == 2) put_rule_extras<K, 1>(e, q);
  if constexpr (is_intergrid<K>()) {
    static_assert(InterGridMap<Q>, "an inter-grid kernel is called with the cell map (ncpc_x, ncpc_y, cell_map) last");
    constexpr int fine = intergrid_arg<K>(MeshArg::Fine);
    static_assert(fine >= 0, "an inter-grid kernel needs a field with mesh_arg = GH_FINE");
    e.cell_map = q.cell_map;
    e.ncpc_x = q.ncpc_x;
    e.ncpc_y = q.ncpc_y;
    // PSyclone: ncell_fine = get_last_halo_cell(depth=2) of the fine mesh (it only dimensions the fine dofmap).
    const Mesh& fine_mesh = field_of(nth<fine>(a...)).fs().mesh();
    e.ncell_fine = fine_mesh.last_halo_cell(std::min(2, fine_mesh.halo_depth()));
  }
  for (int i = 0; i < list.n; ++i) {
    switch (list.kind[i]) {
      case ExtraKind::NormalsH: e.normals[0] = reference_normals(false, 0, 4); break;
      case ExtraKind::NormalsV: e.normals[1] = reference_normals(false, 4, 2); break;
      case ExtraKind::Normals: e.normals[2] = reference_normals(false, 0, 6); break;
      case ExtraKind::OutNormalsH: e.normals[3] = reference_normals(true, 0, 4); break;
      case ExtraKind::OutNormalsV: e.normals[4] = reference_normals(true, 4, 2); break;
      case ExtraKind::OutNormals: e.normals[5] = reference_normals(true, 0, 6); break;
      case ExtraKind::AdjacentFace: e.adjacent_face = adjacent_face_of(mesh); break;
      case ExtraKind::LiteCellStencil: e.lite_cell_stencil = lite_cell_stencil_of(mesh); break;
      default: break;
    }
  }
  (void)q;
  (void)mesh;
  return e;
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
    } else if constexpr (M.mesh == MeshArg::Fine) {
      return std::type_identity<const WholeField<Real>&>{};
    } else if constexpr (M.vector_size > 1 && M.stencil.shape == StencilShape::Cross2D) {
      return std::type_identity<const ColumnStencil2DVector<const R, M.vector_size>&>{};
    } else if constexpr (M.vector_size > 1 && M.stencil.shape != StencilShape::None) {
      return std::type_identity<const ColumnStencilVector<const R, M.vector_size>&>{};
    } else if constexpr (M.vector_size > 1) {
      return std::type_identity<const ColumnFieldVector<Real, M.vector_size>&>{};
    } else if constexpr (M.stencil.shape == StencilShape::Cross2D) {
      return std::type_identity<const ColumnStencil2D<const R>&>{};
    } else if constexpr (M.stencil.shape != StencilShape::None) {
      return std::type_identity<const ColumnStencil<const R>&>{};
    } else {
      return std::type_identity<const ColumnField<Real>&>{};
    }
  } else if constexpr (M.type == ArgType::Operator) {
    using R = value_t<A>;
    using Real = std::conditional_t<writes(M.access), R, const R>;
    return std::type_identity<const ColumnOperator<Real>&>{};
  } else {
    using Real = std::conditional_t<writes(M.access), r_solver, const r_solver>;
    return std::type_identity<const ColumnColumnwiseOperator<Real>&>{};
  }
}

template <class K, std::size_t J>
struct BasisRef {
  using type = const BasisOf<K, J>&;
};

// What a DOF kernel is called with for metadata entry M: the dof's value (a
// reference where it updates it), and for GH_FIELD*N one such value for each
// component, as PSyclone passes them.
template <class... T>
struct TypeList {};
template <class... L>
struct ConcatLists;
template <>
struct ConcatLists<> {
  using type = TypeList<>;
};
template <class... T>
struct ConcatLists<TypeList<T...>> {
  using type = TypeList<T...>;
};
template <class... T, class... U, class... Rest>
struct ConcatLists<TypeList<T...>, TypeList<U...>, Rest...> : ConcatLists<TypeList<T..., U...>, Rest...> {};

template <class T, std::size_t... C>
constexpr auto repeat_type(std::index_sequence<C...>) {
  return TypeList<std::conditional_t<(C < 1000), T, T>...>{};
}
template <class K, Arg M, class A>
struct DofAccessors {
  using one = typename decltype(accessor_type<K, M, A>())::type;
  static constexpr std::size_t n = (M.type == ArgType::Field && M.vector_size >= 2) ? M.vector_size : 1;
  using type = decltype(repeat_type<one>(std::make_index_sequence<n>{}));
};
template <class K, class List>
struct DofInvocable;
template <class K, class... T>
struct DofInvocable<K, TypeList<T...>> : std::bool_constant<std::is_invocable_v<const K&, T...>> {};

template <class K, class Seq, class... A>
struct Signature;
template <class K, std::size_t... I, class... A>
struct Signature<K, std::index_sequence<I...>, A...> {
  // After the accessors and basis functions come the extras (boundary_dofs, reference-element and mesh properties,
  // the quadrature rule), in PSyclone's order.
  template <class... Pre, std::size_t... J, std::size_t... E>
  static constexpr bool cell_call(std::index_sequence<J...>, std::index_sequence<E...>) {
    return std::is_invocable_v<const K&, const Column&, Pre...,
                               typename decltype(accessor_type<K, K::meta_args[I], A>())::type...,
                               typename BasisRef<K, J>::type..., typename ExtraRef<K, E>::type...>;
  }
  static constexpr bool dof_call() {
    return DofInvocable<K, typename ConcatLists<typename DofAccessors<K, K::meta_args[I], A>::type...>::type>::value;
  }
};

template <class K, class... A>
constexpr bool signature_ok() {
  if constexpr (K::meta_args.size() != sizeof...(A)) {
    return true;  // reported by the argument-count assertion
  } else {
    using Sig = Signature<K, std::index_sequence_for<A...>, A...>;
    if constexpr (is_cell_kernel(K::operates_on))
      if constexpr (is_intergrid<K>())
        return Sig::template cell_call<const CellMap&>(std::make_index_sequence<n_basis_args<K>()>{},
                                                       std::make_index_sequence<n_extras<K>()>{});
      else
        return Sig::template cell_call<>(std::make_index_sequence<n_basis_args<K>()>{},
                                         std::make_index_sequence<n_extras<K>()>{});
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

template <class K, class P, class B, std::size_t... I, std::size_t... J, std::size_t... E>
KOKKOS_INLINE_FUNCTION void call_column(const K& k, const Column& col, const P& pack, const B& basis,
                                        const ExtraData& extras, std::index_sequence<I...>, std::index_sequence<J...>,
                                        std::index_sequence<E...>) {
  if constexpr (is_intergrid<K>())
    k(col, CellMap{extras.cell_map, col.cell, extras.ncpc_x, extras.ncpc_y, extras.ncell_fine},
      leaf<I>(pack).at(col.cell)..., basis_at<K, J>(basis)..., extra_value<K, E>(extras, col.cell)...);
  else
    k(col, leaf<I>(pack).at(col.cell)..., basis_at<K, J>(basis)..., extra_value<K, E>(extras, col.cell)...);
}

// Calls a DOF kernel with the value of every argument at dof df, in metadata
// order, a field vector contributing one value per component. `acc` is the
// reduction variable (null when the kernel has none).
template <class K, class P, std::size_t J, class... Args>
KOKKOS_INLINE_FUNCTION void call_dof_from(const K& k, const int df, r_def* acc, const P& pack, Args&&... args) {
  if constexpr (J == K::meta_args.size()) {
    k(std::forward<Args>(args)...);
  } else if constexpr (static_cast<int>(J) == reduction_arg<K>()) {
    call_dof_from<K, P, J + 1>(k, df, acc, pack, std::forward<Args>(args)..., *acc);
  } else {
    leaf<J>(pack).dofs(df, [&](auto&&... values) {
      call_dof_from<K, P, J + 1>(k, df, acc, pack, std::forward<Args>(args)..., std::forward<decltype(values)>(values)...);
    });
  }
}

template <class K, class P, std::size_t... I>
KOKKOS_INLINE_FUNCTION void call_dof(const K& k, const int df, const P& pack, std::index_sequence<I...>) {
  call_dof_from<K, P, 0>(k, df, nullptr, pack);
}

template <class K, class P, std::size_t... I>
KOKKOS_INLINE_FUNCTION void call_dof_reduce(const K& k, const int df, r_def& acc, const P& pack,
                                            std::index_sequence<I...>) {
  call_dof_from<K, P, 0>(k, df, &acc, pack);
}

// --- halo bookkeeping --------------------------------------------------------------------------------

// A kernel may declare `static constexpr bool stencil_clipped_at_halo = true;`: its stencils may reach past the
// edge of the halo. LFRic builds such a stencil with a warning, leaving out the cells off the halo, and the
// hand-written PSy layers of the kernels that use one (remap_on_extended_mesh) exchange the field to the whole
// halo; so the depth such a kernel needs clean stops at the mesh's halo depth.
template <class K>
constexpr bool has_clipped_stencils() {
  if constexpr (requires { K::stencil_clipped_at_halo; })
    return K::stencil_clipped_at_halo;
  else
    return false;
}

// The halo depth argument I must be clean to before a cell loop that runs to `loop_depth`.
template <class K, std::size_t I, class A>
int read_depth(const A& a, const int loop_depth) {
  constexpr Arg M = K::meta_args[I];
  int depth = read_halo_depth(M, loop_depth, stencil_extent_of<M>(a));
  if constexpr (has_clipped_stencils<K>() && M.type == ArgType::Field && M.stencil.shape != StencilShape::None)
    depth = std::min(depth, field_of(a).fs().mesh().halo_depth());
  return depth;
}

template <class K, std::size_t I, class A>
void exchange_before(const A& a, const int loop_depth) {
  constexpr Arg M = K::meta_args[I];
  if constexpr (M.type == ArgType::Field) {
    const int depth = read_depth<K, I>(a, loop_depth);
    if (depth == 0) return;
    if constexpr (is_vector_arg<A>::value) {
      for (const auto& f : vector_of(a)) exchange_one(f, depth, kernel_name<K>());
    } else {
      exchange_one(field_of(a), depth, kernel_name<K>());
    }
  }
}

// Prefetch what an argument holds to the space the loop runs in (see psy::prefetch_view).
template <class A>
void prefetch_arg(const A& a, const bool to_device) {
  if constexpr (is_operator<A>::value)
    psy::prefetch_view(a.matrix(), to_device);
  else if constexpr (is_columnwise<A>::value)
    psy::prefetch_view(a.view().matrix, to_device);
  else if constexpr (is_stencil_arg<A>::value)
    prefetch_arg(a.field, to_device);
  else if constexpr (is_field_vector<A>::value)
    for (const auto& f : a) prefetch_arg(f, to_device);
  else if constexpr (is_field<A>::value)
    psy::prefetch_view(a.data(), to_device);
}
template <class Exec, class... A>
void prefetch_args(const A&... a) {
  if constexpr (host_accessible && !std::is_same_v<Exec, Kokkos::DefaultHostExecutionSpace>)
    (prefetch_arg(a, true), ...);
  else if constexpr (host_accessible) {
    (prefetch_arg(a, false), ...);
    psy::prefetch_wait();  // the host loop reads the data at once: let the migration finish first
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
    case FsKind::W2Broken: return "W2broken";
    case FsKind::W2HBroken: return "W2Hbroken";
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
         std::to_string(fs.undf()) + (fs.ndata() > 1 ? ", ndata " + std::to_string(fs.ndata()) : std::string()) + ")";
}

// The port's discontinuous spaces (no dof shared between cells).
inline bool kind_is_discontinuous(const FsKind k) {
  return k == FsKind::W3 || k == FsKind::Wtheta || k == FsKind::W2V || k == FsKind::W2Broken || k == FsKind::W2HBroken;
}

inline bool same_space(const FunctionSpace& a, const FunctionSpace& b) {
  return a.kind() == b.kind() && a.ndf() == b.ndf() && a.undf() == b.undf() && a.ndata() == b.ndata();
}

// Does a space of kind k satisfy the metadata's space? `known` is false for
// metadata spaces the port has no FsKind for.
//
// w2_parts: the kernel declares `static constexpr bool w2_parts = true;`. LFRic
// kernels documented for "W2 or W2H" (w3_to_w2_average_kernel), or that name W2
// for a flux the algorithm holds on W2H (consistent_dispersion_kernel), are
// given W2H or W2V fields under their W2 label. PSyclone does not check the
// space: the loop, colouring and halo rules follow the label, and the kernel
// sees the field's own ndf and dofmap (the Fortran's ndf_w2 is the field's).
// Without the flag a W2 label accepts W2 only. The same flag lets a W2broken label take a W2Hbroken field.
//
// w2broken_takes_w2: the kernel declares `static constexpr bool w2broken_takes_w2 = true;`.
// restrict_masked_w2_kernel names W2broken for the coarse field it writes, and limited_area_constants_mod gives it
// the (continuous) W2 mask. The loop follows the label: owned cells, not coloured, so a shared face is written by
// both its cells, which is only right because they write the same value.
inline bool space_accepts(const SpaceId m, const FsKind k, bool& known, const bool w2_parts = false,
                          const bool w2broken_takes_w2 = false) {
  known = true;
  switch (m.name) {
    case SpaceId::W0: return k == FsKind::W0;
    case SpaceId::W1: return k == FsKind::W1;
    case SpaceId::W2: return k == FsKind::W2 || (w2_parts && (k == FsKind::W2H || k == FsKind::W2V));
    case SpaceId::W2H: return k == FsKind::W2H;
    case SpaceId::W2V: return k == FsKind::W2V;
    case SpaceId::W3: return k == FsKind::W3;
    case SpaceId::Wtheta: return k == FsKind::Wtheta;
    case SpaceId::Wchi: return k == FsKind::Wchi;
    case SpaceId::AnyW2: return k == FsKind::W2 || k == FsKind::W2H || k == FsKind::W2V || k == FsKind::W2Broken;
    // With w2_parts, the horizontal part too: apply_mixed_u_operator_kernel and assemble_w2h_from_w2hb_kernel name
    // W2broken for the W2Hbroken field mixed_operator_alg gives them.
    case SpaceId::W2broken:
      return k == FsKind::W2Broken || (w2_parts && k == FsKind::W2HBroken) || (w2broken_takes_w2 && k == FsKind::W2);
    case SpaceId::AnySpace: return true;
    // LFRic's convention, not only for discontinuous spaces: a kernel that
    // writes each dof from one cell only (selecting faces by cell) may be given
    // a continuous field under this label, e.g. split_w2_field_kernel's W2H
    // output, GH_WRITE ANY_DISCONTINUOUS_SPACE_2 (lfric_core components/science/
    // source/kernel/inter_function_space/split_w2_field_kernel_mod.F90; generated
    // loop in gravity_wave sci_split_combine_w2_alg_mod_psy.f90: owned cells,
    // uncoloured, set_dirty only). PSyclone does not check the space, and the loop,
    // halo and colouring rules follow the metadata label (discontinuous), so any
    // space is accepted; the label-consistency rule below still applies.
    case SpaceId::AnyDiscontinuousSpace: (void)kind_is_discontinuous; return true;
    case SpaceId::W2trace: case SpaceId::W2Htrace: case SpaceId::W2Vtrace:
      known = false;
      return false;
  }
  known = false;
  return false;
}

[[noreturn]] inline void refuse(const char* kernel, const std::size_t arg, const std::string& what) {
  throw std::runtime_error(std::string(kernel) + ": argument " + std::to_string(arg + 1) + " " + what);
}

// One function space an argument lives on: a field's, or an operator's "to" or
// "from" space.
struct SpaceUse {
  enum Role { Field, To, From };
  const FunctionSpace* fs = nullptr;  // null for an argument with no space (a scalar)
  SpaceId meta{};                     // the space the metadata names
  std::size_t arg = 0;                // the argument, counting from 0
  Role role = Field;
  bool w2_parts = false;              // the kernel accepts W2H / W2V fields under a W2 label
  bool w2broken_takes_w2 = false;     // the kernel accepts a W2 field under a W2broken label
};

// Every field is on the space its metadata names, every operator maps the
// space it names to the space it names, and uses sharing an ANY_SPACE(n),
// ANY_DISCONTINUOUS_SPACE(n) or ANY_W2 label share a space. (Arguments count
// from 1.)
inline void check_spaces(const char* kernel, const SpaceUse* use, const std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) {
    const SpaceUse& u = use[i];
    if (!u.fs) continue;
    bool known = true;
    if (!space_accepts(u.meta, u.fs->kind(), known, u.w2_parts, u.w2broken_takes_w2)) {
      if (!known)
        refuse(kernel, u.arg,
               "has metadata space " + space_name(u.meta) + ", which this port has no function space for");
      if (u.role == SpaceUse::Field)
        refuse(kernel, u.arg, "expects a field on " + space_name(u.meta) + " but was passed one on " + describe(*u.fs));
      refuse(kernel, u.arg,
             "expects an operator with " + std::string(u.role == SpaceUse::To ? "to" : "from") + " space " +
                 space_name(u.meta) + " but was passed one with " + (u.role == SpaceUse::To ? "to" : "from") +
                 " space " + describe(*u.fs));
    }
    if (u.meta.name != SpaceId::AnySpace && u.meta.name != SpaceId::AnyDiscontinuousSpace &&
        u.meta.name != SpaceId::AnyW2)
      continue;
    for (std::size_t j = 0; j < i; ++j) {
      const SpaceUse& v = use[j];
      if (!v.fs || !(v.meta == u.meta)) continue;
      if (!same_space(*u.fs, *v.fs)) {
        const std::string other = "argument " + std::to_string(v.arg + 1) +
                                  (v.role == SpaceUse::Field ? "" : (v.role == SpaceUse::To ? " (to space)" : " (from space)"));
        if (u.role == SpaceUse::Field)
          refuse(kernel, u.arg, "expects a field on " + space_name(u.meta) + ", the space of " + other + " (" +
                                    describe(*v.fs) + "), but was passed one on " + describe(*u.fs));
        refuse(kernel, u.arg, "expects an operator with " + std::string(u.role == SpaceUse::To ? "to" : "from") +
                                  " space " + space_name(u.meta) + ", the space of " + other + " (" +
                                  describe(*v.fs) + "), but was passed one with " +
                                  (u.role == SpaceUse::To ? "to" : "from") + " space " + describe(*u.fs));
      }
      break;  // the first with the label stands for them all
    }
  }
}

// The spaces of an argument (two slots: a field uses the first; an operator its
// "to" then its "from" space), after checking that every component of a field
// vector is on one space.
template <Arg M, class A>
void collect_spaces(const char* kernel, const std::size_t pos, const A& a, SpaceUse* out) {
  if constexpr (M.type == ArgType::Field) {
    if constexpr (is_vector_arg<A>::value) {
      const auto& v = vector_of(a);
      for (std::size_t c = 1; c < v.size(); ++c)
        if (!same_space(v[c].fs(), v[0].fs()))
          refuse(kernel, pos, "is a field vector whose component " + std::to_string(c + 1) + " is on " +
                                  describe(v[c].fs()) + " but component 1 is on " + describe(v[0].fs()));
    }
    out[0] = {&field_of(a).fs(), M.space, pos, SpaceUse::Field};
  } else if constexpr (M.type == ArgType::Operator || M.type == ArgType::ColumnwiseOperator) {
    out[0] = {&a.fs_to(), M.space, pos, SpaceUse::To};
    out[1] = {&a.fs_from(), M.from_space, pos, SpaceUse::From};
  } else {
    (void)kernel;
    (void)pos;
    (void)a;
    (void)out;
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
    if constexpr (is_cell_kernel(K::operates_on)) {
      const int read = read_depth<K, I>(a, loop_depth);
      if (read > need) need = read;
    }
    check_halo(kernel, I, field_of(a).fs(), need);
  }
}

template <class K>
constexpr bool has_w2_parts() {
  if constexpr (requires { K::w2_parts; })
    return K::w2_parts;
  else
    return false;
}

template <class K>
constexpr bool has_w2broken_takes_w2() {
  if constexpr (requires { K::w2broken_takes_w2; })
    return K::w2broken_takes_w2;
  else
    return false;
}

// What invoke checks once per call, before the loop and any halo exchange:
// spaces and halo depths. Throws std::runtime_error naming the kernel and the
// argument.
// The halo depth the kernel's loop runs to: the algorithm's for a halo kernel (`given`), else PSyclone's rule.
template <class K>
int loop_halo_depth(const int given) {
  if constexpr (is_halo_kernel(K::operates_on))
    return given;
  else if constexpr (K::operates_on == OperatesOn::CellColumn)
    return cell_loop_halo_depth<K>();
  else
    return kernel_dof_halo_depth<K>();
}

template <class K, std::size_t... I, class... A>
void check_arguments(const int given_depth, std::index_sequence<I...>, const A&... a) {
  const char* kernel = kernel_name<K>();
  std::array<SpaceUse, 2 * sizeof...(A)> spaces{};  // two slots each: an operator has a "to" and a "from" space
  (collect_spaces<K::meta_args[I]>(kernel, I, a, spaces.data() + 2 * I), ...);
  if constexpr (has_w2_parts<K>())
    for (SpaceUse& u : spaces) u.w2_parts = true;
  if constexpr (has_w2broken_takes_w2<K>())
    for (SpaceUse& u : spaces) u.w2broken_takes_w2 = true;
  check_spaces(kernel, spaces.data(), spaces.size());

  constexpr int it = iteration_arg<K>();
  if constexpr (it >= 0) {
    const int depth = loop_halo_depth<K>(given_depth);
    if (depth < 0)
      throw std::runtime_error(std::string(kernel) + ": the halo depth of the loop is negative");
    const Mesh& mesh = arg_fs(nth<it>(a...)).mesh();
    if (depth > mesh.halo_depth())
      throw std::runtime_error(std::string(kernel) + ": the loop runs to halo depth " + std::to_string(depth) +
                               " but the mesh has halo depth " + std::to_string(mesh.halo_depth()));
    (check_field_halo<K, I>(kernel, a, depth), ...);
  }
}

// True for a kernel with column arrays (column_scratch.hpp), which declares how much memory they take.
template <class K>
constexpr bool uses_column_scratch() {
  return requires { K::column_scratch_bytes(1); };
}

// The loop bodies are named functors rather than lambdas: nvcc's extended device lambdas need the enclosing function
// template to have at most one trailing parameter pack, which invoke_cells / invoke_dofs (index pack + argument pack)
// do not.
template <class K, class P, class B, class X, class Seq>
struct CellBody;
template <class K, class P, class B, class X, std::size_t... I>
struct CellBody<K, P, B, X, std::index_sequence<I...>> {
  K k;
  P pack;
  B basis;
  X extras;
  int nlayers;
#ifdef LFRIC_DYNAMIC_COLUMN_SCRATCH
  // On the device a kernel with column scratch is called with its slice (column_pool.hpp); here, on the host, it gets the
  // calling thread's buffer.
  KOKKOS_FUNCTION void operator()(const int cell) const {
    ColumnScratch scratch;
    if constexpr (uses_column_scratch<K>()) {
      KOKKOS_IF_ON_HOST((scratch = host_column_scratch(K::column_scratch_bytes(column_levels_of(nlayers)));))
    }
    (*this)(cell, scratch);
  }
  KOKKOS_FUNCTION void operator()(const int cell, const ColumnScratch& scratch) const {
    call_column(k, Column{cell, nlayers, scratch}, pack, basis, extras, std::index_sequence<I...>{},
                std::make_index_sequence<n_basis_args<K>()>{}, std::make_index_sequence<n_extras<K>()>{});
  }
#else
  KOKKOS_FUNCTION void operator()(const int cell) const {
    call_column(k, Column{cell, nlayers}, pack, basis, extras, std::index_sequence<I...>{},
                std::make_index_sequence<n_basis_args<K>()>{}, std::make_index_sequence<n_extras<K>()>{});
  }
#endif
};

template <class K, class P, class Seq>
struct DofBody;
template <class K, class P, std::size_t... I>
struct DofBody<K, P, std::index_sequence<I...>> {
  K k;
  P pack;
  KOKKOS_FUNCTION void operator()(const int df) const { call_dof(k, df, pack, std::index_sequence<I...>{}); }
};

template <class K, class P, class Seq>
struct DofReduceBody;
template <class K, class P, std::size_t... I>
struct DofReduceBody<K, P, std::index_sequence<I...>> {
  K k;
  P pack;
  KOKKOS_FUNCTION void operator()(const int df, r_def& local) const {
    call_dof_reduce(k, df, local, pack, std::index_sequence<I...>{});
  }
};

// A kernel whose metadata says a written field is discontinuous but which is used on a space whose dofs cells share
// (split/combine_w2_field above lowest order) declares `static constexpr bool coloured = true`: its cells run colour by
// colour (in cell order under --reference-order), as for a kernel writing a continuous space, so the cell that writes a
// shared dof last is the same on every backend.
template <class K>
constexpr bool loop_coloured() {
  if constexpr (requires { requires K::coloured; })
    return true;
  else
    return writes_shared_dofs<K>();
}

// A kernel whose result depends on the order its cells are visited in (a counter or a flag one cell sets and the
// next reads: the first cell to reach a face claims it) declares `static constexpr bool sequential = true`. Its loop
// runs in cell order on one host thread on every backend, as the unthreaded Fortran PSy loop does (PSyclone would
// colour it when threaded, which changes the answer), whatever the kernel writes; so a HALO_CELL_COLUMN kernel may
// write dofs shared between cells.
template <class K>
constexpr bool loop_sequential() {
  if constexpr (requires { requires K::sequential; })
    return true;
  else
    return false;
}

template <class K, class Q, std::size_t... I, class... A>
void invoke_cells(const K& k, const Q& q, const int given_depth, std::index_sequence<I...> seq, const A&... a) {
  constexpr int it = iteration_arg<K>();
  static_assert(it >= 0, "a CELL_COLUMN kernel needs a field or operator argument");
  static_assert(reduction_arg<K>() < 0, "reductions in CELL_COLUMN kernels are not supported yet");
  static_assert(K::operates_on != OperatesOn::HaloCellColumn || !writes_shared_dofs<K>() || loop_sequential<K>(),
                "a HALO_CELL_COLUMN kernel that writes dofs shared between cells is not supported yet (unless it is "
                "sequential)");
  constexpr int first = first_field_or_operator<K>();
  const FunctionSpace& fs = arg_fs(nth<it>(a...));
  const Mesh& mesh = fs.mesh();
  // PSyclone's loop bounds: owned cells, or out to last_halo_cell(depth); a HALO_CELL_COLUMN kernel starts after
  // the last owned cell (last_edge_cell + 1 in the Fortran's numbering).
  const int depth = loop_halo_depth<K>(given_depth);
  const int ncells = depth == 0 ? mesh.last_edge_cell() : mesh.last_halo_cell(depth);
  const int first_cell = K::operates_on == OperatesOn::HaloCellColumn ? mesh.last_edge_cell() : 0;

  {
    psy::prof::Timer timer("halo+mark");
    (exchange_before<K, I>(a, depth), ...);
  }

  {
    psy::prof::Timer timer(std::string("prefetch:") + kernel_name<K>());
    // A coloured loop in reference order runs serially on the host, so what it touches goes there.
    if (loop_sequential<K>() || (loop_coloured<K>() && options().reference_order))
      prefetch_args<Kokkos::DefaultHostExecutionSpace>(a...);
    else
      prefetch_args<KernelSpace<K>>(a...);
  }
  psy::prof::Timer setup_timer(std::string("setup:") + kernel_name<K>());
  const auto basis = basis_args<K>(q, a...);
  const ExtraData extras = make_extras<K>(mesh, q, a...);
  const detail::Pack<decltype(make_binder<K::meta_args[I]>(a, kernel_name<K>()))...> pack(
      make_binder<K::meta_args[I]>(a, kernel_name<K>())...);
  // PSyclone: nlayers_<first field or operator> = <it>_proxy%vspace (fs_from) %get_nlayers().
  const int nlayers = arg_fs(nth<first>(a...)).nlayers();
  const CellBody<K, std::remove_cv_t<decltype(pack)>, std::remove_cv_t<decltype(basis)>, ExtraData,
                 std::index_sequence<I...>>
      body{k, pack, basis, extras, nlayers};
  setup_timer.stop();
  if constexpr (loop_sequential<K>()) {
    require_host("A sequential kernel");
    psy::prof::Timer timer(kernel_name<K>());
    for (int cell = first_cell; cell < ncells; ++cell) body(cell);
  }
#if defined(LFRIC_DYNAMIC_COLUMN_SCRATCH) && defined(KOKKOS_ENABLE_CUDA)
  else if constexpr (uses_column_scratch<K>() && !std::is_same_v<KernelSpace<K>, Kokkos::DefaultHostExecutionSpace>) {
    const std::size_t slice = K::column_scratch_bytes(column_levels_of(nlayers));
    if constexpr (loop_coloured<K>())
      for_each_cell_coloured_scratch<KernelSpace<K>>(kernel_name<K>(), mesh, ncells, slice, body);
    else
      for_each_cell_scratch<KernelSpace<K>>(kernel_name<K>(), first_cell, ncells, slice, body);
  }
#endif
  else if constexpr (loop_coloured<K>())
    for_each_cell_coloured<KernelSpace<K>>(kernel_name<K>(), mesh, ncells, body);
  else if (first_cell == 0)
    for_each_cell<KernelSpace<K>>(kernel_name<K>(), ncells, body);
  else if (host_accessible && !std::is_same_v<KernelSpace<K>, Kokkos::DefaultHostExecutionSpace> &&
           serial_kernel(kernel_name<K>()))
    for (int cell = first_cell; cell < ncells; ++cell) body(cell);  // LFRIC_SERIAL_KERNELS debug aid
  else
    Kokkos::parallel_for(kernel_name<K>(), Kokkos::RangePolicy<KernelSpace<K>>(first_cell, std::max(first_cell, ncells)), body);
  fence_after_loop<KernelSpace<K>>();

  {
    psy::prof::Timer timer("halo+mark");
    (mark_after<K, I>(a, depth), ...);
  }
  (void)seq;
}

template <class K, std::size_t... I, class... A>
void invoke_dofs(const K& k, std::index_sequence<I...>, const A&... a) {
  constexpr int it = iteration_arg<K>();
  static_assert(it >= 0, "a DOF kernel needs a field argument");
  static_assert([] {
    for (const Arg& m : K::meta_args)
      if (m.stencil.shape != StencilShape::None ||
          (m.type != ArgType::Field && m.type != ArgType::Scalar))
        return false;
    return true;
  }(), "a DOF kernel takes fields, field vectors and scalars");
  const FunctionSpace& fs = field_of(nth<it>(a...)).fs();
  const detail::Pack<decltype(make_binder<K::meta_args[I]>(a, kernel_name<K>()))...> pack(
      make_binder<K::meta_args[I]>(a, kernel_name<K>())...);

  constexpr int r = reduction_arg<K>();
  if constexpr (r < 0) prefetch_args<KernelSpace<K>>(a...);
  if constexpr (r >= 0) {
    // Reductions run over owned dofs only, and are combined across processes.
    const Reduction& red = nth<r>(a...);
    constexpr Access acc = K::meta_args[r].access;
    const int n = fs.last_dof_owned();
    psy::prof::Timer timer(std::string("reduce:") + kernel_name<K>());
    r_def result = acc == Access::Sum ? 0.0 : (acc == Access::Min ? std::numeric_limits<r_def>::max()
                                                                   : -std::numeric_limits<r_def>::max());
    if (red.ordered) {
      require_host("Ordered reduction");
      prefetch_args<Kokkos::DefaultHostExecutionSpace>(a...);
      for (int df = 0; df < n; ++df) call_dof_reduce(k, df, result, pack, std::index_sequence<I...>{});
    } else {
      prefetch_args<KernelSpace<K>>(a...);
      const DofReduceBody<K, std::remove_cv_t<decltype(pack)>, std::index_sequence<I...>> body{k, pack};
      if constexpr (acc == Access::Sum)
        Kokkos::parallel_reduce(kernel_name<K>(), Kokkos::RangePolicy<KernelSpace<K>>(0, n), body, result);
      else if constexpr (acc == Access::Min)
        Kokkos::parallel_reduce(kernel_name<K>(), Kokkos::RangePolicy<KernelSpace<K>>(0, n), body, Kokkos::Min<r_def>(result));
      else
        Kokkos::parallel_reduce(kernel_name<K>(), Kokkos::RangePolicy<KernelSpace<K>>(0, n), body, Kokkos::Max<r_def>(result));
    }
    red.result = acc == Access::Sum ? parallel::global_sum(result)
                                    : (acc == Access::Min ? parallel::global_min(result) : parallel::global_max(result));
  } else {
    constexpr int depth = kernel_dof_halo_depth<K>();
    const int n = depth == 0 ? fs.last_dof_annexed() : fs.last_dof_halo(depth);
    for_each_dof<KernelSpace<K>>(kernel_name<K>(), n, DofBody<K, std::remove_cv_t<decltype(pack)>, std::index_sequence<I...>>{k, pack});
    (mark_after<K, I>(a, depth), ...);
  }
}

}  // namespace detail

namespace detail {

// The checks and the loop, for the kernel's own arguments `a` and the
// quadrature rule `q` (NoQuadrature when the kernel has none).
template <class K, class Q, class... A>
void invoke_checked(const K& k, const Q& q, const int given_depth, const A&... a) {
  static_assert(detail::HasName<K>,
                "psy::invoke: a kernel needs 'static constexpr const char* name' (it labels the Kokkos loop)");
  static_assert(K::meta_args.size() == sizeof...(A), "psy::invoke: the arguments do not match the kernel's meta_args");
  static_assert(detail::signature_ok<K, A...>(),
                "psy::invoke: the kernel's operator() does not match its meta_args: it must take a const psy::Column& "
                "(CELL_COLUMN kernels only), then for each meta_args entry the accessor the metadata implies "
                "(psy::in / psy::out / psy::inout, psy::in_vector<N>, psy::in_stencil, psy::in_operator / "
                "psy::out_operator, ... of the passed field's or operator's value type, or the scalar), then one "
                "psy::Basis per requested basis / diff-basis function, then (where the kernel is a boundary-condition "
                "kernel) a psy::BoundaryDofs, then the reference-element and mesh properties the metadata names (face counts "
                "first, then the arrays, then adjacent_face) and the rule ((GH_QUADRATURE_XYoZ) a psy::Quadrature, "
                "(_FACE) a psy::FaceQuadrature, (_EDGE) a psy::EdgeQuadrature); a DOF kernel takes the dof's "
                "value (a reference where it updates it) for each entry");
  static_assert(K::operates_on != OperatesOn::Dof || kernel_dof_halo_depth<K>() == 0 || !detail::reads_a_field<K>(),
                "psy::invoke: a DOF kernel with redundant_halo_depth > 0 does no halo exchange, so it may read no "
                "field");
  static_assert(!detail::applies_bcs<K>() || detail::applies_operator_bcs<K>() || detail::bc_arg<K>() >= 0,
                "psy::invoke: a boundary-condition kernel (enforce_bc) needs a field on ANY_SPACE(1)");
  detail::check_arguments<K>(given_depth, std::index_sequence_for<A...>{}, a...);
  if constexpr (is_cell_kernel(K::operates_on))
    detail::invoke_cells(k, q, given_depth, std::index_sequence_for<A...>{}, a...);
  else if constexpr (K::operates_on == OperatesOn::Dof)
    detail::invoke_dofs(k, std::index_sequence_for<A...>{}, a...);
  else
    static_assert(K::operates_on != OperatesOn::Domain, "DOMAIN kernels are not supported by psy::invoke yet");
}

// A kernel with a quadrature rule (GH_QUADRATURE_XYoZ, _FACE, _EDGE): the rule is the last of the call's arguments;
// with two shapes, the two rules are, in gh_shape order.
template <class K, class Tuple, std::size_t... I>
void invoke_with_rule(const K& k, const Tuple& t, std::index_sequence<I...>) {
  constexpr std::size_t n = sizeof...(I);
  if constexpr (n_rule_args<K>() == 2) {
    using Q1 = std::remove_cvref_t<std::tuple_element_t<n, Tuple>>;
    using Q2 = std::remove_cvref_t<std::tuple_element_t<n + 1, Tuple>>;
    invoke_checked<K>(k, RulePair<Q1, Q2>{std::get<n>(t), std::get<n + 1>(t)}, 0, std::get<I>(t)...);
  } else {
    invoke_checked<K>(k, std::get<n>(t), 0, std::get<I>(t)...);
  }
}

// A HALO_CELL_COLUMN or OWNED_AND_HALO_CELL_COLUMN kernel: psy::halo_depth(n) is the last of the call's arguments.
template <class K, class Tuple, std::size_t... I>
void invoke_with_halo_depth(const K& k, const Tuple& t, std::index_sequence<I...>) {
  static_assert(std::is_same_v<std::remove_cvref_t<std::tuple_element_t<sizeof...(I), Tuple>>, HaloDepth>,
                "psy::invoke: a HALO_CELL_COLUMN or OWNED_AND_HALO_CELL_COLUMN kernel is called with "
                "psy::halo_depth(n) last");
  invoke_checked<K>(k, NoQuadrature{}, std::get<sizeof...(I)>(t).depth, std::get<I>(t)...);
}

}  // namespace detail

// Runs kernel `k` over the mesh with the given arguments, in the order of its
// meta_args. A kernel with gh_shape = GH_QUADRATURE_XYoZ, _FACE or _EDGE is
// called with the quadrature rule after them, as the Fortran invoke passes qr.
template <class K, class... A>
void invoke(const K& k, const A&... a) {
  if constexpr (is_halo_kernel(K::operates_on)) {
    static_assert(!detail::has_rule<K>(), "psy::invoke: halo kernels with a quadrature rule are not supported yet");
    static_assert(sizeof...(A) >= 1, "psy::invoke: a halo kernel is called with psy::halo_depth(n) last");
    detail::invoke_with_halo_depth<K>(k, std::forward_as_tuple(a...), std::make_index_sequence<(sizeof...(A) > 0 ? sizeof...(A) - 1 : 0)>{});
  } else if constexpr (detail::has_rule<K>()) {
    constexpr std::size_t nr = detail::n_rule_args<K>();
    static_assert(sizeof...(A) >= nr, "psy::invoke: a kernel with a quadrature shape is called with the quadrature rule last");
    detail::invoke_with_rule<K>(k, std::forward_as_tuple(a...),
                                std::make_index_sequence<(sizeof...(A) >= nr ? sizeof...(A) - nr : 0)>{});
  } else {
    detail::invoke_checked<K>(k, detail::NoQuadrature{}, 0, a...);
  }
}

}  // namespace lfric::psy
