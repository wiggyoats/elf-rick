// A field: one value per dof of a function space, held in a Kokkos view,
// plus a record of which halo depths hold up-to-date values.
// Stands in for LFRic's field types and their proxies. LFRic has one field
// type per precision; here the precision is a template parameter.
#pragma once

#include <Kokkos_Core.hpp>

#include <cstdlib>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>

#include "infrastructure/constants.hpp"
#include "infrastructure/function_space.hpp"
#include "infrastructure/psy.hpp"

namespace lfric {

using FieldData = lfric::View<r_def*>;

// Copies of a field refer to the same data and halo state, like Kokkos views.
template <class Real>
class FieldT {
 public:
  using value_type = Real;
  using Data = lfric::View<Real*>;

  FieldT() = default;
  explicit FieldT(std::shared_ptr<const FunctionSpace> fs, std::string name = "none")
      : name_(std::move(name)),
        fs_(std::move(fs)),
        data_(allocate(name_, fs_->undf())),
        halo_dirty_(std::make_shared<std::vector<bool>>(fs_->mesh().halo_depth(), true)) {}

  // On a CUDA build, allocating a managed view costs about 0.3 ms (cudaMallocManaged, the fences Kokkos puts around
  // it, the free), and a time step makes thousands of temporary fields. A field's data goes back to a pool of
  // same-sized views when its last copy is destroyed, and is zeroed when handed out again (a new field is zero).
  // The pool is emptied at Kokkos::finalize.
  struct Pool {
    std::mutex mutex;
    std::map<std::size_t, std::vector<Data>> free;
  };
  static Pool& pool() {
    static Pool* p = [] {
      Pool* q = new Pool;
      Kokkos::push_finalize_hook([q] {
        std::lock_guard<std::mutex> lock(q->mutex);
        q->free.clear();
      });
      return q;
    }();
    return *p;
  }
  static bool pooling() {
#ifdef KOKKOS_ENABLE_CUDA
    static const bool on = std::getenv("LFRIC_NO_FIELD_POOL") == nullptr;
    return on;
#else
    return false;
#endif
  }
  Data allocate(const std::string& name, const std::size_t n) {
    psy::prof::Timer timer("alloc:field");
    if (!pooling()) return Data(name, n);
    Pool& p = pool();
    Data d;
    {
      std::lock_guard<std::mutex> lock(p.mutex);
      auto& v = p.free[n];
      if (!v.empty()) {
        d = std::move(v.back());
        v.pop_back();
      }
    }
    if (d.is_allocated()) {
      Kokkos::deep_copy(d, Real(0));
    } else {
      d = Data(name, n);
    }
    lease_ = std::shared_ptr<Data>(new Data(d), [n](Data* q) {
      Pool& pp = pool();
      {
        std::lock_guard<std::mutex> lock(pp.mutex);
        pp.free[n].push_back(*q);
      }
      delete q;
    });
    return d;
  }

  bool is_initialised() const { return static_cast<bool>(fs_); }
  const std::string& name() const { return name_; }
  const FunctionSpace& fs() const { return *fs_; }
  std::shared_ptr<const FunctionSpace> fs_ptr() const { return fs_; }
  const Data& data() const { return data_; }
  int ndata() const { return fs_->ndata(); }  // values per dof (multidata fields)

  // The same data and halo state seen through another space that numbers its
  // dofs alike (a Wtheta field as W3 on the shifted mesh, as LFRic passes it).
  FieldT viewed_on(std::shared_ptr<const FunctionSpace> fs) const {
    if (fs->undf() != fs_->undf()) throw std::runtime_error("viewed_on: the spaces differ in size");
    FieldT f = *this;
    f.fs_ = std::move(fs);
    return f;
  }

  // Halo bookkeeping, as on LFRic's field proxy. Depths are 1-based.
  void set_dirty() const { halo_dirty_->assign(halo_dirty_->size(), true); }
  void set_clean(int depth) const {
    for (int d = 0; d < depth; ++d) (*halo_dirty_)[d] = false;
  }
  bool is_dirty(int depth) const { return (*halo_dirty_)[depth - 1]; }
  void halo_exchange(int depth) const {
    fs_->halo_routing(depth).exchange(data_);
    set_clean(depth);
  }

 private:
  std::string name_;
  std::shared_ptr<const FunctionSpace> fs_;
  std::shared_ptr<Data> lease_;  // returns data_ to the pool (declared before data_: set while data_ is built)
  Data data_;
  std::shared_ptr<std::vector<bool>> halo_dirty_;
};

using Field = FieldT<r_def>;           // LFRic field_type
using SolverField = FieldT<r_solver>;  // LFRic r_solver_field_type

}  // namespace lfric
