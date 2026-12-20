// Iterative solvers on vectors of fields. Ports of sci_field_vector_mod and
// the BiCGStab and GCR solvers of sci_iterative_solver_mod, with the Fortran's
// convergence messages.
#pragma once

#include <cstdio>
#include <cstdlib>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "infrastructure/field.hpp"
#include "support/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "components/science/algorithms.hpp"
#include "components/science/builtins.hpp"

namespace lfric {

// A list of fields treated as one vector (LFRic's field_vector_type and
// r_solver_field_vector_type). Scalars are passed in 64 bits and converted to
// the fields' precision; dot products and norms are returned in 64 bits.
template <class Real>
class FieldVectorT {
 public:
  using F = FieldT<Real>;

  FieldVectorT() = default;
  explicit FieldVectorT(std::vector<F> fields) : fields_(std::move(fields)) {}

  int size() const { return static_cast<int>(fields_.size()); }
  const F& operator[](int i) const { return fields_[i]; }

  // A new vector on the same function spaces, with its own storage.
  FieldVectorT duplicate() const {
    std::vector<F> out;
    for (const F& f : fields_) out.emplace_back(f.fs_ptr());
    return FieldVectorT(std::move(out));
  }
  void copy(const FieldVectorT& x) const {
    for (int i = 0; i < size(); ++i) builtins::setval_X(fields_[i], x[i]);
  }
  void set_scalar(const r_def c) const {
    for (const F& f : fields_) builtins::setval_c(f, static_cast<Real>(c));
  }
  void axpy(const r_def alpha, const FieldVectorT& x) const {  // this += alpha x
    for (int i = 0; i < size(); ++i) builtins::inc_X_plus_bY(fields_[i], static_cast<Real>(alpha), x[i]);
  }
  void axpby(const r_def a, const FieldVectorT& x, const r_def b, const FieldVectorT& y) const {  // this = a x + b y
    for (int i = 0; i < size(); ++i)
      builtins::aX_plus_bY(fields_[i], static_cast<Real>(a), x[i], static_cast<Real>(b), y[i]);
  }
  r_def field_norm(const int i) const { return std::sqrt(builtins::X_innerproduct_X(fields_[i])); }
  void aypx(const r_def alpha, const FieldVectorT& x) const {  // this = alpha this + x
    for (int i = 0; i < size(); ++i) builtins::inc_aX_plus_Y(static_cast<Real>(alpha), fields_[i], x[i]);
  }
  void scale(const r_def a) const {
    for (const F& f : fields_) builtins::inc_a_times_X(static_cast<Real>(a), f);
  }
  r_def dot(const FieldVectorT& x) const {
    r_def sum = 0.0;
    for (int i = 0; i < size(); ++i) sum = sum + builtins::X_innerproduct_Y(fields_[i], x[i]);
    return sum;
  }
  r_def norm() const {
    r_def sum = 0.0;
    for (const F& f : fields_) sum = sum + builtins::X_innerproduct_X(f);
    return std::sqrt(sum);
  }

 private:
  std::vector<F> fields_;
};

using FieldVector = FieldVectorT<r_def>;
using SolverFieldVector = FieldVectorT<r_solver>;

// y = A x
template <class Real>
struct LinearOperatorT {
  virtual ~LinearOperatorT() = default;
  virtual void apply(const FieldVectorT<Real>& x, const FieldVectorT<Real>& y) = 0;
};

// y = P^-1 x, an approximate inverse
template <class Real>
struct PreconditionerT {
  virtual ~PreconditionerT() = default;
  virtual void apply(const FieldVectorT<Real>& x, const FieldVectorT<Real>& y) = 0;
};

// Solves A x = b, starting from the x passed in.
template <class Real>
struct IterativeSolverT {
  virtual ~IterativeSolverT() = default;
  virtual void apply(const FieldVectorT<Real>& x, const FieldVectorT<Real>& b) = 0;
};

namespace solver_detail {
inline constexpr r_def EPS = 2.220446049250313e-16;
inline std::string int_field(const int value, const int width) {
  std::string s = std::to_string(value);
  if (static_cast<int>(s.size()) < width) s.insert(0, width - s.size(), ' ');
  return s;
}
}  // namespace solver_detail

// Port of precondition_only_solve: one application of the preconditioner,
// x = P^-1 b, with no iteration.
template <class Real>
class PreconditionOnlyT : public IterativeSolverT<Real> {
  using FieldVector = FieldVectorT<Real>;

 public:
  PreconditionOnlyT(LinearOperatorT<Real>& lin_op, PreconditionerT<Real>& prec, bool monitor_convergence)
      : lin_op_(lin_op), prec_(prec), monitor_(monitor_convergence) {
    if (!monitor_) log_event("Precondition only: No diagnostic norm output");
  }

  void apply(const FieldVector& x, const FieldVector& b) override {
    log_event("Precondition only starting", LogLevel::Debug);
    prec_.apply(b, x);
    if (monitor_) {
      const FieldVector res = b.duplicate();
      res.copy(b);
      const r_def e0 = res.norm();
      const FieldVector Ax = x.duplicate();
      lin_op_.apply(x, Ax);
      res.axpy(-1.0, Ax);
      const r_def e = res.norm();
      log_event("Precondition only error,init, relative: = " + fortran_e(e, 15, 8) + fortran_e(e0, 15, 8) +
                    fortran_e(e / e0, 15, 8),
                LogLevel::Debug);
    } else {
      log_event("Precondition only: ... finished", LogLevel::Debug);
    }
  }

 private:
  LinearOperatorT<Real>& lin_op_;
  PreconditionerT<Real>& prec_;
  bool monitor_;
};

// Port of chebyshev_solve: a fixed number of Chebyshev iterations, for an
// operator whose preconditioned eigenvalues lie in [lmin, lmax].
template <class Real>
class ChebyshevT : public IterativeSolverT<Real> {
  using FieldVector = FieldVectorT<Real>;

 public:
  ChebyshevT(LinearOperatorT<Real>& lin_op, PreconditionerT<Real>& prec, r_def r_tol, r_def a_tol, int max_iter,
             bool monitor_convergence, bool fail_on_non_converged, r_def lmin, r_def lmax)
      : lin_op_(lin_op),
        prec_(prec),
        r_tol_(r_tol),
        a_tol_(a_tol),
        max_iter_(max_iter),
        monitor_(monitor_convergence),
        fail_(fail_on_non_converged),
        lmin_(lmin),
        lmax_(lmax) {}

  void apply(const FieldVector& x, const FieldVector& b) override {
    using solver_detail::int_field;
    const int n_fields = x.size();
    std::vector<r_def> init_norm(n_fields, 0.0), final_norm(n_fields, 1.0);
    std::vector<bool> converged(n_fields, false);
    x.set_scalar(0.0);
    const FieldVector xp = x.duplicate(), xo = x.duplicate(), z = x.duplicate(), r = x.duplicate();
    xp.set_scalar(0.0);
    xo.set_scalar(0.0);
    z.set_scalar(0.0);
    if (monitor_)
      for (int n = 0; n < n_fields; ++n) init_norm[n] = std::max(1.0, b.field_norm(n));

    const r_def a1 = 2.0 / (lmax_ - lmin_);
    const r_def a2 = (lmax_ + lmin_) / (lmax_ - lmin_);
    const r_def a_over_b = a1 / a2;
    r_def w = 1.0;
    int final_iter = 0;
    bool all_converged = false;
    for (int iter = 1; iter <= max_iter_; ++iter) {
      if (iter > 1) lin_op_.apply(xo, z);
      r.axpby(1.0, b, -1.0, z);
      prec_.apply(r, z);
      w = 1.0 / (1.0 - w / (4.0 * (a2 * a2)));
      const r_def wa_over_b = w * a_over_b;
      x.axpby(wa_over_b, z, w, xo);
      x.axpy(1.0 - w, xp);
      if (monitor_) {
        std::fill(converged.begin(), converged.end(), false);
        final_iter = iter;
        lin_op_.apply(x, z);
        z.axpy(-1.0, b);
        for (int n = 0; n < n_fields; ++n) {
          final_norm[n] = z.field_norm(n);
          log_event("chebyshev[" + int_field(iter, 4) + "," + int_field(n + 1, 2) + "], residual       = " +
                    fortran_e(final_norm[n] / init_norm[n], 16, 8) + ", initial = " + fortran_e(init_norm[n], 16, 8));
          if (final_norm[n] / init_norm[n] < r_tol_ || final_norm[n] < a_tol_)
            converged[n] = true;
          else
            break;
        }
        all_converged = true;
        for (const bool c : converged) all_converged = all_converged && c;
        if (all_converged) break;
      }
      if (iter < max_iter_) {
        xp.copy(xo);
        xo.copy(x);
      }
    }
    if (monitor_) {
      r_def ratio_sum = 0.0, init_sum = 0.0;
      for (int n = 0; n < n_fields; ++n) {
        ratio_sum = ratio_sum + final_norm[n] / init_norm[n];
        init_sum = init_sum + init_norm[n];
      }
      log_event("chebyshev[" + int_field(final_iter, 4) + "], final residual = " + fortran_e(ratio_sum, 16, 8) +
                    ", initial = " + fortran_e(init_sum, 16, 8),
                !all_converged && fail_ ? LogLevel::Error : LogLevel::Info);
    }
  }

 private:
  LinearOperatorT<Real>& lin_op_;
  PreconditionerT<Real>& prec_;
  r_def r_tol_, a_tol_;
  int max_iter_;
  bool monitor_, fail_;
  r_def lmin_, lmax_;
};

// Port of bicgstab_solve.
template <class Real>
class BiCGStabT : public IterativeSolverT<Real> {
  using FieldVector = FieldVectorT<Real>;

 public:
  BiCGStabT(LinearOperatorT<Real>& lin_op, PreconditionerT<Real>& prec, r_def r_tol, r_def a_tol, int max_iter,
           bool monitor_convergence, bool fail_on_non_converged)
      : lin_op_(lin_op),
        prec_(prec),
        r_tol_(r_tol),
        a_tol_(a_tol),
        max_iter_(max_iter),
        monitor_(monitor_convergence),
        fail_(fail_on_non_converged) {
    log_event("bicgstab_constructor:");
  }

  void apply(const FieldVector& x, const FieldVector& b) override {
    using solver_detail::int_field;
    const FieldVector r = x.duplicate();
    r.copy(b);
    const FieldVector v = x.duplicate();
    v.set_scalar(0.0);
    lin_op_.apply(x, v);
    r.axpy(-1.0, v);
    const FieldVector r0 = r.duplicate();
    r0.copy(r);

    r_def sc_err = r.norm();
    if (sc_err < solver_detail::EPS) {
      log_event("bicgstab converged in 0 iterations... ||b|| = " + fortran_e(sc_err, 15, 8));
      return;
    }
    sc_err = std::max(sc_err, a_tol_);
    if (monitor_) log_event(" bicgstab starting ... ||r|| = ||b - A.x|| = " + fortran_e(sc_err, 15, 8), LogLevel::Debug);

    r_def alpha = 1.0, omega = 1.0, rho_old = 1.0, err = 0.0;
    const FieldVector p = x.duplicate(), s = x.duplicate(), t = x.duplicate();
    v.set_scalar(0.0);
    p.set_scalar(0.0);
    const FieldVector y = x.duplicate(), z = x.duplicate();

    int iter = 1;
    for (; iter <= max_iter_; ++iter) {
      const r_def rho = r.dot(r0);
      const r_def beta = (rho / rho_old) * (alpha / omega);
      t.copy(r);
      t.axpy(-beta * omega, v);
      prec_.apply(t, y);
      p.aypx(beta, y);
      lin_op_.apply(p, v);
      alpha = rho / r0.dot(v);
      s.copy(r);
      s.axpy(-alpha, v);
      prec_.apply(s, z);
      lin_op_.apply(z, t);
      const r_def tt = t.dot(t);
      const r_def ts = t.dot(s);
      omega = ts / tt;
      x.axpy(omega, z);
      x.axpy(alpha, p);
      r.copy(s);
      r.axpy(-omega, t);
      rho_old = rho;
      trace("bicg", {rho, alpha, omega, tt, ts});
      if (monitor_) {
        err = r.norm() / sc_err;
        log_event("bicgstab[" + int_field(iter, 4) + "]: res = " + fortran_e(err, 15, 8), LogLevel::Debug);
        if (err < r_tol_) {
          log_event("bicgstab:converged in " + int_field(iter, 4) + " iters, final=" + fortran_e(err, 15, 8));
          break;
        }
      }
    }
    if (iter >= max_iter_ && monitor_) {
      const std::string message =
          "bicgstab: NOT converged in" + int_field(iter, 3) + " iters, Res=" + fortran_e(err, 15, 8);
      log_event(message, fail_ ? LogLevel::Error : LogLevel::Info);
    }
  }

 private:
  LinearOperatorT<Real>& lin_op_;
  PreconditionerT<Real>& prec_;
  r_def r_tol_, a_tol_;
  int max_iter_;
  bool monitor_, fail_;
};

// Port of cg_solve: preconditioned conjugate gradients. Without convergence
// monitoring it runs max_iter iterations.
template <class Real>
class ConjugateGradientT : public IterativeSolverT<Real> {
  using FieldVector = FieldVectorT<Real>;

 public:
  ConjugateGradientT(LinearOperatorT<Real>& lin_op, PreconditionerT<Real>& prec, r_def r_tol, r_def a_tol, int max_iter,
                     bool monitor_convergence, bool fail_on_non_converged)
      : lin_op_(lin_op),
        prec_(prec),
        r_tol_(r_tol),
        a_tol_(a_tol),
        max_iter_(max_iter),
        monitor_(monitor_convergence),
        fail_(fail_on_non_converged) {}

  void apply(const FieldVector& x, const FieldVector& b) override {
    using solver_detail::int_field;
    const FieldVector r = x.duplicate();
    r.set_scalar(0.0);
    const FieldVector p = x.duplicate();
    p.set_scalar(0.0);
    const FieldVector z = x.duplicate();
    lin_op_.apply(x, r);  // r = A x
    r.scale(-1.0);
    r.axpy(1.0, b);  // r = b - A x
    const r_def r_nrm_0 = r.norm();
    if (r_nrm_0 < solver_detail::EPS) {
      log_event("cg converged in 0 iterations... ||b|| = " + fortran_e(r_nrm_0, 15, 8));
      return;
    }
    if (monitor_) log_event("cg starting ||r|| = ||b - A.x|| = " + fortran_e(r_nrm_0, 15, 8), LogLevel::Debug);
    z.set_scalar(0.0);
    prec_.apply(r, z);
    r_def rz = r.dot(z);
    r_def r_nrm_old = r_nrm_0, r_nrm = 0.0;
    p.copy(z);
    if (monitor_) log_event("iter      ||r_i||        ||r_i||/||r_0||  ||r_i/r_{i-1}||", LogLevel::Debug);
    bool converged = false;
    int iter = 1;
    for (; iter <= max_iter_; ++iter) {
      lin_op_.apply(p, z);  // z = A p
      const r_def alpha = rz / p.dot(z);
      x.axpy(alpha, p);
      r.axpy(-alpha, z);
      if (monitor_) {
        r_nrm = r.norm();
        log_event(int_field(iter, 6) + "    " + fortran_e(r_nrm, 12, 5) + "   " + fortran_e(r_nrm / r_nrm_0, 12, 5) +
                      "   " + fortran_f(r_nrm / r_nrm_old, 8, 4),
                  LogLevel::Debug);
        if (r_nrm / r_nrm_0 <= r_tol_ || r_nrm <= a_tol_) {
          converged = true;
          break;
        }
      }
      prec_.apply(r, z);
      const r_def rz_new = r.dot(z);
      const r_def beta = rz_new / rz;
      p.aypx(beta, z);
      rz = rz_new;
      r_nrm_old = r_nrm;
    }
    if (monitor_) {
      if (converged) {
        log_event("cg converged after " + int_field(iter, 6) + " iterations");
      } else {
        log_event("cg failed to converge after " + int_field(iter, 6) + " iterations",
                  fail_ ? LogLevel::Error : LogLevel::Info);
      }
    }
  }

 private:
  LinearOperatorT<Real>& lin_op_;
  PreconditionerT<Real>& prec_;
  r_def r_tol_, a_tol_;
  int max_iter_;
  bool monitor_, fail_;
};

// Port of gcr_solve: restarted generalised conjugate residual.
template <class Real>
class GCRT : public IterativeSolverT<Real> {
  using FieldVector = FieldVectorT<Real>;

 public:
  GCRT(LinearOperatorT<Real>& lin_op, PreconditionerT<Real>& prec, int gcrk, r_def r_tol, r_def a_tol, int max_iter,
      bool monitor_convergence, bool fail_on_non_converged)
      : lin_op_(lin_op),
        prec_(prec),
        gcrk_(gcrk),
        r_tol_(r_tol),
        a_tol_(a_tol),
        max_iter_(max_iter),
        monitor_(monitor_convergence),
        fail_(fail_on_non_converged) {}

  void apply(const FieldVector& x, const FieldVector& b) override {
    using solver_detail::int_field;
    const FieldVector dx = x.duplicate(), res = x.duplicate(), Ax = x.duplicate();
    dx.set_scalar(0.0);
    prec_.apply(b, dx);
    lin_op_.apply(dx, Ax);
    res.copy(b);
    res.axpy(-1.0, Ax);

    r_def sc_err = b.norm();
    if (sc_err < solver_detail::EPS) {
      log_event("GCR converged in 0 iterations... ||b|| = " + fortran_e(sc_err, 15, 8));
      return;
    }
    r_def init_err = 0.0, err = 0.0;
    if (monitor_) {
      sc_err = std::max(sc_err, a_tol_);
      log_event("GCR starting ... ||b|| = " + fortran_e(b.norm(), 15, 8) + ":" + fortran_e(sc_err, 15, 8));
      init_err = sc_err;
    }

    std::vector<FieldVector> v, Pv;
    for (int iv = 0; iv < gcrk_; ++iv) {
      Pv.push_back(x.duplicate());
      Pv.back().copy(x);  // "allocate(..., source=x)" copies the values
      v.push_back(x.duplicate());
      v.back().copy(x);
    }

    // Debugging aid: LFRIC_DUMP_GCR="first,last" writes the vectors of those
    // inner iterations (counted over the whole run) as raw binary files.
    static int dump_n = 0, dump_lo = 0, dump_hi = -1;
    if (dump_n == 0 && std::getenv("LFRIC_DUMP_GCR")) std::sscanf(std::getenv("LFRIC_DUMP_GCR"), "%d,%d", &dump_lo, &dump_hi);
    const auto dump = [&](const char* name, const FieldVector& vec) {
      if (dump_n < dump_lo || dump_n > dump_hi) return;
      for (int i = 0; i < vec.size(); ++i) {
        const std::string file = std::string(name) + "_" + std::to_string(dump_n) + "_" + std::to_string(i + 1) + ".bin";
        std::FILE* out = std::fopen(file.c_str(), "wb");
        std::fwrite(vec[i].data().data(), sizeof(Real), vec[i].data().extent(0), out);
        std::fclose(out);
      }
    };

    int iter = 1, iv_final = 0;
    for (; iter <= max_iter_; ++iter) {
      for (int iv = 0; iv < gcrk_; ++iv) {
        ++dump_n;
        dump("res", res);
        prec_.apply(res, Pv[iv]);
        lin_op_.apply(Pv[iv], v[iv]);
        dump("Pv0", Pv[iv]);
        dump("v0", v[iv]);
        for (int ivj = 0; ivj < iv; ++ivj) {
          const r_def a = v[iv].dot(v[ivj]);
          trace("gcr_orth", {a});
          v[iv].axpy(-a, v[ivj]);
          Pv[iv].axpy(-a, Pv[ivj]);
        }
        dump("v1", v[iv]);
        r_def alpha = v[iv].norm();
        trace("gcr_norm", {alpha});
        const r_def beta = 1.0 / alpha;
        v[iv].scale(beta);
        Pv[iv].scale(beta);
        dump("v2", v[iv]);
        dump("Pv2", Pv[iv]);
        alpha = res.dot(v[iv]);
        trace("gcr_proj", {alpha});
        dx.axpy(alpha, Pv[iv]);
        res.axpy(-alpha, v[iv]);
        dump("res2", res);
        dump("dx2", dx);
        if (monitor_) {
          err = res.norm() / sc_err;
          iv_final = iv + 1;
          if (err < r_tol_) break;
        }
      }
      if (monitor_) {
        log_event("GCR solver_algorithm: [" + int_field(iter, 2) + "," + int_field(iv_final, 2) + "], iters, init=" +
                  fortran_e(init_err, 12, 4) + " final=" + fortran_e(err, 15, 8));
        if (err < r_tol_) break;
      }
    }
    if ((iter >= max_iter_ && err > r_tol_ && monitor_) || std::isnan(err)) {
      log_event("GCR solver_algorithm: NOT converged in " + int_field(max_iter_, 3) + " iters, Res=" +
                    fortran_e(err, 15, 8),
                LogLevel::Error);
    }
    x.axpy(1.0, dx);
  }

 private:
  LinearOperatorT<Real>& lin_op_;
  PreconditionerT<Real>& prec_;
  int gcrk_;
  r_def r_tol_, a_tol_;
  int max_iter_;
  bool monitor_, fail_;
};

// Port of block_gcr_solve: GCR whose convergence is judged field by field,
// each against its own initial size.
template <class Real>
class BlockGCRT : public IterativeSolverT<Real> {
  using FieldVector = FieldVectorT<Real>;

 public:
  BlockGCRT(LinearOperatorT<Real>& lin_op, PreconditionerT<Real>& prec, int gcrk, r_def r_tol, r_def a_tol,
            int max_iter, bool monitor_convergence, bool fail_on_non_converged)
      : lin_op_(lin_op),
        prec_(prec),
        gcrk_(gcrk),
        r_tol_(r_tol),
        a_tol_(a_tol),
        max_iter_(max_iter),
        monitor_(monitor_convergence),
        fail_(fail_on_non_converged) {}

  void apply(const FieldVector& x, const FieldVector& b) override {
    using solver_detail::int_field;
    const int n_fields = x.size();
    std::vector<r_def> initial_error(n_fields, 0.0), final_error(n_fields, 0.0), relative_error(n_fields, 0.0);
    std::vector<bool> converged(n_fields, false);
    const auto all_converged = [&] { return std::all_of(converged.begin(), converged.end(), [](bool c) { return c; }); };

    const FieldVector res = x.duplicate(), Ax = x.duplicate();
    x.set_scalar(0.0);
    const auto trace_vec = [&](const char* name, const FieldVector& v) {
      if (!trace_enabled()) return;
      std::string line = std::string("DBG ") + name;
      for (int n = 0; n < n_fields; ++n) line += " " + fortran_z16(v.field_norm(n), true);
      log_event(line);
    };
    trace_vec("gcr_b", b);
    prec_.apply(b, x);
    trace_vec("gcr_x0", x);
    lin_op_.apply(x, Ax);
    trace_vec("gcr_ax0", Ax);
    res.copy(b);
    res.axpy(-1.0, Ax);

    r_def init_err = 0.0, err = 0.0, aerr = 0.0;
    if (monitor_) {
      for (int n = 0; n < n_fields; ++n) {
        initial_error[n] = std::max(b.field_norm(n), a_tol_ * r_tol_);
        init_err = init_err + initial_error[n];
      }
      log_event("BLOCK_GCR starting ... ||b|| = " + fortran_e(init_err, 15, 8));
    }

    std::vector<FieldVector> v, Pv;
    for (int iv = 0; iv < gcrk_; ++iv) {
      Pv.push_back(x.duplicate());
      Pv.back().copy(x);  // "allocate(..., source=x)" copies the values
      v.push_back(x.duplicate());
      v.back().copy(x);
    }

    int iter = 1, iv_final = 0;
    for (; iter <= max_iter_; ++iter) {
      for (int iv = 0; iv < gcrk_; ++iv) {
        prec_.apply(res, Pv[iv]);
        trace_vec("gcr_pv", Pv[iv]);
        lin_op_.apply(Pv[iv], v[iv]);
        trace_vec("gcr_v", v[iv]);
        for (int ivj = 0; ivj < iv; ++ivj) {
          const r_def a = v[iv].dot(v[ivj]);
          v[iv].axpy(-a, v[ivj]);
          Pv[iv].axpy(-a, Pv[ivj]);
        }
        r_def alpha = v[iv].norm();
        const r_def beta = 1.0 / alpha;
        v[iv].scale(beta);
        Pv[iv].scale(beta);
        alpha = res.dot(v[iv]);
        x.axpy(alpha, Pv[iv]);
        res.axpy(-alpha, v[iv]);
        trace("block_gcr", {alpha, beta});
        if (monitor_) {
          iv_final = iv + 1;
          // From the last field back: stop at the first that has not converged.
          for (r_def& e : final_error) e = 0.0;
          for (int n = n_fields - 1; n >= 0; --n) {
            final_error[n] = res.field_norm(n);
            if (final_error[n] / initial_error[n] < r_tol_ || final_error[n] < a_tol_)
              converged[n] = true;
            else
              break;
          }
          aerr = 0.0;
          err = 0.0;
          for (int n = 0; n < n_fields; ++n) aerr = aerr + final_error[n];
          for (int n = 0; n < n_fields; ++n) err = err + final_error[n] / initial_error[n];
          if (all_converged()) break;
          converged.assign(n_fields, false);
          for (int n = 0; n < n_fields; ++n) {
            relative_error[n] = final_error[n] / initial_error[n];
            log_event("Intermediate BLOCK_GCR errors (I/F/R): " + int_field(n + 1, 2) +
                          fortran_e(initial_error[n], 16, 8) + fortran_e(final_error[n], 16, 8) +
                          fortran_e(relative_error[n], 16, 8),
                      LogLevel::Debug);
          }
        }
      }
      if (monitor_) {
        log_event("BLOCK_GCR solver_algorithm: [" + int_field(iter, 2) + "," + int_field(iv_final, 2) +
                  "], iters, init=" + fortran_e(init_err, 12, 4) + " final=" + fortran_e(err, 15, 8) +
                  " abs=" + fortran_e(aerr, 15, 8));
        if (all_converged()) break;
      }
    }
    if (monitor_) {
      for (int n = 0; n < n_fields; ++n) {
        relative_error[n] = final_error[n] / initial_error[n];
        log_event("BLOCK_GCR field errors (Init/Final/Rel): " + int_field(n + 1, 2) +
                  fortran_e(initial_error[n], 16, 8) + fortran_e(final_error[n], 16, 8) +
                  fortran_e(relative_error[n], 16, 8));
      }
      if ((iter >= max_iter_ && err > r_tol_) || std::isnan(err))
        log_event("BLOCK_GCR solver_algorithm: NOT converged in " + int_field(max_iter_, 3) + " iters, Res=" +
                      fortran_e(err, 15, 8),
                  fail_ ? LogLevel::Error : LogLevel::Info);
    }
  }

 private:
  LinearOperatorT<Real>& lin_op_;
  PreconditionerT<Real>& prec_;
  int gcrk_;
  r_def r_tol_, a_tol_;
  int max_iter_;
  bool monitor_, fail_;
};

}  // namespace lfric
