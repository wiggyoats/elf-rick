// brent_dekker_mod (convection/comorph/util/brent_dekker_mod.f90), hand-ported.
#include "science/physics_schemes/comorph/hand/brent_dekker_solve.hpp"

#include <vector>

#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

namespace {

// convergence_test
void convergence_test(int n_points, int n_real_arr, float tolerance, int& nc, V1<int> index_ic, V1<float> x_a,
                      V1<float> f_a, V1<float> x_b, V1<float> f_b, V1<float> x_c, V1<float> f_c, V1<float> x_d,
                      V1<lg> l_bisected_last_step, V2<float> args_real_arr, V1<float> x_out) {
  using comorph_constants_mod::min_delta;
  using comorph_constants_mod::sqrt_min_float;
  (void)n_points;
  std::vector<lg> l_continue(nc + 1);
  std::vector<int> index_converged(nc + 1), index_continue(nc + 1);
  const float small_diff = 10.0f * min_delta;
  for (int ic = 1; ic <= nc; ++ic) {
    l_continue[ic] = std::abs(f_b(ic) - f_a(ic)) > sqrt_min_float && std::abs(x_b(ic) - x_a(ic)) > small_diff * std::abs(x_b(ic)) &&
                     std::abs(f_b(ic)) > tolerance * std::abs(x_b(ic));
  }
  int ic_first = 0;
  for (int ic = 1; ic <= nc; ++ic) {
    if (!l_continue[ic]) {
      ic_first = ic;
      break;
    }
  }
  if (ic_first > 0) {
    int n_continue = ic_first - 1;
    int n_converged = 1;
    index_converged[1] = ic_first;
    if (ic_first < nc) {
      for (int ic = ic_first + 1; ic <= nc; ++ic) {
        if (l_continue[ic]) {
          n_continue = n_continue + 1;
          index_continue[n_continue] = ic;
        } else {
          n_converged = n_converged + 1;
          index_converged[n_converged] = ic;
        }
      }
    }
    for (int ic2 = 1; ic2 <= n_converged; ++ic2) {
      int ic = index_converged[ic2];
      x_out(index_ic(ic)) = x_b(ic);
    }
    if (n_continue >= ic_first) {
      for (int ic2 = ic_first; ic2 <= n_continue; ++ic2) {
        int ic = index_continue[ic2];
        index_ic(ic2) = index_ic(ic);
        x_a(ic2) = x_a(ic);
        f_a(ic2) = f_a(ic);
        x_b(ic2) = x_b(ic);
        f_b(ic2) = f_b(ic);
        x_c(ic2) = x_c(ic);
        f_c(ic2) = f_c(ic);
        x_d(ic2) = x_d(ic);
        l_bisected_last_step(ic2) = l_bisected_last_step(ic);
      }
      for (int i_field = 1; i_field <= n_real_arr; ++i_field) {
        for (int ic2 = ic_first; ic2 <= n_continue; ++ic2) {
          int ic = index_continue[ic2];
          args_real_arr(ic2, i_field) = args_real_arr(ic, i_field);
        }
      }
    }
    nc = n_continue;
  }
}

}  // namespace

void brent_dekker_solve(int n_points, int n_real_sca, int n_real_arr, float* args_real_sca_p, float* args_real_arr_p,
                        f_of_x_t f_of_x, int n_iter, float tolerance, int i_check_converge, float* x_a_p, float* f_a_p,
                        float* x_b_p, float* f_b_p, float* x_out_p) {
  using comorph_constants_mod::i_check_bad_none;
  using comorph_constants_mod::min_delta;
  using comorph_constants_mod::sqrt_min_float;
  V2<float> args_real_arr{args_real_arr_p, 1, n_points, 1, n_real_arr};
  V1<float> x_a{x_a_p, 1}, f_a{f_a_p, 1}, x_b{x_b_p, 1}, f_b{f_b_p, 1}, x_out{x_out_p, 1};
  const float zero = 0.0f, quarter = 0.25f, half = 0.5f, one = 1.0f, three = 3.0f;
  std::vector<float> x_n_(n_points + 1), f_n_(n_points + 1), x_c_(n_points + 1), f_c_(n_points + 1), x_d_(n_points + 1);
  std::vector<lg> lb_(n_points + 1);
  std::vector<int> index_ic_(n_points + 1);
  V1<float> x_n{x_n_.data() + 1 - 1, 1}, f_n{f_n_.data(), 1}, x_c{x_c_.data(), 1}, f_c{f_c_.data(), 1}, x_d{x_d_.data(), 1};
  V1<lg> l_bisected_last_step{lb_.data(), 1};
  V1<int> index_ic{index_ic_.data(), 1};
  // V1(i) indexes p[i - lo]: with lo = 1 element 1 is p[0]; our std::vectors start at index 0 = element 1.
  const float small_diff = 10.0f * min_delta;
  const float double_bisect_thresh = 4.0f;
  float tmp;
  int nc = n_points;
  for (int ic = 1; ic <= nc; ++ic) index_ic(ic) = ic;
  for (int ic = 1; ic <= nc; ++ic) {
    if (f_a(ic) * f_b(ic) > zero) throw std::runtime_error("BRENT_DECKER_SOLVE: the input initial guesses don't bracket the root");
  }
  for (int ic = 1; ic <= nc; ++ic) {
    if (std::abs(f_a(ic)) < std::abs(f_b(ic))) {
      tmp = x_a(ic); x_a(ic) = x_b(ic); x_b(ic) = tmp;
      tmp = f_a(ic); f_a(ic) = f_b(ic); f_b(ic) = tmp;
    }
  }
  for (int ic = 1; ic <= nc; ++ic) {
    x_c(ic) = x_a(ic);
    f_c(ic) = f_a(ic);
    x_d(ic) = x_a(ic);
  }
  for (int ic = 1; ic <= nc; ++ic) l_bisected_last_step(ic) = true;
  convergence_test(n_points, n_real_arr, tolerance, nc, index_ic, x_a, f_a, x_b, f_b, x_c, f_c, x_d, l_bisected_last_step,
                   args_real_arr, x_out);
  int iter = 0;
  while (nc > 0 && iter < n_iter) {
    iter = iter + 1;
    if (iter == 1) {
      for (int ic = 1; ic <= nc; ++ic) x_n(ic) = x_b(ic) - f_b(ic) * ((x_b(ic) - x_a(ic)) / (f_b(ic) - f_a(ic)));
    } else {
      for (int ic = 1; ic <= nc; ++ic) {
        if (std::abs(f_c(ic) - f_a(ic)) > sqrt_min_float && std::abs(f_c(ic) - f_b(ic)) > sqrt_min_float) {
          x_n(ic) = x_a(ic) * f_b(ic) * f_c(ic) / ((f_a(ic) - f_b(ic)) * (f_a(ic) - f_c(ic))) +
                    x_b(ic) * f_c(ic) * f_a(ic) / ((f_b(ic) - f_c(ic)) * (f_b(ic) - f_a(ic))) +
                    x_c(ic) * f_a(ic) * f_b(ic) / ((f_c(ic) - f_a(ic)) * (f_c(ic) - f_b(ic)));
        } else {
          x_n(ic) = x_b(ic) - f_b(ic) * ((x_b(ic) - x_a(ic)) / (f_b(ic) - f_a(ic)));
        }
      }
    }
    for (int ic = 1; ic <= nc; ++ic) {
      tmp = (three * x_a(ic) + x_b(ic)) * quarter;
      bool l_bisect = false;
      if (!(x_n(ic) > fmin2(tmp, x_b(ic)) && x_n(ic) < fmax2(tmp, x_b(ic)))) {
        if (std::abs(x_n(ic) - x_b(ic)) < min_delta * std::abs(x_n(ic))) {
          if (x_a(ic) > x_b(ic)) x_n(ic) = x_n(ic) * (one + min_delta);
          else x_n(ic) = x_n(ic) * (one - min_delta);
        } else {
          l_bisect = true;
        }
      } else {
        if (l_bisected_last_step(ic)) {
          if (std::abs(x_n(ic) - x_b(ic)) >= std::abs(x_b(ic) - x_c(ic)) * half ||
              std::abs(x_b(ic) - x_c(ic)) < small_diff * fmax2(std::abs(x_b(ic)), std::abs(x_c(ic)))) {
            if (std::abs(f_a(ic)) < double_bisect_thresh * std::abs(f_b(ic))) l_bisect = true;
          }
        } else {
          if (std::abs(x_n(ic) - x_b(ic)) >= std::abs(x_c(ic) - x_d(ic)) * half ||
              std::abs(x_c(ic) - x_d(ic)) < small_diff * fmax2(std::abs(x_c(ic)), std::abs(x_d(ic)))) {
            l_bisect = true;
          }
        }
      }
      if (l_bisect) {
        x_n(ic) = half * (x_a(ic) + x_b(ic));
        l_bisected_last_step(ic) = true;
      } else {
        l_bisected_last_step(ic) = false;
      }
    }
    f_of_x(nc, n_points, n_real_sca, n_real_arr, args_real_sca_p, args_real_arr_p, x_n.p, f_n.p);
    for (int ic = 1; ic <= nc; ++ic) {
      x_d(ic) = x_c(ic);
      x_c(ic) = x_b(ic);
      f_c(ic) = f_b(ic);
    }
    for (int ic = 1; ic <= nc; ++ic) {
      if (f_a(ic) * f_n(ic) < zero) {
        x_b(ic) = x_n(ic);
        f_b(ic) = f_n(ic);
      } else {
        x_a(ic) = x_n(ic);
        f_a(ic) = f_n(ic);
      }
    }
    for (int ic = 1; ic <= nc; ++ic) {
      if (std::abs(f_a(ic)) < std::abs(f_b(ic))) {
        tmp = x_a(ic); x_a(ic) = x_b(ic); x_b(ic) = tmp;
        tmp = f_a(ic); f_a(ic) = f_b(ic); f_b(ic) = tmp;
      }
    }
    convergence_test(n_points, n_real_arr, tolerance, nc, index_ic, x_a, f_a, x_b, f_b, x_c, f_c, x_d, l_bisected_last_step,
                     args_real_arr, x_out);
  }
  if (nc > 0) {
    for (int ic = 1; ic <= nc; ++ic) x_out(index_ic(ic)) = x_b(ic);
    if (i_check_converge > i_check_bad_none) {
      if (i_check_converge == 2)
        throw std::runtime_error("BRENT_DECKER_SOLVE: failed to converge");
    }
  }
}

}  // namespace lfric::physics::cm
