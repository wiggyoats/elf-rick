// The bookkeeping of fields that stay on the device (support/resident.hpp) and its check, in any build:
//
//   resident_check         LFRIC_RESIDENT=check: random announced host and device accesses give the values of a plain array, and every kind of
//                          access behind the bookkeeping's back stops with a message that names the field and what ran last
//   resident_check thread  the message must also come from a loop on several threads (ends the program with status 1)
//   resident_check off     without LFRIC_RESIDENT: one array, the device accessors give the host's, and nothing is compared or moved
//
// Exit status 0 when all is as it should be. No input data.
#include <Kokkos_Core.hpp>

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "support/device_nan.hpp"
#include "support/resident.hpp"

namespace rs = lfric::physics::resident;
using rs::ResidentArray;

namespace {

int failures = 0;
void expect(const bool ok, const std::string& what) {
  std::printf("%s %s\n", ok ? "ok   " : "FAIL ", what.c_str());
  if (!ok) ++failures;
}

// f must stop, and the message must name the field and hold `part`.
void expect_stop(const std::string& what, const std::string& part, const std::function<void()>& f) {
  std::string message;
  try {
    f();
  } catch (const std::exception& e) {
    message = e.what();
  }
  expect(message.find("field victim") != std::string::npos && message.find(part) != std::string::npos,
         what + (message.empty() ? ": did not stop" : ": " + message));
}

struct Step {  // as Store's loops and calls announce themselves
  explicit Step(const char* what) { rs::running(what); }
  ~Step() { rs::running(""); }
};

ResidentArray victim() {
  ResidentArray a;
  a.assign(100, 1.0);
  a.set_name("victim");
  return a;
}

void announced(const std::uint64_t seed) {
  std::mt19937_64 random(seed);
  std::vector<ResidentArray> a(4);
  std::vector<std::vector<double>> plain(4);
  for (std::size_t j = 0; j < a.size(); ++j) {
    a[j].assign(50 + j, double(j));
    a[j].set_name("array " + std::to_string(j));
    plain[j].assign(50 + j, double(j));
  }
  bool same = true;
  for (int step = 0; step < 20000; ++step) {
    const std::size_t j = random() % a.size(), k = random() % plain[j].size();
    ResidentArray& x = a[j];
    std::vector<double>& p = plain[j];
    const double v = double(random() % 1000);
    switch (random() % 10) {
      case 0: x[k] = v; p[k] = v; break;
      case 1: same = same && std::as_const(x)[k] == p[k]; break;
      case 2: same = same && std::memcmp(std::as_const(x).data(), p.data(), p.size() * 8) == 0; break;
      case 3: for (double& y : x) y = y + 1.0;
              for (double& y : p) y = y + 1.0;
              break;
      case 4: { const Step s("a loop that reads"); const double* d = x.device_read(); same = same && d[k] == p[k]; break; }
      case 5: { const Step s("a loop that writes"); double* d = x.device_write(); d[k] = d[k] * 0.5; p[k] = p[k] * 0.5; break; }
      case 6: { const Step s("a loop that overwrites"); double* d = x.device_overwrite();
                for (std::size_t i = 0; i < p.size(); ++i) d[i] = v + double(i);
                for (std::size_t i = 0; i < p.size(); ++i) p[i] = v + double(i);
                break; }
      case 7: { double* h = x.host_overwrite();
                for (std::size_t i = 0; i < p.size(); ++i) h[i] = v - double(i);
                for (std::size_t i = 0; i < p.size(); ++i) p[i] = v - double(i);
                break; }
      case 8: { ResidentArray moved = std::move(x); x = std::move(moved); break; }
      default: { ResidentArray copy = x; copy[k] = v;  // (a copy is another array)
                 const std::size_t i = random() % a.size();
                 a[i] = std::as_const(x); plain[i] = p; break; }
    }
  }
  for (std::size_t j = 0; j < a.size(); ++j)
    same = same && a[j].size() == plain[j].size() && std::memcmp(std::as_const(a[j]).data(), plain[j].data(), plain[j].size() * 8) == 0;
  expect(same, "20000 announced accesses, seed " + std::to_string(seed));
}

void unannounced() {
  expect_stop("a host pointer kept across a kernel and written", "the host's copy was written", [] {
    ResidentArray a = victim();
    double* kept = a.data();
    { const Step s("kernel one"); a.device_write()[3] = 2.0; }
    kept[5] = 7.0;
    (void)std::as_const(a)[5];
  });
  expect_stop("a host pointer kept across a kernel that only reads, and written", "the copies differ before a read by the device", [] {
    ResidentArray a = victim();
    double* kept = a.data();
    { const Step s("kernel one"); (void)a.device_read(); }
    kept[5] = 7.0;
    { const Step s("kernel two"); (void)a.device_read(); }
  });
  expect_stop("a kernel that writes a field it is said to read, seen by the host", "the copies differ before a read by the host", [] {
    ResidentArray a = victim();
    { const Step s("kernel one"); const_cast<double*>(a.device_read())[8] = 2.0; }
    (void)std::as_const(a)[8];
  });
  expect_stop("the same, seen by the next kernel", "Now: kernel two; before: kernel one", [] {
    ResidentArray a = victim();
    { const Step s("kernel one"); const_cast<double*>(a.device_read())[8] = 2.0; }
    { const Step s("kernel two"); (void)a.device_read(); }
  });
  expect_stop("a device pointer kept while the host writes", "the device's copy was written", [] {
    ResidentArray a = victim();
    double* kept;
    { const Step s("kernel one"); kept = a.device_write(); }
    a[0] = 5.0;
    kept[1] = 6.0;
    { const Step s("kernel two"); (void)a.device_read(); }
  });
  expect_stop("a write through a kept host pointer that nobody reads, at the check of every field", "the host's copy was written", [] {
    ResidentArray a = victim();
    double* kept = a.data();
    { const Step s("kernel one"); (void)a.device_write(); }
    a.check();  // (nothing yet)
    kept[5] = 7.0;
    a.check();
  });
  expect_stop("the same through a kept device pointer", "the device's copy was written", [] {
    ResidentArray a = victim();
    double* kept;
    { const Step s("kernel one"); kept = a.device_write(); }
    a[0] = 5.0;
    a.check();
    kept[1] = 6.0;
    a.check();
  });
  {
    ResidentArray a = victim();
    const double* kept = std::as_const(a).data();
    { const Step s("kernel one"); (void)a.device_write(); }
    expect(kept[0] != kept[0], "a host pointer kept across a kernel reads NaN");
    expect(std::as_const(a)[0] == 1.0, "and the field has its value");
  }
}

void in_threads() {
  ResidentArray a = victim();
  { const Step s("kernel one"); const_cast<double*>(a.device_read())[8] = 2.0; }
  const ResidentArray& read = a;
  std::vector<double> sums(a.size());
  Kokkos::parallel_for(Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, a.size()), [&](const std::size_t k) { sums[k] = read[k]; });
  std::printf("FAIL not stopped\n");
}

void off() {
  ResidentArray a = victim();
  double* h = a.data();
  expect(a.device_read() == h && a.device_write() == h && a.device_overwrite() == h && a.host_overwrite() == h, "one array");
  h[4] = 9.0;
  a.device_write()[5] = 8.0;
  expect(std::as_const(a)[4] == 9.0 && a[5] == 8.0 && !a.used_by_device() && !a.latest_on_device(), "nothing is tracked");
}

// Where a test of the GPU's NaNs would start: on the host the operations are the plain ones.
void nans() {
  double unset;
  const std::uint64_t bits = 0x7ff4000000000000ULL;
  std::memcpy(&unset, &bits, 8);
  Kokkos::View<double*, Kokkos::SharedSpace> r("r", 6);
  Kokkos::parallel_for(1, KOKKOS_LAMBDA(int) {
    r(0) = lfric::physics::hostnan::add(unset, 1.0);
    r(1) = lfric::physics::hostnan::add(1.0, unset);
    r(2) = lfric::physics::hostnan::subtract(1.0, lfric::physics::hostnan::multiply(2.0, unset));
    r(3) = lfric::physics::hostnan::divide(unset, 3.0);
    r(4) = lfric::physics::hostnan::divide(3.0, unset);
    r(5) = lfric::physics::hostnan::divide(6.0, 3.0);
  });
  Kokkos::fence();
  bool ok = r(5) == 2.0;
  for (int k = 0; k < 5; ++k) {
    std::uint64_t got;
    const double x = r(k);
    std::memcpy(&got, &x, 8);
    ok = ok && got == 0x7ffc000000000000ULL;
  }
  expect(ok, "an unset value in a sum, difference, product or quotient gives the host's NaN");
}

}  // namespace

int main(int argc, char** argv) {
  const bool is_off = argc > 1 && std::string(argv[1]) == "off";
  if (is_off) unsetenv("LFRIC_RESIDENT");
  else setenv("LFRIC_RESIDENT", "check", 1);  // (before the first use, which reads it)
  Kokkos::ScopeGuard kokkos(argc, argv);
  if (argc > 1 && std::string(argv[1]) == "thread") {
    in_threads();
    return 1;
  }
  if (is_off) {
    off();
  } else {
    for (std::uint64_t seed = 1; seed <= 5; ++seed) announced(seed);
    unannounced();
  }
  nans();
  std::printf("%d failures\n", failures);
  return failures == 0 ? 0 : 1;
}
