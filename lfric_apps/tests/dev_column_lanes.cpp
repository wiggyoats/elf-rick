// The interleaved arena of the device kernels (support/dev_column.hpp) on the host: 64 threads stand for the two warps of two blocks,
// each allocates, releases and writes its own random sequence of arrays, in step with the others, and after every step each
// thread checks that all its live arrays still hold what it wrote, and that every element lies in its own lane. On the device the
// threads of a warp diverge in the same way where some columns have land and others not.
//
// usage: dev_column_lanes [steps [seed]]     exit status 0 when no thread saw another's write
#include <Kokkos_Core.hpp>

#ifdef KOKKOS_ENABLE_CUDA
#error "dev_column_lanes stands in for the CUDA names: host builds only"
#endif

#include <atomic>
#include <barrier>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <memory>
#include <random>
#include <thread>
#include <vector>

// ---- stand-ins for what CUDA provides
struct LaneIndex {
  unsigned x = 0;
};
thread_local LaneIndex blockIdx, threadIdx;
constexpr LaneIndex blockDim{32};
[[noreturn]] inline void __trap() {
  std::fprintf(stderr, "dev_column_lanes: trap (the arena ran out?)\n");
  std::abort();
}
#define __device__
#define __constant__
#define __CUDA_ARCH__ 0
#define KOKKOS_ENABLE_CUDA
#define LFRIC_DEV_COLUMN_EMULATE
namespace lfric::physics::devarena {
inline void fail() { __trap(); }
}  // namespace lfric::physics::devarena

#include "support/dev_column.hpp"
#include "support/farray_column.hpp"

using namespace lfric::physics;

namespace {

constexpr int lanes = 64;
constexpr std::size_t words = 8192;  // (60 arrays of at most 120 elements)
std::atomic<long> errors{0};

// One live allocation of a lane, of any type: element i can be written from a number and compared with one.
struct Live {
  std::function<void(int, std::uint64_t)> set;
  std::function<bool(int, std::uint64_t)> holds;
  std::function<const void*(int)> address;
  std::function<void()> release;
  int n = 0;
  std::uint64_t key = 0;
};

std::uint64_t mix(std::uint64_t x) {  // (splitmix64)
  x += 0x9e3779b97f4a7c15ull;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
  return x ^ (x >> 31);
}

template <class T>
T as(const std::uint64_t x) {
  if constexpr (std::is_same_v<T, bool>) return (x & 1) != 0;
  else return T(x % 1000003);
}

// An lvec: 8-byte elements, released by its destructor.
template <class T>
Live make_lvec(const int n) {
  auto a = std::make_shared<std::unique_ptr<devarena::lvec<T>>>(std::make_unique<devarena::lvec<T>>(std::size_t(n)));
  Live l;
  l.n = n;
  l.set = [a](int i, std::uint64_t x) { (**a)[std::size_t(i)] = as<T>(x); };
  l.holds = [a](int i, std::uint64_t x) { return (**a).data()[std::size_t(i)] == as<T>(x); };
  l.address = [a](int i) { return static_cast<const void*>((**a).data().get() + std::size_t(i) * devarena::element_stride<T>); };
  l.release = [a] { a->reset(); };
  return l;
}

// The arrays of farray_column.hpp, of any type; released, like a function's, by the scope opened before them. One element lies in the object.
template <class A, class Get>
Live make_array(std::shared_ptr<devarena::ColumnScope> scope, std::shared_ptr<A> a, const int n, Get element) {
  Live l;
  l.n = n;
  using T = std::remove_reference_t<decltype(element(*a, 0))>;
  l.set = [a, element](int i, std::uint64_t x) { element(*a, i) = as<T>(x); };
  l.holds = [a, element](int i, std::uint64_t x) { return element(*a, i) == as<T>(x); };
  l.address = [a, element](int i) { return static_cast<const void*>(&element(*a, i)); };
  // (the scope is destroyed here, while the lane runs: it sets the lane's counter back)
  auto hold = std::make_shared<std::shared_ptr<devarena::ColumnScope>>(std::move(scope));
  l.release = [hold] { hold->reset(); };
  return l;
}

template <class T>
Live make_column_array(const unsigned kind, const int n) {
  auto scope = std::make_shared<devarena::ColumnScope>();
  if (kind == 0)
    return make_array(scope, std::make_shared<colarr::A1<T>>(1, n), n, [](colarr::A1<T>& a, int i) -> T& { return a(1 + i); });
  if (kind == 1) {  // through a view of a (3, n) array
    return make_array(scope, std::make_shared<colarr::A2<T>>(1, 3, 0, n - 1), 3 * n,
                      [](colarr::A2<T>& a, int i) -> T& { return a.view()(1 + i % 3, i / 3); });
  }
  return make_array(scope, std::make_shared<colarr::Buf<T>>(n), n, [](colarr::Buf<T>& a, int i) -> T& { return a.data()[i]; });
}

Live make(const unsigned kind, const int n) {
  switch (kind % 8) {
    case 0: return make_lvec<double>(n);
    case 1: return make_lvec<std::uint64_t>(n);
    case 2: return make_column_array<int>(kind / 8 % 3, n);
    case 3: return make_column_array<bool>(kind / 8 % 3, n);
    case 4: return make_column_array<float>(kind / 8 % 3, n);
    case 5: return make_column_array<char>(kind / 8 % 3, n);
    case 6: return make_column_array<int>(0, n);
    default: return make_column_array<double>(kind / 8 % 3, n);
  }
}

void write(Live& l, const std::uint64_t key) {
  l.key = key;
  for (int i = 0; i < l.n; ++i) l.set(i, mix(key + std::uint64_t(i)));
}

void check(const Live& l, const int lane, const char* base, const int step) {
  for (int i = 0; i < l.n; ++i) {
    const std::size_t word = std::size_t(static_cast<const char*>(l.address(i)) - base) / 8;
    const std::size_t group = devarena::column_lanes * words;
    const bool mine = l.n == 1 || (word < 2 * group && word % devarena::column_lanes == std::size_t(lane) % devarena::column_lanes &&
                                   word / group == std::size_t(lane) / devarena::column_lanes);
    if (mine && l.holds(i, mix(l.key + std::uint64_t(i)))) continue;
    if (errors++ < 10)
      std::fprintf(stderr, "step %d, lane %d: element %d of %d %s\n", step, lane, i, l.n,
                   mine ? "was overwritten" : "lies outside the lane's words");
  }
}

void run_lane(const int lane, const int steps, const std::uint64_t seed, const char* base, std::barrier<>& sync) {
  blockIdx.x = unsigned(lane) / blockDim.x;
  threadIdx.x = unsigned(lane) % blockDim.x;
  devarena::detail::col_reset();
  std::mt19937_64 random(seed * 1000 + std::uint64_t(lane));  // (every lane its own sequence: the counters diverge)
  std::vector<Live> live;
  for (int step = 0; step < steps; ++step) {
    const unsigned what = unsigned(random() % 8);
    if (what < 4 && live.size() < 60) {
      live.push_back(make(unsigned(random() % 64), 1 + int(random() % 40)));
      write(live.back(), random());
    } else if (what < 6 && !live.empty()) {  // back to an earlier point, the newest first
      for (std::size_t k = 1 + random() % live.size(); k > 0; --k) {
        live.back().release();
        live.pop_back();
      }
    } else if (!live.empty()) {
      write(live[random() % live.size()], random());
    }
    sync.arrive_and_wait();  // every lane has written
    for (const Live& l : live) check(l, lane, base, step);
    sync.arrive_and_wait();
  }
  while (!live.empty()) {
    live.back().release();
    live.pop_back();
  }
}

}  // namespace

int main(int argc, char** argv) {
  const int steps = argc > 1 ? std::atoi(argv[1]) : 2000;
  const std::uint64_t seed = argc > 2 ? std::strtoull(argv[2], nullptr, 10) : 1;
  std::vector<std::uint64_t> arena(std::size_t(lanes) * words, 0x5555555555555555ull);
  devarena::detail::c_col_base = reinterpret_cast<char*>(arena.data());
  devarena::detail::c_col_words = words;
  std::barrier<> sync(lanes);
  std::vector<std::thread> threads;
  for (int lane = 0; lane < lanes; ++lane)
    threads.emplace_back([&, lane] { run_lane(lane, steps, seed, reinterpret_cast<const char*>(arena.data()), sync); });
  for (std::thread& t : threads) t.join();
  std::printf("dev_column_lanes: %d steps, %ld errors\n", steps, errors.load());
  return errors.load() == 0 ? 0 : 1;
}
