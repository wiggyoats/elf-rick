#include "support/resident.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <utility>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "support/device_physics.hpp"

namespace lfric::physics::resident {

namespace {

constexpr std::uint64_t poison_bits = 0x7ffbadbadbadbad1ULL;  // (a quiet NaN, not the 7FF4... of the unset fields)

double poison() {
  double x;
  std::memcpy(&x, &poison_bits, 8);
  return x;
}

std::mutex& lock() {
  static std::mutex m;
  return m;
}

// The thread that drives the model: the one that asks for the mode first (Store's first call or field).
const std::thread::id& driver() {
  static const std::thread::id id = std::this_thread::get_id();
  return id;
}

std::string g_running, g_last = "the start";
std::atomic<std::uint64_t> g_epoch{1};

// LFRIC_RESIDENT_BYTES
struct Moved {
  double sent = 0.0, home = 0.0;        // bytes to the device and to the host
  double arguments_in = 0.0, arguments_out = 0.0;  // ... of launches that send every argument
};
class Count {
 public:
  Count() {
    const char* e = std::getenv("LFRIC_RESIDENT_BYTES");
    level_ = e ? std::atoi(e) : 0;
  }
  ~Count() {
    if (level_ < 1) return;
    print("the run", total_, causes_, std::max(steps_, 1L));
  }
  bool on() const { return level_ > 0; }
  void add(const std::string& field, const std::string& cause, const Moved& m) {
    if (!on()) return;
    for (std::map<std::string, Moved>* t : {&total_, level_ > 1 ? &step_ : nullptr})
      if (t) add_to((*t)[field], m);
    if (m.sent + m.home > 0.0) {
      add_to(causes_[cause], m);
      if (level_ > 1) add_to(step_causes_[cause], m);
    }
  }
  void next_step() {
    if (level_ > 1 && !step_.empty()) print(steps_ == 0 ? "before step 1" : "step " + std::to_string(steps_), step_, step_causes_, 1);
    step_.clear();
    step_causes_.clear();
    ++steps_;
  }

 private:
  static void add_to(Moved& a, const Moved& b) {
    a.sent += b.sent;
    a.home += b.home;
    a.arguments_in += b.arguments_in;
    a.arguments_out += b.arguments_out;
  }
  static void print(const std::string& what, const std::map<std::string, Moved>& fields, const std::map<std::string, Moved>& causes,
                    const long steps) {
    const double mb = 1.0e-6 / double(steps);
    Moved sum;
    for (const auto& f : fields) add_to(sum, f.second);
    std::fprintf(stderr,
                 "resident fields, %s, MB per step (%ld steps): %.2f to the device, %.2f to the host; every argument of the device kernels: "
                 "%.2f to, %.2f from\n",
                 what.c_str(), steps, sum.sent * mb, sum.home * mb, sum.arguments_in * mb, sum.arguments_out * mb);
    const auto table = [&](const char* title, const std::map<std::string, Moved>& t, const bool arguments) {
      std::vector<std::pair<std::string, Moved>> v(t.begin(), t.end());
      std::sort(v.begin(), v.end(), [](const auto& a, const auto& b) {
        const double x = a.second.sent + a.second.home, y = b.second.sent + b.second.home;
        return x != y ? x > y : a.second.arguments_in + a.second.arguments_out > b.second.arguments_in + b.second.arguments_out;
      });
      std::fprintf(stderr, "  %-44s %10s %10s%s\n", title, "to device", "to host", arguments ? "   arguments to, from" : "");
      for (const auto& [name, m] : v) {
        std::fprintf(stderr, "  %-44s %10.3f %10.3f", name.c_str(), m.sent * mb, m.home * mb);
        if (arguments) std::fprintf(stderr, " %10.3f %10.3f", m.arguments_in * mb, m.arguments_out * mb);
        std::fprintf(stderr, "\n");
      }
    };
    table("field", fields, true);
    table("while running, or on the host after", causes, false);
  }
  int level_ = 0;
  long steps_ = 0;
  std::map<std::string, Moved> total_, step_, causes_, step_causes_;
};
Count& moved() {
  static Count c;
  return c;
}

std::string now() { return g_running.empty() ? "host code after " + g_last : g_running; }

// The bits of two arrays: the first element that differs, or n.
std::size_t first_difference(const double* a, const double* b, const std::size_t n) {
  if (n == 0 || std::memcmp(a, b, n * 8) == 0) return n;
  for (std::size_t k = 0; k < n; ++k)
    if (std::memcmp(a + k, b + k, 8) != 0) return k;
  return n;
}

}  // namespace

Mode mode() {
  static const Mode m = [] {
    driver();
    const char* e = std::getenv("LFRIC_RESIDENT");
    if (!e || std::strcmp(e, "") == 0 || std::strcmp(e, "0") == 0) return Mode::off;
    if (std::strcmp(e, "check") == 0) return Mode::check;
    if (std::strcmp(e, "1") != 0) throw std::runtime_error(std::string("LFRIC_RESIDENT=") + e + ": only 0, 1 and check are known");
    return devphys::enabled() ? Mode::on : Mode::off;
  }();
  return m;
}

void running(const std::string& what) {
  if (!active() && !counting()) return;
  if (what.empty()) {
    if (!g_running.empty()) g_last = g_running;
    g_running.clear();
  } else {
    g_running = what;
  }
  g_epoch.fetch_add(1, std::memory_order_acq_rel);
}

void next_step() { moved().next_step(); }

bool counting() { return moved().on(); }

void count_arguments(const std::string& field, const std::size_t bytes, const bool written) {
  Moved m;
  m.arguments_in = double(bytes);
  if (written) m.arguments_out = double(bytes);
  moved().add(field, "", m);
}

void ResidentArray::take(ResidentArray& o) noexcept {
  host_ = std::move(o.host_);
  second_ = std::move(o.second_);
  state_.store(o.state_.load());
  compared_.store(o.compared_.load());
  device_user_ = o.device_user_;
  name_ = std::move(o.name_);
  o.host_.clear();
  o.second_.clear();
  o.state_.store(at_host);
}

ResidentArray& ResidentArray::operator=(const ResidentArray& o) {
  if (this == &o) return *this;
  const Storage& from = o.host_values();
  if (state() != at_host) host_overwrite();
  host_ = from;
  second_.clear();  // (made again, with the size of now, when the device next needs it)
  return *this;
}

void ResidentArray::stop(const std::string& what, const std::size_t k, const double host, const double device) const {
  std::uint64_t h, d;
  std::memcpy(&h, &host, 8);
  std::memcpy(&d, &device, 8);
  char bits[128];
  std::snprintf(bits, sizeof bits, "element %zu of %zu, host %016llX, device %016llX", k + 1, host_.size(), (unsigned long long)h,
                (unsigned long long)d);
  const std::string message = "LFRIC_RESIDENT=check: field " + name_ + ": " + what + " (" + bits + "). Now: " + now() + "; before: " + g_last;
  // An exception may not leave a loop that runs on several threads (std::terminate, without the message on some systems): end here.
  bool threaded = std::this_thread::get_id() != driver();
#ifdef _OPENMP
  threaded = threaded || omp_in_parallel();
#endif
  if (threaded) {
    std::fprintf(stderr, "%s\n", message.c_str());
    std::fflush(nullptr);
    std::_Exit(1);
  }
  throw std::runtime_error(message);
}

void ResidentArray::check() const {
  if (mode() != Mode::check) return;
  const std::lock_guard<std::mutex> hold(lock());
  switch (state()) {
    case at_host: must_be_poison(second_, "device"); break;
    case at_both: compare("check of every field"); break;
    default: must_be_poison(host_, "host");
  }
}

// check: a current copy on both sides must be the same one.
void ResidentArray::compare(const char* reader) const {
  if (second_.size() != host_.size()) throw std::logic_error("LFRIC_RESIDENT=check: field " + name_ + ": copies of different sizes");
  const std::size_t k = first_difference(host_.data(), second_.data(), host_.size());
  if (k < host_.size())
    stop(std::string("marked current on both sides, but the copies differ before a ") + reader +
             ": one side was written without an announcement",
         k, host_[k], second_[k]);
}

// check: nobody may have touched the copy that is not current.
void ResidentArray::must_be_poison(const Storage& stale, const char* side) const {
  for (std::size_t k = 0; k < stale.size(); ++k)
    if (std::memcmp(&stale[k], &poison_bits, 8) != 0)
      stop(std::string("the ") + side + "'s copy was written while the other side had the current values, without an announcement", k, host_[k],
           k < second_.size() ? second_[k] : 0.0);
}

void ResidentArray::make_second() const {
  if (second_.size() != host_.size()) second_.assign(host_.size(), poison());
}

// The device has the current values: the host gets them.
void ResidentArray::bring_home(const bool to_write) const {
  const std::size_t bytes = host_.size() * 8;
  Moved m;
  m.home = double(bytes);
  moved().add(name_, now(), m);
  if (mode() == Mode::check) {
    must_be_poison(host_, "host");
    std::copy(second_.begin(), second_.end(), host_.begin());
    return;
  }
  devphys::advise_read_mostly(host_.data(), bytes, !to_write);
  devphys::prefetch(host_.data(), bytes, false);
}

void ResidentArray::host_read_slow() const {
  if (mode() == Mode::on && state() == at_both) return;
  const std::uint64_t epoch = g_epoch.load(std::memory_order_acquire);
  if (state() == at_both && compared_.load(std::memory_order_acquire) == epoch) return;
  const std::lock_guard<std::mutex> hold(lock());
  if (state() == at_device) {
    bring_home(false);
    compared_.store(epoch, std::memory_order_release);
    state_.store(at_both, std::memory_order_release);
  } else if (state() == at_both && compared_.load() != epoch) {
    compare("read by the host");
    compared_.store(epoch, std::memory_order_release);
  }
}

void ResidentArray::host_write_slow() {
  const std::lock_guard<std::mutex> hold(lock());
  const int s = state();
  if (s == at_host) return;  // (another thread was first)
  if (s == at_device) bring_home(true);
  if (mode() == Mode::check) {
    if (s == at_both) compare("read by the host");
    std::fill(second_.begin(), second_.end(), poison());
  } else if (s == at_both) {
    devphys::advise_read_mostly(host_.data(), host_.size() * 8, false);
  }
  state_.store(at_host, std::memory_order_release);
}

double* ResidentArray::host_overwrite() {
  if (state() == at_host) return host_.data();
  const std::lock_guard<std::mutex> hold(lock());
  if (state() == at_device) {  // (in managed memory the pages move all the same)
    Moved m;
    m.home = double(host_.size() * 8);
    moved().add(name_, now(), m);
  }
  if (mode() == Mode::check) {
    if (state() == at_both) compare("read by the host");
    else must_be_poison(host_, "host");
    std::fill(second_.begin(), second_.end(), poison());
  } else {
    devphys::advise_read_mostly(host_.data(), host_.size() * 8, false);
  }
  state_.store(at_host, std::memory_order_release);
  return host_.data();
}

void ResidentArray::assign(const std::size_t n, const double v) {
  if (state() != at_host) host_overwrite();
  host_.assign(n, v);
  if (second_.size() != n) second_.clear();
}

double* ResidentArray::device(const bool written) const {
  if (!active()) return host_.data();
  device_user_ = true;
  const std::lock_guard<std::mutex> hold(lock());
  const std::size_t bytes = host_.size() * 8;
  const bool two = mode() == Mode::check;
  if (state() == at_host) {
    Moved m;
    m.sent = double(bytes);
    moved().add(name_, now(), m);
    if (two) {
      make_second();
      must_be_poison(second_, "device");
      std::copy(host_.begin(), host_.end(), second_.begin());
    } else {
      devphys::advise_read_mostly(host_.data(), bytes, !written);
      devphys::prefetch(host_.data(), bytes, true);
    }
  } else if (two) {
    if (state() == at_both) compare("read by the device");
    else must_be_poison(host_, "host");
  } else if (written && state() == at_both) {
    devphys::advise_read_mostly(host_.data(), bytes, false);
  }
  if (written) {
    if (two && state() != at_device) std::fill(host_.begin(), host_.end(), poison());
    state_.store(at_device, std::memory_order_release);
  } else if (state() == at_host) {
    state_.store(at_both, std::memory_order_release);
  }
  return two ? second_.data() : host_.data();
}

double* ResidentArray::device_overwrite() {
  if (!active()) return host_.data();
  device_user_ = true;
  const std::lock_guard<std::mutex> hold(lock());
  const std::size_t bytes = host_.size() * 8;
  if (state() == at_host) {  // (in managed memory the pages move all the same)
    Moved m;
    m.sent = double(bytes);
    moved().add(name_, now(), m);
  }
  if (mode() == Mode::check) {
    make_second();
    if (state() == at_both) compare("read by the device");
    else must_be_poison(state() == at_host ? second_ : host_, state() == at_host ? "device" : "host");
    std::fill(host_.begin(), host_.end(), poison());
    std::fill(second_.begin(), second_.end(), poison());
  } else if (state() != at_device) {
    devphys::advise_read_mostly(host_.data(), bytes, false);
    if (state() == at_host) devphys::prefetch(host_.data(), bytes, true);
  }
  state_.store(at_device, std::memory_order_release);
  return mode() == Mode::check ? second_.data() : host_.data();
}

}  // namespace lfric::physics::resident
