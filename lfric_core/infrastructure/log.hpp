// Minimal stand-in for LFRic's log_mod. Lines have the same shape as the
// Fortran ones ("<timestamp>:P<rank>:S<step>:INFO : message") so logs can be
// diffed. As in LFRic, a multi-process run writes one log file per process
// (PET<rank>.<program>.Log) and a single process writes to standard output.
#pragma once

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <stdexcept>
#include <string>

namespace lfric {

enum class LogLevel { Trace = 0, Debug, Info, Warning, Error };

class Logger {
 public:
  static Logger& instance() {
    static Logger logger;
    return logger;
  }
  void set_level(LogLevel level) { level_ = level; }
  void set_parallel(const std::string& program_name, int rank, int total_ranks) {
    if (total_ranks <= 1) return;
    // The rank is zero-padded to the width of the highest rank, as in LFRic.
    const int width = static_cast<int>(std::to_string(total_ranks - 1).size());
    std::string number = std::to_string(rank);
    number.insert(0, width - number.size(), '0');
    rank_tag_ = "P" + number + ":";
    out_ = std::fopen(("PET" + number + "." + program_name + ".Log").c_str(), "w");
    if (!out_) out_ = stdout;
  }
  void close() {
    if (out_ != stdout) std::fclose(out_);
    out_ = stdout;
  }
  void set_timestep(int step) { step_ = step; }
  bool at_level(LogLevel level) const { return level >= level_; }

  void event(const std::string& message, LogLevel level) {
    if (level == LogLevel::Error) {
      std::fprintf(stderr, "%s%s%sERROR: %s\n", stamp().c_str(), rank_tag_.c_str(), step_tag().c_str(), message.c_str());
      throw std::runtime_error(message);
    }
    if (!at_level(level)) return;
    static const char* names[] = {"TRACE", "DEBUG", "INFO ", "WARN ", "ERROR"};
    std::fprintf(out_, "%s%s%s%s: %s\n", stamp().c_str(), rank_tag_.c_str(), step_tag().c_str(),
                 names[static_cast<int>(level)], message.c_str());
    std::fflush(out_);
  }

 private:
  std::string step_tag() const { return step_ > 0 ? "S" + std::to_string(step_) + ":" : ""; }
  static std::string stamp() {
    using namespace std::chrono;
    const auto now = system_clock::now();
    const std::time_t t = system_clock::to_time_t(now);
    const auto ms = duration_cast<milliseconds>(now.time_since_epoch()).count() % 1000;
    std::tm tm{};
    gmtime_r(&t, &tm);
    char buf[64];
    std::snprintf(buf, sizeof buf, "%04d%02d%02d%02d%02d%02d.%03d+0000:", tm.tm_year + 1900,
                  tm.tm_mon + 1, tm.tm_mday, tm.tm_hour, tm.tm_min, tm.tm_sec, static_cast<int>(ms));
    return buf;
  }
  LogLevel level_ = LogLevel::Info;
  int step_ = 0;
  std::string rank_tag_;
  std::FILE* out_ = stdout;
};

inline void log_event(const std::string& message, LogLevel level = LogLevel::Info) {
  Logger::instance().event(message, level);
}

}  // namespace lfric
