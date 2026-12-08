// SPDX-License-Identifier: GPL-3.0-or-later
// SPDX-FileCopyrightText: 2011 Stinus Lindgreen <stinus@binf.ku.dk>
// SPDX-FileCopyrightText: 2014 Mikkel Schubert <mikkelsch@gmail.com>
#include "progress.hpp"  // declarations
#include "logging.hpp"   // for info, log_stream, cerr
#include "strutils.hpp"  // for format_rough_number, format_thousand_sep
#include "timeutils.hpp" // for seconds_to_duration
#include <array>         // for array
#include <chrono>        // for milliseconds
#include <cmath>         // for ceil
#include <cstddef>       // for size_t
#include <cstdint>       // for int64_t
#include <sstream>       // for ostringstream
#include <string>        // for string
#include <thread>        // for sleep_for, thread

namespace adapterremoval {

namespace {
//! Print progress report every N read
constexpr size_t PROGRESS_EVERY_NTH_READ = 1'000'000;
//! The minimum amount of time spent sleeping in seconds
constexpr double PROGRESS_MIN_SLEEP_TIME = 0.001;

#ifdef _WIN32
// A simple ASCII spinner is used, to avoid having to deal with encodings
constexpr std::array PROGRESS_SPINNER{ ".", "o", "O", "o" };
#else
constexpr std::array PROGRESS_SPINNER{ "⠙", "⠸", "⢰", "⣠", "⣄", "⡆", "⠇", "⠋" };
#endif
//! Increment the spinner every N seconds
constexpr double PROGRESS_SPIN_RATE = 1.0 / PROGRESS_SPINNER.size();

std::string
format_progress(size_t total_reads,
                double total_seconds,
                size_t current_reads,
                double current_seconds,
                bool exact = false)
{
  std::ostringstream ss;

  ss << "Processed "
     << (exact ? format_thousand_sep(total_reads)
               : format_rough_number(total_reads))
     << " reads in " << seconds_to_duration(total_seconds);

  if (current_seconds > 0.0) {
    ss << "; " << format_rough_number(current_reads / current_seconds)
       << " reads/s";
  }

  return ss.str();
}

} // namespace

progress_timer::progress_timer(progress_type type)
  : m_type(type)
{
  start();
}

progress_timer::~progress_timer()
{
  stop();
}

void
progress_timer::increment(size_t inc)
{
  m_total += inc;

  if (m_type == progress_type::simple) {
    m_current += inc;

    if (m_current >= PROGRESS_EVERY_NTH_READ) {
      const double current_time = m_timer.duration();
      log::info() << format_progress(m_total,
                                     current_time,
                                     m_current,
                                     current_time - m_last_time);

      m_current = 0;
      m_last_time = current_time;
    }
  }
}

void
progress_timer::finalize()
{
  stop();

  const double duration = m_timer.duration();
  log::info() << format_progress(m_total, duration, m_total, duration, true);
}

void
progress_timer::start()
{
  if (m_type == progress_type::spinner && !m_spinner.joinable()) {
    m_spinning = true;
    m_spinner = std::thread(&progress_timer::loop, this);
  }
}

void
progress_timer::loop()
{
  size_t last_reads = 0;
  size_t current_reads = 0;
  double current_time = m_timer.duration();
  double last_time = current_time;
  double next_time = current_time + 1.0;

  auto symbol_it = PROGRESS_SPINNER.begin();
  std::string last_message = "Initializing...";

  while (m_spinning) {
    if (next_time - current_time > PROGRESS_MIN_SLEEP_TIME) {
      double loops_left =
        std::ceil((next_time - current_time) / PROGRESS_SPIN_RATE);
      double next_in = (next_time - current_time) / loops_left;
      auto sleep_for = static_cast<int64_t>(std::ceil(next_in * 1'000));

      std::this_thread::sleep_for(std::chrono::milliseconds(sleep_for));

      if (m_spinning) {
        current_time = m_timer.duration();
        current_reads = m_total;
      } else {
        break;
      }
    }

    if (next_time - current_time <= PROGRESS_MIN_SLEEP_TIME) {
      last_message = format_progress(current_reads,
                                     current_time,
                                     current_reads - last_reads,
                                     current_time - last_time);

      // prevent rapidly firing updates
      next_time = std::ceil(current_time);
      if (next_time - current_time < 0.5) {
        next_time += 1.0;
      }

      last_reads = current_reads;
      last_time = current_time;
    }

    log::progress() << *symbol_it++ << " " << last_message;

    if (symbol_it == PROGRESS_SPINNER.end()) {
      symbol_it = PROGRESS_SPINNER.begin();
    }
  }

  log::progress(); // clear progress message
}

void
progress_timer::stop()
{
  if (m_spinner.joinable()) {
    m_spinning = false;
    m_spinner.join();
  }
}

} // namespace adapterremoval
