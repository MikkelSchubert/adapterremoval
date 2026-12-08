// SPDX-License-Identifier: GPL-3.0-or-later
// SPDX-FileCopyrightText: 2011 Stinus Lindgreen <stinus@binf.ku.dk>
// SPDX-FileCopyrightText: 2014 Mikkel Schubert <mikkelsch@gmail.com>
#pragma once

#include "timer.hpp" // for monotonic_timer
#include <atomic>    // for atomic_bool, atomic_uint64_t
#include <cstddef>   // for size_t
#include <cstdint>   // for uint64_t
#include <thread>    // for thread

namespace adapterremoval {

enum class progress_type
{
  //! No progress reports
  none,
  //! Messages written to the log
  simple,
  //! An animated spinner plus messages
  spinner,
};

/**
 * Timer for reporting current progress of a run.
 *
 * The timer takes two forms:
 *  1. A log based timer that prints the current progress every 1M reads.
 *  2. An animated timer (spinner) that updates the current number of processed
 *     reads once every second. This rate is intentionally lower than the speed
 *     of the animation since it feels noisy to have the statistics constantly
 *     updating.
 *
 * A final summary is printed using the 'finalize' function for both modes
 */
class progress_timer
{
public:
  /** Initializes a progress timer and starts the animation if enabled */
  explicit progress_timer(progress_type type);

  /** Destructor. Silently ends the animation if not finalized. */
  ~progress_timer();

  /** Increment the progress, and (possibly) print a status report. */
  void increment(size_t inc = 1);

  /** Print final summary of the reads processed and ends the animation. */
  void finalize();

  progress_timer(const progress_timer&) = delete;
  progress_timer(progress_timer&&) = delete;
  progress_timer& operator=(const progress_timer&) = delete;
  progress_timer& operator=(progress_timer&&) = delete;

private:
  /** Starts printing progress updates, if enabled */
  void start();
  /** Loop function for spinning thread */
  void loop();
  /** Stop the looping animation */
  void stop();

  //! The kind of progress messages to be printed
  const progress_type m_type;
  //! Starting time (in seconds) of the timer.
  monotonic_timer m_timer{};
  //! Time (in seconds) of the last update
  double m_last_time{};

  //! Thread used for animated spinner
  std::thread m_spinner{};
  //! Indicates if the spinner is active
  std::atomic_bool m_spinning = false;
  //! Total number of items processed
  std::atomic_uint64_t m_total = 0;
  //! Number of items processed since last update
  std::uint64_t m_current = 0;
};

} // namespace adapterremoval
