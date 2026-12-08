// SPDX-License-Identifier: GPL-3.0-or-later
// SPDX-FileCopyrightText: 2022 Mikkel Schubert <mikkelsch@gmail.com>
#pragma once

#include <cstddef> // for size_t
#include <sstream> // for ostringstream
#include <string>  // for string

namespace adapterremoval::log {

/** Log levels */
enum class level
{
  // Debugging messages; used only during development
  debug,
  // General information messages; feature flags, progress, etc.
  info,
  // Warning messages for mostly harmless things; duplicate arguments, etc.
  warning,
  // Error messages for bugs, bad data, likely mistakes, and the like. Errors
  // should always be followed by the program terminating.
  error,
  // Disables regular logging when used with log::set_level, but does not
  // disable `cerr` or `progress` messages
  none,
  // Text written as-is to stderr; a final new-line is added if omitted
  cerr,
  // Progress message; the message is assumed to contain no new-lines. This
  // message will be cleared before any further log messages are printed, and
  // printed again after those log-messages have been written. Logging an empty
  // progress message clears any existing progress message.
  progress,
};

/**
 * Helper class for writing complex log messages.
 *
 * The resulting message is written on destruction. Multi-line messages are
 * split across multiple log-lines and any trailing newlines are stripped.
 */
class log_stream
{
public:
  /* Creates a log stream with the specified log level */
  explicit log_stream(level lvl);
  /** Writes the message if the corresponding log-level is enabled */
  ~log_stream();

  /** Writes value to a cache */
  template<typename T>
  log_stream& operator<<(const T& value)
  {
    m_stream << value;

    return *this;
  }

  log_stream(const log_stream&) = delete;
  log_stream(log_stream&&) = delete;
  log_stream& operator=(const log_stream&) = delete;
  log_stream& operator=(log_stream&&) = delete;

private:
  //! Log level of the current message
  const level m_level;
  //! Stream for caching log output prior to writing
  std::ostringstream m_stream{};
};

/**
 * Helper class that captures any output that would otherwise have been written
 * to STDERR, including `set_preamble()`, `cerr()` and `progress()`. By default,
 * captures DEBUG level output, without colors or timestamps. These settings are
 * reset to their defaults when the object goes out of scope.
 *
 * This class is only intended for testing and only one log_capture object may
 * exist at a time.
 */
class log_capture
{
public:
  /** Starts capturing log messages */
  log_capture();
  /** Restores output to stderr and resets some settings. */
  ~log_capture();

  /** Returns all output captured log messages / output written to cerr. */
  std::string str() const { return m_stream.str(); }

  /** Force enable terminal output */
  void enable_terminal_output() const;

  /** Override terminal width. Implies `enable_terminal_output` */
  void set_terminal_width(size_t width) const;

  log_capture(const log_capture&) = delete;
  log_capture(log_capture&&) = delete;
  log_capture& operator=(const log_capture&) = delete;
  log_capture& operator=(log_capture&&) = delete;

private:
  //! Stream containing text written using `log_stream`
  std::ostringstream m_stream{};
};

/**
 * Writes to stderr (or log_capture); does not write level name or timestamps,
 * but does add a final, trailing newline if one is not already present
 */
inline log_stream
cerr()
{
  return log_stream(level::cerr);
}

/** Logs a debug-level message; only output when verbose logging is enabled */
inline log_stream
debug()
{
  return log_stream(level::debug);
}

/** Logs an info-level message; not output if quiet logging is enabled */
inline log_stream
info()
{
  return log_stream(level::info);
}

/** Logs a warning message; is always output */
inline log_stream
warn()
{
  return log_stream(level::warning);
}

/** Logs an error message; is always output */
inline log_stream
error()
{
  return log_stream(level::error);
}

/** Writes a progress message to STDERR */
inline log_stream
progress()
{
  return log_stream(level::progress);
}

/** Set message to be logged before the first log message */
void
set_preamble(std::string message);

/** Logs preamble (version, etc.) if it has not already been logged */
void
log_preamble();

/** Sets the minimum log level to print */
void
set_level(level l);

/** Returns the current log level */
level
get_level();

/** Enable/disable colors while logging (off by default) */
void
set_colors(bool enabled);

/** Enable/disable timestamps while logging (on by default) */
void
set_timestamps(bool enabled);

/**
 * Returns the terminal width, if available, capped for readability. Returns
 * (size_t)-1 if the terminal width cannot be determined or if there are so few
 * columns that it is pointless to pretty-print.
 */
size_t
get_terminal_width();

/** Returns true if colored/animated terminal output (STDERR) is allowed */
bool
is_fancy_logging_allowed();

} // namespace adapterremoval::log
