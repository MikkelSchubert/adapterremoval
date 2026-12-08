// SPDX-License-Identifier: GPL-3.0-or-later
// SPDX-FileCopyrightText: 2022 Mikkel Schubert <mikkelsch@gmail.com>
#include "logging.hpp"   // declarations
#include "debug.hpp"     // for AR_REQUIRE, AR_FAIL
#include "strutils.hpp"  // for split_lines, cli_formatter, string_vec
#include "timeutils.hpp" // for timestamp
#include <chrono>        // for system_clock
#include <cstddef>       // for size_t
#include <cstdlib>       // for getenv
#include <cstring>       // for strcmp
#include <iostream>      // for cerr
#include <limits>        // for numeric_limits
#include <mutex>         // for mutex, unique_lock
#include <ostream>       // ostream
#include <sstream>       // for ostringstream
#include <string>        // for string
#include <string_view>   // for string_view
#include <unistd.h>      // for size_t, STDERR_FILENO, isatty

#ifndef _WIN32
#include <sys/ioctl.h> // for ioctl, winsize, TIOCGWINSZ
#endif

namespace adapterremoval::log {

namespace {

//! Terminal width required for pretty-printing; at 60 characters, with a level
//! name and a timestamp, there are just 26 characters per line for message.
constexpr size_t MIN_TERMINAL_WIDTH = 60;
//! The default max terminal width used for pretty-printing
constexpr size_t MAX_TERMINAL_WIDTH = 120;
//! Value used to represent unknown/unlimited terminal widths
constexpr size_t UNKNOWN_TERMINAL_WIDTH = std::numeric_limits<size_t>::max();

//! Shared mutex for STDOUT / STDERR
std::recursive_mutex g_log_mutex;
//! Pointer to logging stream; normally this will be std::cerr;
std::ostream* g_log_out = &std::cerr;

//! Minimum log-level to print
level g_log_level = level::debug;
//! Include timestamps when writing log lines
bool g_log_timestamps = true;
//! Use ANSI colors when writing log lines
bool g_log_colors = false;
//! The current progress message
std::string g_log_progress{};
//! Specifies if progress logging is disabled due to errors
bool g_log_progress_disabled = false;
//! Indicates that the preamble has been logged
bool g_preamble_logged = true;
//! Line containing optional preamble logged before next log message
std::string g_preamble{};

enum class test_logging
{
  off,
  pipe,
  term,
};

//! Force a particular logging type for testing
test_logging g_test_logging = test_logging::off;
//! Terminal width for testing
size_t g_test_logging_width = UNKNOWN_TERMINAL_WIDTH;

//! ANSI color codes: https://en.wikipedia.org/wiki/ANSI_escape_code#Colors
enum class color
{
  black = 30,
  red,
  green,
  yellow,
  blue,
  magenta,
  cyan,
  white,
  reset
};

/** Returns the color associated with a given log level */
color
level_color(level l)
{
  switch (l) {
    case level::debug:
      return color::cyan;
    case level::info:
      return color::green;
    case level::warning:
      return color::yellow;
    case level::error:
      return color::red;
    case level::cerr:
    case level::progress:
    case level::none:
      AR_FAIL("unsupported logging level");
    default:
      AR_FAIL("invalid logging level");
  }
}

/** Writes the name of a given log level */
std::ostream&
operator<<(std::ostream& out, level l)
{
  switch (l) {
    case level::debug:
      return out << "DEBUG";
    case level::info:
      return out << "INFO";
    case level::warning:
      return out << "WARNING";
    case level::error:
      return out << "ERROR";
    case level::cerr:
    case level::progress:
    case level::none:
      AR_FAIL("unsupported logging level");
    default:
      AR_FAIL("invalid logging level");
  }
}

/** Writes a color control code */
std::ostream&
operator<<(std::ostream& out, color c)
{
  if (c == color::reset) {
    out << "\033[0m";
  } else {
    out << "\033[0;" << static_cast<int>(c) << "m";
  }

  return out;
}

/** Create timestamp+level prefix for logs */
std::string
log_header(level l, bool colors = false)
{
  std::ostringstream header;
  if (g_log_timestamps) {
    const auto time = std::chrono::system_clock::now();
    header << format_time(time, "%Y-%m-%d %X", true) << " ";
  }

  if (colors) {
    header << "[" << level_color(l) << l << color::reset << "] ";
  } else {
    header << "[" << l << "] ";
  }

  return header.str();
}

void
log_print_lines(std::ostream& out,
                const std::string& head,
                std::string_view message,
                const size_t terminal_width)
{
  // Account for unprinted color codes:
  // Size of color ("\033[0;XXm" = 7) + reset ("\033[0m" = 4)
  const size_t color_width = g_log_colors ? 11 : 0;
  const size_t head_width = head.size() - color_width;

  // Trim trailing newlines here, so that the user doesn't have to
  const size_t end = message.find_last_not_of('\n');
  message = message.substr(0, end == std::string_view::npos ? 0 : end + 1);

  for (const auto& line : split_lines(message)) {
    const auto indent = line.find_first_not_of(' ');
    if (indent == std::string::npos) {
      out << head << "\n";
      continue;
    }

    cli_formatter fmt;
    fmt.set_ljust(2);
    fmt.set_indent(indent);
    if (terminal_width > indent + head_width) {
      fmt.set_column_width(terminal_width - indent - head_width);
    } else {
      fmt.set_column_width(std::numeric_limits<size_t>::max()); // give up
    }

    bool first_line = true;
    for (const auto& fragment : split_lines(fmt.format(line))) {
      if (first_line) {
        out << head + fragment << "\n";
        first_line = false;
      } else {
        out << std::string(head_width, ' ') << fragment << "\n";
      }
    }
  }
}

bool
is_logging_to_terminal()
{
  static const bool is_atty = ::isatty(STDERR_FILENO);

  return (g_test_logging == test_logging::off && is_atty) ||
         g_test_logging == test_logging::term;
}

size_t
get_terminal_width_impl()
{
  switch (g_test_logging) {
    case test_logging::pipe:
      return UNKNOWN_TERMINAL_WIDTH;
    case test_logging::term:
      return g_test_logging_width;
    case test_logging::off:
    default:
      break;
  }

#ifndef _WIN32
  // Captured logs are not pretty-printed, to make testing easier
  if (is_logging_to_terminal() && g_log_out == &std::cerr) {
    struct winsize params = {};
    // Attempt to retrieve the number of columns in the terminal
    if (ioctl(STDERR_FILENO, TIOCGWINSZ, &params) == 0) {
      // May be zero in some contexts, e.g. when run using `docker run`. In that
      // case we assume a reasonable column width
      return params.ws_col == 0 ? 78 : params.ws_col;
    }
  }
#endif

  return UNKNOWN_TERMINAL_WIDTH;
}

size_t
cap_terminal_width(size_t width)
{
  if (width != UNKNOWN_TERMINAL_WIDTH) {
    if (width < MIN_TERMINAL_WIDTH) {
      width = UNKNOWN_TERMINAL_WIDTH;
    } else if (width > MAX_TERMINAL_WIDTH) {
      width = MAX_TERMINAL_WIDTH;
    }
  }

  return width;
}

bool
is_fancy_logging_allowed_impl()
{
  // NO_COLOR is checked as suggested by https://no-color.org/
  const char* no_color = std::getenv("NO_COLOR");
  const char* term = std::getenv("TERM");

  return (!no_color || no_color[0] == '\0') &&
         (!term || std::strcmp(term, "dumb") != 0);
}

} // namespace

////////////////////////////////////////////////////////////////////////////////

void
set_preamble(std::string message)
{
  const std::unique_lock lock{ g_log_mutex };
  g_preamble = std::move(message);
  g_preamble_logged = g_preamble.empty();
}

void
log_preamble()
{
  const std::unique_lock lock{ g_log_mutex };
  if (!g_preamble_logged) {
    g_preamble_logged = true;
    log::info() << g_preamble;
  }
}

void
set_level(level l)
{
  AR_REQUIRE(l <= level::none, "~6733823abe102bb9~");

  const std::unique_lock lock{ g_log_mutex };
  g_log_level = l;
}

level
get_level()
{
  const std::unique_lock lock{ g_log_mutex };

  return g_log_level;
}

void
set_colors(bool enabled)
{
  const std::unique_lock lock{ g_log_mutex };

  g_log_colors = enabled;
}

void
set_timestamps(bool enabled)
{
  const std::unique_lock lock{ g_log_mutex };

  g_log_timestamps = enabled;
}

size_t
get_terminal_width()
{
  const std::unique_lock lock{ g_log_mutex };

  return cap_terminal_width(get_terminal_width_impl());
}

////////////////////////////////////////////////////////////////////////////////

log_stream::log_stream(level lvl)
  : m_level(lvl)
{
  AR_REQUIRE(lvl != level::none);
}

log_stream::~log_stream()
{
  const std::unique_lock lock{ g_log_mutex };
  if (m_level < g_log_level ||
      (m_level == level::progress && g_log_progress_disabled)) {
    return;
  }

  const auto terminal_width = get_terminal_width_impl();
  if (!g_log_progress.empty() && is_logging_to_terminal()) {
    *g_log_out << "\r\033[K";
  }

  if (m_level == level::progress) {
    g_log_progress = m_stream.str();
  } else if (m_level == level::cerr) {
    // Raw messages must end with at least one '\n', to allow for progress lines
    std::string message = m_stream.str();
    if (!message.empty() && message.back() != '\n') {
      message.push_back('\n');
    }

    *g_log_out << message;
  } else {
    if (!g_preamble_logged) {
      g_preamble_logged = true;

      if (level::info >= g_log_level) {
        log_print_lines(*g_log_out,
                        log_header(level::info, g_log_colors),
                        g_preamble,
                        cap_terminal_width(terminal_width));
      }
    }

    // prevent (probably uninformative) trailing progress updates after errors
    if (m_level == level::error) {
      g_log_progress.clear();
      g_log_progress_disabled = true;
    }

    log_print_lines(*g_log_out,
                    log_header(m_level, g_log_colors),
                    m_stream.str(),
                    cap_terminal_width(terminal_width));
  }

  if (!g_log_progress.empty()) {
    // Prevent progress messages from overflowing; for simplicity, this counts
    // every UTF-8 byte as a printed character. Must also account for newline
    if (terminal_width <= g_log_progress.size()) {
      // extremely narrow terminals cut off read stats in progress lines. as
      // benchmarking is not meant for regular use, it is not considered here
      if (terminal_width >= 26) {
        std::string_view view{ g_log_progress };

        *g_log_out << view.substr(0, terminal_width - 1);
      }
    } else {
      *g_log_out << g_log_progress;

      // progress should be disabled already, but ensure it is readable if not
      if (!is_logging_to_terminal()) {
        *g_log_out << "\n";
      }
    }
  }

  g_log_out->flush();
}

bool
is_fancy_logging_allowed()
{
  const std::unique_lock lock{ g_log_mutex };

  static const bool is_allowed = is_fancy_logging_allowed_impl();
  static const bool is_atty = ::isatty(STDERR_FILENO);

  return (g_test_logging == test_logging::off) && is_allowed && is_atty;
}

////////////////////////////////////////////////////////////////////////////////

log_capture::log_capture()
{
  const std::unique_lock lock{ g_log_mutex };

  AR_REQUIRE(g_log_out == &std::cerr);
  g_log_out = &m_stream;

  // Default to simple log output
  g_log_level = level::debug;
  g_log_timestamps = false;
  g_log_colors = false;
  g_log_progress.clear();
  g_log_progress_disabled = false;

  g_test_logging = test_logging::pipe;
  g_test_logging_width = UNKNOWN_TERMINAL_WIDTH;
}

log_capture::~log_capture()
{
  const std::unique_lock lock{ g_log_mutex };

  AR_REQUIRE(g_log_out == &m_stream);
  g_log_out = &std::cerr;

  g_log_level = level::debug;
  g_log_timestamps = true;
  g_log_colors = false;
  g_log_progress.clear();
  g_log_progress_disabled = false;
  g_preamble_logged = true;
  g_preamble.clear();

  g_test_logging = test_logging::off;
  g_test_logging_width = UNKNOWN_TERMINAL_WIDTH;
}

void
// NOLINTNEXTLINE(readability-convert-member-functions-to-static)
log_capture::enable_terminal_output() const
{
  const std::unique_lock lock{ g_log_mutex };
  g_test_logging = test_logging::term;
}

void
// NOLINTNEXTLINE(readability-convert-member-functions-to-static)
log_capture::set_terminal_width(size_t width) const
{
  const std::unique_lock lock{ g_log_mutex };
  g_test_logging = test_logging::term;
  g_test_logging_width = width;
}

} // namespace adapterremoval::log
