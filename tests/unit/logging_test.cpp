// SPDX-License-Identifier: GPL-3.0-or-later
// SPDX-FileCopyrightText: 2022 Mikkel Schubert <mikkelsch@gmail.com>
#include "errors.hpp"   // for assert_failed
#include "logging.hpp"  // for log_capture, info, log_stream, cerr, error, warn
#include "strutils.hpp" // for ends_with
#include "testing.hpp"  // for TEST_CASE, REQUIRE, ...
#include <string>       // for string

#define PARAMETERIZE_LEVELS                                                    \
  GENERATE(log::level::debug,                                                  \
           log::level::info,                                                   \
           log::level::warning,                                                \
           log::level::error)

namespace adapterremoval {

TEST_CASE("log_capture disables timestamps by default")
{
  log::set_timestamps(GENERATE(true, false));

  const log::log_capture cap;
  log::info() << "test 1";
  REQUIRE(cap.str() == "[INFO] test 1\n");
}

TEST_CASE("log_capture may enable timestamps")
{
  log::set_timestamps(GENERATE(true, false));

  const log::log_capture cap;
  log::set_timestamps(true);
  log::info() << "test 2";
  REQUIRE_THAT(cap.str(), Catch::StartsWith("20"));
  REQUIRE_THAT(cap.str(), Catch::EndsWith(" [INFO] test 2\n"));
}

TEST_CASE("log_capture may enable colors")
{
  log::set_colors(GENERATE(true, false));

  const log::log_capture cap;
  log::set_colors(true);
  log::info() << "test 1";
  REQUIRE(cap.str() == "[\033[0;32mINFO\033[0m] test 1\n");
}

TEST_CASE("log_capture disables colors by default")
{
  log::set_colors(GENERATE(true, false));

  const log::log_capture cap;
  log::info() << "test 2";
  REQUIRE(cap.str() == "[INFO] test 2\n");
}

TEST_CASE("log_capture levels")
{
  log::set_level(log::level::debug);

  // default levels
  {
    const log::log_capture cap;
    log::debug() << "test 1";
    log::info() << "test 2";
    log::warn() << "test 3";
    log::error() << "test 4";
    REQUIRE(cap.str() == "[DEBUG] test 1\n"
                         "[INFO] test 2\n"
                         "[WARNING] test 3\n"
                         "[ERROR] test 4\n");
  }

  // filter levels
  {
    const log::log_capture cap;
    log::set_level(log::level::warning);
    log::debug() << "test 1";
    log::info() << "test 2";
    log::warn() << "test 3";
    log::error() << "test 4";
    REQUIRE(cap.str() == "[WARNING] test 3\n"
                         "[ERROR] test 4\n");
  }

  // levels restored
  {
    const log::log_capture cap;
    log::debug() << "test 1";
    log::info() << "test 2";
    log::warn() << "test 3";
    log::error() << "test 4";
    REQUIRE(cap.str() == "[DEBUG] test 1\n"
                         "[INFO] test 2\n"
                         "[WARNING] test 3\n"
                         "[ERROR] test 4\n");
  }
}

////////////////////////////////////////////////////////////////////////////////
// logging: set_level

TEST_CASE("set_level requires valid log level")
{
  const auto level = GENERATE(log::level::cerr, log::level::progress);

  REQUIRE_THROWS_CONTAINS(log::set_level(level),
                          assert_failed,
                          "~6733823abe102bb9~");
}

////////////////////////////////////////////////////////////////////////////////
// logging

TEST_CASE("regular log messages always end with exactly one newline")
{
  const log::log_capture cap;
  log::set_level(log::level::debug);

  {
    log::log_stream stream{ GENERATE(log::level::debug,
                                     log::level::info,
                                     log::level::warning,
                                     log::level::error) };

    stream << "some message" << std::string(GENERATE(0, 1, 2), '\n');
  }

  REQUIRE(ends_with(cap.str(), "] some message\n"));
}

TEST_CASE("log::cerr always ends with at least one newline")
{
  const log::log_capture cap;
  const size_t newlines = GENERATE(0, 1, 2);

  log::cerr() << "some message" << std::string(newlines, '\n');
  REQUIRE(cap.str() ==
          "some message" + std::string(std::max<size_t>(1, newlines), '\n'));
}

TEST_CASE("long messages are wrapped in terminals")
{
  const log::log_capture cap;
  cap.set_terminal_width(60);

  log::info() << "Lorem ipsum dolor sit amet, consectetur adipiscing elit, sed "
                 "do eiusmod tempor incididunt ut labore et dolore magna "
                 "aliqua. Ut enim ad minim veniam, quis nostrud exercitation "
                 "ullamco laboris nisi ut aliquip ex ea commodo consequat.";

  REQUIRE(cap.str() ==
          "[INFO] Lorem ipsum dolor sit amet, consectetur adipiscing\n"
          "         elit, sed do eiusmod tempor incididunt ut labore et\n"
          "         dolore magna aliqua. Ut enim ad minim veniam, quis\n"
          "         nostrud exercitation ullamco laboris nisi ut\n"
          "         aliquip ex ea commodo consequat.\n");
}

TEST_CASE("long messages not wrapped if the terminal is too narrow")
{
  const log::log_capture cap;
  cap.set_terminal_width(GENERATE(0, 1, 59));

  log::info()
    << "a long progress message that is still longer than the minimum width";

  REQUIRE(cap.str() == "[INFO] a long progress message that is still longer "
                       "than the minimum width\n");
}

TEST_CASE("empty messages are shown")
{
  const log::log_capture cap;
  if (GENERATE(true, false)) {
    cap.enable_terminal_output();
  }

  std::ignore = log::info();
  REQUIRE(cap.str() == "[INFO] \n");
}

////////////////////////////////////////////////////////////////////////////////
// logging: progress messages

TEST_CASE("progress messages to pipe always end in newline")
{
  const log::log_capture cap;
  log::progress() << "Progress message 1";
  log::progress() << "Progress message 2";
  log::info() << "Standard message 1";

  REQUIRE(cap.str() == "Progress message 1\n"
                       "Progress message 2\n"
                       "[INFO] Standard message 1\n"
                       "Progress message 2\n");
}

TEST_CASE("progress messages to terminal are cleared")
{
  const log::log_capture cap;
  cap.enable_terminal_output();

  log::progress() << "Progress message 1";
  REQUIRE(cap.str() == "Progress message 1");

  log::progress() << "Progress message 2";

  REQUIRE(cap.str() == "Progress message 1\r\033[K"
                       "Progress message 2");

  log::info() << "Standard message 1";

  REQUIRE(cap.str() == "Progress message 1\r\033[K"
                       "Progress message 2\r\033[K"
                       "[INFO] Standard message 1\n"
                       "Progress message 2");
}

TEST_CASE("empty progress message clears previous message")
{
  const log::log_capture cap;
  cap.enable_terminal_output();

  log::progress() << "Progress message 1";
  log::progress();
  log::info() << "Standard message 1";

  REQUIRE(cap.str() == "Progress message 1\r\033[K"
                       "[INFO] Standard message 1\n");
}

TEST_CASE("errors clears/disables progress messages")
{
  const log::log_capture cap;
  cap.enable_terminal_output();

  log::progress() << "progress 1";
  log::error() << "error";
  log::info() << "info 1";
  log::progress() << "progress 2";
  log::info() << "info 2";

  REQUIRE(cap.str() == "progress 1\r\033[K"
                       "[ERROR] error\n"
                       "[INFO] info 1\n"
                       "[INFO] info 2\n");
}

TEST_CASE("progress messages are cropped to terminal width - 1")
{
  const log::log_capture cap;
  const size_t width = GENERATE(26, 50);
  cap.set_terminal_width(width);

  const std::string message =
    "a long progress message that is still longer than the minimum width";
  log::progress() << message;

  REQUIRE(cap.str() == message.substr(0, width - 1));
}

TEST_CASE("progress messages counts unicode by byte")
{
  const log::log_capture cap;
  cap.set_terminal_width(50);

  log::progress()
    << "⠙ a long progress message that is still longer than the minimum width";

  REQUIRE(cap.str() == "⠙ a long progress message that is still longer ");
}

TEST_CASE("progress messages are dropped on very narrow terminals")
{
  const log::log_capture cap;
  cap.set_terminal_width(GENERATE(0, 1, 25));

  log::progress()
    << "a long progress message that is still longer than the minimum width";

  // NOLINTNEXTLINE(readability-container-size-empty)
  REQUIRE(cap.str() == "");
}

////////////////////////////////////////////////////////////////////////////////
// logging: set preamble

TEST_CASE("log preamble is printed before first real message")
{
  log::set_preamble("some basic information");

  const log::log_capture cap;
  log::cerr() << "something non-standard\n";
  log::info() << "a info message";
  log::error() << "an error";

  REQUIRE(cap.str() == "something non-standard\n"
                       "[INFO] some basic information\n"
                       "[INFO] a info message\n"
                       "[ERROR] an error\n");
}

TEST_CASE("log preamble to terminal with progress")
{
  const log::log_capture cap;
  cap.enable_terminal_output();

  log::set_preamble("some basic information");
  log::progress() << "some progress message";
  log::info() << "a info message";

  REQUIRE(cap.str() == "some progress message\r\033[K"
                       "[INFO] some basic information\n"
                       "[INFO] a info message\n"
                       "some progress message");
}

TEST_CASE("log preamble to pipe with progress")
{
  const log::log_capture cap;
  log::set_preamble("some basic information");
  log::progress() << "some progress message";
  log::info() << "a info message";

  REQUIRE(cap.str() == "some progress message\n"
                       "[INFO] some basic information\n"
                       "[INFO] a info message\n"
                       "some progress message\n");
}

} // namespace adapterremoval
