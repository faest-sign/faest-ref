/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_TESTS_CATCH2_HELPERS_HPP
#define FAEST_TESTS_CATCH2_HELPERS_HPP

#if defined(FAEST_BUNDLED_CATCH2)
#include <catch_amalgamated.hpp>
#else
#include <catch2/catch_session.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_tostring.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_range.hpp>
#include <catch2/matchers/catch_matchers_range_equals.hpp>
#endif

#include <array>
#include <cstdint>
#include <string>
#include <type_traits>
#include <vector>

namespace faest_test {
  // Keep diagnostics on one bounded ASCII line for TAP parsers.
  template <class Range>
  std::string byte_range_to_string(const Range& bytes) {
    constexpr char hex[] = "0123456789abcdef";
    std::string result   = "{ ";
    for (size_t i = 0; i != bytes.size(); ++i) {
      if (bytes.size() > 32 && i == 16) {
        result += "... ";
        i = bytes.size() - 16;
      }
      const auto byte = bytes[i];
      result += "0x";
      result += hex[byte >> 4];
      result += hex[byte & 0x0f];
      result += ' ';
    }
    result += '}';
    if (bytes.size() > 32) {
      result += " (" + std::to_string(bytes.size()) + " bytes)";
    }
    return result;
  }
} // namespace faest_test

namespace Catch {
  // Use the byte printers below instead of Catch2's generic range printer.
  template <size_t N>
  struct is_range<std::array<uint8_t, N>> : std::false_type {};

  template <class Allocator>
  struct is_range<std::vector<uint8_t, Allocator>> : std::false_type {};

  template <size_t N>
  struct StringMaker<std::array<uint8_t, N>> {
    static std::string convert(const std::array<uint8_t, N>& bytes) {
      return faest_test::byte_range_to_string(bytes);
    }
  };

  template <class Allocator>
  struct StringMaker<std::vector<uint8_t, Allocator>> {
    static std::string convert(const std::vector<uint8_t, Allocator>& bytes) {
      return faest_test::byte_range_to_string(bytes);
    }
  };
} // namespace Catch

#endif
