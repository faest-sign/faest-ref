/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_TESTS_FIELDS_BF64_HPP
#define FAEST_TESTS_FIELDS_BF64_HPP

#include "../fields_bf64.h"
#include "../randomness.h"

#include <iomanip>
#include <sstream>
#include <array>

#if defined(HAVE_NTL)
#include <NTL/GF2X.h>
using namespace NTL;
#endif

namespace {
  bf64_t bf64_rand(void) {
    bf64_t ret;
    rand_bytes((uint8_t*)&ret, sizeof(ret));
    return ret;
  }

  class bf64 {
    bf64_t value;

  public:
    typedef std::array<uint8_t, 8> bytes;

    bf64() : value{0} {}
    bf64(bf64_t v) : value{v} {}
    bf64(const bytes& b) : value(bf64_load(b.data())) {}
    bf64(const bf64&) = default;

    bf64& operator=(const bf64&) = default;

    bf64& operator+=(bf64 other) {
      value = bf64_add(value, other.value);
      return *this;
    }

    bf64& operator-=(bf64 other) {
      return *this += other;
    }

    bf64& operator*=(bf64 other) {
      value = bf64_mul(value, other.value);
      return *this;
    }

    bf64 operator+(bf64 other) const {
      return {bf64_add(value, other.value)};
    }

    bf64 operator-(bf64 other) const {
      return *this + other;
    }

    bf64 operator*(bf64 other) const {
      return {bf64_mul(value, other.value)};
    }

    bool operator==(bf64 other) const {
      return as_uint8() == other.as_uint8();
    }

#if defined(HAVE_NTL)
    GF2X as_ntl() const {
      GF2X ret;
      auto v = value;
      for (unsigned int i = 0; i != sizeof(v) * 8 && v; ++i, v >>= 1) {
        SetCoeff(ret, i, v & 1);
      }
      return ret;
    }
#endif

    bf64_t as_internal() const {
      return value;
    }

    bytes as_uint8() const {
      bytes ret;
      bf64_store(ret.data(), value);
      return ret;
    }

#if defined(HAVE_NTL)
    static GF2X ntl_residue() {
      GF2X residue;
      SetCoeff(residue, 64);
      SetCoeff(residue, 4);
      SetCoeff(residue, 3);
      SetCoeff(residue, 1);
      SetCoeff(residue, 0);
      return residue;
    }
#endif

    static bf64 random() {
      return bf64_rand();
    }

    static bf64 zero() {
      return bf64_zero();
    }

    static bf64 one() {
      return bf64_one();
    }
  };

  static inline std::ostream& operator<<(std::ostream& stream, bf64 v) {
    std::ostringstream formatted;
    formatted << std::hex << std::setfill('0') << std::setw(8) << v.as_internal();
    stream << formatted.str();
    return stream;
  }
} // namespace

#endif
