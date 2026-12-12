/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_TESTS_FIELDS_BF8_HPP
#define FAEST_TESTS_FIELDS_BF8_HPP

#include "../fields_bf8.h"
#include "../randomness.h"

#include <iomanip>
#include <sstream>
#include <array>

#if defined(HAVE_NTL)
#include <NTL/GF2X.h>
using namespace NTL;
#endif

namespace {
  bf8_t bf8_rand(void) {
    bf8_t ret;
    rand_bytes(&ret, sizeof(ret));
    return ret;
  }

  class bf8 {
    bf8_t value;

  public:
    bf8() : value{0} {}
    bf8(bf8_t v) : value{v} {}
    bf8(const bf8&) = default;

    bf8& operator=(const bf8&) = default;

    bf8& operator+=(bf8 other) {
      value = bf8_add(value, other.value);
      return *this;
    }

    bf8& operator-=(bf8 other) {
      return *this += other;
    }

    bf8& operator*=(bf8 other) {
      value = bf8_mul(value, other.value);
      return *this;
    }

    bf8 operator+(bf8 other) const {
      return {bf8_add(value, other.value)};
    }

    bf8 operator-(bf8 other) const {
      return *this + other;
    }

    bf8 operator*(bf8 other) const {
      return {bf8_mul(value, other.value)};
    }

    bf8 operator/(bf8 other) const {
      return {bf8_mul(value, bf8_inv(other.value))};
    }

    bool operator==(bf8 other) const {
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

    bf8_t as_internal() const {
      return value;
    }

    std::array<uint8_t, 1> as_uint8() const {
      std::array<uint8_t, 1> ret;
      bf8_store(ret.data(), value);
      return ret;
    }

#if defined(HAVE_NTL)
    static GF2X ntl_residue() {
      GF2X residue;
      SetCoeff(residue, 8);
      SetCoeff(residue, 4);
      SetCoeff(residue, 3);
      SetCoeff(residue, 1);
      SetCoeff(residue, 0);
      return residue;
    }
#endif

    static bf8 random() {
      return bf8_rand();
    }

    static bf8 zero() {
      return bf8_zero();
    }

    static bf8 one() {
      return bf8_one();
    }
  };

  static inline std::ostream& operator<<(std::ostream& stream, bf8 v) {
    std::ostringstream formatted;
    formatted << "0x" << std::hex << std::setfill('0') << std::setw(2)
              << static_cast<unsigned int>(v.as_internal());
    stream << formatted.str();
    return stream;
  }
} // namespace

#endif
