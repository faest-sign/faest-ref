/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_TESTS_FIELDS_HPP
#define FAEST_TESTS_FIELDS_HPP

#include "field_test_backend.hpp"
#include "../fields.h"
#include "fields_bf64.hpp"
#include "../randomness.h"

#include <iomanip>
#include <sstream>
#include <array>
#include <cstddef>
#include <cstdint>
#include <ostream>

#if defined(HAVE_NTL)
#include <NTL/GF2X.h>
using namespace NTL;
#endif

namespace {
  TARGET void bf128_rand(bf128_t* dst) {
    uint8_t buf[BF128_NUM_BYTES];
    rand_bytes(buf, sizeof(buf));
    bf128_load(dst, buf);
  }

  TARGET void bf192_rand(bf192_t* dst) {
    uint8_t buf[BF192_NUM_BYTES];
    rand_bytes(buf, sizeof(buf));
    bf192_load(dst, buf);
  }

  TARGET void bf256_rand(bf256_t* dst) {
    uint8_t buf[BF256_NUM_BYTES];
    rand_bytes(buf, sizeof(buf));
    bf256_load(dst, buf);
  }

  class bf128 {
    bf128_t value;

  public:
    typedef std::array<uint8_t, BF128_NUM_BYTES> bytes;

    TARGET bf128() {
      bf128_zero(&value);
    }
    TARGET bf128(const bf128_t& v) {
      bf128_copy(&value, &v);
    }
    TARGET bf128(const bytes& b) {
      bf128_load(&value, b.data());
    }
    TARGET bf128(const bf128& other) {
      bf128_copy(&value, &other.value);
    }

    TARGET bf128& operator=(const bf128& other) {
      bf128_copy(&value, &other.value);
      return *this;
    }

    TARGET bf128& operator+=(const bf128& other) {
      bf128_add_inplace(&value, &other.value);
      return *this;
    }

    TARGET bf128& operator-=(const bf128& other) {
      return *this += other;
    }

    TARGET bf128& operator*=(const bf128& other) {
      if (this == &other) {
        bf128_square(&value, &value);
      } else {
        bf128_mul_inplace(&value, &other.value);
      }
      return *this;
    }

    TARGET bf128 operator+(const bf128& other) const {
      bf128 ret;
      bf128_add(&ret.value, &value, &other.value);
      return ret;
    }

    TARGET bf128 operator-(const bf128& other) const {
      return *this + other;
    }

    TARGET bf128 operator*(const bf128& other) const {
      bf128 ret;
      bf128_mul(&ret.value, &value, &other.value);
      return ret;
    }

    TARGET bf128 operator*(bf64 other) const {
      bf128 ret(*this);
      bf128_mul_64_inplace(&ret.value, other.as_internal());
      return ret;
    }

    TARGET bf128 operator*(uint8_t bit) const {
      bf128 ret;
      bf128_mul_bit(&ret.value, &value, bit);
      return ret;
    }

    TARGET bool operator==(const bf128& other) const {
      return as_uint8() == other.as_uint8();
    }

#if defined(HAVE_NTL)
    TARGET GF2X as_ntl() const {
      const auto data = as_uint8();
      GF2X ret;
      for (size_t byte = 0; byte != data.size(); ++byte) {
        for (unsigned int bit = 0; bit != 8; ++bit) {
          SetCoeff(ret, 8 * byte + bit, (data[byte] >> bit) & 1u);
        }
      }
      return ret;
    }
#endif

    TARGET const bf128_t& as_internal() const {
      return value;
    }

    TARGET void copy_to(bf128_t* dst) const {
      bf128_copy(dst, &value);
    }

    TARGET bytes as_uint8() const {
      bytes ret;
      bf128_store(ret.data(), &value);
      return ret;
    }

#if defined(HAVE_NTL)
    TARGET static GF2X ntl_residue() {
      GF2X residue;
      SetCoeff(residue, 128);
      SetCoeff(residue, 7);
      SetCoeff(residue, 2);
      SetCoeff(residue, 1);
      SetCoeff(residue, 0);
      return residue;
    }
#endif

    TARGET static bf128 random() {
      bf128 r;
      bf128_rand(&r.value);
      return r;
    }

    TARGET static bf128 zero() {
      bf128 r;
      bf128_zero(&r.value);
      return r;
    }

    TARGET static bf128 from_bit(uint8_t bit) {
      bf128 r;
      bf128_from_bit(&r.value, bit);
      return r;
    }

    TARGET static bf128 one() {
      bf128 r;
      bf128_one(&r.value);
      return r;
    }

    TARGET static bf128 byte_combine(const bf128_t* x) {
      bf128 r;
      bf128_byte_combine(&r.value, x);
      return r;
    }

    TARGET static bf128 byte_combine_bits(uint8_t x) {
      bf128 r;
      bf128_byte_combine_bits(&r.value, x);
      return r;
    }

    TARGET static bf128 sum_poly(const bf128_t* xs) {
      bf128 r;
      bf128_sum_poly(&r.value, xs);
      return r;
    }

    TARGET static bf128 sum_poly_bits(const uint8_t* xs) {
      bf128 r;
      bf128_sum_poly_bits(&r.value, xs);
      return r;
    }

    TARGET bf128 square() const {
      bf128 r;
      bf128_square(&r.value, &value);
      return r;
    }
  };

  TARGET static inline std::ostream& operator<<(std::ostream& stream, const bf128& v) {
    const auto data = v.as_uint8();
    std::ostringstream formatted;
    formatted << std::hex << std::setfill('0');
    for (auto byte = data.rbegin(); byte != data.rend(); ++byte) {
      formatted << std::setw(2) << static_cast<unsigned int>(*byte);
    }
    stream << formatted.str();
    return stream;
  }

  class bf192 {
    bf192_t value;

  public:
    typedef std::array<uint8_t, BF192_NUM_BYTES> bytes;

    TARGET bf192() {
      bf192_zero(&value);
    }
    TARGET bf192(const bf192_t& v) {
      bf192_copy(&value, &v);
    }
    TARGET bf192(const bytes& b) {
      bf192_load(&value, b.data());
    }
    TARGET bf192(const bf192& other) {
      bf192_copy(&value, &other.value);
    }

    TARGET bf192& operator=(const bf192& other) {
      bf192_copy(&value, &other.value);
      return *this;
    }

    TARGET bf192& operator+=(const bf192& other) {
      bf192_add_inplace(&value, &other.value);
      return *this;
    }

    TARGET bf192& operator-=(const bf192& other) {
      return *this += other;
    }

    TARGET bf192& operator*=(const bf192& other) {
      if (this == &other) {
        bf192_square(&value, &value);
      } else {
        bf192_mul_inplace(&value, &other.value);
      }
      return *this;
    }

    TARGET bf192 operator+(const bf192& other) const {
      bf192 ret;
      bf192_add(&ret.value, &value, &other.value);
      return ret;
    }

    TARGET bf192 operator-(const bf192& other) const {
      return *this + other;
    }

    TARGET bf192 operator*(const bf192& other) const {
      bf192 ret;
      bf192_mul(&ret.value, &value, &other.value);
      return ret;
    }

    TARGET bf192 operator*(bf64 other) const {
      bf192 ret(*this);
      bf192_mul_64_inplace(&ret.value, other.as_internal());
      return ret;
    }

    TARGET bf192 operator*(uint8_t bit) const {
      bf192 ret;
      bf192_mul_bit(&ret.value, &value, bit);
      return ret;
    }

    TARGET bool operator==(const bf192& other) const {
      return as_uint8() == other.as_uint8();
    }

#if defined(HAVE_NTL)
    TARGET GF2X as_ntl() const {
      const auto data = as_uint8();
      GF2X ret;
      for (size_t byte = 0; byte != data.size(); ++byte) {
        for (unsigned int bit = 0; bit != 8; ++bit) {
          SetCoeff(ret, 8 * byte + bit, (data[byte] >> bit) & 1u);
        }
      }
      return ret;
    }
#endif

    TARGET const bf192_t& as_internal() const {
      return value;
    }

    TARGET void copy_to(bf192_t* dst) const {
      bf192_copy(dst, &value);
    }

    TARGET bytes as_uint8() const {
      bytes ret;
      bf192_store(ret.data(), &value);
      return ret;
    }

#if defined(HAVE_NTL)
    TARGET static GF2X ntl_residue() {
      GF2X residue;
      SetCoeff(residue, 192);
      SetCoeff(residue, 7);
      SetCoeff(residue, 2);
      SetCoeff(residue, 1);
      SetCoeff(residue, 0);
      return residue;
    }
#endif

    TARGET static bf192 random() {
      bf192 r;
      bf192_rand(&r.value);
      return r;
    }

    TARGET static bf192 zero() {
      bf192 r;
      bf192_zero(&r.value);
      return r;
    }

    TARGET static bf192 from_bit(uint8_t bit) {
      bf192 r;
      bf192_from_bit(&r.value, bit);
      return r;
    }

    TARGET static bf192 one() {
      bf192 r;
      bf192_one(&r.value);
      return r;
    }

    TARGET static bf192 byte_combine(const bf192_t* x) {
      bf192 r;
      bf192_byte_combine(&r.value, x);
      return r;
    }

    TARGET static bf192 byte_combine_bits(uint8_t x) {
      bf192 r;
      bf192_byte_combine_bits(&r.value, x);
      return r;
    }

    TARGET static bf192 sum_poly(const bf192_t* xs) {
      bf192 r;
      bf192_sum_poly(&r.value, xs);
      return r;
    }

    TARGET static bf192 sum_poly_bits(const uint8_t* xs) {
      bf192 r;
      bf192_sum_poly_bits(&r.value, xs);
      return r;
    }

    TARGET bf192 square() const {
      bf192 r;
      bf192_square(&r.value, &value);
      return r;
    }
  };

  TARGET static inline std::ostream& operator<<(std::ostream& stream, const bf192& v) {
    const auto data = v.as_uint8();
    std::ostringstream formatted;
    formatted << std::hex << std::setfill('0');
    for (auto byte = data.rbegin(); byte != data.rend(); ++byte) {
      formatted << std::setw(2) << static_cast<unsigned int>(*byte);
    }
    stream << formatted.str();
    return stream;
  }

  class bf256 {
    bf256_t value;

  public:
    typedef std::array<uint8_t, BF256_NUM_BYTES> bytes;

    TARGET bf256() {
      bf256_zero(&value);
    }
    TARGET bf256(const bf256_t& v) {
      bf256_copy(&value, &v);
    }
    TARGET bf256(const bytes& b) {
      bf256_load(&value, b.data());
    }
    TARGET bf256(const bf256& other) {
      bf256_copy(&value, &other.value);
    }

    TARGET bf256& operator=(const bf256& other) {
      bf256_copy(&value, &other.value);
      return *this;
    }

    TARGET bf256& operator+=(const bf256& other) {
      bf256_add_inplace(&value, &other.value);
      return *this;
    }

    TARGET bf256& operator-=(const bf256& other) {
      return *this += other;
    }

    TARGET bf256& operator*=(const bf256& other) {
      if (this == &other) {
        bf256_square(&value, &value);
      } else {
        bf256_mul_inplace(&value, &other.value);
      }
      return *this;
    }

    TARGET bf256 operator+(const bf256& other) const {
      bf256 ret;
      bf256_add(&ret.value, &value, &other.value);
      return ret;
    }

    TARGET bf256 operator-(const bf256& other) const {
      return *this + other;
    }

    TARGET bf256 operator*(const bf256& other) const {
      bf256 ret;
      bf256_mul(&ret.value, &value, &other.value);
      return ret;
    }

    TARGET bf256 operator*(bf64 other) const {
      bf256 ret(*this);
      bf256_mul_64_inplace(&ret.value, other.as_internal());
      return ret;
    }

    TARGET bf256 operator*(uint8_t bit) const {
      bf256 ret;
      bf256_mul_bit(&ret.value, &value, bit);
      return ret;
    }

    TARGET bool operator==(const bf256& other) const {
      return as_uint8() == other.as_uint8();
    }

#if defined(HAVE_NTL)
    TARGET GF2X as_ntl() const {
      const auto data = as_uint8();
      GF2X ret;
      for (size_t byte = 0; byte != data.size(); ++byte) {
        for (unsigned int bit = 0; bit != 8; ++bit) {
          SetCoeff(ret, 8 * byte + bit, (data[byte] >> bit) & 1u);
        }
      }
      return ret;
    }
#endif

    TARGET const bf256_t& as_internal() const {
      return value;
    }

    TARGET void copy_to(bf256_t* dst) const {
      bf256_copy(dst, &value);
    }

    TARGET bytes as_uint8() const {
      bytes ret;
      bf256_store(ret.data(), &value);
      return ret;
    }

#if defined(HAVE_NTL)
    TARGET static GF2X ntl_residue() {
      GF2X residue;
      SetCoeff(residue, 256);
      SetCoeff(residue, 10);
      SetCoeff(residue, 5);
      SetCoeff(residue, 2);
      SetCoeff(residue, 0);
      return residue;
    }
#endif

    TARGET static bf256 random() {
      bf256 r;
      bf256_rand(&r.value);
      return r;
    }

    TARGET static bf256 zero() {
      bf256 r;
      bf256_zero(&r.value);
      return r;
    }

    TARGET static bf256 from_bit(uint8_t bit) {
      bf256 r;
      bf256_from_bit(&r.value, bit);
      return r;
    }

    TARGET static bf256 one() {
      bf256 r;
      bf256_one(&r.value);
      return r;
    }

    TARGET static bf256 byte_combine(const bf256_t* x) {
      bf256 r;
      bf256_byte_combine(&r.value, x);
      return r;
    }

    TARGET static bf256 byte_combine_bits(uint8_t x) {
      bf256 r;
      bf256_byte_combine_bits(&r.value, x);
      return r;
    }

    TARGET static bf256 sum_poly(const bf256_t* xs) {
      bf256 r;
      bf256_sum_poly(&r.value, xs);
      return r;
    }

    TARGET static bf256 sum_poly_bits(const uint8_t* xs) {
      bf256 r;
      bf256_sum_poly_bits(&r.value, xs);
      return r;
    }

    TARGET bf256 square() const {
      bf256 r;
      bf256_square(&r.value, &value);
      return r;
    }
  };

  TARGET static inline std::ostream& operator<<(std::ostream& stream, const bf256& v) {
    const auto data = v.as_uint8();
    std::ostringstream formatted;
    formatted << std::hex << std::setfill('0');
    for (auto byte = data.rbegin(); byte != data.rend(); ++byte) {
      formatted << std::setw(2) << static_cast<unsigned int>(*byte);
    }
    stream << formatted.str();
    return stream;
  }
} // namespace

#endif
