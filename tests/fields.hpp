/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_TESTS_FIELDS_HPP
#define FAEST_TESTS_FIELDS_HPP

#include "../fields.h"
#include "fields_bf64.hpp"
#include "../randomness.h"

#include <boost/format.hpp>
#include <algorithm>
#include <iterator>
#include <array>

#if defined(HAVE_NTL)
#include <NTL/GF2X.h>
using namespace NTL;
#endif

namespace {
  void bf128_rand(bf128_t* dst) {
    uint8_t buf[BF128_NUM_BYTES];
    rand_bytes(buf, sizeof(buf));
    bf128_load(dst, buf);
  }

  void bf192_rand(bf192_t* dst) {
    uint8_t buf[BF192_NUM_BYTES];
    rand_bytes(buf, sizeof(buf));
    bf192_load(dst, buf);
  }

  void bf256_rand(bf256_t* dst) {
    uint8_t buf[BF256_NUM_BYTES];
    rand_bytes(buf, sizeof(buf));
    bf256_load(dst, buf);
  }

  class bf128 {
    bf128_t value;

  public:
    typedef std::array<uint8_t, BF128_NUM_BYTES> bytes;

    bf128() : value{0} {}
    bf128(bf128_t v) : value{v} {}
    bf128(const bytes& b) {
      bf128_load(&value, b.data());
    }
    bf128(const bf128&) = default;

    bf128& operator=(const bf128&) = default;

    bf128& operator+=(bf128 other) {
      bf128_add_inplace(&value, &other.value);
      return *this;
    }

    bf128& operator-=(bf128 other) {
      return *this += other;
    }

    bf128& operator*=(bf128 other) {
      bf128_mul_inplace(&value, &other.value);
      return *this;
    }

    bf128 operator+(bf128 other) const {
      bf128_t v;
      bf128_add(&v, &value, &other.value);
      return {v};
    }

    bf128 operator-(bf128 other) const {
      return *this + other;
    }

    bf128 operator*(bf128 other) const {
      bf128_t v;
      bf128_mul(&v, &value, &other.value);
      return {v};
    }

    bf128 operator*(bf64 other) const {
      auto ret = value;
      bf128_mul_64_inplace(&ret, other.as_internal());
      return {ret};
    }

    bf128 operator*(uint8_t bit) const {
      bf128_t v;
      bf128_mul_bit(&v, &value, bit);
      return {v};
    }

    bool operator==(bf128 other) const {
      return as_uint8() == other.as_uint8();
    }

#if defined(HAVE_NTL)
    GF2X as_ntl() const {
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

    bf128_t as_internal() const {
      return value;
    }

    bytes as_uint8() const {
      bytes ret;
      bf128_store(ret.data(), &value);
      return ret;
    }

#if defined(HAVE_NTL)
    static GF2X ntl_residue() {
      GF2X residue;
      SetCoeff(residue, 128);
      SetCoeff(residue, 7);
      SetCoeff(residue, 2);
      SetCoeff(residue, 1);
      SetCoeff(residue, 0);
      return residue;
    }
#endif

    static bf128 random() {
      bf128 r;
      bf128_rand(&r.value);
      return r;
    }

    static bf128 zero() {
      return bf128_zero();
    }

    static bf128 one() {
      return bf128_one();
    }

    static bf128 byte_combine(const bf128_t* x) {
      bf128 r;
      bf128_byte_combine(&r.value, x);
      return r;
    }

    static bf128 byte_combine_bits(uint8_t x) {
      bf128 r;
      bf128_byte_combine_bits(&r.value, x);
      return r;
    }

    static bf128 sum_poly(const bf128_t* xs) {
      bf128 r;
      bf128_sum_poly(&r.value, xs);
      return r;
    }

    static bf128 sum_poly_bits(const uint8_t* xs) {
      bf128 r;
      bf128_sum_poly_bits(&r.value, xs);
      return r;
    }

    bf128 square() const {
      bf128 r;
      bf128_square(&r.value, &value);
      return r;
    }
  };

  static inline std::ostream& operator<<(std::ostream& stream, bf128 v) {
    const auto data = v.as_uint8();
    for (auto byte = data.rbegin(); byte != data.rend(); ++byte) {
      stream << boost::format("%02x") % static_cast<unsigned int>(*byte);
    }
    return stream;
  }

  class bf192 {
    bf192_t value;

  public:
    typedef std::array<uint8_t, BF192_NUM_BYTES> bytes;

    bf192() : value{0} {}
    bf192(bf192_t v) : value{v} {}
    bf192(const bytes& b) {
      bf192_load(&value, b.data());
    }
    bf192(const bf192&) = default;

    bf192& operator=(const bf192&) = default;

    bf192& operator+=(bf192 other) {
      bf192_add_inplace(&value, &other.value);
      return *this;
    }

    bf192& operator-=(bf192 other) {
      return *this += other;
    }

    bf192& operator*=(bf192 other) {
      bf192_mul_inplace(&value, &other.value);
      return *this;
    }

    bf192 operator+(bf192 other) const {
      bf192_t v;
      bf192_add(&v, &value, &other.value);
      return {v};
    }

    bf192 operator-(bf192 other) const {
      return *this + other;
    }

    bf192 operator*(bf192 other) const {
      bf192_t v;
      bf192_mul(&v, &value, &other.value);
      return {v};
    }

    bf192 operator*(bf64 other) const {
      auto ret = value;
      bf192_mul_64_inplace(&ret, other.as_internal());
      return {ret};
    }

    bf192 operator*(uint8_t bit) const {
      bf192_t v;
      bf192_mul_bit(&v, &value, bit);
      return {v};
    }

    bool operator==(bf192 other) const {
      return as_uint8() == other.as_uint8();
    }

#if defined(HAVE_NTL)
    GF2X as_ntl() const {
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

    bf192_t as_internal() const {
      return value;
    }

    bytes as_uint8() const {
      bytes ret;
      bf192_store(ret.data(), &value);
      return ret;
    }

#if defined(HAVE_NTL)
    static GF2X ntl_residue() {
      GF2X residue;
      SetCoeff(residue, 192);
      SetCoeff(residue, 7);
      SetCoeff(residue, 2);
      SetCoeff(residue, 1);
      SetCoeff(residue, 0);
      return residue;
    }
#endif

    static bf192 random() {
      bf192 r;
      bf192_rand(&r.value);
      return r;
    }

    static bf192 zero() {
      return bf192_zero();
    }

    static bf192 one() {
      return bf192_one();
    }

    static bf192 byte_combine(const bf192_t* x) {
      bf192 r;
      bf192_byte_combine(&r.value, x);
      return r;
    }

    static bf192 byte_combine_bits(uint8_t x) {
      bf192 r;
      bf192_byte_combine_bits(&r.value, x);
      return r;
    }

    static bf192 sum_poly(const bf192_t* xs) {
      bf192 r;
      bf192_sum_poly(&r.value, xs);
      return r;
    }

    static bf192 sum_poly_bits(const uint8_t* xs) {
      bf192 r;
      bf192_sum_poly_bits(&r.value, xs);
      return r;
    }

    bf192 square() const {
      bf192 r;
      bf192_square(&r.value, &value);
      return r;
    }
  };

  static inline std::ostream& operator<<(std::ostream& stream, bf192 v) {
    const auto data = v.as_uint8();
    for (auto byte = data.rbegin(); byte != data.rend(); ++byte) {
      stream << boost::format("%02x") % static_cast<unsigned int>(*byte);
    }
    return stream;
  }

  class bf256 {
    bf256_t value;

  public:
    typedef std::array<uint8_t, BF256_NUM_BYTES> bytes;

    bf256() : value{0} {}
    bf256(bf256_t v) : value{v} {}
    bf256(const bytes& b) {
      bf256_load(&value, b.data());
    }
    bf256(const bf256&) = default;

    bf256& operator=(const bf256&) = default;

    bf256& operator+=(bf256 other) {
      bf256_add_inplace(&value, &other.value);
      return *this;
    }

    bf256& operator-=(bf256 other) {
      return *this += other;
    }

    bf256& operator*=(bf256 other) {
      bf256_mul_inplace(&value, &other.value);
      return *this;
    }

    bf256 operator+(bf256 other) const {
      bf256_t v;
      bf256_add(&v, &value, &other.value);
      return {v};
    }

    bf256 operator-(bf256 other) const {
      return *this + other;
    }

    bf256 operator*(bf256 other) const {
      bf256_t v;
      bf256_mul(&v, &value, &other.value);
      return {v};
    }

    bf256 operator*(bf64 other) const {
      auto ret = value;
      bf256_mul_64_inplace(&ret, other.as_internal());
      return {ret};
    }

    bf256 operator*(uint8_t bit) const {
      bf256_t v;
      bf256_mul_bit(&v, &value, bit);
      return {v};
    }

    bool operator==(bf256 other) const {
      return as_uint8() == other.as_uint8();
    }

#if defined(HAVE_NTL)
    GF2X as_ntl() const {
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

    bf256_t as_internal() const {
      return value;
    }

    bytes as_uint8() const {
      bytes ret;
      bf256_store(ret.data(), &value);
      return ret;
    }

#if defined(HAVE_NTL)
    static GF2X ntl_residue() {
      GF2X residue;
      SetCoeff(residue, 256);
      SetCoeff(residue, 10);
      SetCoeff(residue, 5);
      SetCoeff(residue, 2);
      SetCoeff(residue, 0);
      return residue;
    }
#endif

    static bf256 random() {
      bf256 r;
      bf256_rand(&r.value);
      return r;
    }

    static bf256 zero() {
      return bf256_zero();
    }

    static bf256 one() {
      return bf256_one();
    }

    static bf256 byte_combine(const bf256_t* x) {
      bf256 r;
      bf256_byte_combine(&r.value, x);
      return r;
    }

    static bf256 byte_combine_bits(uint8_t x) {
      bf256 r;
      bf256_byte_combine_bits(&r.value, x);
      return r;
    }

    static bf256 sum_poly(const bf256_t* xs) {
      bf256 r;
      bf256_sum_poly(&r.value, xs);
      return r;
    }

    static bf256 sum_poly_bits(const uint8_t* xs) {
      bf256 r;
      bf256_sum_poly_bits(&r.value, xs);
      return r;
    }

    bf256 square() const {
      bf256 r;
      bf256_square(&r.value, &value);
      return r;
    }
  };

  static inline std::ostream& operator<<(std::ostream& stream, bf256 v) {
    const auto data = v.as_uint8();
    for (auto byte = data.rbegin(); byte != data.rend(); ++byte) {
      stream << boost::format("%02x") % static_cast<unsigned int>(*byte);
    }
    return stream;
  }
} // namespace

#endif
