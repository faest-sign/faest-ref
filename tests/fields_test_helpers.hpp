/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_TESTS_FIELDS_TEST_HELPERS_HPP
#define FAEST_TESTS_FIELDS_TEST_HELPERS_HPP

#include "catch2_helpers.hpp"

#if defined(HAVE_NTL)
#include <NTL/GF2X.h>
using namespace NTL;
#endif

namespace {
  constexpr unsigned int reps = 8;

#if defined(HAVE_NTL)
  static inline GF2X DivMod(const GF2X& lhs, const GF2X& rhs, const GF2XModulus& modulus) {
    const auto denom = InvMod(rhs, modulus);
    return MulMod(lhs, denom, modulus);
  }
#endif

  template <class B>
  void check_add(const B& lhs, const B& rhs, const B& expected) {
    const auto result = lhs + rhs;
    CHECK(result == expected);
#if defined(HAVE_NTL)
    const auto ntl_result = lhs.as_ntl() + rhs.as_ntl();
    CHECK(ntl_result == result.as_ntl());
#endif
    B inplace(lhs);
    inplace += rhs;
    CHECK(inplace == expected);
  }

#if defined(HAVE_NTL)
  template <class B>
  void check_add(const B& lhs, const B& rhs) {
    const auto result     = lhs + rhs;
    const auto ntl_result = lhs.as_ntl() + rhs.as_ntl();
    CHECK(ntl_result == result.as_ntl());
  }
#endif

  template <class B>
  void check_mul(const B& lhs, const B& rhs, const B& expected) {
    const auto result = lhs * rhs;
    CHECK(result == expected);
#if defined(HAVE_NTL)
    const auto ntl_result = MulMod(lhs.as_ntl(), rhs.as_ntl(), B::ntl_residue());
    CHECK(ntl_result == result.as_ntl());
#endif
    B inplace(lhs);
    inplace *= rhs;
    CHECK(inplace == expected);

    CHECK(inplace * uint8_t{1} == inplace);
    CHECK(inplace * uint8_t{0} == B::zero());
  }

#if defined(HAVE_NTL)
  template <class B>
  void check_mul(const B& lhs, const B& rhs) {
    const auto result     = lhs * rhs;
    const auto ntl_result = MulMod(lhs.as_ntl(), rhs.as_ntl(), B::ntl_residue());
    CHECK(ntl_result == result.as_ntl());
  }
#endif

  template <class B>
  void check_div(const B& lhs, const B& rhs, const B& expected) {
    const auto result = lhs / rhs;
    CHECK(result == expected);
#if defined(HAVE_NTL)
    const auto ntl_result = DivMod(lhs.as_ntl(), rhs.as_ntl(), B::ntl_residue());
    CHECK(ntl_result == result.as_ntl());
#endif
  }

#if defined(HAVE_NTL)
  template <class B>
  void check_div(const B& lhs, const B& rhs) {
    const auto result     = lhs / rhs;
    const auto ntl_result = DivMod(lhs.as_ntl(), rhs.as_ntl(), B::ntl_residue());
    CHECK(ntl_result == result.as_ntl());
  }
#endif

  template <class B>
  void add_invariants() {
    for (unsigned int i = 0; i != reps; ++i) {
      auto rand = B::random();
      check_add<B>(rand, B::zero(), rand);
      check_add<B>(B::zero(), rand, rand);
      check_add<B>(rand, rand, B::zero());
    }
  }

#if defined(HAVE_NTL)
  template <class B>
  void add_random() {
    for (unsigned int i = 0; i != reps; ++i) {
      auto lhs = B::random();
      auto rhs = B::random();
      check_add(lhs, rhs);
    }
  }
#endif

  template <class B>
  void mul_invariants() {
    for (unsigned int i = 0; i != reps; ++i) {
      auto rand = B::random();
      check_mul<B>(rand, B::zero(), B::zero());
      check_mul<B>(B::zero(), rand, B::zero());
      check_mul<B>(rand, B::one(), rand);
      check_mul<B>(B::one(), rand, rand);
    }
  }

  template <class B>
  void div_invariants() {
    for (unsigned int i = 0; i != reps; ++i) {
      auto rand = B::random();
      check_div<B>(rand, B::one(), rand);
    }
  }

  template <class B>
  void square_invariants() {
    for (unsigned int i = 0; i != reps; ++i) {
      auto rand = B::random();
      CHECK(rand.square() == rand * rand);
      B inplace(rand);
      inplace *= inplace;
      CHECK(inplace == rand.square());
    }
  }

#if defined(HAVE_NTL)
  template <class B>
  void mul_random() {
    for (unsigned int i = 0; i != reps; ++i) {
      auto lhs = B::random();
      auto rhs = B::random();
      check_mul(lhs, rhs);
    }
  }
#endif

#if defined(HAVE_NTL)
  template <class B>
  void div_random() {
    for (unsigned int i = 0; i != reps; ++i) {
      auto lhs = B::random();
      auto rhs = B::random();
      if (rhs == B::zero()) {
        continue;
      }
      check_div(lhs, rhs);
    }
  }
#endif
} // namespace

#endif
