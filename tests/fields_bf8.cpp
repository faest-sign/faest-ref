/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "fields_bf8.hpp"
#include "fields_test_helpers.hpp"

#include "catch2_helpers.hpp"

namespace fields_bf8 {

  TEST_CASE("fields_bf8/test_bf8_add_invariants", "[fields_bf8]") {
    add_invariants<bf8>();
  }

#if defined(HAVE_NTL)
  TEST_CASE("fields_bf8/test_bf8_add_random", "[fields_bf8]") {
    add_random<bf8>();
  }
#endif

  TEST_CASE("fields_bf8/test_bf8_mul_invariants", "[fields_bf8]") {
    mul_invariants<bf8>();
    div_invariants<bf8>();
  }

#if defined(HAVE_NTL)
  TEST_CASE("fields_bf8/test_bf8_mul_random", "[fields_bf8]") {
    mul_random<bf8>();
  }

  TEST_CASE("fields_bf8/test_bf8_div_random", "[fields_bf8]") {
    div_random<bf8>();
  }
#endif

} // namespace fields_bf8
