/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "fields_bf8.hpp"
#include "fields_test_helpers.hpp"

#include <boost/test/unit_test.hpp>

BOOST_AUTO_TEST_SUITE(fields_bf8)

BOOST_AUTO_TEST_CASE(test_bf8_add_invariants) {
  add_invariants<bf8>();
}

#if defined(HAVE_NTL)
BOOST_AUTO_TEST_CASE(test_bf8_add_random) {
  add_random<bf8>();
}
#endif

BOOST_AUTO_TEST_CASE(test_bf8_mul_invariants) {
  mul_invariants<bf8>();
  div_invariants<bf8>();
}

#if defined(HAVE_NTL)
BOOST_AUTO_TEST_CASE(test_bf8_mul_random) {
  mul_random<bf8>();
}

BOOST_AUTO_TEST_CASE(test_bf8_div_random) {
  div_random<bf8>();
}
#endif

BOOST_AUTO_TEST_SUITE_END()
