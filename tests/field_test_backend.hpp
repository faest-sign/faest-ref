/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_TESTS_FIELD_TEST_BACKEND_HPP
#define FAEST_TESTS_FIELD_TEST_BACKEND_HPP

#include "macros.h"

#if defined(FAEST_FIELD_BACKEND)
#include "field_dispatch.h"
#include <boost/test/unit_test.hpp>

#define FAEST_FIELD_TEST_STRING_(name) #name
#define FAEST_FIELD_TEST_STRING(name) FAEST_FIELD_TEST_STRING_(name)

static boost::test_tools::assertion_result
field_test_backend_supported(boost::unit_test::test_unit_id) {
  const char* name = FAEST_FIELD_TEST_STRING(FAEST_FIELD_BACKEND);
  boost::test_tools::assertion_result result(faest_is_field_backend_supported(name));
  if (!result) {
    result.message() << "unsupported field backend: " << name;
  }
  return result;
}

#define FAEST_FIELD_TEST_BEGIN                                                                     \
  BOOST_AUTO_TEST_SUITE(FAEST_FIELD_BACKEND,                                                       \
                        *boost::unit_test::precondition(::field_test_backend_supported))

#define FAEST_FIELD_TEST_END BOOST_AUTO_TEST_SUITE_END()
#else
#define FAEST_FIELD_TEST_BEGIN
#define FAEST_FIELD_TEST_END
#endif

#if defined(FAEST_TEST_FIELD_BACKEND_AVX512)
#define TARGET ATTR_TARGET_AVX512F ATTR_TARGET_VPCLMULQDQ
#elif defined(FAEST_TEST_FIELD_BACKEND_AVX2)
#define TARGET ATTR_TARGET_AVX2 ATTR_TARGET_PCLMUL
#elif defined(FAEST_TEST_FIELD_BACKEND_SSE2)
#define TARGET ATTR_TARGET_SSE2
#elif defined(FAEST_TEST_FIELD_BACKEND_NEON)
#define TARGET ATTR_TARGET_NEON
#else
#define TARGET
#endif

#endif
