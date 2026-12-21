/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_TESTS_FIELD_TEST_BACKEND_HPP
#define FAEST_TESTS_FIELD_TEST_BACKEND_HPP

#include "macros.h"

#include "catch2_helpers.hpp"

#if defined(FAEST_FIELD_BACKEND)
#include "field_dispatch.h"

#define FAEST_FIELD_TEST_STRING_(name) #name
#define FAEST_FIELD_TEST_STRING(name) FAEST_FIELD_TEST_STRING_(name)

namespace {
  struct field_test_backend_fixture {
    field_test_backend_fixture() {
      const char* name = FAEST_FIELD_TEST_STRING(FAEST_FIELD_BACKEND);
      if (!faest_is_field_backend_supported(name)) {
        SKIP("unsupported field backend: " << name);
      }
    }
  };
} // namespace

#define FAEST_FIELD_TEST_BEGIN namespace FAEST_FIELD_BACKEND {
#define FAEST_FIELD_TEST_END }
#define FAEST_FIELD_TEST_CASE(name, suite)                                                         \
  TEST_CASE_METHOD(field_test_backend_fixture,                                                     \
                   FAEST_FIELD_TEST_STRING(FAEST_FIELD_BACKEND) "/" name,                          \
                   "[" FAEST_FIELD_TEST_STRING(FAEST_FIELD_BACKEND) "/" suite "]")
#else
#define FAEST_FIELD_TEST_BEGIN
#define FAEST_FIELD_TEST_END
#define FAEST_FIELD_TEST_CASE(name, suite) TEST_CASE(name, "[" suite "]")
#endif

#if defined(FAEST_TEST_FIELD_BACKEND_AVX512)
#define TARGET ATTR_TARGET_AVX512VL ATTR_TARGET_VPCLMULQDQ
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
