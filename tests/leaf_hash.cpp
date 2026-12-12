/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "field_test_backend.hpp"

#include "leaf_hash.h"
#include "leaf_hash_tvs.hpp"

#include "catch2_helpers.hpp"
#include <array>

FAEST_FIELD_TEST_BEGIN

namespace leaf_hashing {

  FAEST_FIELD_TEST_CASE("leaf_hashing/test_leaf_hash_128_tv", "leaf_hashing") {
    std::array<uint8_t, leaf_hash_tvs::leaf_hash_128::expected_h.size()> digest{};
    leaf_hash_128(digest.data(), leaf_hash_tvs::leaf_hash_128::uhash.data(),
                  leaf_hash_tvs::leaf_hash_128::x.data());
    CHECK(digest == leaf_hash_tvs::leaf_hash_128::expected_h);
  }

  FAEST_FIELD_TEST_CASE("leaf_hashing/test_leaf_hash_192_tv", "leaf_hashing") {
    std::array<uint8_t, leaf_hash_tvs::leaf_hash_192::expected_h.size()> digest{};
    leaf_hash_192(digest.data(), leaf_hash_tvs::leaf_hash_192::uhash.data(),
                  leaf_hash_tvs::leaf_hash_192::x.data());
    CHECK(digest == leaf_hash_tvs::leaf_hash_192::expected_h);
  }

  FAEST_FIELD_TEST_CASE("leaf_hashing/test_leaf_hash_256_tv", "leaf_hashing") {
    std::array<uint8_t, leaf_hash_tvs::leaf_hash_256::expected_h.size()> digest{};
    leaf_hash_256(digest.data(), leaf_hash_tvs::leaf_hash_256::uhash.data(),
                  leaf_hash_tvs::leaf_hash_256::x.data());
    CHECK(digest == leaf_hash_tvs::leaf_hash_256::expected_h);
  }

} // namespace leaf_hashing

FAEST_FIELD_TEST_END
