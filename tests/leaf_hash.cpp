/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "field_test_backend.hpp"

#include "leaf_hash.h"
#include "leaf_hash_tvs.hpp"

#include <boost/test/unit_test.hpp>
#include <array>

FAEST_FIELD_TEST_BEGIN

BOOST_AUTO_TEST_SUITE(leaf_hashing)

BOOST_AUTO_TEST_CASE(test_leaf_hash_128_tv) {
  std::array<uint8_t, leaf_hash_tvs::leaf_hash_128::expected_h.size()> digest{};
  leaf_hash_128(digest.data(), leaf_hash_tvs::leaf_hash_128::uhash.data(),
                leaf_hash_tvs::leaf_hash_128::x.data());
  BOOST_TEST(digest == leaf_hash_tvs::leaf_hash_128::expected_h);
}

BOOST_AUTO_TEST_CASE(test_leaf_hash_192_tv) {
  std::array<uint8_t, leaf_hash_tvs::leaf_hash_192::expected_h.size()> digest{};
  leaf_hash_192(digest.data(), leaf_hash_tvs::leaf_hash_192::uhash.data(),
                leaf_hash_tvs::leaf_hash_192::x.data());
  BOOST_TEST(digest == leaf_hash_tvs::leaf_hash_192::expected_h);
}

BOOST_AUTO_TEST_CASE(test_leaf_hash_256_tv) {
  std::array<uint8_t, leaf_hash_tvs::leaf_hash_256::expected_h.size()> digest{};
  leaf_hash_256(digest.data(), leaf_hash_tvs::leaf_hash_256::uhash.data(),
                leaf_hash_tvs::leaf_hash_256::x.data());
  BOOST_TEST(digest == leaf_hash_tvs::leaf_hash_256::expected_h);
}

BOOST_AUTO_TEST_SUITE_END()

FAEST_FIELD_TEST_END
