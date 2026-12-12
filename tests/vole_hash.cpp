/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "field_test_backend.hpp"

#include "vole_hash.h"
#include "fields.h"
#include "instances.h"
#include "randomness.h"
#include "vole_hash_tvs.hpp"

#include <boost/test/unit_test.hpp>
#include <array>
#include <vector>

FAEST_FIELD_TEST_BEGIN

namespace {
  template <size_t N, size_t S, size_t X>
  void check_vole_hash_verifier(const std::array<uint8_t, S>& sd, const std::array<uint8_t, X>& x,
                                unsigned int ell, const std::array<uint8_t, N>& hash,
                                uint64_t modulus) {
    constexpr size_t lambda_bytes = N / 4;
    std::array<uint8_t, lambda_bytes> delta{};
    delta[0] = 2;

    // Multiplication by X
    std::array<uint8_t, N> u_tilde{};
    u_tilde[lambda_bytes]         = 0x01;
    u_tilde[3 * lambda_bytes - 1] = 0x80;
    u_tilde[4 * lambda_bytes - 1] = 0x40;

    auto expected = hash;
    expected[lambda_bytes] ^= 0x02;
    for (size_t byte = 0; byte != sizeof(modulus); ++byte) {
      expected[2 * lambda_bytes + byte] ^= static_cast<uint8_t>(modulus >> (8 * byte));
    }
    expected.back() ^= 0x80;

    std::array<uint8_t, N> result{};
    vole_hash_verifier(result.data(), sd.data(), x.data(), delta.data(), u_tilde.data(), ell,
                       8 * lambda_bytes);
    BOOST_TEST(result == expected);
  }

  constexpr unsigned int ell  = 32;
  constexpr unsigned int d_zk = D_ZK;
} // namespace

BOOST_AUTO_TEST_SUITE(vole_hashing)

BOOST_AUTO_TEST_CASE(test_vole_hash_128) {
  constexpr unsigned int lambda       = 128;
  constexpr unsigned int lambda_bytes = lambda / 8;
  std::array<uint8_t, (8 * lambda + 64) / 8> sd{};
  rand_bytes(sd.data(), sd.size());

  std::vector<uint8_t> x;
  x.resize((ell + (d_zk - 1) + 4) * lambda_bytes);
  rand_bytes(x.data(), x.size());

  std::array<uint8_t, 4 * lambda_bytes> digest{};
  vole_hash(digest.data(), sd.data(), x.data(), ell, lambda);
  BOOST_TEST(digest != decltype(digest){});
}

BOOST_AUTO_TEST_CASE(test_vole_hash_128_7_tv) {
  namespace tv = vole_hash_tvs::vole_hash_128_7_tv;

  std::array<uint8_t, 4 * BF128_NUM_BYTES> digest;
  vole_hash(digest.data(), tv::sd.data(), tv::x.data(), tv::ell, 128);
  BOOST_TEST(digest == tv::digest);
  check_vole_hash_verifier(tv::sd, tv::x, tv::ell, tv::digest, BF128_MODULUS);
}

BOOST_AUTO_TEST_CASE(test_vole_hash_192) {
  constexpr unsigned int lambda       = 192;
  constexpr unsigned int lambda_bytes = lambda / 8;
  std::array<uint8_t, (8 * lambda + 64) / 8> sd{};
  rand_bytes(sd.data(), sd.size());

  std::vector<uint8_t> x;
  x.resize((ell + (d_zk - 1) + 4) * lambda_bytes);
  rand_bytes(x.data(), x.size());

  std::array<uint8_t, 4 * lambda_bytes> digest{};
  vole_hash(digest.data(), sd.data(), x.data(), ell, lambda);
  BOOST_TEST(digest != decltype(digest){});
}

BOOST_AUTO_TEST_CASE(test_vole_hash_192_7_tv) {
  namespace tv = vole_hash_tvs::vole_hash_192_7_tv;

  std::array<uint8_t, 4 * BF192_NUM_BYTES> digest;
  vole_hash(digest.data(), tv::sd.data(), tv::x.data(), tv::ell, 192);
  BOOST_TEST(digest == tv::digest);
  check_vole_hash_verifier(tv::sd, tv::x, tv::ell, tv::digest, BF192_MODULUS);
}

BOOST_AUTO_TEST_CASE(test_vole_hash_256) {
  constexpr unsigned int lambda       = 256;
  constexpr unsigned int lambda_bytes = lambda / 8;
  std::array<uint8_t, (8 * lambda + 64) / 8> sd{};
  rand_bytes(sd.data(), sd.size());

  std::vector<uint8_t> x;
  x.resize((ell + (d_zk - 1) + 4) * lambda_bytes);
  rand_bytes(x.data(), x.size());

  std::array<uint8_t, 4 * lambda_bytes> digest{};
  vole_hash(digest.data(), sd.data(), x.data(), ell, lambda);
  BOOST_TEST(digest != decltype(digest){});
}

BOOST_AUTO_TEST_CASE(test_vole_hash_256_7_tv) {
  namespace tv = vole_hash_tvs::vole_hash_256_7_tv;

  std::array<uint8_t, 4 * BF256_NUM_BYTES> digest;
  vole_hash(digest.data(), tv::sd.data(), tv::x.data(), tv::ell, 256);
  BOOST_TEST(digest == tv::digest);
  check_vole_hash_verifier(tv::sd, tv::x, tv::ell, tv::digest, BF256_MODULUS);
}

BOOST_AUTO_TEST_SUITE_END()

FAEST_FIELD_TEST_END
