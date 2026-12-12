/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "field_test_backend.hpp"

#include "universal_hashing.h"
#include "universal_hashing.hpp"
#include "fields.hpp"
#include "randomness.h"

#include "catch2_helpers.hpp"
#include <algorithm>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_range.hpp>
#include <array>
#include <iterator>

FAEST_FIELD_TEST_BEGIN

namespace {
  void zk_hash_128(uint8_t* h, const uint8_t* sd, const bf128_t* x, unsigned int ell) {
    zk_hash_128_ctx ctx;
    zk_hash_128_init(&ctx, sd);
    for (unsigned int i = 0; i != ell; ++i) {
      zk_hash_128_update(&ctx, &x[i]);
    }
    zk_hash_128_finalize(h, &ctx, &x[ell]);
  }

  void zk_hash_192(uint8_t* h, const uint8_t* sd, const bf192_t* x, unsigned int ell) {
    zk_hash_192_ctx ctx;
    zk_hash_192_init(&ctx, sd);
    for (unsigned int i = 0; i != ell; ++i) {
      zk_hash_192_update(&ctx, &x[i]);
    }
    zk_hash_192_finalize(h, &ctx, &x[ell]);
  }

  void zk_hash_256(uint8_t* h, const uint8_t* sd, const bf256_t* x, unsigned int ell) {
    zk_hash_256_ctx ctx;
    zk_hash_256_init(&ctx, sd);
    for (unsigned int i = 0; i != ell; ++i) {
      zk_hash_256_update(&ctx, &x[i]);
    }
    zk_hash_256_finalize(h, &ctx, &x[ell]);
  }

} // namespace

namespace universal_hashing {

  namespace tv = universal_hashing_tvs;

  FAEST_FIELD_TEST_CASE("universal_hashing/test_zk_hash_128_7", "universal_hashing") {
    std::array<uint8_t, 3 * BF128_NUM_BYTES + 8> seed;
    rand_bytes(seed.data(), seed.size());

    zk_hash_128_ctx single[7];
    zk_hash_128_7_ctx combined;
    zk_hash_128_7_init(&combined, seed.data());
    for (auto& ctx : single) {
      zk_hash_128_init(&ctx, seed.data());
    }

    bf128_t values[7];
    for (unsigned int round = 0; round != 4; ++round) {
      for (auto& value : values) {
        value = bf128::random().as_internal();
      }
      zk_hash_128_7_update(&combined, values);
      for (unsigned int i = 0; i != 7; ++i) {
        zk_hash_128_update(&single[i], &values[i]);
      }

      // Raising adds zero to the first five streams and values to the last two.
      zk_hash_128_7_raise_and_update(&combined, &values[5], &values[6]);
      for (unsigned int i = 0; i != 5; ++i) {
        values[i] = bf128::zero().as_internal();
      }
      for (unsigned int i = 0; i != 7; ++i) {
        zk_hash_128_update(&single[i], &values[i]);
      }
    }
    bf128_t masks[7];
    for (auto& mask : masks) {
      mask = bf128::random().as_internal();
    }

    std::array<uint8_t, BF128_NUM_BYTES> a0;
    std::array<uint8_t, 6 * BF128_NUM_BYTES> a1;
    zk_hash_128_7_finalize(a0.data(), a1.data(), &combined, masks);
    for (unsigned int stream = 0; stream != 7; ++stream) {
      std::array<uint8_t, BF128_NUM_BYTES> expected{};
      zk_hash_128_finalize(expected.data(), &single[stream], &masks[stream]);
      const uint8_t* actual = stream == 0 ? a0.data() : a1.data() + (stream - 1) * BF128_NUM_BYTES;
      {
        INFO("stream " << stream);
        for (size_t byte = 0; byte != expected.size(); ++byte) {
          {
            INFO("byte " << byte);
            CHECK(actual[byte] == expected[byte]);
          }
        }
      }
    }
  }

  FAEST_FIELD_TEST_CASE("universal_hashing/test_zk_hash_192_7", "universal_hashing") {
    std::array<uint8_t, 3 * BF192_NUM_BYTES + 8> seed;
    rand_bytes(seed.data(), seed.size());

    zk_hash_192_ctx single[7];
    zk_hash_192_7_ctx combined;
    zk_hash_192_7_init(&combined, seed.data());
    for (auto& ctx : single) {
      zk_hash_192_init(&ctx, seed.data());
    }

    bf192_t values[7];
    for (unsigned int round = 0; round != 4; ++round) {
      for (auto& value : values) {
        value = bf192::random().as_internal();
      }
      zk_hash_192_7_update(&combined, values);
      for (unsigned int i = 0; i != 7; ++i) {
        zk_hash_192_update(&single[i], &values[i]);
      }

      // Raising adds zero to the first five streams and values to the last two.
      zk_hash_192_7_raise_and_update(&combined, &values[5], &values[6]);
      for (unsigned int i = 0; i != 5; ++i) {
        values[i] = bf192::zero().as_internal();
      }
      for (unsigned int i = 0; i != 7; ++i) {
        zk_hash_192_update(&single[i], &values[i]);
      }
    }
    bf192_t masks[7];
    for (auto& mask : masks) {
      mask = bf192::random().as_internal();
    }

    std::array<uint8_t, BF192_NUM_BYTES> a0;
    std::array<uint8_t, 6 * BF192_NUM_BYTES> a1;
    zk_hash_192_7_finalize(a0.data(), a1.data(), &combined, masks);
    for (unsigned int stream = 0; stream != 7; ++stream) {
      std::array<uint8_t, BF192_NUM_BYTES> expected{};
      zk_hash_192_finalize(expected.data(), &single[stream], &masks[stream]);
      const uint8_t* actual = stream == 0 ? a0.data() : a1.data() + (stream - 1) * BF192_NUM_BYTES;
      {
        INFO("stream " << stream);
        for (size_t byte = 0; byte != expected.size(); ++byte) {
          {
            INFO("byte " << byte);
            CHECK(actual[byte] == expected[byte]);
          }
        }
      }
    }
  }

  FAEST_FIELD_TEST_CASE("universal_hashing/test_zk_hash_256_7", "universal_hashing") {
    std::array<uint8_t, 3 * BF256_NUM_BYTES + 8> seed;
    rand_bytes(seed.data(), seed.size());

    zk_hash_256_ctx single[7];
    zk_hash_256_7_ctx combined;
    zk_hash_256_7_init(&combined, seed.data());
    for (auto& ctx : single) {
      zk_hash_256_init(&ctx, seed.data());
    }

    bf256_t values[7];
    for (unsigned int round = 0; round != 4; ++round) {
      for (auto& value : values) {
        value = bf256::random().as_internal();
      }
      zk_hash_256_7_update(&combined, values);
      for (unsigned int i = 0; i != 7; ++i) {
        zk_hash_256_update(&single[i], &values[i]);
      }

      // Raising adds zero to the first five streams and values to the last two.
      zk_hash_256_7_raise_and_update(&combined, &values[5], &values[6]);
      for (unsigned int i = 0; i != 5; ++i) {
        values[i] = bf256::zero().as_internal();
      }
      for (unsigned int i = 0; i != 7; ++i) {
        zk_hash_256_update(&single[i], &values[i]);
      }
    }
    bf256_t masks[7];
    for (auto& mask : masks) {
      mask = bf256::random().as_internal();
    }

    std::array<uint8_t, BF256_NUM_BYTES> a0;
    std::array<uint8_t, 6 * BF256_NUM_BYTES> a1;
    zk_hash_256_7_finalize(a0.data(), a1.data(), &combined, masks);
    for (unsigned int stream = 0; stream != 7; ++stream) {
      std::array<uint8_t, BF256_NUM_BYTES> expected{};
      zk_hash_256_finalize(expected.data(), &single[stream], &masks[stream]);
      const uint8_t* actual = stream == 0 ? a0.data() : a1.data() + (stream - 1) * BF256_NUM_BYTES;
      {
        INFO("stream " << stream);
        for (size_t byte = 0; byte != expected.size(); ++byte) {
          {
            INFO("byte " << byte);
            CHECK(actual[byte] == expected[byte]);
          }
        }
      }
    }
  }

  FAEST_FIELD_TEST_CASE("universal_hashing/test_zk_hash_128", "universal_hashing") {
    std::array<uint8_t, (3 * 128 + 64) / 8> sd{};
    rand_bytes(sd.data(), sd.size());

    bf128_t x[tv::xs + 1];
    for (unsigned int i = 0; i != std::size(x); ++i) {
      x[i] = bf128::random().as_internal();
    }

    std::array<uint8_t, 128 / 8> digest{};
    zk_hash_128(digest.data(), sd.data(), x, tv::xs);
    CHECK(digest != decltype(digest){});
  }

  FAEST_FIELD_TEST_CASE("universal_hashing/test_zk_hash_192", "universal_hashing") {
    std::array<uint8_t, (3 * 192 + 64) / 8> sd{};
    rand_bytes(sd.data(), sd.size());

    bf192_t x[tv::xs + 1];
    for (unsigned int i = 0; i != std::size(x); ++i) {
      x[i] = bf192::random().as_internal();
    }

    std::array<uint8_t, 192 / 8> digest{};
    zk_hash_192(digest.data(), sd.data(), x, tv::xs);
    CHECK(digest != decltype(digest){});
  }

  FAEST_FIELD_TEST_CASE("universal_hashing/test_zk_hash_256", "universal_hashing") {
    std::array<uint8_t, (3 * 256 + 64) / 8> sd{};
    rand_bytes(sd.data(), sd.size());

    bf256_t x[tv::xs + 1];
    for (unsigned int i = 0; i != std::size(x); ++i) {
      x[i] = bf256::random().as_internal();
    }

    std::array<uint8_t, 256 / 8> digest{};
    zk_hash_256(digest.data(), sd.data(), x, tv::xs);
    CHECK(digest != decltype(digest){});
  }

  FAEST_FIELD_TEST_CASE("universal_hashing/test_zk_hash_128_tv", "universal_hashing") {
    const auto i = GENERATE(Catch::Generators::range(size_t{0}, tv::TEST_VECTORS));
    bf128_t x[tv::xs + 1];
    for (unsigned int j = 0; j != tv::xs + 1; ++j) {
      bf128::bytes tmp;
      std::copy(tv::zk_hash_128_xs.data() + i * (tv::xs * sizeof(bf128::bytes)) +
                    j * sizeof(bf128::bytes),
                tv::zk_hash_128_xs.data() + i * (tv::xs * sizeof(bf128::bytes)) +
                    (j + 1) * sizeof(bf128::bytes),
                tmp.begin());
      x[j] = bf128{tmp}.as_internal();
    }

    std::array<uint8_t, sizeof(bf128::bytes)> digest{}, expected_digest;
    std::copy(tv::zk_hash_128_digest.data() + i * sizeof(bf128::bytes),
              tv::zk_hash_128_digest.data() + (i + 1) * sizeof(bf128::bytes),
              expected_digest.begin());
    zk_hash_128(digest.data(),
                tv::zk_hash_128_sd.data() + i * (3 * sizeof(bf128::bytes) + sizeof(bf64::bytes)), x,
                tv::xs);
    CHECK(digest == expected_digest);
  }

  FAEST_FIELD_TEST_CASE("universal_hashing/test_zk_hash_192_tv", "universal_hashing") {
    const auto i = GENERATE(Catch::Generators::range(size_t{0}, tv::TEST_VECTORS));
    bf192_t x[tv::xs + 1];
    for (unsigned int j = 0; j != tv::xs + 1; ++j) {
      bf192::bytes tmp;
      std::copy(tv::zk_hash_192_xs.data() + i * (tv::xs * sizeof(bf192::bytes)) +
                    j * sizeof(bf192::bytes),
                tv::zk_hash_192_xs.data() + i * (tv::xs * sizeof(bf192::bytes)) +
                    (j + 1) * sizeof(bf192::bytes),
                tmp.begin());
      x[j] = bf192{tmp}.as_internal();
    }

    std::array<uint8_t, sizeof(bf192::bytes)> digest{}, expected_digest;
    std::copy(tv::zk_hash_192_digest.data() + i * sizeof(bf192::bytes),
              tv::zk_hash_192_digest.data() + (i + 1) * sizeof(bf192::bytes),
              expected_digest.begin());
    zk_hash_192(digest.data(),
                tv::zk_hash_192_sd.data() + i * (3 * sizeof(bf192::bytes) + sizeof(bf64::bytes)), x,
                tv::xs);
    CHECK(digest == expected_digest);
  }

  FAEST_FIELD_TEST_CASE("universal_hashing/test_zk_hash_256_tv", "universal_hashing") {
    const auto i = GENERATE(Catch::Generators::range(size_t{0}, tv::TEST_VECTORS));
    bf256_t x[tv::xs + 1];
    for (unsigned int j = 0; j != tv::xs + 1; ++j) {
      bf256::bytes tmp;
      std::copy(tv::zk_hash_256_xs.data() + i * (tv::xs * sizeof(bf256::bytes)) +
                    j * sizeof(bf256::bytes),
                tv::zk_hash_256_xs.data() + i * (tv::xs * sizeof(bf256::bytes)) +
                    (j + 1) * sizeof(bf256::bytes),
                tmp.begin());
      x[j] = bf256{tmp}.as_internal();
    }

    std::array<uint8_t, sizeof(bf256::bytes)> digest{}, expected_digest;
    std::copy(tv::zk_hash_256_digest.data() + i * sizeof(bf256::bytes),
              tv::zk_hash_256_digest.data() + (i + 1) * sizeof(bf256::bytes),
              expected_digest.begin());
    zk_hash_256(digest.data(),
                tv::zk_hash_256_sd.data() + i * (3 * sizeof(bf256::bytes) + sizeof(bf64::bytes)), x,
                tv::xs);
    CHECK(digest == expected_digest);
  }

} // namespace universal_hashing

FAEST_FIELD_TEST_END
