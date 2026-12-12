/*
 *  SPDX-License-Identifier: MIT
 */

// Reference - https://nvlpubs.nist.gov/nistpubs/fips/nist.fips.197.pdf
// Tested against Appendix C.1

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "../aes.h"
#include "field_dispatch.h"
#include "parameters.h"

#include "catch2_helpers.hpp"
#include <algorithm>
#include <array>
#include <cstring>
#include <random>
#include <vector>

#include "faest_tvs.hpp"
#include "utils.hpp"

namespace {
  typedef std::array<uint8_t, 16> block_t;
  typedef std::array<uint8_t, 24> block192_t;
  typedef std::array<uint8_t, 32> block256_t;
} // namespace

namespace aes {

  TEST_CASE("aes/test_aes128", "[aes]") {
    constexpr uint8_t key_128[16] = {
        0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07,
        0x08, 0x09, 0x0a, 0x0b, 0x0c, 0x0d, 0x0e, 0x0f,
    };
    constexpr uint8_t plaintext_128[16] = {
        0x00, 0x11, 0x22, 0x33, 0x44, 0x55, 0x66, 0x77,
        0x88, 0x99, 0xaa, 0xbb, 0xcc, 0xdd, 0xee, 0xff,
    };
    constexpr block_t expected_128 = {
        0x69, 0xc4, 0xe0, 0xd8, 0x6a, 0x7b, 0x04, 0x30,
        0xd8, 0xcd, 0xb7, 0x80, 0x70, 0xb4, 0xc5, 0x5a,
    };

    aes_round_keys_t ctx;
    aes128_init_round_keys(&ctx, key_128);

    block_t output_128;
    aes128_encrypt_block(&ctx, plaintext_128, output_128.data());

    CHECK(output_128 == expected_128);
  }

  TEST_CASE("aes/test_aes192", "[aes]") {
    constexpr uint8_t key_192[24] = {
        0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x08, 0x09, 0x0a, 0x0b,
        0x0c, 0x0d, 0x0e, 0x0f, 0x10, 0x11, 0x12, 0x13, 0x14, 0x15, 0x16, 0x17,
    };
    constexpr uint8_t plaintext_192[16] = {
        0x00, 0x11, 0x22, 0x33, 0x44, 0x55, 0x66, 0x77,
        0x88, 0x99, 0xaa, 0xbb, 0xcc, 0xdd, 0xee, 0xff,
    };
    constexpr block_t expected_192 = {
        0xdd, 0xa9, 0x7c, 0xa4, 0x86, 0x4c, 0xdf, 0xe0,
        0x6e, 0xaf, 0x70, 0xa0, 0xec, 0x0d, 0x71, 0x91,
    };

    aes_round_keys_t ctx;
    aes192_init_round_keys(&ctx, key_192);

    block_t output_192;
    aes192_encrypt_block(&ctx, plaintext_192, output_192.data());

    CHECK(output_192 == expected_192);
  }

  TEST_CASE("aes/test_aes256", "[aes]") {
    constexpr uint8_t key_256[32] = {
        0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x08, 0x09, 0x0a,
        0x0b, 0x0c, 0x0d, 0x0e, 0x0f, 0x10, 0x11, 0x12, 0x13, 0x14, 0x15,
        0x16, 0x17, 0x18, 0x19, 0x1a, 0x1b, 0x1c, 0x1d, 0x1e, 0x1f,
    };
    constexpr uint8_t plaintext_256[16] = {
        0x00, 0x11, 0x22, 0x33, 0x44, 0x55, 0x66, 0x77,
        0x88, 0x99, 0xaa, 0xbb, 0xcc, 0xdd, 0xee, 0xff,
    };
    constexpr block_t expected_256 = {
        0x8e, 0xa2, 0xb7, 0xca, 0x51, 0x67, 0x45, 0xbf,
        0xea, 0xfc, 0x49, 0x90, 0x4b, 0x49, 0x60, 0x89,
    };

    aes_round_keys_t ctx;
    aes256_init_round_keys(&ctx, key_256);

    block_t output_256;
    aes256_encrypt_block(&ctx, plaintext_256, output_256.data());

    CHECK(output_256 == expected_256);
  }

  TEST_CASE("aes/test_rijndael192", "[aes]") {
    constexpr block192_t key_192       = {0x80, 0x00};
    constexpr block192_t expected_192  = {0x56, 0x4d, 0x36, 0xfd, 0xeb, 0x8b, 0xf7, 0xe2,
                                          0x75, 0xf0, 0x10, 0xb2, 0xf5, 0xee, 0x69, 0xcf,
                                          0xea, 0xe6, 0x7e, 0xa0, 0xe3, 0x7e, 0x32, 0x09};
    constexpr block192_t plaintext_192 = {0};

    aes_round_keys_t ctx;
    rijndael192_init_round_keys(&ctx, key_192.data());

    block192_t output_192;
    rijndael192_encrypt_block(&ctx, plaintext_192.data(), output_192.data());

    CHECK(output_192 == expected_192);
  }

  TEST_CASE("aes/test_rijndael256", "[aes]") {
    constexpr block256_t key_256      = {0x80, 0x00};
    constexpr block256_t expected_256 = {
        0xE6, 0x2A, 0xBC, 0xE0, 0x69, 0x83, 0x7B, 0x65, 0x30, 0x9B, 0xE4,
        0xED, 0xA2, 0xC0, 0xE1, 0x49, 0xFE, 0x56, 0xC0, 0x7B, 0x70, 0x82,
        0xD3, 0x28, 0x7F, 0x59, 0x2C, 0x4A, 0x49, 0x27, 0xA2, 0x77,
    };
    constexpr block256_t plaintext_256 = {0};

    aes_round_keys_t ctx;
    rijndael256_init_round_keys(&ctx, key_256.data());

    block256_t output_256;
    rijndael256_encrypt_block(&ctx, plaintext_256.data(), output_256.data());

    CHECK(output_256 == expected_256);
  }

  TEST_CASE("aes/test_extend_witness_new_aes128", "[aes]") {
    namespace tv = faest_tvs::faest_128s;
    auto params  = faest_get_paramset(FAEST_128S);

    std::vector<uint8_t> witness;
    witness.resize(params->ell / 8);

    aes_extend_witness_7(witness.data(), tv::sk.data() + params->owf_input_size, tv::sk.data(),
                         params);

    std::vector<uint8_t> expected_witness{tv::witness.begin(), tv::witness.end()};
    CHECK(expected_witness == witness);
  }

  TEST_CASE("aes/test_extend_witness_new_aes192", "[aes]") {
    namespace tv = faest_tvs::faest_192s;
    auto params  = faest_get_paramset(FAEST_192S);

    std::vector<uint8_t> witness;
    witness.resize(params->ell / 8);

    aes_extend_witness_7(witness.data(), tv::sk.data() + params->owf_input_size, tv::sk.data(),
                         params);

    std::vector<uint8_t> expected_witness{tv::witness.begin(), tv::witness.end()};
    CHECK(expected_witness == witness);
  }

  TEST_CASE("aes/test_extend_witness_new_aes256", "[aes]") {
    namespace tv = faest_tvs::faest_256s;
    auto params  = faest_get_paramset(FAEST_256S);

    std::vector<uint8_t> witness;
    witness.resize(params->ell / 8);

    aes_extend_witness_7(witness.data(), tv::sk.data() + params->owf_input_size, tv::sk.data(),
                         params);

    std::vector<uint8_t> expected_witness{tv::witness.begin(), tv::witness.end()};
    CHECK(expected_witness == witness);
  }

  TEST_CASE("aes/test_extend_witness_new_em128", "[aes]") {
    namespace tv = faest_tvs::faest_em_128s;
    auto params  = faest_get_paramset(FAEST_EM_128S);

    std::vector<uint8_t> witness;
    witness.resize(params->ell / 8);

    aes_extend_witness_7(witness.data(), tv::sk.data() + params->owf_input_size, tv::sk.data(),
                         params);

    std::vector<uint8_t> expected_witness{tv::witness.begin(), tv::witness.end()};
    CHECK(expected_witness == witness);
  }

  TEST_CASE("aes/test_extend_witness_new_em192", "[aes]") {
    namespace tv = faest_tvs::faest_em_192s;
    auto params  = faest_get_paramset(FAEST_EM_192S);

    std::vector<uint8_t> witness;
    witness.resize(params->ell / 8);

    aes_extend_witness_7(witness.data(), tv::sk.data() + params->owf_input_size, tv::sk.data(),
                         params);

    std::vector<uint8_t> expected_witness{tv::witness.begin(), tv::witness.end()};
    CHECK(expected_witness == witness);
  }

  TEST_CASE("aes/test_extend_witness_new_em256", "[aes]") {
    namespace tv = faest_tvs::faest_em_256s;
    auto params  = faest_get_paramset(FAEST_EM_256S);

    std::vector<uint8_t> witness;
    witness.resize(params->ell / 8);

    aes_extend_witness_7(witness.data(), tv::sk.data() + params->owf_input_size, tv::sk.data(),
                         params);

    std::vector<uint8_t> expected_witness{tv::witness.begin(), tv::witness.end()};
    CHECK(expected_witness == witness);
  }

#if defined(FAEST_RUNTIME_FIELDS)
  namespace {
    void check_constraints_match_u64(const faest_field_backend_t* backend) {
      std::mt19937_64 rd{0x5eed};

      const struct {
        faest_paramid_t id;
        const uint8_t* pk;
        const uint8_t* witness;
      } test_cases[] = {
          {FAEST_128S, faest_tvs::faest_128s::pk.data(), faest_tvs::faest_128s::witness.data()},
          {FAEST_192S, faest_tvs::faest_192s::pk.data(), faest_tvs::faest_192s::witness.data()},
          {FAEST_256S, faest_tvs::faest_256s::pk.data(), faest_tvs::faest_256s::witness.data()},
          {FAEST_EM_128S, faest_tvs::faest_em_128s::pk.data(),
           faest_tvs::faest_em_128s::witness.data()},
          {FAEST_EM_192S, faest_tvs::faest_em_192s::pk.data(),
           faest_tvs::faest_em_192s::witness.data()},
          {FAEST_EM_256S, faest_tvs::faest_em_256s::pk.data(),
           faest_tvs::faest_em_256s::witness.data()},
          {FAEST_192F, faest_tvs::faest_192f::pk.data(), faest_tvs::faest_192f::witness.data()},
      };

      for (const auto& tv : test_cases) {
        const auto id      = tv.id;
        const auto* params = faest_get_paramset(id);
        const size_t bytes = params->lambda / 8;

        std::vector<uint8_t> matrix_data(params->ell * bytes);
        std::vector<uint8_t> challenge(3 * bytes + 8);
        std::vector<uint8_t> delta(bytes);
        for (auto& buffer : {&matrix_data, &challenge, &delta}) {
          std::generate(buffer->begin(), buffer->end(),
                        [&rd] { return static_cast<uint8_t>(rd() >> 56); });
        }

        std::vector<uint8_t> witness((params->ell + 7) / 8);
        std::copy_n(tv.witness, witness.size(), witness.begin());
        std::vector<uint8_t> in(params->owf_input_size);
        std::copy_n(tv.pk, in.size(), in.begin());
        std::vector<uint8_t> out(params->owf_output_size);
        std::copy_n(tv.pk + in.size(), out.size(), out.begin());

        const byte_matrix_t matrix{matrix_data.data(), bytes};
        std::vector<uint8_t> u((D_ZK - 1) * bytes);
        std::vector<uint8_t> v(D_ZK * bytes);
        std::vector<uint8_t> a0(bytes);
        std::vector<uint8_t> coefficients((D_ZK - 1) * bytes);
        std::vector<uint8_t> expected_a0(bytes);
        std::vector<uint8_t> expected_coefficients((D_ZK - 1) * bytes);
        std::vector<uint8_t> actual(bytes);
        std::vector<uint8_t> expected(bytes);

        const auto prover = [params](const faest_field_backend_t* candidate) {
          return params->lambda == 128   ? candidate->aes_128_prover
                 : params->lambda == 192 ? candidate->aes_192_prover
                                         : candidate->aes_256_prover;
        };
        const auto verifier = [params](const faest_field_backend_t* candidate) {
          return params->lambda == 128   ? candidate->aes_128_verifier
                 : params->lambda == 192 ? candidate->aes_192_verifier
                                         : candidate->aes_256_verifier;
        };

        const auto u64_prover   = prover(&faest_backend_u64);
        const auto u64_verifier = verifier(&faest_backend_u64);
        u64_prover(expected_a0.data(), expected_coefficients.data(), witness.data(), &matrix,
                   u.data(), v.data(), in.data(), out.data(), challenge.data(), params);
        u64_verifier(expected.data(), witness.data(), &matrix, v.data(), in.data(), out.data(),
                     challenge.data(), delta.data(), expected_coefficients.data(), params);
        {
          INFO("reference u64, parameter set " << faest_get_param_name(id));
          CHECK(expected == expected_a0);
        }

        {
          INFO("backend " << backend->name << ", parameter set " << faest_get_param_name(id));
          prover(backend)(a0.data(), coefficients.data(), witness.data(), &matrix, u.data(),
                          v.data(), in.data(), out.data(), challenge.data(), params);
          CHECK(a0 == expected_a0);
          for (unsigned int degree = 1; degree < D_ZK; ++degree) {
            const auto offset               = (degree - 1) * bytes;
            const auto coefficient          = coefficients.begin() + offset;
            const auto expected_coefficient = expected_coefficients.begin() + offset;
            INFO("coefficient a" << degree);
            CHECK(std::vector<uint8_t>(coefficient, coefficient + bytes) ==
                  std::vector<uint8_t>(expected_coefficient, expected_coefficient + bytes));
          }

          verifier(backend)(actual.data(), witness.data(), &matrix, v.data(), in.data(), out.data(),
                            challenge.data(), delta.data(), expected_coefficients.data(), params);
          CHECK(actual == expected);
        }
      }
    }

  } // namespace

#define FAEST_AES_BACKEND_TEST(name)                                                               \
  TEST_CASE("aes/constraints_match_u64/" #name, "[aes]") {                                         \
    if (!faest_is_field_backend_supported(#name)) {                                                \
      SKIP("unsupported field backend: " << #name);                                                \
    }                                                                                              \
    check_constraints_match_u64(&faest_backend_##name);                                            \
  }

  FAEST_AES_BACKEND_TEST(u64)
#if defined(FAEST_HAVE_BACKEND_VECTOR)
  FAEST_AES_BACKEND_TEST(vector)
#endif
#if defined(FAEST_HAVE_BACKEND_SSE2)
  FAEST_AES_BACKEND_TEST(sse2)
#endif
#if defined(FAEST_HAVE_BACKEND_AVX2)
  FAEST_AES_BACKEND_TEST(avx2)
#endif
#if defined(FAEST_HAVE_BACKEND_AVX512)
  FAEST_AES_BACKEND_TEST(avx512)
#endif
#if defined(FAEST_HAVE_BACKEND_NEON)
  FAEST_AES_BACKEND_TEST(neon)
#endif

#undef FAEST_AES_BACKEND_TEST

#endif

} // namespace aes
