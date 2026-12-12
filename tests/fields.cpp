/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "field_test_backend.hpp"

#include "fields.hpp"
#include "fields_bf2.h"
#include "fields_test_helpers.hpp"
#include "fields_tvs.hpp"
#include "randomness.h"
#include "utils.h"
#include "vole.h"
#include "crt_vole_commit_tvs.hpp"
#include "field_tvs.hpp"

#include "catch2_helpers.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

FAEST_FIELD_TEST_BEGIN

namespace {
  template <size_t N>
  void check_tree_reduction(const std::array<uint8_t, N>& input,
                            const std::array<uint8_t, N>& expected, uint16_t modulus,
                            unsigned int degree) {
    static_assert(N <= sizeof(uint32_t), "Invalid assumptions");
    uint32_t value     = 0;
    uint32_t remainder = 0;
    for (size_t byte = 0; byte < N; ++byte) {
      value |= uint32_t{input[byte]} << (8 * byte);
      remainder |= uint32_t{expected[byte]} << (8 * byte);
    }
    CHECK(reduce_tree_product(value, modulus, degree) == remainder);
  }
} // namespace

namespace fields {

  FAEST_FIELD_TEST_CASE("fields/test_bf128_add_invariants", "fields") {
    add_invariants<bf128>();
  }

#if defined(HAVE_NTL)
  FAEST_FIELD_TEST_CASE("fields/test_bf128_add_random", "fields") {
    add_random<bf128>();
  }
#endif

  FAEST_FIELD_TEST_CASE("fields/test_bf128_mul_invariants", "fields") {
    mul_invariants<bf128>();
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf128_square", "fields") {
    square_invariants<bf128>();
  }

#if defined(HAVE_NTL)
  FAEST_FIELD_TEST_CASE("fields/test_bf128_mul_random", "fields") {
    mul_random<bf128>();
  }
#endif

  FAEST_FIELD_TEST_CASE("fields/test_bf192_add_invariants", "fields") {
    add_invariants<bf192>();
  }

#if defined(HAVE_NTL)
  FAEST_FIELD_TEST_CASE("fields/test_bf192_add_random", "fields") {
    add_random<bf192>();
  }
#endif

  FAEST_FIELD_TEST_CASE("fields/test_bf192_mul_invariants", "fields") {
    mul_invariants<bf192>();
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf192_square", "fields") {
    square_invariants<bf192>();
  }

#if defined(HAVE_NTL)
  FAEST_FIELD_TEST_CASE("fields/test_bf192_mul_random", "fields") {
    mul_random<bf192>();
  }
#endif

  FAEST_FIELD_TEST_CASE("fields/test_bf256_add_invariants", "fields") {
    add_invariants<bf256>();
  }

#if defined(HAVE_NTL)
  FAEST_FIELD_TEST_CASE("fields/test_bf256_add_random", "fields") {
    add_random<bf256>();
  }
#endif

  FAEST_FIELD_TEST_CASE("fields/test_bf256_mul_invariants", "fields") {
    mul_invariants<bf256>();
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf256_square", "fields") {
    square_invariants<bf256>();
  }

#if defined(HAVE_NTL)
  FAEST_FIELD_TEST_CASE("fields/test_bf256_mul_random", "fields") {
    mul_random<bf256>();
  }
#endif

  FAEST_FIELD_TEST_CASE("fields/test_bf128_test_vectors", "fields") {
    namespace tv = fields_tvs::bf128_mul;

    bf128 l{tv::lhs};
    bf128 r{tv::rhs};

    const auto o = (l * r).as_uint8();
    CHECK(o == tv::expected);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf128_test_vectors_with64", "fields") {
    namespace tv = fields_tvs::bf128_mul_64;

    bf128 l{tv::lhs};
    bf64 r{tv::rhs};

    const auto o = (l * r).as_uint8();
    CHECK(o == tv::expected);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf192_test_vectors", "fields") {
    namespace tv = fields_tvs::bf192_mul;

    bf192 l{tv::lhs};
    bf192 r{tv::rhs};

    const auto o = (l * r).as_uint8();
    CHECK(o == tv::expected);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf192_test_vectors_with64", "fields") {
    namespace tv = fields_tvs::bf192_mul_64;

    bf192 l{tv::lhs};
    bf64 r{tv::rhs};

    const auto o = (l * r).as_uint8();
    CHECK(o == tv::expected);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf256_test_vectors", "fields") {
    namespace tv = fields_tvs::bf256_mul;

    bf256 l{tv::lhs};
    bf256 r{tv::rhs};

    const auto o = (l * r).as_uint8();
    CHECK(o == tv::expected);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf256_test_vectors_with64", "fields") {
    namespace tv = fields_tvs::bf256_mul_64;

    bf256 l{tv::lhs};
    bf64 r{tv::rhs};

    const auto o = (l * r).as_uint8();
    CHECK(o == tv::expected);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf128_tv", "fields") {
    namespace tv = fields_tvs;

    for (size_t offset = 0; offset < tv::enc_poly128_vec_xs.size();
         offset += sizeof(bf128::bytes)) {
      bf128::bytes tmp;
      std::copy(tv::enc_poly128_vec_xs.begin() + offset,
                tv::enc_poly128_vec_xs.begin() + offset + tmp.size(), tmp.begin());
      bf128 lhs{tmp};
      std::copy(tv::enc_poly128_vec_ys.begin() + offset,
                tv::enc_poly128_vec_ys.begin() + offset + tmp.size(), tmp.begin());
      bf128 rhs{tmp};
      std::copy(tv::enc_poly128_vec_products.begin() + offset,
                tv::enc_poly128_vec_products.begin() + offset + tmp.size(), tmp.begin());
      bf128 prod{tmp};

      CHECK(lhs * rhs == prod);
    }
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf192_tv", "fields") {
    namespace tv = fields_tvs;

    for (size_t offset = 0; offset < tv::enc_poly192_vec_xs.size();
         offset += sizeof(bf192::bytes)) {
      bf192::bytes tmp;
      std::copy(tv::enc_poly192_vec_xs.begin() + offset,
                tv::enc_poly192_vec_xs.begin() + offset + tmp.size(), tmp.begin());
      bf192 lhs{tmp};
      std::copy(tv::enc_poly192_vec_ys.begin() + offset,
                tv::enc_poly192_vec_ys.begin() + offset + tmp.size(), tmp.begin());
      bf192 rhs{tmp};
      std::copy(tv::enc_poly192_vec_products.begin() + offset,
                tv::enc_poly192_vec_products.begin() + offset + tmp.size(), tmp.begin());
      bf192 prod{tmp};

      CHECK(lhs * rhs == prod);
    }
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf256_tv", "fields") {
    namespace tv = fields_tvs;

    for (size_t offset = 0; offset < tv::enc_poly256_vec_xs.size();
         offset += sizeof(bf256::bytes)) {
      bf256::bytes tmp;
      std::copy(tv::enc_poly256_vec_xs.begin() + offset,
                tv::enc_poly256_vec_xs.begin() + offset + tmp.size(), tmp.begin());
      bf256 lhs{tmp};
      std::copy(tv::enc_poly256_vec_ys.begin() + offset,
                tv::enc_poly256_vec_ys.begin() + offset + tmp.size(), tmp.begin());
      bf256 rhs{tmp};
      std::copy(tv::enc_poly256_vec_products.begin() + offset,
                tv::enc_poly256_vec_products.begin() + offset + tmp.size(), tmp.begin());
      bf256 prod{tmp};

      CHECK(lhs * rhs == prod);
    }
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf128_byte_combine_invariants", "fields") {
    CHECK(bf128::byte_combine_bits(0) == bf128::zero());
    CHECK(bf128::byte_combine_bits(1) == bf128::one());

    bf128_t all_zeroes[8];
    for (auto& x : all_zeroes) {
      x = bf128::zero().as_internal();
    }
    CHECK(bf128::byte_combine(all_zeroes) == bf128::zero());
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf128_byte_combine_bits", "fields") {
    const auto& inputs  = fields_tvs::poly128_from_8_poly1_input;
    const auto& outputs = fields_tvs::poly128_from_8_poly1_output;

    for (size_t index = 0; index < fields_tvs::TEST_VEC_LEN; ++index) {
      bf128::bytes out;
      std::copy(outputs[index].begin(), outputs[index].end(), out.begin());

      bf128 combined = bf128::byte_combine_bits(inputs[index]);
      CHECK(combined == bf128{out});
    }
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf192_byte_combine_invariants", "fields") {
    CHECK(bf192::byte_combine_bits(0) == bf192::zero());
    CHECK(bf192::byte_combine_bits(1) == bf192::one());

    bf192_t all_zeroes[8];
    for (auto& x : all_zeroes) {
      x = bf192::zero().as_internal();
    }
    CHECK(bf192::byte_combine(all_zeroes) == bf192::zero());
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf192_byte_combine_bits", "fields") {
    const auto& inputs  = fields_tvs::poly192_from_8_poly1_input;
    const auto& outputs = fields_tvs::poly192_from_8_poly1_output;

    for (size_t index = 0; index < fields_tvs::TEST_VEC_LEN; ++index) {
      bf192::bytes out;
      std::copy(outputs[index].begin(), outputs[index].end(), out.begin());

      bf192 combined = bf192::byte_combine_bits(inputs[index]);
      CHECK(combined == bf192{out});
    }
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf256_byte_combine_invariants", "fields") {
    CHECK(bf256::byte_combine_bits(0) == bf256::zero());
    CHECK(bf256::byte_combine_bits(1) == bf256::one());

    bf256_t all_zeroes[8];
    for (auto& x : all_zeroes) {
      x = bf256::zero().as_internal();
    }
    CHECK(bf256::byte_combine(all_zeroes) == bf256::zero());
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf256_byte_combine_bits", "fields") {
    const auto& inputs  = fields_tvs::poly256_from_8_poly1_input;
    const auto& outputs = fields_tvs::poly256_from_8_poly1_output;

    for (size_t index = 0; index < fields_tvs::TEST_VEC_LEN; ++index) {
      bf256::bytes out;
      std::copy(outputs[index].begin(), outputs[index].end(), out.begin());

      bf256 combined = bf256::byte_combine_bits(inputs[index]);
      CHECK(combined == bf256{out});
    }
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf128_byte_combine", "fields") {
    const auto& inputs  = fields_tvs::poly128_from_8_poly128_input;
    const auto& outputs = fields_tvs::poly128_from_8_poly128_output;

    for (size_t index = 0; index < fields_tvs::TEST_VEC_LEN; ++index) {
      bf128_t polys[8];
      for (size_t bit = 0; bit < 8; ++bit) {
        bf128::bytes tmp;
        std::copy(inputs.data() + (index * 8 + bit) * 16,
                  inputs.data() + (index * 8 + bit + 1) * 16, tmp.begin());
        polys[bit] = bf128(tmp).as_internal();
      }

      bf128::bytes out;
      std::copy(outputs[index].begin(), outputs[index].end(), out.begin());

      bf128 combined = bf128::byte_combine(polys);
      CHECK(combined == bf128(out));
    }
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf192_byte_combine", "fields") {
    const auto& inputs  = fields_tvs::poly192_from_8_poly192_input;
    const auto& outputs = fields_tvs::poly192_from_8_poly192_output;

    for (size_t index = 0; index < fields_tvs::TEST_VEC_LEN; ++index) {
      bf192_t polys[8];
      for (size_t bit = 0; bit < 8; ++bit) {
        bf192::bytes tmp;
        std::copy(inputs.data() + (index * 8 + bit) * 24,
                  inputs.data() + (index * 8 + bit + 1) * 24, tmp.begin());
        polys[bit] = bf192(tmp).as_internal();
      }

      bf192::bytes out;
      std::copy(outputs[index].begin(), outputs[index].end(), out.begin());

      bf192 combined = bf192::byte_combine(polys);
      CHECK(combined == bf192(out));
    }
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf256_byte_combine", "fields") {
    const auto& inputs  = fields_tvs::poly256_from_8_poly256_input;
    const auto& outputs = fields_tvs::poly256_from_8_poly256_output;

    for (size_t index = 0; index < fields_tvs::TEST_VEC_LEN; ++index) {
      bf256_t polys[8];
      for (size_t bit = 0; bit < 8; ++bit) {
        bf256::bytes tmp;
        std::copy(inputs.data() + (index * 8 + bit) * 32,
                  inputs.data() + (index * 8 + bit + 1) * 32, tmp.begin());
        polys[bit] = bf256(tmp).as_internal();
      }

      bf256::bytes out;
      std::copy(outputs[index].begin(), outputs[index].end(), out.begin());

      bf256 combined = bf256::byte_combine(polys);
      CHECK(combined == bf256(out));
    }
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf128_sum_poly_invariants", "fields") {
    bf128_t polys[128];
    for (size_t bit = 0; bit < 128; ++bit) {
      polys[bit] = bf128::zero().as_internal();
    }

    bf128 sum = bf128::sum_poly(polys);
    CHECK(sum == bf128::zero());

    for (size_t bit = 0; bit < 128; ++bit) {
      polys[bit] = bf128::one().as_internal();
    }

    bf128::bytes all_ones;
    all_ones.fill(0xff);

    sum = bf128::sum_poly(polys);
    CHECK(sum == bf128(all_ones));
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf192_sum_poly_invariants", "fields") {
    bf192_t polys[192];
    for (size_t bit = 0; bit < 192; ++bit) {
      polys[bit] = bf192::zero().as_internal();
    }

    bf192 sum = bf192::sum_poly(polys);
    CHECK(sum == bf192::zero());

    for (size_t bit = 0; bit < 192; ++bit) {
      polys[bit] = bf192::one().as_internal();
    }

    bf192::bytes all_ones;
    all_ones.fill(0xff);

    sum = bf192::sum_poly(polys);
    CHECK(sum == bf192(all_ones));
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf256_sum_poly_invariants", "fields") {
    bf256_t polys[256];
    for (size_t bit = 0; bit < 256; ++bit) {
      polys[bit] = bf256::zero().as_internal();
    }

    bf256 sum = bf256::sum_poly(polys);
    CHECK(sum == bf256::zero());

    for (size_t bit = 0; bit < 256; ++bit) {
      polys[bit] = bf256::one().as_internal();
    }

    bf256::bytes all_ones;
    all_ones.fill(0xff);

    sum = bf256::sum_poly(polys);
    CHECK(sum == bf256(all_ones));
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf128_sum_poly", "fields") {
    const auto& inputs = fields_tvs::poly128_from_8_poly128_input;
    const auto& output = fields_tvs::poly128_sum_poly_output;

    bf128_t polys[128];
    for (size_t bit = 0; bit < 128; ++bit) {
      bf128::bytes tmp;
      std::copy(inputs.data() + bit * 16, inputs.data() + (bit + 1) * 16, tmp.begin());
      polys[bit] = bf128(tmp).as_internal();
    }

    bf128 sum = bf128::sum_poly(polys);
    CHECK(sum == bf128(output));
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf128_sum_poly_bits", "fields") {
    std::array<uint8_t, sizeof(bf128::bytes)> bits;
    rand_bytes(bits.data(), bits.size());

    bf128_t bf_bits[sizeof(bf128::bytes) * 8];
    for (unsigned int i = 0; i != sizeof(bf128::bytes) * 8; ++i) {
      bf_bits[i] = bf128::from_bit(ptr_get_bit(bits.data(), i)).as_internal();
    }

    bf128 sum   = bf128::sum_poly_bits(bits.data());
    bf128 check = bf128::sum_poly(bf_bits);
    CHECK(sum == check);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf192_sum_poly", "fields") {
    const auto& inputs = fields_tvs::poly192_from_8_poly192_input;
    const auto& output = fields_tvs::poly192_sum_poly_output;

    bf192_t polys[192];
    for (size_t bit = 0; bit < 192; ++bit) {
      const auto reduced_bit = bit % 128;

      bf192::bytes tmp;
      std::copy(inputs.data() + reduced_bit * 24, inputs.data() + (reduced_bit + 1) * 24,
                tmp.begin());
      polys[bit] = bf192(tmp).as_internal();
    }

    bf192 sum = bf192::sum_poly(polys);
    CHECK(sum == bf192(output));
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf192_sum_poly_bits", "fields") {
    std::array<uint8_t, sizeof(bf192::bytes)> bits;
    rand_bytes(bits.data(), bits.size());

    bf192_t bf_bits[sizeof(bf192::bytes) * 8];
    for (unsigned int i = 0; i != sizeof(bf192::bytes) * 8; ++i) {
      bf_bits[i] = bf192::from_bit(ptr_get_bit(bits.data(), i)).as_internal();
    }

    bf192 sum   = bf192::sum_poly_bits(bits.data());
    bf192 check = bf192::sum_poly(bf_bits);
    CHECK(sum == check);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf256_sum_poly", "fields") {
    const auto& inputs = fields_tvs::poly256_from_8_poly256_input;
    const auto& output = fields_tvs::poly256_sum_poly_output;

    bf256_t polys[256];
    for (size_t bit = 0; bit < 256; ++bit) {
      const auto reduced_bit = bit % 128;

      bf256::bytes tmp;
      std::copy(inputs.data() + reduced_bit * 32, inputs.data() + (reduced_bit + 1) * 32,
                tmp.begin());
      polys[bit] = bf256(tmp).as_internal();
    }

    bf256 sum = bf256::sum_poly(polys);
    CHECK(sum == bf256(output));
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf256_sum_poly_bits", "fields") {
    std::array<uint8_t, sizeof(bf256::bytes)> bits;
    rand_bytes(bits.data(), bits.size());

    bf256_t bf_bits[sizeof(bf256::bytes) * 8];
    for (unsigned int i = 0; i != sizeof(bf256::bytes) * 8; ++i) {
      bf_bits[i] = bf256::from_bit(ptr_get_bit(bits.data(), i)).as_internal();
    }

    bf256 sum   = bf256::sum_poly_bits(bits.data());
    bf256 check = bf256::sum_poly(bf_bits);
    CHECK(sum == check);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf128_sq_bit", "fields") {
    bf128_t in[8], out[8];
    for (auto& v : in) {
      v = bf128::random().as_internal();
    }

    bf128_sq_bit(out, in);
    bf128_sq_bit_inplace(in);
    CHECK(bf128{in[0]} == bf128{out[0]});
    CHECK(bf128{in[1]} == bf128{out[1]});
    CHECK(bf128{in[2]} == bf128{out[2]});
    CHECK(bf128{in[3]} == bf128{out[3]});
    CHECK(bf128{in[4]} == bf128{out[4]});
    CHECK(bf128{in[5]} == bf128{out[5]});
    CHECK(bf128{in[6]} == bf128{out[6]});
    CHECK(bf128{in[7]} == bf128{out[7]});
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf192_sq_bit", "fields") {
    bf192_t in[8], out[8];
    for (auto& v : in) {
      v = bf192::random().as_internal();
    }

    bf192_sq_bit(out, in);
    bf192_sq_bit_inplace(in);
    CHECK(bf192{in[0]} == bf192{out[0]});
    CHECK(bf192{in[1]} == bf192{out[1]});
    CHECK(bf192{in[2]} == bf192{out[2]});
    CHECK(bf192{in[3]} == bf192{out[3]});
    CHECK(bf192{in[4]} == bf192{out[4]});
    CHECK(bf192{in[5]} == bf192{out[5]});
    CHECK(bf192{in[6]} == bf192{out[6]});
    CHECK(bf192{in[7]} == bf192{out[7]});
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf256_sq_bit", "fields") {
    bf256_t in[8], out[8];
    for (auto& v : in) {
      v = bf256::random().as_internal();
    }

    bf256_sq_bit(out, in);
    bf256_sq_bit_inplace(in);
    CHECK(bf256{in[0]} == bf256{out[0]});
    CHECK(bf256{in[1]} == bf256{out[1]});
    CHECK(bf256{in[2]} == bf256{out[2]});
    CHECK(bf256{in[3]} == bf256{out[3]});
    CHECK(bf256{in[4]} == bf256{out[4]});
    CHECK(bf256{in[5]} == bf256{out[5]});
    CHECK(bf256{in[6]} == bf256{out[6]});
    CHECK(bf256{in[7]} == bf256{out[7]});
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_matrix_mul_tbl_128f", "fields") {
    namespace tv = crt_tvs_128f;

    const auto& params = *faest_get_paramset(FAEST_128F);

    auto delta = decltype(tv::expected_crt_delta_bytes){0};
    bf2_matrix_mul_tbl(delta.data(), tv::delta_bytes.data(), params.W_CRT,
                       params.lambda - params.w_grind, params.lambda, params.w_crt_words);
    CHECK(delta == tv::expected_crt_delta_bytes);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_matrix_mul_tbl_128s", "fields") {
    namespace tv = crt_tvs_128s;

    const auto& params = *faest_get_paramset(FAEST_128S);

    auto delta = decltype(tv::expected_crt_delta_bytes){0};
    bf2_matrix_mul_tbl(delta.data(), tv::delta_bytes.data(), params.W_CRT,
                       params.lambda - params.w_grind, params.lambda, params.w_crt_words);
    CHECK(delta == tv::expected_crt_delta_bytes);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_matrix_mul_tbl_192f", "fields") {
    namespace tv = crt_tvs_192f;

    const auto& params = *faest_get_paramset(FAEST_192F);

    auto delta = decltype(tv::expected_crt_delta_bytes){0};
    bf2_matrix_mul_tbl(delta.data(), tv::delta_bytes.data(), params.W_CRT,
                       params.lambda - params.w_grind, params.lambda, params.w_crt_words);
    CHECK(delta == tv::expected_crt_delta_bytes);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_matrix_mul_tbl_192s", "fields") {
    namespace tv = crt_tvs_192s;

    const auto& params = *faest_get_paramset(FAEST_192S);

    auto delta = decltype(tv::expected_crt_delta_bytes){0};
    bf2_matrix_mul_tbl(delta.data(), tv::delta_bytes.data(), params.W_CRT,
                       params.lambda - params.w_grind, params.lambda, params.w_crt_words);
    CHECK(delta == tv::expected_crt_delta_bytes);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_matrix_mul_tbl_256f", "fields") {
    namespace tv = crt_tvs_256f;

    const auto& params = *faest_get_paramset(FAEST_256F);

    auto delta = decltype(tv::expected_crt_delta_bytes){0};
    bf2_matrix_mul_tbl(delta.data(), tv::delta_bytes.data(), params.W_CRT,
                       params.lambda - params.w_grind, params.lambda, params.w_crt_words);
    CHECK(delta == tv::expected_crt_delta_bytes);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_matrix_mul_tbl_256s", "fields") {
    namespace tv = crt_tvs_256s;

    const auto& params = *faest_get_paramset(FAEST_256S);

    auto delta = decltype(tv::expected_crt_delta_bytes){0};
    bf2_matrix_mul_tbl(delta.data(), tv::delta_bytes.data(), params.W_CRT,
                       params.lambda - params.w_grind, params.lambda, params.w_crt_words);
    CHECK(delta == tv::expected_crt_delta_bytes);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_matrix_mul_tbl_em_128f", "fields") {
    namespace tv = crt_tvs_128f;

    const auto& params = *faest_get_paramset(FAEST_EM_128F);

    auto delta = decltype(tv::expected_crt_delta_bytes){0};
    bf2_matrix_mul_tbl(delta.data(), tv::delta_bytes.data(), params.W_CRT,
                       params.lambda - params.w_grind, params.lambda, params.w_crt_words);
    CHECK(delta == tv::expected_crt_delta_bytes);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_matrix_mul_tbl_em_128s", "fields") {
    namespace tv = crt_tvs_128s;

    const auto& params = *faest_get_paramset(FAEST_EM_128S);

    auto delta = decltype(tv::expected_crt_delta_bytes){0};
    bf2_matrix_mul_tbl(delta.data(), tv::delta_bytes.data(), params.W_CRT,
                       params.lambda - params.w_grind, params.lambda, params.w_crt_words);
    CHECK(delta == tv::expected_crt_delta_bytes);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_matrix_mul_tbl_em_192f", "fields") {
    namespace tv = crt_tvs_em_192f;

    const auto& params = *faest_get_paramset(FAEST_EM_192F);

    auto delta = decltype(tv::expected_crt_delta_bytes){0};
    bf2_matrix_mul_tbl(delta.data(), tv::delta_bytes.data(), params.W_CRT,
                       params.lambda - params.w_grind, params.lambda, params.w_crt_words);
    CHECK(delta == tv::expected_crt_delta_bytes);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_matrix_mul_tbl_em_192s", "fields") {
    namespace tv = crt_tvs_em_192s;

    const auto& params = *faest_get_paramset(FAEST_EM_192S);

    auto delta = decltype(tv::expected_crt_delta_bytes){0};
    bf2_matrix_mul_tbl(delta.data(), tv::delta_bytes.data(), params.W_CRT,
                       params.lambda - params.w_grind, params.lambda, params.w_crt_words);
    CHECK(delta == tv::expected_crt_delta_bytes);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_matrix_mul_tbl_em_256f", "fields") {
    namespace tv = crt_tvs_256f;

    const auto& params = *faest_get_paramset(FAEST_EM_256F);

    auto delta = decltype(tv::expected_crt_delta_bytes){0};
    bf2_matrix_mul_tbl(delta.data(), tv::delta_bytes.data(), params.W_CRT,
                       params.lambda - params.w_grind, params.lambda, params.w_crt_words);
    CHECK(delta == tv::expected_crt_delta_bytes);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_matrix_mul_tbl_em_256s", "fields") {
    namespace tv = crt_tvs_256s;

    const auto& params = *faest_get_paramset(FAEST_EM_256S);

    auto delta = decltype(tv::expected_crt_delta_bytes){0};
    bf2_matrix_mul_tbl(delta.data(), tv::delta_bytes.data(), params.W_CRT,
                       params.lambda - params.w_grind, params.lambda, params.w_crt_words);
    CHECK(delta == tv::expected_crt_delta_bytes);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_poly_faest_128f", "fields") {
    namespace tv = field_tvs::FAEST_128F;

    const auto& params = *faest_get_paramset(FAEST_128F);

    auto res = decltype(tv::res){0};
    bf2_poly_mul(res.data(), tv::lhs.data(), params.w_grind, params.M_TREE,
                 params.lambda - params.w_grind + 1);
    CHECK(res == tv::res);

    check_tree_reduction(tv::unreduced, tv::reduced, params.TREE_MODULI[0], tv::deg);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_poly_faest_128s", "fields") {
    namespace tv = field_tvs::FAEST_128S;

    const auto& params = *faest_get_paramset(FAEST_128S);

    auto res = decltype(tv::res){0};
    bf2_poly_mul(res.data(), tv::lhs.data(), params.w_grind, params.M_TREE,
                 params.lambda - params.w_grind + 1);
    CHECK(res == tv::res);

    check_tree_reduction(tv::unreduced, tv::reduced, params.TREE_MODULI[0], tv::deg);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_poly_faest_192f", "fields") {
    namespace tv = field_tvs::FAEST_192F;

    const auto& params = *faest_get_paramset(FAEST_192F);

    auto res = decltype(tv::res){0};
    bf2_poly_mul(res.data(), tv::lhs.data(), params.w_grind, params.M_TREE,
                 params.lambda - params.w_grind + 1);
    CHECK(res == tv::res);

    check_tree_reduction(tv::unreduced, tv::reduced, params.TREE_MODULI[0], tv::deg);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_poly_faest_192s", "fields") {
    namespace tv = field_tvs::FAEST_192S;

    const auto& params = *faest_get_paramset(FAEST_192S);

    auto res = decltype(tv::res){0};
    bf2_poly_mul(res.data(), tv::lhs.data(), params.w_grind, params.M_TREE,
                 params.lambda - params.w_grind + 1);
    CHECK(res == tv::res);

    check_tree_reduction(tv::unreduced, tv::reduced, params.TREE_MODULI[0], tv::deg);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_poly_faest_256f", "fields") {
    namespace tv = field_tvs::FAEST_256F;

    const auto& params = *faest_get_paramset(FAEST_256F);

    auto res = decltype(tv::res){0};
    bf2_poly_mul(res.data(), tv::lhs.data(), params.w_grind, params.M_TREE,
                 params.lambda - params.w_grind + 1);
    CHECK(res == tv::res);

    check_tree_reduction(tv::unreduced, tv::reduced, params.TREE_MODULI[0], tv::deg);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_poly_faest_256s", "fields") {
    namespace tv = field_tvs::FAEST_256S;

    const auto& params = *faest_get_paramset(FAEST_256S);

    auto res = decltype(tv::res){0};
    bf2_poly_mul(res.data(), tv::lhs.data(), params.w_grind, params.M_TREE,
                 params.lambda - params.w_grind + 1);
    CHECK(res == tv::res);

    check_tree_reduction(tv::unreduced, tv::reduced, params.TREE_MODULI[0], tv::deg);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_poly_faest_em_128f", "fields") {
    namespace tv = field_tvs::FAEST_EM_128F;

    const auto& params = *faest_get_paramset(FAEST_EM_128F);

    auto res = decltype(tv::res){0};
    bf2_poly_mul(res.data(), tv::lhs.data(), params.w_grind, params.M_TREE,
                 params.lambda - params.w_grind + 1);
    CHECK(res == tv::res);

    check_tree_reduction(tv::unreduced, tv::reduced, params.TREE_MODULI[0], tv::deg);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_poly_faest_em_128s", "fields") {
    namespace tv = field_tvs::FAEST_EM_128S;

    const auto& params = *faest_get_paramset(FAEST_EM_128S);

    auto res = decltype(tv::res){0};
    bf2_poly_mul(res.data(), tv::lhs.data(), params.w_grind, params.M_TREE,
                 params.lambda - params.w_grind + 1);
    CHECK(res == tv::res);

    check_tree_reduction(tv::unreduced, tv::reduced, params.TREE_MODULI[0], tv::deg);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_poly_faest_em_192f", "fields") {
    namespace tv = field_tvs::FAEST_EM_192F;

    const auto& params = *faest_get_paramset(FAEST_EM_192F);

    auto res = decltype(tv::res){0};
    bf2_poly_mul(res.data(), tv::lhs.data(), params.w_grind, params.M_TREE,
                 params.lambda - params.w_grind + 1);
    CHECK(res == tv::res);

    check_tree_reduction(tv::unreduced, tv::reduced, params.TREE_MODULI[0], tv::deg);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_poly_faest_em_192s", "fields") {
    namespace tv = field_tvs::FAEST_EM_192S;

    const auto& params = *faest_get_paramset(FAEST_EM_192S);

    auto res = decltype(tv::res){0};
    bf2_poly_mul(res.data(), tv::lhs.data(), params.w_grind, params.M_TREE,
                 params.lambda - params.w_grind + 1);
    CHECK(res == tv::res);

    check_tree_reduction(tv::unreduced, tv::reduced, params.TREE_MODULI[0], tv::deg);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_poly_faest_em_256f", "fields") {
    namespace tv = field_tvs::FAEST_EM_256F;

    const auto& params = *faest_get_paramset(FAEST_EM_256F);

    auto res = decltype(tv::res){0};
    bf2_poly_mul(res.data(), tv::lhs.data(), params.w_grind, params.M_TREE,
                 params.lambda - params.w_grind + 1);
    CHECK(res == tv::res);

    check_tree_reduction(tv::unreduced, tv::reduced, params.TREE_MODULI[0], tv::deg);
  }

  FAEST_FIELD_TEST_CASE("fields/test_bf2_poly_faest_em_256s", "fields") {
    namespace tv = field_tvs::FAEST_EM_256S;

    const auto& params = *faest_get_paramset(FAEST_EM_256S);

    auto res = decltype(tv::res){0};
    bf2_poly_mul(res.data(), tv::lhs.data(), params.w_grind, params.M_TREE,
                 params.lambda - params.w_grind + 1);
    CHECK(res == tv::res);

    check_tree_reduction(tv::unreduced, tv::reduced, params.TREE_MODULI[0], tv::deg);
  }

} // namespace fields

FAEST_FIELD_TEST_END
