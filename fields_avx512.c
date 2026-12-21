/*
 *  SPDX-License-Identifier: MIT
 */

#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "fields.h"
#include "fields_bf64.h"

#if FAEST_FIELDS == FAEST_FIELDS_USE_AVX512
#define TARGET ATTR_TARGET_AVX512VL ATTR_TARGET_VPCLMULQDQ

// Multiply each limb by the same 64-bit polynomial, keeping low and high halves separate.
TARGET static inline void bf_limb_products(__m512i* low, __m512i* high, __m512i lhs, __m512i rhs) {
  const __m512i even = _mm512_clmulepi64_epi128(lhs, rhs, 0x00);
  const __m512i odd  = _mm512_clmulepi64_epi128(lhs, rhs, 0x01);

  *low  = _mm512_permutex2var_epi64(even, _mm512_setr_epi64(0, 8, 2, 10, 4, 12, 6, 14), odd);
  *high = _mm512_permutex2var_epi64(even, _mm512_setr_epi64(1, 9, 3, 11, 5, 13, 7, 15), odd);
}

TARGET static inline __m512i bf_shift_1(__m512i value) {
  return _mm512_maskz_permutexvar_epi64(0xfe, _mm512_setr_epi64(0, 0, 1, 2, 3, 4, 5, 6), value);
}

TARGET static inline __m512i bf_shift_2(__m512i value) {
  return _mm512_maskz_permutexvar_epi64(0xfc, _mm512_setr_epi64(0, 0, 0, 1, 2, 3, 4, 5), value);
}

TARGET static inline __m512i bf_shift_3(__m512i value) {
  return _mm512_maskz_permutexvar_epi64(0xf8, _mm512_setr_epi64(0, 0, 0, 0, 1, 2, 3, 4), value);
}

TARGET static inline __m512i bf_shift_4(__m512i value) {
  return _mm512_maskz_permutexvar_epi64(0xf0, _mm512_setr_epi64(0, 0, 0, 0, 0, 1, 2, 3), value);
}

TARGET static inline __m512i bf_high_1(__m512i value) {
  return _mm512_maskz_permutexvar_epi64(0x01, _mm512_setr_epi64(7, 0, 0, 0, 0, 0, 0, 0), value);
}

TARGET static inline __m512i bf_high_2(__m512i value) {
  return _mm512_maskz_permutexvar_epi64(0x03, _mm512_setr_epi64(6, 7, 0, 0, 0, 0, 0, 0), value);
}

TARGET static inline __m512i bf_high_3(__m512i value) {
  return _mm512_maskz_permutexvar_epi64(0x07, _mm512_setr_epi64(5, 6, 7, 0, 0, 0, 0, 0), value);
}

TARGET static inline __m512i bf_high_4(__m512i value) {
  return _mm512_maskz_permutexvar_epi64(0x0f, _mm512_setr_epi64(4, 5, 6, 7, 0, 0, 0, 0), value);
}

TARGET static inline __m256i bf_shift_1_256(__m256i value) {
  return _mm256_alignr_epi64(value, _mm256_setzero_si256(), 3);
}

TARGET static inline __m256i bf_fold_7_2_1(__m256i high) {
  return _mm256_xor_si256(_mm256_xor_si256(high, _mm256_slli_epi64(high, 7)),
                          _mm256_xor_si256(_mm256_slli_epi64(high, 2), _mm256_slli_epi64(high, 1)));
}

TARGET static inline __m256i bf_carry_7_2_1(__m256i high) {
  return _mm256_xor_si256(
      _mm256_srli_epi64(high, 57),
      _mm256_xor_si256(_mm256_srli_epi64(high, 62), _mm256_srli_epi64(high, 63)));
}

TARGET static inline __m256i bf_fold_10_5_2(__m256i high) {
  return _mm256_xor_si256(_mm256_xor_si256(high, _mm256_slli_epi64(high, 10)),
                          _mm256_xor_si256(_mm256_slli_epi64(high, 5), _mm256_slli_epi64(high, 2)));
}

TARGET static inline __m256i bf_carry_10_5_2(__m256i high) {
  return _mm256_xor_si256(
      _mm256_srli_epi64(high, 54),
      _mm256_xor_si256(_mm256_srli_epi64(high, 59), _mm256_srli_epi64(high, 62)));
}

TARGET static inline __m128i bf128_reduce(__m128i low, __m128i high) {
  const __m128i modulus = _mm_cvtsi64_si128(BF128_MODULUS);
  const __m128i upper   = _mm_clmulepi64_si128(high, modulus, 0x01);
  const __m128i folded  = _mm_xor_si128(high, _mm_srli_si128(upper, 8));

  return _mm_xor_si128(_mm_xor_si128(low, _mm_slli_si128(upper, 8)),
                       _mm_clmulepi64_si128(folded, modulus, 0x00));
}

TARGET static inline void bf192_reduce(bf192_t* dst, __m512i product) {
  const __m256i low      = _mm512_castsi512_si256(product);
  const __m256i high     = _mm512_castsi512_si256(_mm512_alignr_epi64(product, product, 3));
  const __m256i carry    = bf_carry_7_2_1(high);
  const __m256i overflow = _mm256_maskz_alignr_epi64(0x01, carry, carry, 2);

  __m256i result = _mm256_xor_si256(low, bf_fold_7_2_1(high));
  result         = _mm256_xor_si256(result, bf_shift_1_256(carry));
  result         = _mm256_xor_si256(result, bf_fold_7_2_1(overflow));
  dst->values[0] = _mm256_maskz_mov_epi64(0x07, result);
}

TARGET static inline void bf256_reduce(bf256_t* dst, __m512i product) {
  const __m256i low      = _mm512_castsi512_si256(product);
  const __m256i high     = _mm512_extracti64x4_epi64(product, 1);
  const __m256i carry    = bf_carry_10_5_2(high);
  const __m256i overflow = _mm256_maskz_alignr_epi64(0x01, carry, carry, 3);

  __m256i result = _mm256_xor_si256(low, bf_fold_10_5_2(high));
  result         = _mm256_xor_si256(result, bf_shift_1_256(carry));
  result         = _mm256_xor_si256(result, bf_fold_10_5_2(overflow));
  dst->values[0] = result;
}

TARGET static inline void bf384_reduce(bf384_t* dst, __m512i product) {
  // The upper product is at most 128 bits, so a single fold suffices.
  const __m512i high =
      _mm512_maskz_permutexvar_epi64(0x03, _mm512_setr_epi64(6, 7, 0, 0, 0, 0, 0, 0), product);

  __m512i low, carry;
  bf_limb_products(&low, &carry, high, _mm512_set1_epi64(BF384_MODULUS));

  const __m512i result = _mm512_xor_si512(product, _mm512_xor_si512(low, bf_shift_1(carry)));
  dst->values[0]       = _mm512_maskz_mov_epi64(0x3f, result);
}

TARGET static inline void bf576_reduce(bf576_t* dst, __m512i product0, __m512i product1) {
  // The upper product is at most 192 bits, so a single fold suffices.
  const __m512i high =
      _mm512_maskz_permutexvar_epi64(0x07, _mm512_setr_epi64(1, 2, 3, 0, 0, 0, 0, 0), product1);

  __m512i low, carry;
  bf_limb_products(&low, &carry, high, _mm512_set1_epi64(BF576_MODULUS));

  const __m512i result = _mm512_xor_si512(product0, _mm512_xor_si512(low, bf_shift_1(carry)));
  dst->values[0]       = result;
  dst->values[1]       = _mm512_maskz_mov_epi64(0x01, product1);
}

TARGET static inline void bf768_reduce(bf768_t* dst, __m512i product0, __m512i product1) {
  // The upper product is at most 256 bits, so a single fold suffices.
  const __m512i high =
      _mm512_maskz_permutexvar_epi64(0x0f, _mm512_setr_epi64(4, 5, 6, 7, 0, 0, 0, 0), product1);

  __m512i low, carry;
  bf_limb_products(&low, &carry, high, _mm512_set1_epi64(BF768_MODULUS));

  const __m512i result = _mm512_xor_si512(product0, _mm512_xor_si512(low, bf_shift_1(carry)));
  dst->values[0]       = result;
  dst->values[1]       = _mm512_maskz_mov_epi64(0x0f, product1);
}

// GF(2^128) implementation

TARGET static inline __m256i bf128_pack_limbs(__m128i value) {
  // Arrange limbs as [low, high] and [high, low] in the two 128-bit lanes.
  return _mm256_permute4x64_epi64(_mm256_castsi128_si256(value), _MM_SHUFFLE(0, 1, 1, 0));
}

TARGET void bf128_mul_bit_8(bf128_t* dst, const bf128_t* lhs, uint8_t rhs) {
  // Select an even and an odd output bit in each pair of 128-bit lanes.
  const __m256i bits     = _mm256_setr_epi32(1, 4, 16, 64, 2, 8, 32, 128);
  const __m256i selected = _mm256_and_si256(_mm256_set1_epi32(rhs), bits);
  const __m256i masks    = _mm256_cmpeq_epi32(selected, bits);
  const __m256i value    = _mm256_broadcastsi128_si256(lhs->values[0]);

  _mm256_storeu_si256((__m256i_u*)dst, _mm256_and_si256(value, _mm256_shuffle_epi32(masks, 0x00)));
  _mm256_storeu_si256((__m256i_u*)(dst + 2),
                      _mm256_and_si256(value, _mm256_shuffle_epi32(masks, 0x55)));
  _mm256_storeu_si256((__m256i_u*)(dst + 4),
                      _mm256_and_si256(value, _mm256_shuffle_epi32(masks, 0xaa)));
  _mm256_storeu_si256((__m256i_u*)(dst + 6),
                      _mm256_and_si256(value, _mm256_shuffle_epi32(masks, 0xff)));
}

TARGET void bf128_mul(bf128_t* dst, const bf128_t* lhs, const bf128_t* rhs) {
  const __m256i left           = bf128_pack_limbs(lhs->values[0]);
  const __m256i right          = bf128_pack_limbs(rhs->values[0]);
  const __m256i diagonal       = _mm256_clmulepi64_epi128(left, right, 0x00);
  const __m256i cross_products = _mm256_clmulepi64_epi128(left, right, 0x10);
  const __m128i diagonal_low   = _mm256_castsi256_si128(diagonal);
  const __m128i diagonal_high  = _mm256_extracti128_si256(diagonal, 1);
  const __m128i cross          = _mm_xor_si128(_mm256_castsi256_si128(cross_products),
                                               _mm256_extracti128_si256(cross_products, 1));

  dst->values[0] = bf128_reduce(_mm_xor_si128(diagonal_low, _mm_slli_si128(cross, 8)),
                                _mm_xor_si128(diagonal_high, _mm_srli_si128(cross, 8)));
}

TARGET void bf128_mul_inplace(bf128_t* lhs, const bf128_t* rhs) {
  bf128_mul(lhs, lhs, rhs);
}

TARGET void bf128_mul_64_inplace(bf128_t* lhs, bf64_t rhs) {
  const __m128i value = _mm_cvtsi64_si128((long long)rhs);
  const __m128i left  = lhs->values[0];
  const __m128i low   = _mm_clmulepi64_si128(left, value, 0x00);
  const __m128i high  = _mm_clmulepi64_si128(left, value, 0x01);
  // The unreduced product has at most 64 bits above bit 127, so one fold suffices.
  const __m128i fold =
      _mm_clmulepi64_si128(_mm_srli_si128(high, 8), _mm_cvtsi64_si128(BF128_MODULUS), 0x00);

  lhs->values[0] = _mm_xor_si128(_mm_xor_si128(low, _mm_slli_si128(high, 8)), fold);
}

TARGET void bf128_square(bf128_t* dst, const bf128_t* lhs) {
  const __m128i value = lhs->values[0];
  const __m128i low   = _mm_clmulepi64_si128(value, value, 0x00);
  const __m128i high  = _mm_clmulepi64_si128(value, value, 0x11);

  dst->values[0] = bf128_reduce(low, high);
}

#if defined(FAEST_TESTS)
TARGET void bf128_sum_poly(bf128_t* dst, const bf128_t* xs) {
  __m128i acc = xs[128 - 1].values[0];
  for (unsigned int i = 128 - 1; i != 0; --i) {
    const __m128i carry     = _mm_slli_si128(_mm_srli_epi64(acc, 63), 8);
    const __mmask8 overflow = _mm_cmplt_epi64_mask(acc, _mm_setzero_si128()) >> 1;
    const __m128i fold      = _mm_maskz_set1_epi64(overflow, BF128_MODULUS);

    acc = _mm_xor_si128(_mm_xor_si128(_mm_add_epi64(acc, acc), carry),
                        _mm_xor_si128(fold, xs[i - 1].values[0]));
  }
  dst->values[0] = acc;
}
#endif

TARGET void bf128_sq_bit(bf128_t* out_tag, const bf128_t* in_tag) {
  bf128_add(&out_tag[7], &in_tag[6], &in_tag[7]);
  bf128_add(&out_tag[0], &in_tag[0], &in_tag[4]);
  bf128_add_inplace(&out_tag[0], &in_tag[6]);
  bf128_add(&out_tag[1], &in_tag[4], &out_tag[7]);
  bf128_add(&out_tag[2], &in_tag[1], &in_tag[5]);
  bf128_add(&out_tag[3], &out_tag[1], &in_tag[5]);
  bf128_add(&out_tag[4], &in_tag[2], &in_tag[4]);
  bf128_add_inplace(&out_tag[4], &in_tag[7]);
  bf128_add(&out_tag[5], &in_tag[5], &in_tag[6]);
  bf128_add(&out_tag[6], &in_tag[3], &in_tag[5]);
}

// GF(2^192) implementation

TARGET void bf192_mul_bit_8(bf192_t* dst, const bf192_t* lhs, uint8_t rhs) {
  const __m256i value = lhs->values[0];
  for (unsigned int i = 0; i != 8; ++i) {
    dst[i].values[0] = _mm256_maskz_mov_epi64(-(__mmask8)((rhs >> i) & 1u), value);
  }
}

TARGET void bf192_mul(bf192_t* dst, const bf192_t* lhs, const bf192_t* rhs) {
  const __m512i left  = _mm512_zextsi256_si512(lhs->values[0]);
  const __m512i right = _mm512_zextsi256_si512(rhs->values[0]);

  __m512i low0, high0;
  bf_limb_products(&low0, &high0, left, _mm512_permutexvar_epi64(_mm512_set1_epi64(0), right));

  __m512i low1, high1;
  bf_limb_products(&low1, &high1, left, _mm512_permutexvar_epi64(_mm512_set1_epi64(1), right));

  __m512i low2, high2;
  bf_limb_products(&low2, &high2, left, _mm512_permutexvar_epi64(_mm512_set1_epi64(2), right));

  __m512i product = low0;
  product         = _mm512_xor_si512(product, bf_shift_1(_mm512_xor_si512(high0, low1)));
  product         = _mm512_xor_si512(product, bf_shift_2(_mm512_xor_si512(high1, low2)));
  product         = _mm512_xor_si512(product, bf_shift_3(high2));
  bf192_reduce(dst, product);
}

TARGET void bf192_mul_inplace(bf192_t* lhs, const bf192_t* rhs) {
  bf192_mul(lhs, lhs, rhs);
}

TARGET void bf192_mul_64_inplace(bf192_t* lhs, bf64_t rhs) {
  const __m512i left  = _mm512_zextsi256_si512(lhs->values[0]);
  const __m512i right = _mm512_set1_epi64((long long)rhs);

  __m512i low, high;
  bf_limb_products(&low, &high, left, right);

  bf192_reduce(lhs, _mm512_xor_si512(low, bf_shift_1(high)));
}

TARGET void bf192_square(bf192_t* dst, const bf192_t* lhs) {
  const __m512i value = _mm512_zextsi256_si512(lhs->values[0]);
  const __m512i even  = _mm512_clmulepi64_epi128(value, value, 0x00);
  const __m512i odd   = _mm512_clmulepi64_epi128(value, value, 0x11);

  const __m512i product =
      _mm512_permutex2var_epi64(even, _mm512_setr_epi64(0, 1, 8, 9, 2, 3, 10, 11), odd);
  bf192_reduce(dst, product);
}

#if defined(FAEST_TESTS)
TARGET void bf192_sum_poly(bf192_t* dst, const bf192_t* xs) {
  __m256i acc = xs[192 - 1].values[0];
  for (unsigned int i = 192 - 1; i != 0; --i) {
    const __m256i carry     = bf_shift_1_256(_mm256_srli_epi64(acc, 63));
    const __mmask8 overflow = (_mm256_cmplt_epi64_mask(acc, _mm256_setzero_si256()) >> 2) & 1u;
    const __m256i fold      = _mm256_maskz_set1_epi64(overflow, BF192_MODULUS);
    const __m256i shifted   = _mm256_or_si256(_mm256_slli_epi64(acc, 1), carry);
    acc = _mm256_maskz_xor_epi64(0x07, _mm256_xor_si256(shifted, fold), xs[i - 1].values[0]);
  }
  dst->values[0] = acc;
}
#endif

TARGET void bf192_sq_bit(bf192_t* out_tag, const bf192_t* in_tag) {
  bf192_add(&out_tag[7], &in_tag[6], &in_tag[7]);
  bf192_add(&out_tag[0], &in_tag[0], &in_tag[4]);
  bf192_add_inplace(&out_tag[0], &in_tag[6]);
  bf192_add(&out_tag[1], &in_tag[4], &out_tag[7]);
  bf192_add(&out_tag[2], &in_tag[1], &in_tag[5]);
  bf192_add(&out_tag[3], &out_tag[1], &in_tag[5]);
  bf192_add(&out_tag[4], &in_tag[2], &in_tag[4]);
  bf192_add_inplace(&out_tag[4], &in_tag[7]);
  bf192_add(&out_tag[5], &in_tag[5], &in_tag[6]);
  bf192_add(&out_tag[6], &in_tag[3], &in_tag[5]);
}

// GF(2^256) implementation

TARGET void bf256_mul_bit_8(bf256_t* dst, const bf256_t* lhs, uint8_t rhs) {
  const __m256i value = lhs->values[0];
  for (unsigned int i = 0; i != 8; ++i) {
    dst[i].values[0] = _mm256_maskz_mov_epi64(-(__mmask8)((rhs >> i) & 1u), value);
  }
}

TARGET void bf256_mul(bf256_t* dst, const bf256_t* lhs, const bf256_t* rhs) {
  const __m512i left  = _mm512_zextsi256_si512(lhs->values[0]);
  const __m512i right = _mm512_zextsi256_si512(rhs->values[0]);

  __m512i low0, high0;
  bf_limb_products(&low0, &high0, left, _mm512_permutexvar_epi64(_mm512_set1_epi64(0), right));

  __m512i low1, high1;
  bf_limb_products(&low1, &high1, left, _mm512_permutexvar_epi64(_mm512_set1_epi64(1), right));

  __m512i low2, high2;
  bf_limb_products(&low2, &high2, left, _mm512_permutexvar_epi64(_mm512_set1_epi64(2), right));

  __m512i low3, high3;
  bf_limb_products(&low3, &high3, left, _mm512_permutexvar_epi64(_mm512_set1_epi64(3), right));

  __m512i product = low0;
  product         = _mm512_xor_si512(product, bf_shift_1(_mm512_xor_si512(high0, low1)));
  product         = _mm512_xor_si512(product, bf_shift_2(_mm512_xor_si512(high1, low2)));
  product         = _mm512_xor_si512(product, bf_shift_3(_mm512_xor_si512(high2, low3)));
  product         = _mm512_xor_si512(product, bf_shift_4(high3));
  bf256_reduce(dst, product);
}

TARGET void bf256_mul_inplace(bf256_t* lhs, const bf256_t* rhs) {
  bf256_mul(lhs, lhs, rhs);
}

TARGET void bf256_mul_64_inplace(bf256_t* lhs, bf64_t rhs) {
  const __m512i left  = _mm512_zextsi256_si512(lhs->values[0]);
  const __m512i right = _mm512_set1_epi64((long long)rhs);

  __m512i low, high;
  bf_limb_products(&low, &high, left, right);

  bf256_reduce(lhs, _mm512_xor_si512(low, bf_shift_1(high)));
}

TARGET void bf256_square(bf256_t* dst, const bf256_t* lhs) {
  const __m512i value = _mm512_zextsi256_si512(lhs->values[0]);
  const __m512i even  = _mm512_clmulepi64_epi128(value, value, 0x00);
  const __m512i odd   = _mm512_clmulepi64_epi128(value, value, 0x11);

  const __m512i product =
      _mm512_permutex2var_epi64(even, _mm512_setr_epi64(0, 1, 8, 9, 2, 3, 10, 11), odd);
  bf256_reduce(dst, product);
}

#if defined(FAEST_TESTS)
TARGET void bf256_sum_poly(bf256_t* dst, const bf256_t* xs) {
  __m256i acc = xs[256 - 1].values[0];
  for (unsigned int i = 256 - 1; i != 0; --i) {
    const __m256i carry     = bf_shift_1_256(_mm256_srli_epi64(acc, 63));
    const __mmask8 overflow = _mm256_cmplt_epi64_mask(acc, _mm256_setzero_si256()) >> 3;
    const __m256i fold      = _mm256_maskz_set1_epi64(overflow, BF256_MODULUS);
    const __m256i shifted   = _mm256_or_si256(_mm256_slli_epi64(acc, 1), carry);
    acc = _mm256_xor_si256(_mm256_xor_si256(shifted, fold), xs[i - 1].values[0]);
  }
  dst->values[0] = acc;
}
#endif

TARGET void bf256_sq_bit(bf256_t* out_tag, const bf256_t* in_tag) {
  bf256_add(&out_tag[7], &in_tag[6], &in_tag[7]);
  bf256_add(&out_tag[0], &in_tag[0], &in_tag[4]);
  bf256_add_inplace(&out_tag[0], &in_tag[6]);
  bf256_add(&out_tag[1], &in_tag[4], &out_tag[7]);
  bf256_add(&out_tag[2], &in_tag[1], &in_tag[5]);
  bf256_add(&out_tag[3], &out_tag[1], &in_tag[5]);
  bf256_add(&out_tag[4], &in_tag[2], &in_tag[4]);
  bf256_add_inplace(&out_tag[4], &in_tag[7]);
  bf256_add(&out_tag[5], &in_tag[5], &in_tag[6]);
  bf256_add(&out_tag[6], &in_tag[3], &in_tag[5]);
}

TARGET void bf384_mul_128_inplace(bf384_t* lhs, const bf128_t* rhs) {
  const __m512i right = _mm512_zextsi128_si512(rhs->values[0]);
  const __m512i left0 = lhs->values[0];

  __m512i low00, high00;
  bf_limb_products(&low00, &high00, left0, _mm512_permutexvar_epi64(_mm512_set1_epi64(0), right));

  __m512i low01, high01;
  bf_limb_products(&low01, &high01, left0, _mm512_permutexvar_epi64(_mm512_set1_epi64(1), right));

  __m512i product0       = low00;
  const __m512i middle01 = _mm512_xor_si512(high00, low01);
  product0               = _mm512_xor_si512(product0, bf_shift_1(middle01));
  product0               = _mm512_xor_si512(product0, bf_shift_2(high01));
  bf384_reduce(lhs, product0);
}

TARGET void bf576_mul_192_inplace(bf576_t* lhs, const bf192_t* rhs) {
  const __m512i right = _mm512_zextsi256_si512(rhs->values[0]);
  const __m512i left0 = lhs->values[0];
  const __m512i left1 = lhs->values[1];

  __m512i low00, high00;
  bf_limb_products(&low00, &high00, left0, _mm512_permutexvar_epi64(_mm512_set1_epi64(0), right));

  __m512i low01, high01;
  bf_limb_products(&low01, &high01, left0, _mm512_permutexvar_epi64(_mm512_set1_epi64(1), right));

  __m512i low02, high02;
  bf_limb_products(&low02, &high02, left0, _mm512_permutexvar_epi64(_mm512_set1_epi64(2), right));

  __m512i low10, high10;
  bf_limb_products(&low10, &high10, left1, _mm512_permutexvar_epi64(_mm512_set1_epi64(0), right));

  __m512i low11, high11;
  bf_limb_products(&low11, &high11, left1, _mm512_permutexvar_epi64(_mm512_set1_epi64(1), right));

  __m512i low12, high12;
  bf_limb_products(&low12, &high12, left1, _mm512_permutexvar_epi64(_mm512_set1_epi64(2), right));

  __m512i product0       = low00;
  const __m512i middle01 = _mm512_xor_si512(high00, low01);
  product0               = _mm512_xor_si512(product0, bf_shift_1(middle01));
  const __m512i middle02 = _mm512_xor_si512(high01, low02);
  product0               = _mm512_xor_si512(product0, bf_shift_2(middle02));
  product0               = _mm512_xor_si512(product0, bf_shift_3(high02));
  __m512i product1       = low10;
  const __m512i middle11 = _mm512_xor_si512(high10, low11);
  product1               = _mm512_xor_si512(product1, bf_shift_1(middle11));
  const __m512i middle12 = _mm512_xor_si512(high11, low12);
  product1               = _mm512_xor_si512(product1, bf_shift_2(middle12));
  product1               = _mm512_xor_si512(product1, bf_shift_3(high12));
  product1               = _mm512_xor_si512(product1, bf_high_1(middle01));
  product1               = _mm512_xor_si512(product1, bf_high_2(middle02));
  product1               = _mm512_xor_si512(product1, bf_high_3(high02));
  bf576_reduce(lhs, product0, product1);
}

TARGET void bf768_mul_256_inplace(bf768_t* lhs, const bf256_t* rhs) {
  const __m512i right = _mm512_zextsi256_si512(rhs->values[0]);
  const __m512i left0 = lhs->values[0];
  const __m512i left1 = lhs->values[1];

  __m512i low00, high00;
  bf_limb_products(&low00, &high00, left0, _mm512_permutexvar_epi64(_mm512_set1_epi64(0), right));

  __m512i low01, high01;
  bf_limb_products(&low01, &high01, left0, _mm512_permutexvar_epi64(_mm512_set1_epi64(1), right));

  __m512i low02, high02;
  bf_limb_products(&low02, &high02, left0, _mm512_permutexvar_epi64(_mm512_set1_epi64(2), right));

  __m512i low03, high03;
  bf_limb_products(&low03, &high03, left0, _mm512_permutexvar_epi64(_mm512_set1_epi64(3), right));

  __m512i low10, high10;
  bf_limb_products(&low10, &high10, left1, _mm512_permutexvar_epi64(_mm512_set1_epi64(0), right));

  __m512i low11, high11;
  bf_limb_products(&low11, &high11, left1, _mm512_permutexvar_epi64(_mm512_set1_epi64(1), right));

  __m512i low12, high12;
  bf_limb_products(&low12, &high12, left1, _mm512_permutexvar_epi64(_mm512_set1_epi64(2), right));

  __m512i low13, high13;
  bf_limb_products(&low13, &high13, left1, _mm512_permutexvar_epi64(_mm512_set1_epi64(3), right));

  __m512i product0       = low00;
  const __m512i middle01 = _mm512_xor_si512(high00, low01);
  product0               = _mm512_xor_si512(product0, bf_shift_1(middle01));
  const __m512i middle02 = _mm512_xor_si512(high01, low02);
  product0               = _mm512_xor_si512(product0, bf_shift_2(middle02));
  const __m512i middle03 = _mm512_xor_si512(high02, low03);
  product0               = _mm512_xor_si512(product0, bf_shift_3(middle03));
  product0               = _mm512_xor_si512(product0, bf_shift_4(high03));
  __m512i product1       = low10;
  const __m512i middle11 = _mm512_xor_si512(high10, low11);
  product1               = _mm512_xor_si512(product1, bf_shift_1(middle11));
  const __m512i middle12 = _mm512_xor_si512(high11, low12);
  product1               = _mm512_xor_si512(product1, bf_shift_2(middle12));
  const __m512i middle13 = _mm512_xor_si512(high12, low13);
  product1               = _mm512_xor_si512(product1, bf_shift_3(middle13));
  product1               = _mm512_xor_si512(product1, bf_shift_4(high13));
  product1               = _mm512_xor_si512(product1, bf_high_1(middle01));
  product1               = _mm512_xor_si512(product1, bf_high_2(middle02));
  product1               = _mm512_xor_si512(product1, bf_high_3(middle03));
  product1               = _mm512_xor_si512(product1, bf_high_4(high03));
  bf768_reduce(lhs, product0, product1);
}

#endif
