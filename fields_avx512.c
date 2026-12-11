/*
 *  SPDX-License-Identifier: MIT
 */

#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "fields.h"
#include "fields_bf64.h"

#if FAEST_FIELDS == FAEST_FIELDS_USE_AVX512
#define TARGET ATTR_TARGET_AVX512F ATTR_TARGET_VPCLMULQDQ

TARGET ATTR_CONST ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint64_t
bf_word(__m512i value, unsigned int lane) {
  return (uint64_t)_mm_cvtsi128_si64(
      _mm512_castsi512_si128(_mm512_permutexvar_epi64(_mm512_set1_epi64(lane), value)));
}

// Multiply all eight limbs by the same 64-bit polynomial. VPCLMULQDQ computes
// four independent products per instruction; interleave their low/high limbs.
TARGET static inline void bf_limb_products(__m512i* low, __m512i* high, __m512i lhs, __m512i rhs) {
  const __m512i even = _mm512_clmulepi64_epi128(lhs, rhs, 0x00);
  const __m512i odd  = _mm512_clmulepi64_epi128(lhs, rhs, 0x01);
  *low  = _mm512_permutex2var_epi64(even, _mm512_setr_epi64(0, 8, 2, 10, 4, 12, 6, 14), odd);
  *high = _mm512_permutex2var_epi64(even, _mm512_setr_epi64(1, 9, 3, 11, 5, 13, 7, 15), odd);
}

// Accumulate a register starting at the given limb offset. The second input
// register is only partially occupied, so its shifted product fits in product[1].
TARGET static inline void bf_accumulate(__m512i* product, __m512i value, unsigned int offset,
                                        unsigned int block) {
  const __m512i indices =
      _mm512_sub_epi64(_mm512_setr_epi64(0, 1, 2, 3, 4, 5, 6, 7), _mm512_set1_epi64(offset));
  const __mmask8 carry_mask = (__mmask8)((1u << offset) - 1);
  product[block]            = _mm512_xor_si512(
      product[block], _mm512_maskz_permutexvar_epi64((__mmask8)~carry_mask, indices, value));
  if (block == 0) {
    product[1] =
        _mm512_xor_si512(product[1], _mm512_maskz_permutexvar_epi64(carry_mask, indices, value));
  }
}

TARGET static inline void bf_reduce(__m512i* dst, const __m512i* product, unsigned int words,
                                    unsigned int upper_words, uint64_t modulus) {
  // The upper part has at most four limbs, even for the extension fields.
  const __m512i indices =
      _mm512_add_epi64(_mm512_setr_epi64(0, 1, 2, 3, 4, 5, 6, 7), _mm512_set1_epi64(words));
  const __m512i upper = _mm512_maskz_permutex2var_epi64((__mmask8)((1u << upper_words) - 1),
                                                        product[0], indices, product[1]);
  const __m512i mod   = _mm512_set1_epi64((long long)modulus);
  __m512i low, high;
  bf_limb_products(&low, &high, upper, mod);
  const __m512i carry =
      _mm512_maskz_permutexvar_epi64(0xfe, _mm512_setr_epi64(0, 0, 1, 2, 3, 4, 5, 6), high);
  const __m512i folded = _mm512_xor_si512(low, carry);

  // Folding can overflow the small fields by at most deg(modulus) bits. A
  // second carryless multiply fits entirely into the first limb.
  const __m512i overflow =
      words < 8 ? _mm512_set1_epi64((long long)bf_word(folded, words)) : _mm512_setzero_si512();
  const __m512i folded_twice =
      _mm512_maskz_mov_epi64(0x01, _mm512_clmulepi64_epi128(overflow, mod, 0x00));
  const __m512i result = _mm512_xor_si512(product[0], _mm512_xor_si512(folded, folded_twice));
  dst[0] = _mm512_maskz_mov_epi64((__mmask8)((1u << (words < 8 ? words : 8)) - 1), result);
  if (words > 8) {
    dst[1] = _mm512_maskz_mov_epi64((__mmask8)((1u << (words - 8)) - 1), product[1]);
  }
}

TARGET static inline void bf_multiply(__m512i* dst, const __m512i* lhs, const __m512i* rhs,
                                      unsigned int words, unsigned int rhs_words,
                                      uint64_t modulus) {
  __m512i product[2] = {_mm512_setzero_si512(), _mm512_setzero_si512()};
  for (unsigned int j = 0; j != rhs_words; ++j) {
    const __m512i right = _mm512_permutexvar_epi64(_mm512_set1_epi64(j), rhs[0]);
    for (unsigned int i = 0; i < words; i += 8) {
      __m512i low, high;
      bf_limb_products(&low, &high, lhs[i / 8], right);
      bf_accumulate(product, low, j, i / 8);
      bf_accumulate(product, high, j + 1, i / 8);
    }
  }
  bf_reduce(dst, product, words, rhs_words, modulus);
}

TARGET static inline void bf_square(__m512i* dst, __m512i lhs, unsigned int words,
                                    uint64_t modulus) {
  // Cross terms cancel in characteristic two. Interleave the four independent
  // squares of even and odd limbs into the unreduced polynomial.
  const __m512i even       = _mm512_clmulepi64_epi128(lhs, lhs, 0x00);
  const __m512i odd        = _mm512_clmulepi64_epi128(lhs, lhs, 0x11);
  const __m512i product[2] = {
      _mm512_permutex2var_epi64(even, _mm512_setr_epi64(0, 1, 8, 9, 2, 3, 10, 11), odd),
      _mm512_setzero_si512()};
  bf_reduce(dst, product, words, words, modulus);
}

// GF(2^128) implementation

TARGET void bf128_mul_bit_8(bf128_t* dst, const bf128_t* lhs, uint8_t rhs) {
  const __m512i value = _mm512_zextsi128_si512(lhs->values[0]);
  for (unsigned int i = 0; i != 8; ++i) {
    dst[i].values[0] =
        _mm512_castsi512_si128(_mm512_maskz_mov_epi64((__mmask8) - (int)((rhs >> i) & 1u), value));
  }
}

TARGET void bf128_mul(bf128_t* dst, const bf128_t* lhs, const bf128_t* rhs) {
  const __m512i left  = _mm512_zextsi128_si512(lhs->values[0]);
  const __m512i right = _mm512_zextsi128_si512(rhs->values[0]);
  __m512i result;
  bf_multiply(&result, &left, &right, 2, 2, BF128_MODULUS);
  dst->values[0] = _mm512_castsi512_si128(result);
}

TARGET void bf128_mul_inplace(bf128_t* lhs, const bf128_t* rhs) {
  bf128_mul(lhs, lhs, rhs);
}

TARGET void bf128_mul_64_inplace(bf128_t* lhs, bf64_t rhs) {
  const __m512i right = _mm512_maskz_set1_epi64(0x01, (long long)rhs);
  const __m512i left  = _mm512_zextsi128_si512(lhs->values[0]);
  __m512i result;
  bf_multiply(&result, &left, &right, 2, 1, BF128_MODULUS);
  lhs->values[0] = _mm512_castsi512_si128(result);
}

TARGET void bf128_square(bf128_t* dst, const bf128_t* lhs) {
  __m512i result;
  bf_square(&result, _mm512_zextsi128_si512(lhs->values[0]), 2, BF128_MODULUS);
  dst->values[0] = _mm512_castsi512_si128(result);
}

#if defined(FAEST_TESTS)
TARGET void bf128_sum_poly(bf128_t* dst, const bf128_t* xs) {
  bf128_t acc = xs[128 - 1];
  for (unsigned int i = 1; i != 128; ++i) {
    const __m512i value   = _mm512_zextsi128_si512(acc.values[0]);
    const __m512i carries = _mm512_maskz_permutexvar_epi64(
        0xfe, _mm512_setr_epi64(0, 0, 1, 2, 3, 4, 5, 6), _mm512_srli_epi64(value, 63));
    const uint64_t overflow = bf_word(value, 1) >> 63;
    const __m512i folded    = _mm512_maskz_set1_epi64(0x01, (long long)(BF128_MODULUS & -overflow));
    acc.values[0]           = _mm512_castsi512_si128(_mm512_maskz_mov_epi64(
        0x03, _mm512_xor_si512(_mm512_or_si512(_mm512_slli_epi64(value, 1), carries), folded)));
    bf128_add_inplace(&acc, &xs[128 - 1 - i]);
  }
  *dst = acc;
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
  const __m512i value = _mm512_zextsi256_si512(lhs->values[0]);
  for (unsigned int i = 0; i != 8; ++i) {
    dst[i].values[0] =
        _mm512_castsi512_si256(_mm512_maskz_mov_epi64((__mmask8) - (int)((rhs >> i) & 1u), value));
  }
}

TARGET void bf192_mul(bf192_t* dst, const bf192_t* lhs, const bf192_t* rhs) {
  const __m512i left  = _mm512_zextsi256_si512(lhs->values[0]);
  const __m512i right = _mm512_zextsi256_si512(rhs->values[0]);
  __m512i result;
  bf_multiply(&result, &left, &right, 3, 3, BF192_MODULUS);
  dst->values[0] = _mm512_castsi512_si256(result);
}

TARGET void bf192_mul_inplace(bf192_t* lhs, const bf192_t* rhs) {
  bf192_mul(lhs, lhs, rhs);
}

TARGET void bf192_mul_64_inplace(bf192_t* lhs, bf64_t rhs) {
  const __m512i right = _mm512_maskz_set1_epi64(0x01, (long long)rhs);
  const __m512i left  = _mm512_zextsi256_si512(lhs->values[0]);
  __m512i result;
  bf_multiply(&result, &left, &right, 3, 1, BF192_MODULUS);
  lhs->values[0] = _mm512_castsi512_si256(result);
}

TARGET void bf192_square(bf192_t* dst, const bf192_t* lhs) {
  __m512i result;
  bf_square(&result, _mm512_zextsi256_si512(lhs->values[0]), 3, BF192_MODULUS);
  dst->values[0] = _mm512_castsi512_si256(result);
}

#if defined(FAEST_TESTS)
TARGET void bf192_sum_poly(bf192_t* dst, const bf192_t* xs) {
  bf192_t acc = xs[192 - 1];
  for (unsigned int i = 1; i != 192; ++i) {
    const __m512i value   = _mm512_zextsi256_si512(acc.values[0]);
    const __m512i carries = _mm512_maskz_permutexvar_epi64(
        0xfe, _mm512_setr_epi64(0, 0, 1, 2, 3, 4, 5, 6), _mm512_srli_epi64(value, 63));
    const uint64_t overflow = bf_word(value, 2) >> 63;
    const __m512i folded    = _mm512_maskz_set1_epi64(0x01, (long long)(BF192_MODULUS & -overflow));
    acc.values[0]           = _mm512_castsi512_si256(_mm512_maskz_mov_epi64(
        0x07, _mm512_xor_si512(_mm512_or_si512(_mm512_slli_epi64(value, 1), carries), folded)));
    bf192_add_inplace(&acc, &xs[192 - 1 - i]);
  }
  *dst = acc;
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
  const __m512i value = _mm512_zextsi256_si512(lhs->values[0]);
  for (unsigned int i = 0; i != 8; ++i) {
    dst[i].values[0] =
        _mm512_castsi512_si256(_mm512_maskz_mov_epi64((__mmask8) - (int)((rhs >> i) & 1u), value));
  }
}

TARGET void bf256_mul(bf256_t* dst, const bf256_t* lhs, const bf256_t* rhs) {
  const __m512i left  = _mm512_zextsi256_si512(lhs->values[0]);
  const __m512i right = _mm512_zextsi256_si512(rhs->values[0]);
  __m512i result;
  bf_multiply(&result, &left, &right, 4, 4, BF256_MODULUS);
  dst->values[0] = _mm512_castsi512_si256(result);
}

TARGET void bf256_mul_inplace(bf256_t* lhs, const bf256_t* rhs) {
  bf256_mul(lhs, lhs, rhs);
}

TARGET void bf256_mul_64_inplace(bf256_t* lhs, bf64_t rhs) {
  const __m512i right = _mm512_maskz_set1_epi64(0x01, (long long)rhs);
  const __m512i left  = _mm512_zextsi256_si512(lhs->values[0]);
  __m512i result;
  bf_multiply(&result, &left, &right, 4, 1, BF256_MODULUS);
  lhs->values[0] = _mm512_castsi512_si256(result);
}

TARGET void bf256_square(bf256_t* dst, const bf256_t* lhs) {
  __m512i result;
  bf_square(&result, _mm512_zextsi256_si512(lhs->values[0]), 4, BF256_MODULUS);
  dst->values[0] = _mm512_castsi512_si256(result);
}

#if defined(FAEST_TESTS)
TARGET void bf256_sum_poly(bf256_t* dst, const bf256_t* xs) {
  bf256_t acc = xs[256 - 1];
  for (unsigned int i = 1; i != 256; ++i) {
    const __m512i value   = _mm512_zextsi256_si512(acc.values[0]);
    const __m512i carries = _mm512_maskz_permutexvar_epi64(
        0xfe, _mm512_setr_epi64(0, 0, 1, 2, 3, 4, 5, 6), _mm512_srli_epi64(value, 63));
    const uint64_t overflow = bf_word(value, 3) >> 63;
    const __m512i folded    = _mm512_maskz_set1_epi64(0x01, (long long)(BF256_MODULUS & -overflow));
    acc.values[0]           = _mm512_castsi512_si256(_mm512_maskz_mov_epi64(
        0x0f, _mm512_xor_si512(_mm512_or_si512(_mm512_slli_epi64(value, 1), carries), folded)));
    bf256_add_inplace(&acc, &xs[256 - 1 - i]);
  }
  *dst = acc;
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
  bf_multiply(lhs->values, lhs->values, &right, 6, 2, BF384_MODULUS);
}

TARGET void bf576_mul_192_inplace(bf576_t* lhs, const bf192_t* rhs) {
  const __m512i right = _mm512_zextsi256_si512(rhs->values[0]);
  bf_multiply(lhs->values, lhs->values, &right, 9, 3, BF576_MODULUS);
}

TARGET void bf768_mul_256_inplace(bf768_t* lhs, const bf256_t* rhs) {
  const __m512i right = _mm512_zextsi256_si512(rhs->values[0]);
  bf_multiply(lhs->values, lhs->values, &right, 12, 4, BF768_MODULUS);
}

#endif
