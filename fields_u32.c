/*
 *  SPDX-License-Identifier: MIT
 */

#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "fields.h"
#include "fields_bf64.h"

#include "utils.h"

#if FAEST_FIELDS == FAEST_FIELDS_USE_U32
#define bf64_get_bit(value, bit) ((((uint64_t)(value)) >> (bit)) & UINT64_C(1))

// Square a 32-bit polynomial over GF(2) by inserting a zero between each pair of input bits.
static inline void bf_square_expand(uint32_t* dst, uint32_t value) {
  uint32_t low  = value & UINT32_C(0xffff);
  uint32_t high = value >> 16;

  low        = (low | (low << 8)) & UINT32_C(0x00ff00ff);
  high       = (high | (high << 8)) & UINT32_C(0x00ff00ff);
  low        = (low | (low << 4)) & UINT32_C(0x0f0f0f0f);
  high       = (high | (high << 4)) & UINT32_C(0x0f0f0f0f);
  low        = (low | (low << 2)) & UINT32_C(0x33333333);
  high       = (high | (high << 2)) & UINT32_C(0x33333333);
  *dst       = (low | (low << 1)) & UINT32_C(0x55555555);
  *(dst + 1) = (high | (high << 1)) & UINT32_C(0x55555555);
}

// Reduce the upper half of a squared field element modulo X^(32*4) + X^7 + X^2 + X + 1.
static void bf_square_reduce_7_2_1_4(uint32_t* square) {
  for (unsigned int i = 2 * 4; i-- > 4;) {
    const uint32_t high    = square[i];
    const unsigned int low = i - 4;

    square[i] = 0;
    square[low] ^= high ^ (high << 1) ^ (high << 2) ^ (high << 7);
    square[low + 1] ^= (high >> 31) ^ (high >> 30) ^ (high >> 25);
  }
}

// Reduce the upper half of a squared field element modulo X^(32*6) + X^7 + X^2 + X + 1.
static void bf_square_reduce_7_2_1_6(uint32_t* square) {
  for (unsigned int i = 2 * 6; i-- > 6;) {
    const uint32_t high    = square[i];
    const unsigned int low = i - 6;

    square[i] = 0;
    square[low] ^= high ^ (high << 1) ^ (high << 2) ^ (high << 7);
    square[low + 1] ^= (high >> 31) ^ (high >> 30) ^ (high >> 25);
  }
}

// Reduce the upper half of a squared field element modulo X^(32*8) + X^10 + X^5 + X^2 + 1.
static void bf_square_reduce_10_5_2(uint32_t* square) {
  for (unsigned int i = 2 * 8; i-- > 8;) {
    const uint32_t high    = square[i];
    const unsigned int low = i - 8;

    square[i] = 0;
    square[low] ^= high ^ (high << 2) ^ (high << 5) ^ (high << 10);
    square[low + 1] ^= (high >> 30) ^ (high >> 27) ^ (high >> 22);
  }
}

#if !defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
// Carryless multiplication using integer products with three-bit holes, as described in
// https://www.bearssl.org/constanttime.html#ghash-for-gcm.
ATTR_CONST static inline uint32_t bf_clmul_low(uint32_t lhs, uint32_t rhs) {
  const uint32_t mask = UINT32_C(0x11111111);
  uint32_t left[4], right[4];
  for (unsigned int i = 0; i < 4; ++i) {
    left[i]  = lhs & (mask << i);
    right[i] = rhs & (mask << i);
  }

  uint32_t result = 0;
  for (unsigned int lane = 0; lane < 4; ++lane) {
    uint32_t product = 0;
    for (unsigned int i = 0; i < 4; ++i) {
      product ^= left[i] * right[(lane - i) & 3u];
    }
    result |= product & (mask << lane);
  }
  return result;
}

ATTR_CONST static inline uint32_t bf_reverse_bits(uint32_t value) {
#if __has_builtin(__builtin_bitreverse32)
  return __builtin_bitreverse32(value);
#else
  value = ((value >> 1) & UINT32_C(0x55555555)) | ((value & UINT32_C(0x55555555)) << 1);
  value = ((value >> 2) & UINT32_C(0x33333333)) | ((value & UINT32_C(0x33333333)) << 2);
  value = ((value >> 4) & UINT32_C(0x0f0f0f0f)) | ((value & UINT32_C(0x0f0f0f0f)) << 4);
  value = ((value >> 8) & UINT32_C(0x00ff00ff)) | ((value & UINT32_C(0x00ff00ff)) << 8);
  value = ((value >> 16) & UINT32_C(0x0000ffff)) | ((value & UINT32_C(0x0000ffff)) << 16);
  return value;
#endif
}

static inline void bf_clmul(uint32_t* dst, uint32_t lhs, uint32_t rhs) {
  dst[0] = bf_clmul_low(lhs, rhs);
  dst[1] = bf_reverse_bits(bf_clmul_low(bf_reverse_bits(lhs), bf_reverse_bits(rhs))) >> 1;
}

static inline void bf_poly_mul_2(uint32_t* dst, const uint32_t* lhs, const uint32_t* rhs) {
  uint32_t middle[2];
  bf_clmul(dst, lhs[0], rhs[0]);
  bf_clmul(dst + 2, lhs[1], rhs[1]);
  bf_clmul(middle, lhs[0] ^ lhs[1], rhs[0] ^ rhs[1]);
  middle[0] ^= dst[0] ^ dst[2];
  middle[1] ^= dst[1] ^ dst[3];
  dst[1] ^= middle[0];
  dst[2] ^= middle[1];
}

static inline void bf_poly_mul_3(uint32_t* dst, const uint32_t* lhs, const uint32_t* rhs) {
  uint32_t diagonal[6];
  for (unsigned int i = 0; i < 3; ++i) {
    bf_clmul(diagonal + 2 * i, lhs[i], rhs[i]);
  }
  memcpy(dst, diagonal, sizeof(diagonal));
  for (unsigned int i = 0; i < 3; ++i) {
    for (unsigned int j = i + 1; j < 3; ++j) {
      uint32_t cross[2];
      bf_clmul(cross, lhs[i] ^ lhs[j], rhs[i] ^ rhs[j]);
      dst[i + j] ^= cross[0] ^ diagonal[2 * i] ^ diagonal[2 * j];
      dst[i + j + 1] ^= cross[1] ^ diagonal[2 * i + 1] ^ diagonal[2 * j + 1];
    }
  }
}

static inline void bf_poly_mul_4(uint32_t* dst, const uint32_t* lhs, const uint32_t* rhs) {
  uint32_t left[2], right[2], middle[4];
  for (unsigned int i = 0; i < 2; ++i) {
    left[i]  = lhs[i] ^ lhs[i + 2];
    right[i] = rhs[i] ^ rhs[i + 2];
  }
  bf_poly_mul_2(dst, lhs, rhs);
  bf_poly_mul_2(dst + 4, lhs + 2, rhs + 2);
  bf_poly_mul_2(middle, left, right);
  for (unsigned int i = 0; i < 4; ++i) {
    middle[i] ^= dst[i] ^ dst[i + 4];
  }
  for (unsigned int i = 0; i < 4; ++i) {
    dst[i + 2] ^= middle[i];
  }
}

static inline void bf_poly_mul_6(uint32_t* dst, const uint32_t* lhs, const uint32_t* rhs) {
  uint32_t left[3], right[3], middle[6];
  for (unsigned int i = 0; i < 3; ++i) {
    left[i]  = lhs[i] ^ lhs[i + 3];
    right[i] = rhs[i] ^ rhs[i + 3];
  }
  bf_poly_mul_3(dst, lhs, rhs);
  bf_poly_mul_3(dst + 6, lhs + 3, rhs + 3);
  bf_poly_mul_3(middle, left, right);
  for (unsigned int i = 0; i < 6; ++i) {
    middle[i] ^= dst[i] ^ dst[i + 6];
  }
  for (unsigned int i = 0; i < 6; ++i) {
    dst[i + 3] ^= middle[i];
  }
}

static inline void bf_poly_mul_8(uint32_t* dst, const uint32_t* lhs, const uint32_t* rhs) {
  uint32_t left[4], right[4], middle[8];
  for (unsigned int i = 0; i < 4; ++i) {
    left[i]  = lhs[i] ^ lhs[i + 4];
    right[i] = rhs[i] ^ rhs[i + 4];
  }
  bf_poly_mul_4(dst, lhs, rhs);
  bf_poly_mul_4(dst + 8, lhs + 4, rhs + 4);
  bf_poly_mul_4(middle, left, right);
  for (unsigned int i = 0; i < 8; ++i) {
    middle[i] ^= dst[i] ^ dst[i + 8];
  }
  for (unsigned int i = 0; i < 8; ++i) {
    dst[i + 4] ^= middle[i];
  }
}

#endif

ATTR_ALWAYS_INLINE static inline void bf_select_if(uint32_t* dst, const uint32_t* src,
                                                   uint32_t selection_bit, size_t len) {
#if defined(__clang__) &&                                                                          \
    (defined(__x86_64__) || defined(__i386__) || defined(_M_X64) || defined(_M_IX86))
  uint32_t mask = selection_bit;
  __asm__ volatile("test{ %[len], %[len]| %[len], %[len]}\n\t"
                   "jz .Lbf_select_done%=\n\t"
                   "neg{l %[mask]| %[mask]}\n\t"
                   ".Lbf_select_loop%=:\n\t"
                   "mov{l (%[src]), %%eax| eax, DWORD PTR [%[src]]}\n\t"
                   "and{l %[mask], %%eax| eax, %[mask]}\n\t"
                   "mov{l %%eax, (%[dst])| DWORD PTR [%[dst]], eax}\n\t"
                   "add{ $4, %[src]| %[src], 4}\n\t"
                   "add{ $4, %[dst]| %[dst], 4}\n\t"
                   "dec %[len]\n\t"
                   "jnz .Lbf_select_loop%=\n\t"
                   ".Lbf_select_done%=:"
                   : [dst] "+&r"(dst), [src] "+&r"(src), [mask] "+&r"(mask), [len] "+&r"(len)
                   :
                   : "eax", "cc", "memory");
#else
#if defined(__clang__)
  __asm__("" : "+r"(selection_bit));
#endif
  const uint32_t mask = -selection_bit;
  for (size_t i = 0; i != len; ++i) {
    dst[i] = src[i] & mask;
  }
#endif
}

ATTR_ALWAYS_INLINE static inline void bf128_select_if(bf128_t* dst, const bf128_t* lhs,
                                                      uint32_t selection_bit) {
  bf_select_if(dst->values, lhs->values, selection_bit, ARRAY_SIZE(lhs->values));
}

#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL) || defined(FAEST_TESTS)
static inline void bf128_shift_left_1(bf128_t* value) {
  for (unsigned int i = ARRAY_SIZE(value->values) - 1; i; --i) {
    value->values[i] = (value->values[i] << 1) | (value->values[i - 1] >> 31);
  }
  value->values[0] = value->values[0] << 1;
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint32_t
bf128_get_bit(const bf128_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 32;
  const unsigned int bit_idx  = bit % 32;

  return (value->values[byte_idx] >> bit_idx) & UINT32_C(1);
}

#endif

void bf128_mul(bf128_t* dst, const bf128_t* lhs, const bf128_t* rhs) {
#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
  bf128_t tmp;
  bf128_copy(&tmp, lhs);
  bf128_select_if(dst, lhs, bf128_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 128; ++idx) {
    const uint32_t selection_bit = bf128_get_bit(&tmp, 128 - 1);
    bf128_shift_left_1(&tmp);
    tmp.values[0] ^= ct_select_if_u32(BF128_MODULUS, selection_bit);

    bf128_t tmp1;
    bf128_select_if(&tmp1, &tmp, bf128_get_bit(rhs, idx));
    bf128_add_inplace(dst, &tmp1);
  }
#else
  uint32_t product[8];
  bf_poly_mul_4(product, lhs->values, rhs->values);

  // Reduce modulo X^128 + X^7 + X^2 + X^1 + 1.
  for (unsigned int i = 8; i-- > 4;) {
    const uint32_t high    = product[i];
    const unsigned int low = i - 4;
    product[i]             = 0;
    product[low] ^= high ^ (high << 1) ^ (high << 2) ^ (high << 7);
    product[low + 1] ^= (high >> 31) ^ (high >> 30) ^ (high >> 25);
  }
  memcpy(dst->values, product, sizeof(dst->values));
#endif
}

void bf128_square(bf128_t* dst, const bf128_t* lhs) {
  ATTR_ALIGNED(16) uint32_t square[8];
  for (unsigned int i = 0; i != 4; ++i) {
    bf_square_expand(square + 2 * i, lhs->values[i]);
  }
  bf_square_reduce_7_2_1_4(square);

  for (unsigned int i = 0; i != 4; ++i) {
    dst->values[i] = square[i];
  }
}

void bf128_mul_inplace(bf128_t* lhs, const bf128_t* rhs) {
#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
  bf128_t tmp;
  bf128_copy(&tmp, lhs);
  bf128_select_if(lhs, lhs, bf128_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 128; ++idx) {
    const uint32_t selection_bit = bf128_get_bit(&tmp, 128 - 1);
    bf128_shift_left_1(&tmp);
    tmp.values[0] ^= ct_select_if_u32(BF128_MODULUS, selection_bit);

    bf128_t tmp1;
    bf128_select_if(&tmp1, &tmp, bf128_get_bit(rhs, idx));
    bf128_add_inplace(lhs, &tmp1);
  }
#else
  bf128_mul(lhs, lhs, rhs);
#endif
}

void bf128_mul_64_inplace(bf128_t* lhs, bf64_t rhs) {
#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
  bf128_t tmp;
  bf128_copy(&tmp, lhs);
  bf128_select_if(lhs, lhs, bf64_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 64; ++idx) {
    const uint32_t selection_bit = bf128_get_bit(&tmp, 128 - 1);
    bf128_shift_left_1(&tmp);
    tmp.values[0] ^= ct_select_if_u32(BF128_MODULUS, selection_bit);

    bf128_t tmp1;
    bf128_select_if(&tmp1, &tmp, bf64_get_bit(rhs, idx));
    bf128_add_inplace(lhs, &tmp1);
  }
#else
  const uint32_t right[2] = {(uint32_t)rhs, (uint32_t)(rhs >> 32)};
  uint32_t product[6]     = {0};
  uint32_t block[4];
  for (unsigned int offset = 0; offset < 4; offset += 2) {
    bf_poly_mul_2(block, lhs->values + offset, right);
    for (unsigned int i = 0; i < 4; ++i) {
      product[offset + i] ^= block[i];
    }
  }

  // Reduce modulo X^128 + X^7 + X^2 + X^1 + 1.
  for (unsigned int i = 6; i-- > 4;) {
    const uint32_t high    = product[i];
    const unsigned int low = i - 4;
    product[i]             = 0;
    product[low] ^= high ^ (high << 1) ^ (high << 2) ^ (high << 7);
    product[low + 1] ^= (high >> 31) ^ (high >> 30) ^ (high >> 25);
  }
  memcpy(lhs->values, product, sizeof(lhs->values));
#endif
}

void bf128_mul_bit(bf128_t* dst, const bf128_t* lhs, uint8_t rhs) {
  bf128_select_if(dst, lhs, rhs & 1);
}

void bf128_mul_bit_8(bf128_t* dst, const bf128_t* lhs, uint8_t rhs) {
  bf128_t value;
  bf128_copy(&value, lhs);
  for (unsigned int i = 0; i != 8; ++i) {
    bf128_select_if(&dst[i], &value, (rhs >> i) & 1);
  }
}

#if defined(FAEST_TESTS)
static inline void bf128_dbl_inplace(bf128_t* lhs) {
  const uint32_t selection_bit = bf128_get_bit(lhs, 128 - 1);
  bf128_shift_left_1(lhs);
  lhs->values[0] ^= ct_select_if_u32(BF128_MODULUS, selection_bit);
}

void bf128_sum_poly(bf128_t* dst, const bf128_t* xs) {
  bf128_copy(dst, &xs[128 - 1]);
  for (size_t i = 1; i < 128; ++i) {
    bf128_dbl_inplace(dst);
    bf128_add_inplace(dst, &xs[128 - 1 - i]);
  }
}
#endif

ATTR_ALWAYS_INLINE static inline void bf192_select_if(bf192_t* dst, const bf192_t* lhs,
                                                      uint32_t selection_bit) {
  bf_select_if(dst->values, lhs->values, selection_bit, ARRAY_SIZE(lhs->values));
}

#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL) || defined(FAEST_TESTS)
static inline void bf192_shift_left_1(bf192_t* value) {
  for (unsigned int i = ARRAY_SIZE(value->values) - 1; i; --i) {
    value->values[i] = (value->values[i] << 1) | (value->values[i - 1] >> 31);
  }
  value->values[0] = value->values[0] << 1;
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint32_t
bf192_get_bit(const bf192_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 32;
  const unsigned int bit_idx  = bit % 32;

  return (value->values[byte_idx] >> bit_idx) & UINT32_C(1);
}

#endif

void bf192_mul(bf192_t* dst, const bf192_t* lhs, const bf192_t* rhs) {
#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
  bf192_t tmp;
  bf192_copy(&tmp, lhs);
  bf192_select_if(dst, lhs, bf192_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 192; ++idx) {
    const uint32_t selection_bit = bf192_get_bit(&tmp, 192 - 1);
    bf192_shift_left_1(&tmp);
    tmp.values[0] ^= ct_select_if_u32(BF192_MODULUS, selection_bit);

    bf192_t tmp1;
    bf192_select_if(&tmp1, &tmp, bf192_get_bit(rhs, idx));
    bf192_add_inplace(dst, &tmp1);
  }
#else
  uint32_t product[12];
  bf_poly_mul_6(product, lhs->values, rhs->values);

  // Reduce modulo X^192 + X^7 + X^2 + X^1 + 1.
  for (unsigned int i = 12; i-- > 6;) {
    const uint32_t high    = product[i];
    const unsigned int low = i - 6;
    product[i]             = 0;
    product[low] ^= high ^ (high << 1) ^ (high << 2) ^ (high << 7);
    product[low + 1] ^= (high >> 31) ^ (high >> 30) ^ (high >> 25);
  }
  memcpy(dst->values, product, sizeof(dst->values));
#endif
}

void bf192_square(bf192_t* dst, const bf192_t* lhs) {
  ATTR_ALIGNED(16) uint32_t square[12];
  for (unsigned int i = 0; i != 6; ++i) {
    bf_square_expand(square + 2 * i, lhs->values[i]);
  }
  bf_square_reduce_7_2_1_6(square);

  for (unsigned int i = 0; i != 6; ++i) {
    dst->values[i] = square[i];
  }
}

void bf192_mul_inplace(bf192_t* lhs, const bf192_t* rhs) {
#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
  bf192_t tmp;
  bf192_copy(&tmp, lhs);
  bf192_select_if(lhs, lhs, bf192_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 192; ++idx) {
    const uint32_t selection_bit = bf192_get_bit(&tmp, 192 - 1);
    bf192_shift_left_1(&tmp);
    tmp.values[0] ^= ct_select_if_u32(BF192_MODULUS, selection_bit);

    bf192_t tmp1;
    bf192_select_if(&tmp1, &tmp, bf192_get_bit(rhs, idx));
    bf192_add_inplace(lhs, &tmp1);
  }
#else
  bf192_mul(lhs, lhs, rhs);
#endif
}

void bf192_mul_64_inplace(bf192_t* lhs, bf64_t rhs) {
#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
  bf192_t tmp;
  bf192_copy(&tmp, lhs);
  bf192_select_if(lhs, lhs, bf64_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 64; ++idx) {
    const uint32_t selection_bit = bf192_get_bit(&tmp, 192 - 1);
    bf192_shift_left_1(&tmp);
    tmp.values[0] ^= ct_select_if_u32(BF192_MODULUS, selection_bit);

    bf192_t tmp1;
    bf192_select_if(&tmp1, &tmp, bf64_get_bit(rhs, idx));
    bf192_add_inplace(lhs, &tmp1);
  }
#else
  const uint32_t right[2] = {(uint32_t)rhs, (uint32_t)(rhs >> 32)};
  uint32_t product[8]     = {0};
  uint32_t block[4];
  for (unsigned int offset = 0; offset < 6; offset += 2) {
    bf_poly_mul_2(block, lhs->values + offset, right);
    for (unsigned int i = 0; i < 4; ++i) {
      product[offset + i] ^= block[i];
    }
  }

  // Reduce modulo X^192 + X^7 + X^2 + X^1 + 1.
  for (unsigned int i = 8; i-- > 6;) {
    const uint32_t high    = product[i];
    const unsigned int low = i - 6;
    product[i]             = 0;
    product[low] ^= high ^ (high << 1) ^ (high << 2) ^ (high << 7);
    product[low + 1] ^= (high >> 31) ^ (high >> 30) ^ (high >> 25);
  }
  memcpy(lhs->values, product, sizeof(lhs->values));
#endif
}

void bf192_mul_bit(bf192_t* dst, const bf192_t* lhs, uint8_t rhs) {
  bf192_select_if(dst, lhs, rhs & 1);
}

void bf192_mul_bit_8(bf192_t* dst, const bf192_t* lhs, uint8_t rhs) {
  bf192_t value;
  bf192_copy(&value, lhs);
  for (unsigned int i = 0; i != 8; ++i) {
    bf192_select_if(&dst[i], &value, (rhs >> i) & 1);
  }
}

#if defined(FAEST_TESTS)
static inline void bf192_dbl_inplace(bf192_t* lhs) {
  const uint32_t selection_bit = bf192_get_bit(lhs, 192 - 1);
  bf192_shift_left_1(lhs);
  lhs->values[0] ^= ct_select_if_u32(BF192_MODULUS, selection_bit);
}

void bf192_sum_poly(bf192_t* dst, const bf192_t* xs) {
  bf192_copy(dst, &xs[192 - 1]);
  for (size_t i = 1; i < 192; ++i) {
    bf192_dbl_inplace(dst);
    bf192_add_inplace(dst, &xs[192 - 1 - i]);
  }
}
#endif

ATTR_ALWAYS_INLINE static inline void bf256_select_if(bf256_t* dst, const bf256_t* lhs,
                                                      uint32_t selection_bit) {
  bf_select_if(dst->values, lhs->values, selection_bit, ARRAY_SIZE(lhs->values));
}

#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL) || defined(FAEST_TESTS)
static inline void bf256_shift_left_1(bf256_t* value) {
  for (unsigned int i = ARRAY_SIZE(value->values) - 1; i; --i) {
    value->values[i] = (value->values[i] << 1) | (value->values[i - 1] >> 31);
  }
  value->values[0] = value->values[0] << 1;
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint32_t
bf256_get_bit(const bf256_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 32;
  const unsigned int bit_idx  = bit % 32;

  return (value->values[byte_idx] >> bit_idx) & UINT32_C(1);
}
#endif

void bf256_mul(bf256_t* dst, const bf256_t* lhs, const bf256_t* rhs) {
#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
  bf256_t tmp;
  bf256_copy(&tmp, lhs);
  bf256_select_if(dst, lhs, bf256_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 256; ++idx) {
    const uint32_t selection_bit = bf256_get_bit(&tmp, 256 - 1);
    bf256_shift_left_1(&tmp);
    tmp.values[0] ^= ct_select_if_u32(BF256_MODULUS, selection_bit);

    bf256_t tmp1;
    bf256_select_if(&tmp1, &tmp, bf256_get_bit(rhs, idx));
    bf256_add_inplace(dst, &tmp1);
  }
#else
  uint32_t product[16];
  bf_poly_mul_8(product, lhs->values, rhs->values);

  // Reduce modulo X^256 + X^10 + X^5 + X^2 + 1.
  for (unsigned int i = 16; i-- > 8;) {
    const uint32_t high    = product[i];
    const unsigned int low = i - 8;
    product[i]             = 0;
    product[low] ^= high ^ (high << 2) ^ (high << 5) ^ (high << 10);
    product[low + 1] ^= (high >> 30) ^ (high >> 27) ^ (high >> 22);
  }
  memcpy(dst->values, product, sizeof(dst->values));
#endif
}

void bf256_square(bf256_t* dst, const bf256_t* lhs) {
  ATTR_ALIGNED(16) uint32_t square[16];
  for (unsigned int i = 0; i != 8; ++i) {
    bf_square_expand(square + 2 * i, lhs->values[i]);
  }
  bf_square_reduce_10_5_2(square);

  for (unsigned int i = 0; i != 8; ++i) {
    dst->values[i] = square[i];
  }
}

void bf256_mul_inplace(bf256_t* lhs, const bf256_t* rhs) {
#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
  bf256_t tmp;
  bf256_copy(&tmp, lhs);
  bf256_select_if(lhs, lhs, bf256_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 256; ++idx) {
    const uint32_t selection_bit = bf256_get_bit(&tmp, 256 - 1);
    bf256_shift_left_1(&tmp);
    tmp.values[0] ^= ct_select_if_u32(BF256_MODULUS, selection_bit);

    bf256_t tmp1;
    bf256_select_if(&tmp1, &tmp, bf256_get_bit(rhs, idx));
    bf256_add_inplace(lhs, &tmp1);
  }
#else
  bf256_mul(lhs, lhs, rhs);
#endif
}

void bf256_mul_64_inplace(bf256_t* lhs, bf64_t rhs) {
#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
  bf256_t tmp;
  bf256_copy(&tmp, lhs);
  bf256_select_if(lhs, lhs, bf64_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 64; ++idx) {
    const uint32_t selection_bit = bf256_get_bit(&tmp, 256 - 1);
    bf256_shift_left_1(&tmp);
    tmp.values[0] ^= ct_select_if_u32(BF256_MODULUS, selection_bit);

    bf256_t tmp1;
    bf256_select_if(&tmp1, &tmp, bf64_get_bit(rhs, idx));
    bf256_add_inplace(lhs, &tmp1);
  }
#else
  const uint32_t right[2] = {(uint32_t)rhs, (uint32_t)(rhs >> 32)};
  uint32_t product[10]    = {0};
  uint32_t block[4];
  for (unsigned int offset = 0; offset < 8; offset += 2) {
    bf_poly_mul_2(block, lhs->values + offset, right);
    for (unsigned int i = 0; i < 4; ++i) {
      product[offset + i] ^= block[i];
    }
  }

  // Reduce modulo X^256 + X^10 + X^5 + X^2 + 1.
  for (unsigned int i = 10; i-- > 8;) {
    const uint32_t high    = product[i];
    const unsigned int low = i - 8;
    product[i]             = 0;
    product[low] ^= high ^ (high << 2) ^ (high << 5) ^ (high << 10);
    product[low + 1] ^= (high >> 30) ^ (high >> 27) ^ (high >> 22);
  }
  memcpy(lhs->values, product, sizeof(lhs->values));
#endif
}

void bf256_mul_bit(bf256_t* dst, const bf256_t* lhs, uint8_t rhs) {
  bf256_select_if(dst, lhs, rhs & 1);
}

void bf256_mul_bit_8(bf256_t* dst, const bf256_t* lhs, uint8_t rhs) {
  bf256_t value;
  bf256_copy(&value, lhs);
  for (unsigned int i = 0; i != 8; ++i) {
    bf256_select_if(&dst[i], &value, (rhs >> i) & 1);
  }
}

#if defined(FAEST_TESTS)
static inline void bf256_dbl_inplace(bf256_t* lhs) {
  uint32_t mask = -bf256_get_bit(lhs, 256 - 1);
  bf256_shift_left_1(lhs);
  lhs->values[0] ^= mask & BF256_MODULUS;
}

void bf256_sum_poly(bf256_t* dst, const bf256_t* xs) {
  bf256_copy(dst, &xs[256 - 1]);
  for (size_t i = 1; i < 256; ++i) {
    bf256_dbl_inplace(dst);
    bf256_add_inplace(dst, &xs[256 - 1 - i]);
  }
}
#endif

#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
ATTR_ALWAYS_INLINE static inline void bf384_select_if(bf384_t* dst, const bf384_t* lhs,
                                                      uint32_t selection_bit) {
  bf_select_if(dst->values, lhs->values, selection_bit, ARRAY_SIZE(lhs->values));
}

static inline void bf384_shift_left_1(bf384_t* value) {
  for (unsigned int i = ARRAY_SIZE(value->values) - 1; i; --i) {
    value->values[i] = (value->values[i] << 1) | (value->values[i - 1] >> 31);
  }
  value->values[0] = value->values[0] << 1;
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint32_t
bf384_get_bit(const bf384_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 32;
  const unsigned int bit_idx  = bit % 32;

  return (value->values[byte_idx] >> bit_idx) & UINT32_C(1);
}

#endif

void bf384_mul_128_inplace(bf384_t* lhs, const bf128_t* rhs) {
#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
  bf384_t tmp;
  bf384_copy(&tmp, lhs);
  bf384_select_if(lhs, lhs, bf128_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 128; ++idx) {
    const uint32_t selection_bit = bf384_get_bit(&tmp, 384 - 1);
    bf384_shift_left_1(&tmp);
    tmp.values[0] ^= ct_select_if_u32(BF384_MODULUS, selection_bit);

    bf384_t tmp1;
    bf384_select_if(&tmp1, &tmp, bf128_get_bit(rhs, idx));
    bf384_add_inplace(lhs, &tmp1);
  }
#else
  uint32_t product[16] = {0};
  uint32_t block[8];
  for (unsigned int offset = 0; offset < 12; offset += 4) {
    bf_poly_mul_4(block, lhs->values + offset, rhs->values);
    for (unsigned int i = 0; i < 8; ++i) {
      product[offset + i] ^= block[i];
    }
  }

  // Reduce modulo X^384 + X^12 + X^3 + X^2 + 1.
  for (unsigned int i = 16; i-- > 12;) {
    const uint32_t high    = product[i];
    const unsigned int low = i - 12;
    product[i]             = 0;
    product[low] ^= high ^ (high << 2) ^ (high << 3) ^ (high << 12);
    product[low + 1] ^= (high >> 30) ^ (high >> 29) ^ (high >> 20);
  }
  memcpy(lhs->values, product, sizeof(lhs->values));
#endif
}

// GF(2^576)

#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
ATTR_ALWAYS_INLINE static inline void bf576_select_if(bf576_t* dst, const bf576_t* lhs,
                                                      uint32_t selection_bit) {
  bf_select_if(dst->values, lhs->values, selection_bit, ARRAY_SIZE(lhs->values));
}

static inline void bf576_shift_left_1(bf576_t* value) {
  for (unsigned int i = ARRAY_SIZE(value->values) - 1; i; --i) {
    value->values[i] = (value->values[i] << 1) | (value->values[i - 1] >> 31);
  }
  value->values[0] = value->values[0] << 1;
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint32_t
bf576_get_bit(const bf576_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 32;
  const unsigned int bit_idx  = bit % 32;

  return (value->values[byte_idx] >> bit_idx) & UINT32_C(1);
}

#endif

void bf576_mul_192_inplace(bf576_t* lhs, const bf192_t* rhs) {
#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
  bf576_t tmp;
  bf576_copy(&tmp, lhs);
  bf576_select_if(lhs, lhs, bf192_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 192; ++idx) {
    const uint32_t selection_bit = bf576_get_bit(&tmp, 576 - 1);
    bf576_shift_left_1(&tmp);
    tmp.values[0] ^= ct_select_if_u32(BF576_MODULUS, selection_bit);

    bf576_t tmp1;
    bf576_select_if(&tmp1, &tmp, bf192_get_bit(rhs, idx));
    bf576_add_inplace(lhs, &tmp1);
  }
#else
  uint32_t product[24] = {0};
  uint32_t block[12];
  for (unsigned int offset = 0; offset < 18; offset += 6) {
    bf_poly_mul_6(block, lhs->values + offset, rhs->values);
    for (unsigned int i = 0; i < 12; ++i) {
      product[offset + i] ^= block[i];
    }
  }

  // Reduce modulo X^576 + X^13 + X^4 + X^3 + 1.
  for (unsigned int i = 24; i-- > 18;) {
    const uint32_t high    = product[i];
    const unsigned int low = i - 18;
    product[i]             = 0;
    product[low] ^= high ^ (high << 3) ^ (high << 4) ^ (high << 13);
    product[low + 1] ^= (high >> 29) ^ (high >> 28) ^ (high >> 19);
  }
  memcpy(lhs->values, product, sizeof(lhs->values));
#endif
}

// GF(2^768)

#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
ATTR_ALWAYS_INLINE static inline void bf768_select_if(bf768_t* dst, const bf768_t* lhs,
                                                      uint32_t selection_bit) {
  bf_select_if(dst->values, lhs->values, selection_bit, ARRAY_SIZE(lhs->values));
}

static inline void bf768_shift_left_1(bf768_t* value) {
  for (unsigned int i = ARRAY_SIZE(value->values) - 1; i; --i) {
    value->values[i] = (value->values[i] << 1) | (value->values[i - 1] >> 31);
  }
  value->values[0] = value->values[0] << 1;
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint32_t
bf768_get_bit(const bf768_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 32;
  const unsigned int bit_idx  = bit % 32;

  return (value->values[byte_idx] >> bit_idx) & UINT32_C(1);
}

#endif

void bf768_mul_256_inplace(bf768_t* lhs, const bf256_t* rhs) {
#if defined(FAEST_FIELDS_NO_CT_INTEGER_MUL)
  bf768_t tmp;
  bf768_copy(&tmp, lhs);
  bf768_select_if(lhs, lhs, bf256_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 256; ++idx) {
    const uint32_t selection_bit = bf768_get_bit(&tmp, 768 - 1);
    bf768_shift_left_1(&tmp);
    tmp.values[0] ^= ct_select_if_u32(BF768_MODULUS, selection_bit);

    bf768_t tmp1;
    bf768_select_if(&tmp1, &tmp, bf256_get_bit(rhs, idx));
    bf768_add_inplace(lhs, &tmp1);
  }
#else
  uint32_t product[32] = {0};
  uint32_t block[16];
  for (unsigned int offset = 0; offset < 24; offset += 8) {
    bf_poly_mul_8(block, lhs->values + offset, rhs->values);
    for (unsigned int i = 0; i < 16; ++i) {
      product[offset + i] ^= block[i];
    }
  }

  // Reduce modulo X^768 + X^19 + X^17 + X^4 + 1.
  for (unsigned int i = 32; i-- > 24;) {
    const uint32_t high    = product[i];
    const unsigned int low = i - 24;
    product[i]             = 0;
    product[low] ^= high ^ (high << 4) ^ (high << 17) ^ (high << 19);
    product[low + 1] ^= (high >> 28) ^ (high >> 15) ^ (high >> 13);
  }
  memcpy(lhs->values, product, sizeof(lhs->values));
#endif
}

void bf128_sq_bit(bf128_t* out_tag, const bf128_t* in_tag) {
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

void bf192_sq_bit(bf192_t* out_tag, const bf192_t* in_tag) {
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

void bf256_sq_bit(bf256_t* out_tag, const bf256_t* in_tag) {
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

#endif
