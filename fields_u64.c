/*
 *  SPDX-License-Identifier: MIT
 */

#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "fields.h"

#include "utils.h"

#if FAEST_FIELDS == FAEST_FIELDS_USE_U64
#define bf64_get_bit(value, bit) ((((uint64_t)(value)) >> (bit)) & UINT64_C(1))

// Square a 64-bit polynomial over GF(2) by inserting a zero between each pair of input bits.
static inline void bf_square_expand(uint64_t* dst, uint64_t value) {
  uint64_t low  = value & UINT64_C(0xffffffff);
  uint64_t high = value >> 32;

  low        = (low | (low << 16)) & UINT64_C(0x0000ffff0000ffff);
  high       = (high | (high << 16)) & UINT64_C(0x0000ffff0000ffff);
  low        = (low | (low << 8)) & UINT64_C(0x00ff00ff00ff00ff);
  high       = (high | (high << 8)) & UINT64_C(0x00ff00ff00ff00ff);
  low        = (low | (low << 4)) & UINT64_C(0x0f0f0f0f0f0f0f0f);
  high       = (high | (high << 4)) & UINT64_C(0x0f0f0f0f0f0f0f0f);
  low        = (low | (low << 2)) & UINT64_C(0x3333333333333333);
  high       = (high | (high << 2)) & UINT64_C(0x3333333333333333);
  *dst       = (low | (low << 1)) & UINT64_C(0x5555555555555555);
  *(dst + 1) = (high | (high << 1)) & UINT64_C(0x5555555555555555);
}

// Reduce the upper half of a squared field element modulo X^(64*2) + X^7 + X^2 + X + 1.
static void bf_square_reduce_7_2_1_2(uint64_t* square) {
  for (unsigned int i = 2 * 2; i-- > 2;) {
    const uint64_t high    = square[i];
    const unsigned int low = i - 2;

    square[i] = 0;
    square[low] ^= high ^ (high << 1) ^ (high << 2) ^ (high << 7);
    square[low + 1] ^= (high >> 63) ^ (high >> 62) ^ (high >> 57);
  }
}

// Reduce the upper half of a squared field element modulo X^(64*3) + X^7 + X^2 + X + 1.
static void bf_square_reduce_7_2_1_3(uint64_t* square) {
  for (unsigned int i = 2 * 3; i-- > 3;) {
    const uint64_t high    = square[i];
    const unsigned int low = i - 3;

    square[i] = 0;
    square[low] ^= high ^ (high << 1) ^ (high << 2) ^ (high << 7);
    square[low + 1] ^= (high >> 63) ^ (high >> 62) ^ (high >> 57);
  }
}

// Reduce the upper half of a squared field element modulo X^(64*4) + X^10 + X^5 + X^2 + 1.
static void bf_square_reduce_10_5_2(uint64_t* square) {
  for (unsigned int i = 2 * 4; i-- > 4;) {
    const uint64_t high    = square[i];
    const unsigned int low = i - 4;

    square[i] = 0;
    square[low] ^= high ^ (high << 2) ^ (high << 5) ^ (high << 10);
    square[low + 1] ^= (high >> 62) ^ (high >> 59) ^ (high >> 54);
  }
}

ATTR_ALWAYS_INLINE static inline void bf128_select_if(bf128_t* dst, const bf128_t* lhs,
                                                      uint64_t selection_bit) {
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
  uint64_t mask = selection_bit;
  uint64_t r0   = lhs->values[0];
  uint64_t r1   = lhs->values[1];
  __asm__("neg{q %0| %0}\n\t"
          "and{q %0, %1| %1, %0}\n\t"
          "and{q %0, %2| %2, %0}"
          : "+&r"(mask), "+r"(r0), "+r"(r1)
          :
          : "cc");
  dst->values[0] = r0;
  dst->values[1] = r1;
#elif defined(__clang__) && (defined(__i386__) || defined(_M_IX86))
  uint32_t mask = (uint32_t)selection_bit;
  uint32_t result;
#define BF128_SELECT_WORD(offset)                                                                  \
  "mov{l " #offset "(%[src]), %[result]| %[result], DWORD PTR [%[src] + " #offset "]}\n\t"         \
  "and{l %[mask], %[result]| %[result], %[mask]}\n\t"                                              \
  "mov{l %[result], " #offset "(%[dst])| DWORD PTR [%[dst] + " #offset "], %[result]}\n\t"
  __asm__("neg{l %[mask]| %[mask]}\n\t" BF128_SELECT_WORD(0) BF128_SELECT_WORD(4)
              BF128_SELECT_WORD(8) BF128_SELECT_WORD(12)
          : [mask] "+&r"(mask), [result] "=&r"(result)
          : [src] "r"(lhs), [dst] "r"(dst)
          : "cc", "memory");
#undef BF128_SELECT_WORD
#else
  const uint64_t rhs = -(uint64_t)selection_bit;
  for (unsigned int i = 0; i != ARRAY_SIZE(lhs->values); ++i) {
    dst->values[i] = lhs->values[i] & rhs;
  }
#endif
}

ATTR_CONST
static inline bf128_t bf128_shift_left_1(bf128_t value) {
  value.values[1] = (value.values[1] << 1) | (value.values[0] >> 63);
  value.values[0] = value.values[0] << 1;
  return value;
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint64_t
bf128_get_bit(const bf128_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 64;
  const unsigned int bit_idx  = bit % 64;

  return (BF_VALUE(*value, byte_idx) >> bit_idx) & UINT64_C(1);
}

void bf128_mul(bf128_t* dst, const bf128_t* lhs, const bf128_t* rhs) {
  bf128_t tmp = *lhs;
  bf128_select_if(dst, lhs, bf128_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 128; ++idx) {
    const uint64_t selection_bit = bf128_get_bit(&tmp, 128 - 1);
    tmp                          = bf128_shift_left_1(tmp);
    BF_VALUE(tmp, 0) ^= ct_select_if_u64(BF128_MODULUS, selection_bit);

    bf128_t tmp1;
    bf128_select_if(&tmp1, &tmp, bf128_get_bit(rhs, idx));
    bf128_add_inplace(dst, &tmp1);
  }
}

void bf128_square(bf128_t* dst, const bf128_t* lhs) {
  ATTR_ALIGNED(16) uint64_t square[4];
  for (unsigned int i = 0; i != 2; ++i) {
    bf_square_expand(square + 2 * i, BF_VALUE(*lhs, i));
  }
  bf_square_reduce_7_2_1_2(square);

  BF_VALUE(*dst, 0) = square[0];
  BF_VALUE(*dst, 1) = square[1];
}

void bf128_mul_inplace(bf128_t* lhs, const bf128_t* rhs) {
  bf128_t tmp = *lhs;
  bf128_select_if(lhs, lhs, bf128_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 128; ++idx) {
    const uint64_t selection_bit = bf128_get_bit(&tmp, 128 - 1);
    tmp                          = bf128_shift_left_1(tmp);
    BF_VALUE(tmp, 0) ^= ct_select_if_u64(BF128_MODULUS, selection_bit);

    bf128_t tmp1;
    bf128_select_if(&tmp1, &tmp, bf128_get_bit(rhs, idx));
    bf128_add_inplace(lhs, &tmp1);
  }
}

void bf128_mul_64_inplace(bf128_t* lhs, bf64_t rhs) {
  bf128_t tmp = *lhs;
  bf128_select_if(lhs, lhs, bf64_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 64; ++idx) {
    const uint64_t selection_bit = bf128_get_bit(&tmp, 128 - 1);
    tmp                          = bf128_shift_left_1(tmp);
    BF_VALUE(tmp, 0) ^= ct_select_if_u64(BF128_MODULUS, selection_bit);

    bf128_t tmp1;
    bf128_select_if(&tmp1, &tmp, bf64_get_bit(rhs, idx));
    bf128_add_inplace(lhs, &tmp1);
  }
}

void bf128_mul_bit(bf128_t* dst, const bf128_t* lhs, uint8_t rhs) {
  bf128_select_if(dst, lhs, rhs & 1);
}

void bf128_mul_bit_8(bf128_t* dst, const bf128_t* lhs, uint8_t rhs) {
  const bf128_t value = *lhs;
  for (unsigned int i = 0; i != 8; ++i) {
    bf128_select_if(&dst[i], &value, (rhs >> i) & 1);
  }
}

#if defined(FAEST_TESTS)
static inline void bf128_dbl_inplace(bf128_t* lhs) {
  const uint64_t selection_bit = bf128_get_bit(lhs, 128 - 1);
  *lhs                         = bf128_shift_left_1(*lhs);
  BF_VALUE(*lhs, 0) ^= ct_select_if_u64(BF128_MODULUS, selection_bit);
}

void bf128_sum_poly(bf128_t* dst, const bf128_t* xs) {
  *dst = xs[128 - 1];
  for (size_t i = 1; i < 128; ++i) {
    bf128_dbl_inplace(dst);
    bf128_add_inplace(dst, &xs[128 - 1 - i]);
  }
}
#endif
ATTR_ALWAYS_INLINE static inline void bf192_select_if(bf192_t* dst, const bf192_t* lhs,
                                                      uint64_t selection_bit) {
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
  uint64_t mask = selection_bit;
  uint64_t r0   = lhs->values[0];
  uint64_t r1   = lhs->values[1];
  uint64_t r2   = lhs->values[2];
  __asm__("neg{q %0| %0}\n\t"
          "and{q %0, %1| %1, %0}\n\t"
          "and{q %0, %2| %2, %0}\n\t"
          "and{q %0, %3| %3, %0}"
          : "+&r"(mask), "+r"(r0), "+r"(r1), "+r"(r2)
          :
          : "cc");
  dst->values[0] = r0;
  dst->values[1] = r1;
  dst->values[2] = r2;
#elif defined(__clang__) && (defined(__i386__) || defined(_M_IX86))
  uint32_t mask = (uint32_t)selection_bit;
  uint32_t result;
#define BF192_SELECT_WORD(offset)                                                                  \
  "mov{l " #offset "(%[src]), %[result]| %[result], DWORD PTR [%[src] + " #offset "]}\n\t"         \
  "and{l %[mask], %[result]| %[result], %[mask]}\n\t"                                              \
  "mov{l %[result], " #offset "(%[dst])| DWORD PTR [%[dst] + " #offset "], %[result]}\n\t"
  __asm__("neg{l %[mask]| %[mask]}\n\t" BF192_SELECT_WORD(0) BF192_SELECT_WORD(4)
              BF192_SELECT_WORD(8) BF192_SELECT_WORD(12) BF192_SELECT_WORD(16) BF192_SELECT_WORD(20)
          : [mask] "+&r"(mask), [result] "=&r"(result)
          : [src] "r"(lhs), [dst] "r"(dst)
          : "cc", "memory");
#undef BF192_SELECT_WORD
#else
  const uint64_t rhs = -(uint64_t)selection_bit;
  for (unsigned int i = 0; i != ARRAY_SIZE(lhs->values); ++i) {
    dst->values[i] = lhs->values[i] & rhs;
  }
#endif
}

ATTR_CONST
static inline bf192_t bf192_shift_left_1(bf192_t value) {
  value.values[2] = (value.values[2] << 1) | (value.values[1] >> 63);
  value.values[1] = (value.values[1] << 1) | (value.values[0] >> 63);
  value.values[0] = value.values[0] << 1;
  return value;
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint64_t
bf192_get_bit(const bf192_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 64;
  const unsigned int bit_idx  = bit % 64;

  return (BF_VALUE(*value, byte_idx) >> bit_idx) & UINT64_C(1);
}

void bf192_mul(bf192_t* dst, const bf192_t* lhs, const bf192_t* rhs) {
  bf192_t tmp = *lhs;
  bf192_select_if(dst, lhs, bf192_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 192; ++idx) {
    const uint64_t selection_bit = bf192_get_bit(&tmp, 192 - 1);
    tmp                          = bf192_shift_left_1(tmp);
    BF_VALUE(tmp, 0) ^= ct_select_if_u64(BF192_MODULUS, selection_bit);

    bf192_t tmp1;
    bf192_select_if(&tmp1, &tmp, bf192_get_bit(rhs, idx));
    bf192_add_inplace(dst, &tmp1);
  }
}

void bf192_square(bf192_t* dst, const bf192_t* lhs) {
  ATTR_ALIGNED(16) uint64_t square[6];
  for (unsigned int i = 0; i != 3; ++i) {
    bf_square_expand(square + 2 * i, BF_VALUE(*lhs, i));
  }
  bf_square_reduce_7_2_1_3(square);

  BF_VALUE(*dst, 0) = square[0];
  BF_VALUE(*dst, 1) = square[1];
  BF_VALUE(*dst, 2) = square[2];
}

void bf192_mul_inplace(bf192_t* lhs, const bf192_t* rhs) {
  bf192_t tmp = *lhs;
  bf192_select_if(lhs, lhs, bf192_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 192; ++idx) {
    const uint64_t selection_bit = bf192_get_bit(&tmp, 192 - 1);
    tmp                          = bf192_shift_left_1(tmp);
    BF_VALUE(tmp, 0) ^= ct_select_if_u64(BF192_MODULUS, selection_bit);

    bf192_t tmp1;
    bf192_select_if(&tmp1, &tmp, bf192_get_bit(rhs, idx));
    bf192_add_inplace(lhs, &tmp1);
  }
}

void bf192_mul_64_inplace(bf192_t* lhs, bf64_t rhs) {
  bf192_t tmp = *lhs;
  bf192_select_if(lhs, lhs, bf64_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 64; ++idx) {
    const uint64_t selection_bit = bf192_get_bit(&tmp, 192 - 1);
    tmp                          = bf192_shift_left_1(tmp);
    BF_VALUE(tmp, 0) ^= ct_select_if_u64(BF192_MODULUS, selection_bit);

    bf192_t tmp1;
    bf192_select_if(&tmp1, &tmp, bf64_get_bit(rhs, idx));
    bf192_add_inplace(lhs, &tmp1);
  }
}

void bf192_mul_bit(bf192_t* dst, const bf192_t* lhs, uint8_t rhs) {
  bf192_select_if(dst, lhs, rhs & 1);
}

void bf192_mul_bit_8(bf192_t* dst, const bf192_t* lhs, uint8_t rhs) {
  const bf192_t value = *lhs;
  for (unsigned int i = 0; i != 8; ++i) {
    bf192_select_if(&dst[i], &value, (rhs >> i) & 1);
  }
}

#if defined(FAEST_TESTS)
static inline void bf192_dbl_inplace(bf192_t* lhs) {
  const uint64_t selection_bit = bf192_get_bit(lhs, 192 - 1);
  *lhs                         = bf192_shift_left_1(*lhs);
  BF_VALUE(*lhs, 0) ^= ct_select_if_u64(BF192_MODULUS, selection_bit);
}

void bf192_sum_poly(bf192_t* dst, const bf192_t* xs) {
  *dst = xs[192 - 1];
  for (size_t i = 1; i < 192; ++i) {
    bf192_dbl_inplace(dst);
    bf192_add_inplace(dst, &xs[192 - 1 - i]);
  }
}
#endif
ATTR_ALWAYS_INLINE static inline void bf256_select_if(bf256_t* dst, const bf256_t* lhs,
                                                      uint64_t selection_bit) {
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
  uint64_t mask = selection_bit;
  uint64_t r0   = lhs->values[0];
  uint64_t r1   = lhs->values[1];
  uint64_t r2   = lhs->values[2];
  uint64_t r3   = lhs->values[3];
  __asm__("neg{q %0| %0}\n\t"
          "and{q %0, %1| %1, %0}\n\t"
          "and{q %0, %2| %2, %0}\n\t"
          "and{q %0, %3| %3, %0}\n\t"
          "and{q %0, %4| %4, %0}"
          : "+&r"(mask), "+r"(r0), "+r"(r1), "+r"(r2), "+r"(r3)
          :
          : "cc");
  dst->values[0] = r0;
  dst->values[1] = r1;
  dst->values[2] = r2;
  dst->values[3] = r3;
#elif defined(__clang__) && (defined(__i386__) || defined(_M_IX86))
  uint32_t mask = (uint32_t)selection_bit;
  uint32_t result;
#define BF256_SELECT_WORD(offset)                                                                  \
  "mov{l " #offset "(%[src]), %[result]| %[result], DWORD PTR [%[src] + " #offset "]}\n\t"         \
  "and{l %[mask], %[result]| %[result], %[mask]}\n\t"                                              \
  "mov{l %[result], " #offset "(%[dst])| DWORD PTR [%[dst] + " #offset "], %[result]}\n\t"
  __asm__("neg{l %[mask]| %[mask]}\n\t" BF256_SELECT_WORD(0) BF256_SELECT_WORD(4)
              BF256_SELECT_WORD(8) BF256_SELECT_WORD(12) BF256_SELECT_WORD(16) BF256_SELECT_WORD(20)
                  BF256_SELECT_WORD(24) BF256_SELECT_WORD(28)
          : [mask] "+&r"(mask), [result] "=&r"(result)
          : [src] "r"(lhs), [dst] "r"(dst)
          : "cc", "memory");
#undef BF256_SELECT_WORD
#else
  const uint64_t rhs = -(uint64_t)selection_bit;
  for (unsigned int i = 0; i != ARRAY_SIZE(lhs->values); ++i) {
    dst->values[i] = lhs->values[i] & rhs;
  }
#endif
}

ATTR_CONST
static inline bf256_t bf256_shift_left_1(bf256_t value) {
  value.values[3] = (value.values[3] << 1) | (value.values[2] >> 63);
  value.values[2] = (value.values[2] << 1) | (value.values[1] >> 63);
  value.values[1] = (value.values[1] << 1) | (value.values[0] >> 63);
  value.values[0] = value.values[0] << 1;
  return value;
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint64_t
bf256_bit_to_uint64_mask(const bf256_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 64;
  const unsigned int bit_idx  = bit % 64;

  return -((BF_VALUE(*value, byte_idx) >> bit_idx) & 1);
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint32_t
bf256_get_bit(const bf256_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 64;
  const unsigned int bit_idx  = bit % 64;

  return (BF_VALUE(*value, byte_idx) >> bit_idx) & UINT64_C(1);
}

void bf256_mul(bf256_t* dst, const bf256_t* lhs, const bf256_t* rhs) {
  bf256_t tmp = *lhs;
  bf256_select_if(dst, lhs, bf256_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 256; ++idx) {
    const uint64_t selection_bit = bf256_get_bit(&tmp, 256 - 1);
    tmp                          = bf256_shift_left_1(tmp);
    BF_VALUE(tmp, 0) ^= ct_select_if_u64(BF256_MODULUS, selection_bit);

    bf256_t tmp1;
    bf256_select_if(&tmp1, &tmp, bf256_get_bit(rhs, idx));
    bf256_add_inplace(dst, &tmp1);
  }
}

void bf256_square(bf256_t* dst, const bf256_t* lhs) {
  ATTR_ALIGNED(16) uint64_t square[8];
  for (unsigned int i = 0; i != 4; ++i) {
    bf_square_expand(square + 2 * i, BF_VALUE(*lhs, i));
  }
  bf_square_reduce_10_5_2(square);

  BF_VALUE(*dst, 0) = square[0];
  BF_VALUE(*dst, 1) = square[1];
  BF_VALUE(*dst, 2) = square[2];
  BF_VALUE(*dst, 3) = square[3];
}

void bf256_mul_inplace(bf256_t* lhs, const bf256_t* rhs) {
  bf256_t tmp = *lhs;
  bf256_select_if(lhs, lhs, bf256_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 256; ++idx) {
    const uint64_t selection_bit = bf256_get_bit(&tmp, 256 - 1);
    tmp                          = bf256_shift_left_1(tmp);
    BF_VALUE(tmp, 0) ^= ct_select_if_u64(BF256_MODULUS, selection_bit);

    bf256_t tmp1;
    bf256_select_if(&tmp1, &tmp, bf256_get_bit(rhs, idx));
    bf256_add_inplace(lhs, &tmp1);
  }
}

void bf256_mul_64_inplace(bf256_t* lhs, bf64_t rhs) {
  bf256_t tmp = *lhs;
  bf256_select_if(lhs, lhs, bf64_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 64; ++idx) {
    const uint64_t mask = bf256_bit_to_uint64_mask(&tmp, 256 - 1);
    tmp                 = bf256_shift_left_1(tmp);
    BF_VALUE(tmp, 0) ^= (mask & BF256_MODULUS);

    bf256_t tmp1;
    bf256_select_if(&tmp1, &tmp, bf64_get_bit(rhs, idx));
    bf256_add_inplace(lhs, &tmp1);
  }
}

void bf256_mul_bit(bf256_t* dst, const bf256_t* lhs, uint8_t rhs) {
  bf256_select_if(dst, lhs, rhs & 1);
}

void bf256_mul_bit_8(bf256_t* dst, const bf256_t* lhs, uint8_t rhs) {
  const bf256_t value = *lhs;
  for (unsigned int i = 0; i != 8; ++i) {
    bf256_select_if(&dst[i], &value, (rhs >> i) & 1);
  }
}

#if defined(FAEST_TESTS)
static inline void bf256_dbl_inplace(bf256_t* lhs) {
  uint64_t mask = bf256_bit_to_uint64_mask(lhs, 256 - 1);
  *lhs          = bf256_shift_left_1(*lhs);
  BF_VALUE(*lhs, 0) ^= mask & BF256_MODULUS;
}

void bf256_sum_poly(bf256_t* dst, const bf256_t* xs) {
  *dst = xs[256 - 1];
  for (size_t i = 1; i < 256; ++i) {
    bf256_dbl_inplace(dst);
    bf256_add_inplace(dst, &xs[256 - 1 - i]);
  }
}
#endif
ATTR_ALWAYS_INLINE static inline void bf384_select_if(bf384_t* dst, const bf384_t* lhs,
                                                      uint64_t selection_bit) {
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
  uint64_t mask = selection_bit;
  uint64_t r0   = lhs->values[0];
  uint64_t r1   = lhs->values[1];
  uint64_t r2   = lhs->values[2];
  uint64_t r3   = lhs->values[3];
  uint64_t r4   = lhs->values[4];
  uint64_t r5   = lhs->values[5];
  __asm__("neg{q %0| %0}\n\t"
          "and{q %0, %1| %1, %0}\n\t"
          "and{q %0, %2| %2, %0}\n\t"
          "and{q %0, %3| %3, %0}\n\t"
          "and{q %0, %4| %4, %0}\n\t"
          "and{q %0, %5| %5, %0}\n\t"
          "and{q %0, %6| %6, %0}"
          : "+&r"(mask), "+r"(r0), "+r"(r1), "+r"(r2), "+r"(r3), "+r"(r4), "+r"(r5)
          :
          : "cc");
  dst->values[0] = r0;
  dst->values[1] = r1;
  dst->values[2] = r2;
  dst->values[3] = r3;
  dst->values[4] = r4;
  dst->values[5] = r5;
#elif defined(__clang__) && (defined(__i386__) || defined(_M_IX86))
  uint32_t mask = (uint32_t)selection_bit;
  uint32_t result;
#define BF384_SELECT_WORD(offset)                                                                  \
  "mov{l " #offset "(%[src]), %[result]| %[result], DWORD PTR [%[src] + " #offset "]}\n\t"         \
  "and{l %[mask], %[result]| %[result], %[mask]}\n\t"                                              \
  "mov{l %[result], " #offset "(%[dst])| DWORD PTR [%[dst] + " #offset "], %[result]}\n\t"
  __asm__("neg{l %[mask]| %[mask]}\n\t" BF384_SELECT_WORD(0) BF384_SELECT_WORD(4)
              BF384_SELECT_WORD(8) BF384_SELECT_WORD(12) BF384_SELECT_WORD(16) BF384_SELECT_WORD(20)
                  BF384_SELECT_WORD(24) BF384_SELECT_WORD(28) BF384_SELECT_WORD(32)
                      BF384_SELECT_WORD(36) BF384_SELECT_WORD(40) BF384_SELECT_WORD(44)
          : [mask] "+&r"(mask), [result] "=&r"(result)
          : [src] "r"(lhs), [dst] "r"(dst)
          : "cc", "memory");
#undef BF384_SELECT_WORD
#else
  const uint64_t rhs = -(uint64_t)selection_bit;
  for (unsigned int i = 0; i != ARRAY_SIZE(lhs->values); ++i) {
    dst->values[i] = lhs->values[i] & rhs;
  }
#endif
}

ATTR_CONST
static inline bf384_t bf384_shift_left_1(bf384_t value) {
  for (unsigned int i = ARRAY_SIZE(value.values) - 1; i; --i) {
    value.values[i] = (value.values[i] << 1) | (value.values[i - 1] >> 63);
  }
  value.values[0] = value.values[0] << 1;
  return value;
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint64_t
bf384_get_bit(const bf384_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 64;
  const unsigned int bit_idx  = bit % 64;

  return (BF_VALUE(*value, byte_idx) >> bit_idx) & UINT64_C(1);
}

void bf384_mul_128_inplace(bf384_t* lhs, const bf128_t* rhs) {
  bf384_t tmp = *lhs;
  bf384_select_if(lhs, lhs, bf128_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 128; ++idx) {
    const uint64_t selection_bit = bf384_get_bit(&tmp, 384 - 1);
    tmp                          = bf384_shift_left_1(tmp);
    BF_VALUE(tmp, 0) ^= ct_select_if_u64(BF384_MODULUS, selection_bit);

    bf384_t tmp1;
    bf384_select_if(&tmp1, &tmp, bf128_get_bit(rhs, idx));
    bf384_add_inplace(lhs, &tmp1);
  }
}

// GF(2^576)

ATTR_ALWAYS_INLINE static inline void bf576_select_if(bf576_t* dst, const bf576_t* lhs,
                                                      uint64_t selection_bit) {
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
  uint64_t mask = selection_bit;
  uint64_t r0   = lhs->values[0];
  uint64_t r1   = lhs->values[1];
  uint64_t r2   = lhs->values[2];
  uint64_t r3   = lhs->values[3];
  uint64_t r4   = lhs->values[4];
  uint64_t r5   = lhs->values[5];
  uint64_t r6   = lhs->values[6];
  uint64_t r7   = lhs->values[7];
  uint64_t r8   = lhs->values[8];
  __asm__("neg{q %0| %0}\n\t"
          "and{q %0, %1| %1, %0}\n\t"
          "and{q %0, %2| %2, %0}\n\t"
          "and{q %0, %3| %3, %0}\n\t"
          "and{q %0, %4| %4, %0}\n\t"
          "and{q %0, %5| %5, %0}\n\t"
          "and{q %0, %6| %6, %0}\n\t"
          "and{q %0, %7| %7, %0}\n\t"
          "and{q %0, %8| %8, %0}\n\t"
          "and{q %0, %9| %9, %0}"
          : "+&r"(mask), "+r"(r0), "+r"(r1), "+r"(r2), "+r"(r3), "+r"(r4), "+r"(r5), "+r"(r6),
            "+r"(r7), "+r"(r8)
          :
          : "cc");
  dst->values[0] = r0;
  dst->values[1] = r1;
  dst->values[2] = r2;
  dst->values[3] = r3;
  dst->values[4] = r4;
  dst->values[5] = r5;
  dst->values[6] = r6;
  dst->values[7] = r7;
  dst->values[8] = r8;
#elif defined(__clang__) && (defined(__i386__) || defined(_M_IX86))
  uint32_t mask = (uint32_t)selection_bit;
  uint32_t result;
#define BF576_SELECT_WORD(offset)                                                                  \
  "mov{l " #offset "(%[src]), %[result]| %[result], DWORD PTR [%[src] + " #offset "]}\n\t"         \
  "and{l %[mask], %[result]| %[result], %[mask]}\n\t"                                              \
  "mov{l %[result], " #offset "(%[dst])| DWORD PTR [%[dst] + " #offset "], %[result]}\n\t"
  __asm__("neg{l %[mask]| %[mask]}\n\t" BF576_SELECT_WORD(0) BF576_SELECT_WORD(4)
              BF576_SELECT_WORD(8) BF576_SELECT_WORD(12) BF576_SELECT_WORD(16) BF576_SELECT_WORD(20)
                  BF576_SELECT_WORD(24) BF576_SELECT_WORD(28) BF576_SELECT_WORD(32)
                      BF576_SELECT_WORD(36) BF576_SELECT_WORD(40) BF576_SELECT_WORD(44)
                          BF576_SELECT_WORD(48) BF576_SELECT_WORD(52) BF576_SELECT_WORD(56)
                              BF576_SELECT_WORD(60) BF576_SELECT_WORD(64) BF576_SELECT_WORD(68)
          : [mask] "+&r"(mask), [result] "=&r"(result)
          : [src] "r"(lhs), [dst] "r"(dst)
          : "cc", "memory");
#undef BF576_SELECT_WORD
#else
  const uint64_t rhs = -(uint64_t)selection_bit;
  for (unsigned int i = 0; i != ARRAY_SIZE(lhs->values); ++i) {
    dst->values[i] = lhs->values[i] & rhs;
  }
#endif
}

ATTR_CONST
static inline bf576_t bf576_shift_left_1(bf576_t value) {
  for (unsigned int i = ARRAY_SIZE(value.values) - 1; i; --i) {
    value.values[i] = (value.values[i] << 1) | (value.values[i - 1] >> 63);
  }
  value.values[0] = value.values[0] << 1;
  return value;
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint64_t
bf576_get_bit(const bf576_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 64;
  const unsigned int bit_idx  = bit % 64;

  return (BF_VALUE(*value, byte_idx) >> bit_idx) & UINT64_C(1);
}

void bf576_mul_192_inplace(bf576_t* lhs, const bf192_t* rhs) {
  bf576_t tmp = *lhs;
  bf576_select_if(lhs, lhs, bf192_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 192; ++idx) {
    const uint64_t selection_bit = bf576_get_bit(&tmp, 576 - 1);
    tmp                          = bf576_shift_left_1(tmp);
    BF_VALUE(tmp, 0) ^= ct_select_if_u64(BF576_MODULUS, selection_bit);

    bf576_t tmp1;
    bf576_select_if(&tmp1, &tmp, bf192_get_bit(rhs, idx));
    bf576_add_inplace(lhs, &tmp1);
  }
}

// GF(2^768)

ATTR_ALWAYS_INLINE static inline void bf768_select_if(bf768_t* dst, const bf768_t* lhs,
                                                      uint64_t selection_bit) {
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
  uint64_t mask = selection_bit;
  uint64_t r0   = lhs->values[0];
  uint64_t r1   = lhs->values[1];
  uint64_t r2   = lhs->values[2];
  uint64_t r3   = lhs->values[3];
  uint64_t r4   = lhs->values[4];
  uint64_t r5   = lhs->values[5];
  uint64_t r6   = lhs->values[6];
  uint64_t r7   = lhs->values[7];
  uint64_t r8   = lhs->values[8];
  uint64_t r9   = lhs->values[9];
  uint64_t r10  = lhs->values[10];
  uint64_t r11  = lhs->values[11];
  __asm__("neg{q %0| %0}\n\t"
          "and{q %0, %1| %1, %0}\n\t"
          "and{q %0, %2| %2, %0}\n\t"
          "and{q %0, %3| %3, %0}\n\t"
          "and{q %0, %4| %4, %0}\n\t"
          "and{q %0, %5| %5, %0}\n\t"
          "and{q %0, %6| %6, %0}\n\t"
          "and{q %0, %7| %7, %0}\n\t"
          "and{q %0, %8| %8, %0}\n\t"
          "and{q %0, %9| %9, %0}\n\t"
          "and{q %0, %10| %10, %0}\n\t"
          "and{q %0, %11| %11, %0}\n\t"
          "and{q %0, %12| %12, %0}"
          : "+&r"(mask), "+r"(r0), "+r"(r1), "+r"(r2), "+r"(r3), "+r"(r4), "+r"(r5), "+r"(r6),
            "+r"(r7), "+r"(r8), "+r"(r9), "+r"(r10), "+r"(r11)
          :
          : "cc");
  dst->values[0]  = r0;
  dst->values[1]  = r1;
  dst->values[2]  = r2;
  dst->values[3]  = r3;
  dst->values[4]  = r4;
  dst->values[5]  = r5;
  dst->values[6]  = r6;
  dst->values[7]  = r7;
  dst->values[8]  = r8;
  dst->values[9]  = r9;
  dst->values[10] = r10;
  dst->values[11] = r11;
#elif defined(__clang__) && (defined(__i386__) || defined(_M_IX86))
  uint32_t mask = (uint32_t)selection_bit;
  uint32_t result;
#define BF768_SELECT_WORD(offset)                                                                  \
  "mov{l " #offset "(%[src]), %[result]| %[result], DWORD PTR [%[src] + " #offset "]}\n\t"         \
  "and{l %[mask], %[result]| %[result], %[mask]}\n\t"                                              \
  "mov{l %[result], " #offset "(%[dst])| DWORD PTR [%[dst] + " #offset "], %[result]}\n\t"
  __asm__("neg{l %[mask]| %[mask]}\n\t" BF768_SELECT_WORD(0) BF768_SELECT_WORD(4)
              BF768_SELECT_WORD(8) BF768_SELECT_WORD(12) BF768_SELECT_WORD(16) BF768_SELECT_WORD(20)
                  BF768_SELECT_WORD(24) BF768_SELECT_WORD(28) BF768_SELECT_WORD(32)
                      BF768_SELECT_WORD(36) BF768_SELECT_WORD(40) BF768_SELECT_WORD(44)
                          BF768_SELECT_WORD(48) BF768_SELECT_WORD(52) BF768_SELECT_WORD(56)
                              BF768_SELECT_WORD(60) BF768_SELECT_WORD(64) BF768_SELECT_WORD(68)
                                  BF768_SELECT_WORD(72) BF768_SELECT_WORD(76) BF768_SELECT_WORD(80)
                                      BF768_SELECT_WORD(84) BF768_SELECT_WORD(88)
                                          BF768_SELECT_WORD(92)
          : [mask] "+&r"(mask), [result] "=&r"(result)
          : [src] "r"(lhs), [dst] "r"(dst)
          : "cc", "memory");
#undef BF768_SELECT_WORD
#else
  const uint64_t rhs = -(uint64_t)selection_bit;
  for (unsigned int i = 0; i != ARRAY_SIZE(lhs->values); ++i) {
    dst->values[i] = lhs->values[i] & rhs;
  }
#endif
}

ATTR_CONST
static inline bf768_t bf768_shift_left_1(bf768_t value) {
  for (unsigned int i = ARRAY_SIZE(value.values) - 1; i; --i) {
    value.values[i] = (value.values[i] << 1) | (value.values[i - 1] >> 63);
  }
  value.values[0] = value.values[0] << 1;
  return value;
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint64_t
bf768_get_bit(const bf768_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 64;
  const unsigned int bit_idx  = bit % 64;

  return (BF_VALUE(*value, byte_idx) >> bit_idx) & UINT64_C(1);
}

void bf768_mul_256_inplace(bf768_t* lhs, const bf256_t* rhs) {
  bf768_t tmp = *lhs;
  bf768_select_if(lhs, lhs, bf256_get_bit(rhs, 0));
  for (unsigned int idx = 1; idx != 256; ++idx) {
    const uint64_t selection_bit = bf768_get_bit(&tmp, 768 - 1);
    tmp                          = bf768_shift_left_1(tmp);
    BF_VALUE(tmp, 0) ^= ct_select_if_u64(BF768_MODULUS, selection_bit);

    bf768_t tmp1;
    bf768_select_if(&tmp1, &tmp, bf256_get_bit(rhs, idx));
    bf768_add_inplace(lhs, &tmp1);
  }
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
