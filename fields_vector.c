/*
 *  SPDX-License-Identifier: MIT
 */

#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "fields.h"
#include "fields_bf64.h"

#if FAEST_FIELDS == FAEST_FIELDS_USE_VECTOR
static const uint8_t bf256_modulus_bytes[BF256_NUM_BYTES] = {0x25, 0x04};
static const uint8_t bf384_modulus_bytes[BF128_NUM_BYTES] = {0x0d, 0x10};
static const uint8_t bf576_modulus_bytes[BF192_NUM_BYTES] = {0x19, 0x20};
static const uint8_t bf768_modulus_bytes[BF256_NUM_BYTES] = {0x11, 0x00, 0x0a};

#define bf64_bit_to_mask(value, bit) -((((uint64_t)(value)) >> (bit)) & 1)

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

ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf128_and_64(bf128_t* dst, const bf128_t* lhs,
                                                                   bf64_t rhs) {
  *dst = *lhs & rhs;
}

#if __has_builtin(__builtin_shufflevector)
ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf128_shift_right_64(bf128_t* dst,
                                                                           const bf128_t* value) {
  const bf128_t zero = {0};
  *dst               = __builtin_shufflevector(*value, zero, 2, 0);
}
#else
ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf128_shift_right_64(bf128_t* dst,
                                                                           const bf128_t* src) {
  bf128_t v1;
  bf128_copy(&v1, src);
  (*dst)[0] = 0;
  (*dst)[1] = v1[0];
}
#endif

ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf128_shift_left_1(bf128_t* value) {
  const bf128_t high = *value >> 63;
  bf128_t carry;
  bf128_shift_right_64(&carry, &high);
  *value = (*value << 1) | carry;
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint64_t
bf128_bit_to_uint64_mask(const bf128_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 64;
  const unsigned int bit_idx  = bit % 64;

  return -(((*value)[byte_idx] >> bit_idx) & 1);
}

void bf128_mul_bit_8(bf128_t* dst, const bf128_t* lhs, uint8_t rhs) {
  bf128_t value;
  bf128_copy(&value, lhs);
  for (unsigned int i = 0; i != 8; ++i) {
    bf128_mul_bit(&dst[i], &value, rhs >> i);
  }
}

void bf128_mul(bf128_t* dst, const bf128_t* lhs, const bf128_t* rhs) {
  bf128_t tmp;
  bf128_copy(&tmp, lhs);
  bf128_and_64(dst, lhs, bf128_bit_to_uint64_mask(rhs, 0));
  for (unsigned int idx = 1; idx != 128; ++idx) {
    const uint64_t mask = bf128_bit_to_uint64_mask(&tmp, 128 - 1);
    bf128_shift_left_1(&tmp);
    tmp[0] ^= (mask & BF128_MODULUS);

    bf128_t tmp1;
    bf128_and_64(&tmp1, &tmp, bf128_bit_to_uint64_mask(rhs, idx));
    bf128_add_inplace(dst, &tmp1);
  }
}

void bf128_square(bf128_t* dst, const bf128_t* lhs) {
  ATTR_ALIGNED(16) uint64_t square[4];
  for (unsigned int i = 0; i != 2; ++i) {
    bf_square_expand(square + 2 * i, (*lhs)[i]);
  }
  bf_square_reduce_7_2_1_2(square);

  (*dst)[0] = square[0];
  (*dst)[1] = square[1];
}

void bf128_mul_inplace(bf128_t* lhs, const bf128_t* rhs) {
  bf128_t tmp;
  bf128_copy(&tmp, lhs);
  bf128_and_64(lhs, lhs, bf128_bit_to_uint64_mask(rhs, 0));
  for (unsigned int idx = 1; idx != 128; ++idx) {
    const uint64_t mask = bf128_bit_to_uint64_mask(&tmp, 128 - 1);
    bf128_shift_left_1(&tmp);
    tmp[0] ^= (mask & BF128_MODULUS);

    bf128_t tmp1;
    bf128_and_64(&tmp1, &tmp, bf128_bit_to_uint64_mask(rhs, idx));
    bf128_add_inplace(lhs, &tmp1);
  }
}

void bf128_mul_64_inplace(bf128_t* lhs, bf64_t rhs) {
  bf128_t tmp;
  bf128_copy(&tmp, lhs);
  bf128_and_64(lhs, lhs, bf64_bit_to_mask(rhs, 0));
  for (unsigned int idx = 1; idx != 64; ++idx) {
    const uint64_t mask = bf128_bit_to_uint64_mask(&tmp, 128 - 1);
    bf128_shift_left_1(&tmp);
    tmp[0] ^= (mask & BF128_MODULUS);

    bf128_t tmp1;
    bf128_and_64(&tmp1, &tmp, bf64_bit_to_mask(rhs, idx));
    bf128_add_inplace(lhs, &tmp1);
  }
}

#if defined(FAEST_TESTS)
static inline void bf128_dbl_inplace(bf128_t* lhs) {
  uint64_t mask = bf128_bit_to_uint64_mask(lhs, 128 - 1);
  bf128_shift_left_1(lhs);
  (*lhs)[0] ^= (mask & BF128_MODULUS);
}

void bf128_sum_poly(bf128_t* dst, const bf128_t* xs) {
  bf128_copy(dst, &xs[128 - 1]);
  for (size_t i = 1; i < 128; ++i) {
    bf128_dbl_inplace(dst);
    bf128_add_inplace(dst, &xs[128 - 1 - i]);
  }
}
#endif
ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf192_and_64(bf192_t* dst, const bf192_t* lhs,
                                                                   bf64_t rhs) {
  *dst = *lhs & rhs;
}

#if __has_builtin(__builtin_shufflevector)
ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf192_shift_right_64(bf192_t* dst,
                                                                           const bf192_t* value) {
  const bf192_t zero = {0};
  *dst               = __builtin_shufflevector(*value, zero, 4, 0, 1, 5);
}
#else
ATTR_ALWAYS_INLINE static inline void bf192_shift_right_64(bf192_t* dst, const bf192_t* src) {
  bf192_t v1;
  bf192_copy(&v1, src);
  (*dst)[0] = 0;
  (*dst)[1] = v1[0];
  (*dst)[2] = v1[1];
  (*dst)[3] = 0;
}
#endif

static inline void bf192_shift_left_1(bf192_t* value) {
  static const uint8_t mask_bytes[BF192_NUM_BYTES] = {
      0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
      0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff};
  bf192_t mask;
  bf192_load(&mask, mask_bytes);
  const bf192_t high = *value >> 63;
  bf192_t carry;
  bf192_shift_right_64(&carry, &high);
  *value = ((*value << 1) | carry) & mask;
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint64_t
bf192_bit_to_uint64_mask(const bf192_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 64;
  const unsigned int bit_idx  = bit % 64;

  return -(((*value)[byte_idx] >> bit_idx) & 1);
}

void bf192_mul_bit_8(bf192_t* dst, const bf192_t* lhs, uint8_t rhs) {
  bf192_t value;
  bf192_copy(&value, lhs);
  for (unsigned int i = 0; i != 8; ++i) {
    bf192_mul_bit(&dst[i], &value, rhs >> i);
  }
}

void bf192_mul(bf192_t* dst, const bf192_t* lhs, const bf192_t* rhs) {
  bf192_t tmp;
  bf192_copy(&tmp, lhs);
  bf192_and_64(dst, lhs, bf192_bit_to_uint64_mask(rhs, 0));
  for (unsigned int idx = 1; idx != 192; ++idx) {
    const uint64_t mask = bf192_bit_to_uint64_mask(&tmp, 192 - 1);
    bf192_shift_left_1(&tmp);
    tmp[0] ^= (mask & BF192_MODULUS);

    bf192_t tmp1;
    bf192_and_64(&tmp1, &tmp, bf192_bit_to_uint64_mask(rhs, idx));
    bf192_add_inplace(dst, &tmp1);
  }
}

void bf192_square(bf192_t* dst, const bf192_t* lhs) {
  ATTR_ALIGNED(16) uint64_t square[6];
  for (unsigned int i = 0; i != 3; ++i) {
    bf_square_expand(square + 2 * i, (*lhs)[i]);
  }
  bf_square_reduce_7_2_1_3(square);

  (*dst)[0] = square[0];
  (*dst)[1] = square[1];
  (*dst)[2] = square[2];
  (*dst)[3] = 0;
}

void bf192_mul_inplace(bf192_t* lhs, const bf192_t* rhs) {
  bf192_t tmp;
  bf192_copy(&tmp, lhs);
  bf192_and_64(lhs, lhs, bf192_bit_to_uint64_mask(rhs, 0));
  for (unsigned int idx = 1; idx != 192; ++idx) {
    const uint64_t mask = bf192_bit_to_uint64_mask(&tmp, 192 - 1);
    bf192_shift_left_1(&tmp);
    tmp[0] ^= (mask & BF192_MODULUS);

    bf192_t tmp1;
    bf192_and_64(&tmp1, &tmp, bf192_bit_to_uint64_mask(rhs, idx));
    bf192_add_inplace(lhs, &tmp1);
  }
}

void bf192_mul_64_inplace(bf192_t* lhs, bf64_t rhs) {
  bf192_t tmp;
  bf192_copy(&tmp, lhs);
  bf192_and_64(lhs, lhs, bf64_bit_to_mask(rhs, 0));
  for (unsigned int idx = 1; idx != 64; ++idx) {
    const uint64_t mask = bf192_bit_to_uint64_mask(&tmp, 192 - 1);
    bf192_shift_left_1(&tmp);
    tmp[0] ^= (mask & BF192_MODULUS);

    bf192_t tmp1;
    bf192_and_64(&tmp1, &tmp, bf64_bit_to_mask(rhs, idx));
    bf192_add_inplace(lhs, &tmp1);
  }
}

#if defined(FAEST_TESTS)
static inline void bf192_dbl_inplace(bf192_t* lhs) {
  uint64_t mask = bf192_bit_to_uint64_mask(lhs, 192 - 1);
  bf192_shift_left_1(lhs);
  (*lhs)[0] ^= (mask & BF192_MODULUS);
}

void bf192_sum_poly(bf192_t* dst, const bf192_t* xs) {
  bf192_copy(dst, &xs[192 - 1]);
  for (size_t i = 1; i < 192; ++i) {
    bf192_dbl_inplace(dst);
    bf192_add_inplace(dst, &xs[192 - 1 - i]);
  }
}
#endif
ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf256_and_64(bf256_t* dst, const bf256_t* lhs,
                                                                   bf64_t rhs) {
  *dst = *lhs & rhs;
}

#if __has_builtin(__builtin_shufflevector)
ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf256_shift_right_64(bf256_t* dst,
                                                                           const bf256_t* value) {
  const bf256_t zero = {0};
  *dst               = __builtin_shufflevector(*value, zero, 4, 0, 1, 2);
}
#else
ATTR_ALWAYS_INLINE static inline void bf256_shift_right_64(bf256_t* dst, const bf256_t* src) {
  bf256_t v1;
  bf256_copy(&v1, src);
  (*dst)[0] = 0;
  (*dst)[1] = v1[0];
  (*dst)[2] = v1[1];
  (*dst)[3] = v1[2];
}
#endif

ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf256_shift_left_1(bf256_t* value) {
  const bf256_t high = *value >> 63;
  bf256_t carry;
  bf256_shift_right_64(&carry, &high);
  *value = (*value << 1) | carry;
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint64_t
bf256_bit_to_uint64_mask(const bf256_t* value, unsigned int bit) {
  const unsigned int byte_idx = bit / 64;
  const unsigned int bit_idx  = bit % 64;

  return -(((*value)[byte_idx] >> bit_idx) & 1);
}

void bf256_mul_bit_8(bf256_t* dst, const bf256_t* lhs, uint8_t rhs) {
  bf256_t value;
  bf256_copy(&value, lhs);
  for (unsigned int i = 0; i != 8; ++i) {
    bf256_mul_bit(&dst[i], &value, rhs >> i);
  }
}

void bf256_mul(bf256_t* dst, const bf256_t* lhs, const bf256_t* rhs) {
  bf256_t mod;
  bf256_load(&mod, bf256_modulus_bytes);
  bf256_t tmp;
  bf256_copy(&tmp, lhs);
  bf256_and_64(dst, lhs, bf256_bit_to_uint64_mask(rhs, 0));
  for (unsigned int idx = 1; idx != 256; ++idx) {
    const uint64_t mask = bf256_bit_to_uint64_mask(&tmp, 256 - 1);
    bf256_shift_left_1(&tmp);
    tmp ^= mod & mask;

    bf256_t tmp1;
    bf256_and_64(&tmp1, &tmp, bf256_bit_to_uint64_mask(rhs, idx));
    bf256_add_inplace(dst, &tmp1);
  }
}

void bf256_square(bf256_t* dst, const bf256_t* lhs) {
  ATTR_ALIGNED(16) uint64_t square[8];
  for (unsigned int i = 0; i != 4; ++i) {
    bf_square_expand(square + 2 * i, (*lhs)[i]);
  }
  bf_square_reduce_10_5_2(square);

  (*dst)[0] = square[0];
  (*dst)[1] = square[1];
  (*dst)[2] = square[2];
  (*dst)[3] = square[3];
}

void bf256_mul_inplace(bf256_t* lhs, const bf256_t* rhs) {
  bf256_t mod;
  bf256_load(&mod, bf256_modulus_bytes);
  bf256_t tmp;
  bf256_copy(&tmp, lhs);

  bf256_and_64(lhs, lhs, bf256_bit_to_uint64_mask(rhs, 0));
  for (unsigned int idx = 1; idx != 256; ++idx) {
    const uint64_t mask = bf256_bit_to_uint64_mask(&tmp, 256 - 1);
    bf256_shift_left_1(&tmp);
    tmp ^= mod & mask;

    bf256_t tmp1;
    bf256_and_64(&tmp1, &tmp, bf256_bit_to_uint64_mask(rhs, idx));
    bf256_add_inplace(lhs, &tmp1);
  }
}

void bf256_mul_64_inplace(bf256_t* lhs, bf64_t rhs) {
  bf256_t mod;
  bf256_load(&mod, bf256_modulus_bytes);
  bf256_t tmp;
  bf256_copy(&tmp, lhs);
  bf256_and_64(lhs, lhs, bf64_bit_to_mask(rhs, 0));
  for (unsigned int idx = 1; idx != 64; ++idx) {
    const uint64_t mask = bf256_bit_to_uint64_mask(&tmp, 256 - 1);
    bf256_shift_left_1(&tmp);
    tmp ^= mod & mask;

    bf256_t tmp1;
    bf256_and_64(&tmp1, &tmp, bf64_bit_to_mask(rhs, idx));
    bf256_add_inplace(lhs, &tmp1);
  }
}

#if defined(FAEST_TESTS)
static inline void bf256_dbl_inplace(bf256_t* lhs) {
  uint64_t mask = bf256_bit_to_uint64_mask(lhs, 256 - 1);
  bf256_shift_left_1(lhs);
  bf256_t mod;
  bf256_load(&mod, bf256_modulus_bytes);
  *lhs ^= mod & mask;
}

void bf256_sum_poly(bf256_t* dst, const bf256_t* xs) {
  bf256_copy(dst, &xs[256 - 1]);
  for (size_t i = 1; i < 256; ++i) {
    bf256_dbl_inplace(dst);
    bf256_add_inplace(dst, &xs[256 - 1 - i]);
  }
}
#endif

ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf384_and_64(bf384_t* dst, const bf384_t* lhs,
                                                                   bf64_t rhs) {
  for (unsigned int i = 0; i != ARRAY_SIZE(lhs->inner); ++i) {
    dst->inner[i] = lhs->inner[i] & rhs;
  }
}

#if __has_builtin(__builtin_shufflevector)
ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf384_shift_right_64(bf384_t* dst,
                                                                           const bf384_t* src) {
  bf384_t v1;
  bf384_copy(&v1, src);
  const bf128_t zero = {0};
  dst->inner[0]      = __builtin_shufflevector(v1.inner[0], zero, 2, 0);
  dst->inner[1]      = __builtin_shufflevector(v1.inner[1], zero, 2, 0) |
                  __builtin_shufflevector(v1.inner[0], zero, 1, 3);
  dst->inner[2] = __builtin_shufflevector(v1.inner[2], zero, 2, 0) |
                  __builtin_shufflevector(v1.inner[1], zero, 1, 3);
}
#else
ATTR_ALWAYS_INLINE static inline void bf384_shift_right_64(bf384_t* dst, const bf384_t* src) {
  bf384_t v1;
  bf384_copy(&v1, src);
  dst->inner[0][0] = 0;
  dst->inner[0][1] = v1.inner[0][0];
  dst->inner[1][0] = v1.inner[0][1];
  dst->inner[1][1] = v1.inner[1][0];
  dst->inner[2][0] = v1.inner[1][1];
  dst->inner[2][1] = v1.inner[2][0];
}
#endif

static inline void bf384_shift_left_1(bf384_t* value) {
  bf384_t rhs;
  bf384_shift_right_64(&rhs, value);
  for (unsigned int i = 0; i != ARRAY_SIZE(value->inner); ++i) {
    value->inner[i] = (value->inner[i] << 1) | (rhs.inner[i] >> 63);
  }
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint64_t
bf384_bit_to_uint64_mask(const bf384_t* value, unsigned int bit) {
  const unsigned int inner_idx = bit / 128;
  const unsigned int inner_bit = bit % 128;
  const unsigned int byte_idx  = inner_bit / 64;
  const unsigned int bit_idx   = inner_bit % 64;

  return -((value->inner[inner_idx][byte_idx] >> bit_idx) & 1);
}

void bf384_mul_128_inplace(bf384_t* lhs, const bf128_t* rhs) {
  bf128_t mod;
  bf128_load(&mod, bf384_modulus_bytes);
  bf384_t tmp;
  bf384_copy(&tmp, lhs);
  bf384_and_64(lhs, lhs, bf128_bit_to_uint64_mask(rhs, 0));
  for (unsigned int idx = 1; idx != 128; ++idx) {
    const uint64_t mask = bf384_bit_to_uint64_mask(&tmp, 384 - 1);
    bf384_shift_left_1(&tmp);
    tmp.inner[0] ^= mod & mask;

    bf384_t tmp1;
    bf384_and_64(&tmp1, &tmp, bf128_bit_to_uint64_mask(rhs, idx));
    bf384_add_inplace(lhs, &tmp1);
  }
}

// GF(2^576)

ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf576_and_64(bf576_t* dst, const bf576_t* lhs,
                                                                   bf64_t rhs) {
  for (unsigned int i = 0; i != ARRAY_SIZE(lhs->inner); ++i) {
    dst->inner[i] = lhs->inner[i] & rhs;
  }
}

#if __has_builtin(__builtin_shufflevector)
ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf576_shift_right_64(bf576_t* dst,
                                                                           const bf576_t* src) {
  bf576_t v1;
  bf576_copy(&v1, src);
  const bf256_t zero = {0};
  dst->inner[0]      = __builtin_shufflevector(v1.inner[0], zero, 4, 0, 1, 7);
  dst->inner[1]      = __builtin_shufflevector(v1.inner[1], zero, 4, 0, 1, 7) |
                  __builtin_shufflevector(v1.inner[0], zero, 2, 5, 6, 7);
  dst->inner[2] = __builtin_shufflevector(v1.inner[2], zero, 4, 0, 1, 7) |
                  __builtin_shufflevector(v1.inner[1], zero, 2, 5, 6, 7);
}
#else
ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf576_shift_right_64(bf576_t* dst,
                                                                           const bf576_t* src) {
  bf576_t v1;
  bf576_copy(&v1, src);
  dst->inner[0][0] = 0;
  dst->inner[0][1] = v1.inner[0][0];
  dst->inner[0][2] = v1.inner[0][1];
  dst->inner[0][3] = 0;
  dst->inner[1][0] = v1.inner[0][2];
  dst->inner[1][1] = v1.inner[1][0];
  dst->inner[1][2] = v1.inner[1][1];
  dst->inner[1][3] = 0;
  dst->inner[2][0] = v1.inner[1][2];
  dst->inner[2][1] = v1.inner[2][0];
  dst->inner[2][2] = v1.inner[2][1];
  dst->inner[2][3] = 0;
}
#endif

static inline void bf576_shift_left_1(bf576_t* value) {
  bf576_t rhs;
  bf576_shift_right_64(&rhs, value);
  for (unsigned int i = 0; i != ARRAY_SIZE(value->inner); ++i) {
    value->inner[i] = (value->inner[i] << 1) | (rhs.inner[i] >> 63);
  }
}

ATTR_PURE ATTR_ALWAYS_INLINE static inline uint64_t bf576_bit_to_uint64_mask(const bf576_t* value,
                                                                             unsigned int bit) {
  const unsigned int inner_idx = bit / 192;
  const unsigned int inner_bit = bit % 192;
  const unsigned int byte_idx  = inner_bit / 64;
  const unsigned int bit_idx   = inner_bit % 64;

  return -((value->inner[inner_idx][byte_idx] >> bit_idx) & 1);
}

void bf576_mul_192_inplace(bf576_t* lhs, const bf192_t* rhs) {
  bf192_t mod;
  bf192_load(&mod, bf576_modulus_bytes);
  bf576_t tmp;
  bf576_copy(&tmp, lhs);
  bf576_and_64(lhs, lhs, bf192_bit_to_uint64_mask(rhs, 0));
  for (unsigned int idx = 1; idx != 192; ++idx) {
    const uint64_t mask = bf576_bit_to_uint64_mask(&tmp, 576 - 1);
    bf576_shift_left_1(&tmp);
    tmp.inner[0] ^= mod & mask;

    bf576_t tmp1;
    bf576_and_64(&tmp1, &tmp, bf192_bit_to_uint64_mask(rhs, idx));
    bf576_add_inplace(lhs, &tmp1);
  }
}

// GF(2^768)

ATTR_ALWAYS_INLINE static inline void bf768_and_64(bf768_t* dst, const bf768_t* lhs, bf64_t rhs) {
  for (unsigned int i = 0; i != ARRAY_SIZE(lhs->inner); ++i) {
    dst->inner[i] = lhs->inner[i] & rhs;
  }
}

#if __has_builtin(__builtin_shufflevector)
ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf768_shift_right_64(bf768_t* dst,
                                                                           const bf768_t* src) {
  bf768_t v1;
  bf768_copy(&v1, src);
  const bf256_t zero = {0};
  dst->inner[0]      = __builtin_shufflevector(v1.inner[0], zero, 4, 0, 1, 2);
  dst->inner[1]      = __builtin_shufflevector(v1.inner[1], zero, 4, 0, 1, 2) |
                  __builtin_shufflevector(v1.inner[0], zero, 3, 5, 6, 7);
  dst->inner[2] = __builtin_shufflevector(v1.inner[2], zero, 4, 0, 1, 2) |
                  __builtin_shufflevector(v1.inner[1], zero, 3, 5, 6, 7);
}
#else
ATTR_ALWAYS_INLINE static inline void bf768_shift_right_64(bf768_t* dst, const bf768_t* src) {
  bf768_t v1;
  bf768_copy(&v1, src);
  dst->inner[0][0] = 0;
  dst->inner[0][1] = v1.inner[0][0];
  dst->inner[0][2] = v1.inner[0][1];
  dst->inner[0][3] = v1.inner[0][2];
  dst->inner[1][0] = v1.inner[0][3];
  dst->inner[1][1] = v1.inner[1][0];
  dst->inner[1][2] = v1.inner[1][1];
  dst->inner[1][3] = v1.inner[1][2];
  dst->inner[2][0] = v1.inner[1][3];
  dst->inner[2][1] = v1.inner[2][0];
  dst->inner[2][2] = v1.inner[2][1];
  dst->inner[2][3] = v1.inner[2][2];
}
#endif

static inline void bf768_shift_left_1(bf768_t* value) {
  bf768_t rhs;
  bf768_shift_right_64(&rhs, value);
  for (unsigned int i = 0; i != ARRAY_SIZE(value->inner); ++i) {
    value->inner[i] = (value->inner[i] << 1) | (rhs.inner[i] >> 63);
  }
}

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline uint64_t
bf768_bit_to_uint64_mask(const bf768_t* value, unsigned int bit) {
  const unsigned int inner_idx = bit / 256;
  const unsigned int inner_bit = bit % 256;
  const unsigned int byte_idx  = inner_bit / 64;
  const unsigned int bit_idx   = inner_bit % 64;

  return -((value->inner[inner_idx][byte_idx] >> bit_idx) & 1);
}

void bf768_mul_256_inplace(bf768_t* lhs, const bf256_t* rhs) {
  bf256_t mod;
  bf256_load(&mod, bf768_modulus_bytes);
  bf768_t tmp;
  bf768_copy(&tmp, lhs);
  bf768_and_64(lhs, lhs, bf256_bit_to_uint64_mask(rhs, 0));
  for (unsigned int idx = 1; idx != 256; ++idx) {
    const uint64_t mask = bf768_bit_to_uint64_mask(&tmp, 768 - 1);
    bf768_shift_left_1(&tmp);
    tmp.inner[0] ^= mod & mask;

    bf768_t tmp1;
    bf768_and_64(&tmp1, &tmp, bf256_bit_to_uint64_mask(rhs, idx));
    bf768_add_inplace(lhs, &tmp1);
  }
}

void bf128_sq_bit(bf128_t* out_tag, const bf128_t* in_tag) {
  out_tag[7] = in_tag[6] ^ in_tag[7];
  out_tag[0] = in_tag[0] ^ in_tag[4] ^ in_tag[6];
  out_tag[1] = in_tag[4] ^ out_tag[7];
  out_tag[2] = in_tag[1] ^ in_tag[5];
  out_tag[3] = out_tag[1] ^ in_tag[5];
  out_tag[4] = in_tag[2] ^ in_tag[4] ^ in_tag[7];
  out_tag[5] = in_tag[5] ^ in_tag[6];
  out_tag[6] = in_tag[3] ^ in_tag[5];
}

void bf192_sq_bit(bf192_t* out_tag, const bf192_t* in_tag) {
  out_tag[7] = in_tag[6] ^ in_tag[7];
  out_tag[0] = in_tag[0] ^ in_tag[4] ^ in_tag[6];
  out_tag[1] = in_tag[4] ^ out_tag[7];
  out_tag[2] = in_tag[1] ^ in_tag[5];
  out_tag[3] = out_tag[1] ^ in_tag[5];
  out_tag[4] = in_tag[2] ^ in_tag[4] ^ in_tag[7];
  out_tag[5] = in_tag[5] ^ in_tag[6];
  out_tag[6] = in_tag[3] ^ in_tag[5];
}

void bf256_sq_bit(bf256_t* out_tag, const bf256_t* in_tag) {
  out_tag[7] = in_tag[6] ^ in_tag[7];
  out_tag[0] = in_tag[0] ^ in_tag[4] ^ in_tag[6];
  out_tag[1] = in_tag[4] ^ out_tag[7];
  out_tag[2] = in_tag[1] ^ in_tag[5];
  out_tag[3] = out_tag[1] ^ in_tag[5];
  out_tag[4] = in_tag[2] ^ in_tag[4] ^ in_tag[7];
  out_tag[5] = in_tag[5] ^ in_tag[6];
  out_tag[6] = in_tag[3] ^ in_tag[5];
}
#endif
