/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_FIELDS_AVX512_H
#define FAEST_FIELDS_AVX512_H

#include "fields_bf64.h"

#include <immintrin.h>

#define BF128_ALIGN 16
#define BF192_ALIGN 32
#define BF256_ALIGN 32
#define BF384_ALIGN 64
#define BF576_ALIGN 64
#define BF768_ALIGN 64

typedef struct ATTR_ALIGNED(BF128_ALIGN) {
  __m128i values[1];
} bf128_t;

typedef struct ATTR_ALIGNED(BF192_ALIGN) {
  __m256i values[1];
} bf192_t;

typedef struct ATTR_ALIGNED(BF256_ALIGN) {
  __m256i values[1];
} bf256_t;

typedef struct ATTR_ALIGNED(BF384_ALIGN) {
  __m512i values[1];
} bf384_t;

typedef struct ATTR_ALIGNED(BF576_ALIGN) {
  __m512i values[2];
} bf576_t;

typedef struct ATTR_ALIGNED(BF768_ALIGN) {
  __m512i values[2];
} bf768_t;

// GF(2^128) implementation

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf128_load(bf128_t* dst, const uint8_t* src) {
  dst->values[0] = _mm_loadu_si128((const __m128i_u*)src);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf128_store(uint8_t* dst, const bf128_t* src) {
  _mm_storeu_si128((__m128i_u*)dst, src->values[0]);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf128_copy(bf128_t* dst, const bf128_t* src) {
  for (unsigned int i = 0; i != sizeof(dst->values) / sizeof(dst->values[0]); ++i) {
    dst->values[i] = src->values[i];
  }
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf128_zero(bf128_t* dst) {
  dst->values[0] = _mm_setzero_si128();
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf128_from_bit(bf128_t* dst, uint8_t bit) {
  dst->values[0] = _mm_set_epi64x(0, bit & 1u);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf128_one(bf128_t* dst) {
  bf128_from_bit(dst, 1);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf128_add(bf128_t* dst, const bf128_t* lhs, const bf128_t* rhs) {
  dst->values[0] = _mm_xor_si128(lhs->values[0], rhs->values[0]);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf128_add_inplace(bf128_t* lhs, const bf128_t* rhs) {
  bf128_add(lhs, lhs, rhs);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf128_mul_bit(bf128_t* dst, const bf128_t* lhs, uint8_t rhs) {
  const __m128i mask = _mm_set1_epi32(-(int)(rhs & 1u));
  dst->values[0]     = _mm_and_si128(lhs->values[0], mask);
}

// Multiply lhs by each bit of rhs, from least to most significant.
void bf128_mul_bit_8(bf128_t* dst, const bf128_t* lhs, uint8_t rhs);
void bf128_mul(bf128_t* dst, const bf128_t* lhs, const bf128_t* rhs);
void bf128_square(bf128_t* dst, const bf128_t* lhs);
void bf128_mul_inplace(bf128_t* lhs, const bf128_t* rhs);
void bf128_mul_64_inplace(bf128_t* lhs, bf64_t rhs);

// GF(2^192) implementation

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf192_load(bf192_t* dst, const uint8_t* src) {
  dst->values[0] =
      _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_loadu_si128((const __m128i_u*)src)),
                              _mm_loadl_epi64((const __m128i_u*)(src + 16)), 1);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf192_store(uint8_t* dst, const bf192_t* src) {
  _mm_storeu_si128((__m128i_u*)dst, _mm256_castsi256_si128(src->values[0]));
  _mm_storel_epi64((__m128i_u*)(dst + 16), _mm256_extracti128_si256(src->values[0], 1));
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf192_copy(bf192_t* dst, const bf192_t* src) {
  for (unsigned int i = 0; i != sizeof(dst->values) / sizeof(dst->values[0]); ++i) {
    dst->values[i] = src->values[i];
  }
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf192_zero(bf192_t* dst) {
  dst->values[0] = _mm256_setzero_si256();
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf192_from_bit(bf192_t* dst, uint8_t bit) {
  dst->values[0] = _mm256_set_epi64x(0, 0, 0, bit & 1u);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf192_one(bf192_t* dst) {
  bf192_from_bit(dst, 1);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf192_add(bf192_t* dst, const bf192_t* lhs, const bf192_t* rhs) {
  dst->values[0] = _mm256_xor_si256(lhs->values[0], rhs->values[0]);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf192_add_inplace(bf192_t* lhs, const bf192_t* rhs) {
  bf192_add(lhs, lhs, rhs);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf192_mul_bit(bf192_t* dst, const bf192_t* lhs, uint8_t rhs) {
  const __m256i mask = _mm256_set1_epi32(-(int)(rhs & 1u));
  dst->values[0]     = _mm256_and_si256(lhs->values[0], mask);
}

// Multiply lhs by each bit of rhs, from least to most significant.
void bf192_mul_bit_8(bf192_t* dst, const bf192_t* lhs, uint8_t rhs);
void bf192_mul(bf192_t* dst, const bf192_t* lhs, const bf192_t* rhs);
void bf192_square(bf192_t* dst, const bf192_t* lhs);
void bf192_mul_inplace(bf192_t* lhs, const bf192_t* rhs);
void bf192_mul_64_inplace(bf192_t* lhs, bf64_t rhs);

// GF(2^256) implementation

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf256_load(bf256_t* dst, const uint8_t* src) {
  dst->values[0] = _mm256_loadu_si256((const __m256i_u*)src);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf256_store(uint8_t* dst, const bf256_t* src) {
  _mm256_storeu_si256((__m256i_u*)dst, src->values[0]);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf256_copy(bf256_t* dst, const bf256_t* src) {
  for (unsigned int i = 0; i != sizeof(dst->values) / sizeof(dst->values[0]); ++i) {
    dst->values[i] = src->values[i];
  }
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf256_zero(bf256_t* dst) {
  dst->values[0] = _mm256_setzero_si256();
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf256_from_bit(bf256_t* dst, uint8_t bit) {
  dst->values[0] = _mm256_set_epi64x(0, 0, 0, bit & 1u);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf256_one(bf256_t* dst) {
  bf256_from_bit(dst, 1);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf256_add(bf256_t* dst, const bf256_t* lhs, const bf256_t* rhs) {
  dst->values[0] = _mm256_xor_si256(lhs->values[0], rhs->values[0]);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf256_add_inplace(bf256_t* lhs, const bf256_t* rhs) {
  bf256_add(lhs, lhs, rhs);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf256_mul_bit(bf256_t* dst, const bf256_t* lhs, uint8_t rhs) {
  const __m256i mask = _mm256_set1_epi32(-(int)(rhs & 1u));
  dst->values[0]     = _mm256_and_si256(lhs->values[0], mask);
}

// Multiply lhs by each bit of rhs, from least to most significant.
void bf256_mul_bit_8(bf256_t* dst, const bf256_t* lhs, uint8_t rhs);
void bf256_mul(bf256_t* dst, const bf256_t* lhs, const bf256_t* rhs);
void bf256_square(bf256_t* dst, const bf256_t* lhs);
void bf256_mul_inplace(bf256_t* lhs, const bf256_t* rhs);
void bf256_mul_64_inplace(bf256_t* lhs, bf64_t rhs);

// GF(2^384) implementation

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf384_load(bf384_t* dst, const uint8_t* src) {
  dst->values[0] = _mm512_maskz_loadu_epi64(0x3f, src + 0);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf384_store(uint8_t* dst, const bf384_t* src) {
  _mm512_mask_storeu_epi64(dst + 0, 0x3f, src->values[0]);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf384_copy(bf384_t* dst, const bf384_t* src) {
  for (unsigned int i = 0; i != sizeof(dst->values) / sizeof(dst->values[0]); ++i) {
    dst->values[i] = src->values[i];
  }
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf384_zero(bf384_t* dst) {
  dst->values[0] = _mm512_setzero_si512();
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf384_add(bf384_t* dst, const bf384_t* lhs, const bf384_t* rhs) {
  dst->values[0] = _mm512_xor_si512(lhs->values[0], rhs->values[0]);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf384_add_inplace(bf384_t* lhs, const bf384_t* rhs) {
  bf384_add(lhs, lhs, rhs);
}

// GF(2^576) implementation

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf576_load(bf576_t* dst, const uint8_t* src) {
  dst->values[0] = _mm512_maskz_loadu_epi64(0xff, src + 0);
  dst->values[1] = _mm512_maskz_loadu_epi64(0x01, src + 64);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf576_store(uint8_t* dst, const bf576_t* src) {
  _mm512_mask_storeu_epi64(dst + 0, 0xff, src->values[0]);
  _mm512_mask_storeu_epi64(dst + 64, 0x01, src->values[1]);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf576_copy(bf576_t* dst, const bf576_t* src) {
  for (unsigned int i = 0; i != sizeof(dst->values) / sizeof(dst->values[0]); ++i) {
    dst->values[i] = src->values[i];
  }
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf576_zero(bf576_t* dst) {
  dst->values[0] = _mm512_setzero_si512();
  dst->values[1] = _mm512_setzero_si512();
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf576_add(bf576_t* dst, const bf576_t* lhs, const bf576_t* rhs) {
  dst->values[0] = _mm512_xor_si512(lhs->values[0], rhs->values[0]);
  dst->values[1] = _mm512_xor_si512(lhs->values[1], rhs->values[1]);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf576_add_inplace(bf576_t* lhs, const bf576_t* rhs) {
  bf576_add(lhs, lhs, rhs);
}

// GF(2^768) implementation

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf768_load(bf768_t* dst, const uint8_t* src) {
  dst->values[0] = _mm512_maskz_loadu_epi64(0xff, src + 0);
  dst->values[1] = _mm512_maskz_loadu_epi64(0x0f, src + 64);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf768_store(uint8_t* dst, const bf768_t* src) {
  _mm512_mask_storeu_epi64(dst + 0, 0xff, src->values[0]);
  _mm512_mask_storeu_epi64(dst + 64, 0x0f, src->values[1]);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf768_copy(bf768_t* dst, const bf768_t* src) {
  for (unsigned int i = 0; i != sizeof(dst->values) / sizeof(dst->values[0]); ++i) {
    dst->values[i] = src->values[i];
  }
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf768_zero(bf768_t* dst) {
  dst->values[0] = _mm512_setzero_si512();
  dst->values[1] = _mm512_setzero_si512();
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf768_add(bf768_t* dst, const bf768_t* lhs, const bf768_t* rhs) {
  dst->values[0] = _mm512_xor_si512(lhs->values[0], rhs->values[0]);
  dst->values[1] = _mm512_xor_si512(lhs->values[1], rhs->values[1]);
}

ATTR_TARGET_AVX512VL ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void
bf768_add_inplace(bf768_t* lhs, const bf768_t* rhs) {
  bf768_add(lhs, lhs, rhs);
}

#endif
