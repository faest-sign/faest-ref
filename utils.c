/*
 *  SPDX-License-Identifier: MIT
 */

#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "utils.h"

#include "cpu.h"
#if defined(HAVE_AVX512VL) || defined(HAVE_AVX2)
#include <immintrin.h>
#elif defined(HAVE_SSE2)
#include <emmintrin.h>
#endif
#if defined(HAVE_NEON)
#if defined(_MSC_VER) && !defined(__clang__) && (defined(_M_ARM64) || defined(_M_ARM64EC))
#include <arm64_neon.h>
#else
#include <arm_neon.h>
#endif
#endif

#include <assert.h>
#include <string.h>

uint16_t extract_bit_slice(const uint8_t* src, unsigned int offset, unsigned int bits) {
  const unsigned int bit_offset = offset & 7;
  const unsigned int byte_idx   = offset >> 3;
  assert(bits > 0 && bits <= 16);

  uint32_t value = src[byte_idx] >> bit_offset;
  if (bit_offset + bits > 8) {
    value |= (uint32_t)src[byte_idx + 1] << (8 - bit_offset);
  }
  if (bit_offset + bits > 16) {
    value |= (uint32_t)src[byte_idx + 2] << (16 - bit_offset);
  }
  return (uint16_t)(value & ((UINT32_C(1) << bits) - 1));
}

// DecodeChall_3
static int decode_chall_3(uint16_t* decoded_chall, const uint8_t* chall, unsigned int i,
                          const faest_paramset_t* params) {
  if (i >= params->tau) {
    return FAEST_ERROR_INVALID_SIGNATURE;
  }

  const unsigned int t1 = params->tau1;
  const unsigned int k  = params->k;

  unsigned int lo;
  unsigned int hi;
  if (i < t1) {
    lo = i * k;
    hi = (i + 1) * k;
  } else {
    const unsigned int t = i - t1;

    lo = (t1 * k) + (t * (k - 1));
    hi = (t1 * k) + ((t + 1) * (k - 1));
  }

  *decoded_chall = extract_bit_slice(chall, lo, hi - lo);
  return 0;
}

int decode_all_chall_3(uint16_t* decoded_chall, const uint8_t* chall,
                       const faest_paramset_t* params) {
  for (unsigned int i = 0; i != params->tau; ++i) {
    if (decode_chall_3(&decoded_chall[i], chall, i, params) != 0) {
      return FAEST_ERROR_INVALID_SIGNATURE;
    }
  }
  return 0;
}

#if defined(HAVE_AVX512VL)
ATTR_TARGET_AVX512VL static inline void xor_u8_array_512(uint8_t* out, const uint8_t* a,
                                                         const uint8_t* b, size_t len) {
  const size_t blocks = len / sizeof(__m512i);
  for (size_t idx = 0; idx != blocks;
       ++idx, a += sizeof(__m512i), b += sizeof(__m512i), out += sizeof(__m512i)) {
    const __m512i_u* pa = (const __m512i_u*)a;
    const __m512i_u* pb = (const __m512i_u*)b;
    __m512i_u* pout     = (__m512i_u*)out;

    _mm512_storeu_si512(pout, _mm512_xor_si512(_mm512_loadu_si512(pa), _mm512_loadu_si512(pb)));
  }

  xor_small_u8_array(out, a, b, len - blocks * sizeof(__m512i));
}

ATTR_TARGET_AVX512VL static inline void xor_u8_array_inplace_512(uint8_t* out, const uint8_t* a,
                                                                 size_t len) {
  const size_t blocks = len / sizeof(__m512i);
  for (size_t idx = 0; idx != blocks; ++idx, a += sizeof(__m512i), out += sizeof(__m512i)) {
    const __m512i_u* pa = (const __m512i_u*)a;
    __m512i_u* pout     = (__m512i_u*)out;

    _mm512_storeu_si512(pout, _mm512_xor_si512(_mm512_loadu_si512(pout), _mm512_loadu_si512(pa)));
  }

  xor_small_u8_array_inplace(out, a, len - blocks * sizeof(__m512i));
}
#endif

#if defined(HAVE_AVX2)
ATTR_TARGET_AVX2 static inline void xor_u8_array_256(uint8_t* out, const uint8_t* a,
                                                     const uint8_t* b, size_t len) {
  const size_t blocks = len / sizeof(__m256i);
  for (size_t idx = 0; idx != blocks;
       ++idx, a += sizeof(__m256i), b += sizeof(__m256i), out += sizeof(__m256i)) {
    const __m256i_u* pa = (const __m256i_u*)a;
    const __m256i_u* pb = (const __m256i_u*)b;
    __m256i_u* pout     = (__m256i_u*)out;

    _mm256_storeu_si256(pout, _mm256_xor_si256(_mm256_loadu_si256(pa), _mm256_loadu_si256(pb)));
  }

  xor_small_u8_array(out, a, b, len - blocks * sizeof(__m256i));
}

ATTR_TARGET_AVX2 static inline void xor_u8_array_inplace_256(uint8_t* out, const uint8_t* a,
                                                             size_t len) {
  const size_t blocks = len / sizeof(__m256i);
  for (size_t idx = 0; idx != blocks; ++idx, a += sizeof(__m256i), out += sizeof(__m256i)) {
    const __m256i_u* pa = (const __m256i_u*)a;
    __m256i_u* pout     = (__m256i_u*)out;

    _mm256_storeu_si256(pout, _mm256_xor_si256(_mm256_loadu_si256(pout), _mm256_loadu_si256(pa)));
  }

  xor_small_u8_array_inplace(out, a, len - blocks * sizeof(__m256i));
}
#endif

#if defined(HAVE_SSE2)
ATTR_TARGET_SSE2 static inline void xor_u8_array_128(uint8_t* out, const uint8_t* a,
                                                     const uint8_t* b, size_t len) {
  const size_t blocks = len / sizeof(__m128i);
  for (size_t idx = 0; idx != blocks;
       ++idx, a += sizeof(__m128i), b += sizeof(__m128i), out += sizeof(__m128i)) {
    const __m128i_u* pa = (const __m128i_u*)a;
    const __m128i_u* pb = (const __m128i_u*)b;
    __m128i_u* pout     = (__m128i_u*)out;

    _mm_storeu_si128(pout, _mm_xor_si128(_mm_loadu_si128(pa), _mm_loadu_si128(pb)));
  }

  xor_small_u8_array(out, a, b, len - blocks * sizeof(__m128i));
}

ATTR_TARGET_SSE2 static inline void xor_u8_array_inplace_128(uint8_t* out, const uint8_t* a,
                                                             size_t len) {
  const size_t blocks = len / sizeof(__m128i);
  for (size_t idx = 0; idx != blocks; ++idx, a += sizeof(__m128i), out += sizeof(__m128i)) {
    const __m128i_u* pa = (const __m128i_u*)a;
    __m128i_u* pout     = (__m128i_u*)out;

    _mm_storeu_si128(pout, _mm_xor_si128(_mm_loadu_si128(pout), _mm_loadu_si128(pa)));
  }

  xor_small_u8_array_inplace(out, a, len - blocks * sizeof(__m128i));
}
#elif defined(HAVE_NEON)
ATTR_TARGET_NEON static inline void xor_u8_array_128(uint8_t* out, const uint8_t* a,
                                                     const uint8_t* b, size_t len) {
  const size_t blocks = len / sizeof(uint8x16_t);
  for (size_t idx = 0; idx != blocks;
       ++idx, a += sizeof(uint8x16_t), b += sizeof(uint8x16_t), out += sizeof(uint8x16_t)) {
    vst1q_u8(out, veorq_u8(vld1q_u8(a), vld1q_u8(b)));
  }

  xor_small_u8_array(out, a, b, len - blocks * sizeof(uint8x16_t));
}

ATTR_TARGET_NEON static inline void xor_u8_array_inplace_128(uint8_t* out, const uint8_t* a,
                                                             size_t len) {
  const size_t blocks = len / sizeof(uint8x16_t);
  for (size_t idx = 0; idx != blocks; ++idx, a += sizeof(uint8x16_t), out += sizeof(uint8x16_t)) {
    vst1q_u8(out, veorq_u8(vld1q_u8(out), vld1q_u8(a)));
  }

  xor_small_u8_array_inplace(out, a, len - blocks * sizeof(uint8x16_t));
}
#endif

static inline void xor_u8_array_64(uint8_t* out, const uint8_t* a, const uint8_t* b, size_t len) {
  const size_t blocks = len / sizeof(uint64_t);
  for (size_t idx = 0; idx != blocks;
       ++idx, a += sizeof(uint64_t), b += sizeof(uint64_t), out += sizeof(uint64_t)) {
    uint64_t lhs;
    uint64_t rhs;
    memcpy(&lhs, a, sizeof(lhs));
    memcpy(&rhs, b, sizeof(rhs));
    lhs ^= rhs;
    memcpy(out, &lhs, sizeof(lhs));
  }

  xor_small_u8_array(out, a, b, len - blocks * sizeof(uint64_t));
}

static inline void xor_u8_array_inplace_64(uint8_t* out, const uint8_t* a, size_t len) {
  const size_t blocks = len / sizeof(uint64_t);
  for (size_t idx = 0; idx != blocks; ++idx, a += sizeof(uint64_t), out += sizeof(uint64_t)) {
    uint64_t lhs;
    uint64_t rhs;
    memcpy(&lhs, out, sizeof(lhs));
    memcpy(&rhs, a, sizeof(rhs));
    lhs ^= rhs;
    memcpy(out, &lhs, sizeof(lhs));
  }

  xor_small_u8_array_inplace(out, a, len - blocks * sizeof(uint64_t));
}

#if defined(HAVE_AVX512VL)
ATTR_TARGET_AVX512VL static inline void masked_xor_u8_array_512(uint8_t* out, const uint8_t* a,
                                                                const uint8_t* b, uint8_t mask_bit,
                                                                size_t len) {
  const size_t blocks = len / sizeof(__m512i);
  const __mmask8 mask = -(__mmask8)mask_bit;
  for (size_t idx = 0; idx != blocks;
       ++idx, a += sizeof(__m512i), b += sizeof(__m512i), out += sizeof(__m512i)) {
    const __m512i_u* pa = (const __m512i_u*)a;
    const __m512i_u* pb = (const __m512i_u*)b;
    __m512i_u* pout     = (__m512i_u*)out;

    _mm512_storeu_si512(
        pout, _mm512_xor_si512(_mm512_loadu_si512(pa), _mm512_maskz_loadu_epi64(mask, pb)));
  }

  masked_xor_small_u8_array(out, a, b, mask_bit, len - blocks * sizeof(__m512i));
}
#endif

#if defined(HAVE_AVX2)
ATTR_TARGET_AVX2 static inline void masked_xor_u8_array_256(uint8_t* out, const uint8_t* a,
                                                            const uint8_t* b, uint8_t mask_bit,
                                                            size_t len) {
  const size_t blocks = len / sizeof(__m256i);
  const __m256i mask  = _mm256_set1_epi64x(-(uint64_t)mask_bit);
  for (size_t idx = 0; idx != blocks;
       ++idx, a += sizeof(__m256i), b += sizeof(__m256i), out += sizeof(__m256i)) {
    const __m256i_u* pa = (const __m256i_u*)a;
    const __m256i_u* pb = (const __m256i_u*)b;
    __m256i_u* pout     = (__m256i_u*)out;

    _mm256_storeu_si256(pout, _mm256_xor_si256(_mm256_loadu_si256(pa),
                                               _mm256_and_si256(_mm256_loadu_si256(pb), mask)));
  }

  masked_xor_small_u8_array(out, a, b, mask_bit, len - blocks * sizeof(__m256i));
}
#endif

#if defined(HAVE_SSE2)
ATTR_TARGET_SSE2 static inline void masked_xor_u8_array_128(uint8_t* out, const uint8_t* a,
                                                            const uint8_t* b, uint8_t mask_bit,
                                                            size_t len) {
  const size_t blocks = len / sizeof(__m128i);
  const __m128i mask  = _mm_set1_epi64x(-(uint64_t)mask_bit);
  for (size_t idx = 0; idx != blocks;
       ++idx, a += sizeof(__m128i), b += sizeof(__m128i), out += sizeof(__m128i)) {
    const __m128i_u* pa = (const __m128i_u*)a;
    const __m128i_u* pb = (const __m128i_u*)b;
    __m128i_u* pout     = (__m128i_u*)out;

    _mm_storeu_si128(pout,
                     _mm_xor_si128(_mm_loadu_si128(pa), _mm_and_si128(_mm_loadu_si128(pb), mask)));
  }

  masked_xor_small_u8_array(out, a, b, mask_bit, len - blocks * sizeof(__m128i));
}
#elif defined(HAVE_NEON)
ATTR_TARGET_NEON static inline void masked_xor_u8_array_128(uint8_t* out, const uint8_t* a,
                                                            const uint8_t* b, uint8_t mask_bit,
                                                            size_t len) {
  const size_t blocks   = len / sizeof(uint8x16_t);
  const uint8x16_t mask = vdupq_n_u8((uint8_t)-mask_bit);
  for (size_t idx = 0; idx != blocks;
       ++idx, a += sizeof(uint8x16_t), b += sizeof(uint8x16_t), out += sizeof(uint8x16_t)) {
    vst1q_u8(out, veorq_u8(vld1q_u8(a), vandq_u8(vld1q_u8(b), mask)));
  }

  masked_xor_small_u8_array(out, a, b, mask_bit, len - blocks * sizeof(uint8x16_t));
}
#endif

static inline void masked_xor_u8_array_64(uint8_t* out, const uint8_t* a, const uint8_t* b,
                                          uint8_t mask_bit, size_t len) {
  const size_t blocks = len / sizeof(uint64_t);
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
  size_t remaining = blocks;
  uint64_t mask    = mask_bit;
  __asm__ volatile("test{ %[remaining], %[remaining]| %[remaining], %[remaining]}\n\t"
                   "jz .Lmasked_xor_64_done%=\n\t"
                   "neg{q %[mask]| %[mask]}\n\t"
                   ".Lmasked_xor_64_loop%=:\n\t"
                   "mov{q (%[b]), %%rax| rax, QWORD PTR [%[b]]}\n\t"
                   "and{q %[mask], %%rax| rax, %[mask]}\n\t"
                   "xor{q (%[a]), %%rax| rax, QWORD PTR [%[a]]}\n\t"
                   "mov{q %%rax, (%[out])| QWORD PTR [%[out]], rax}\n\t"
                   "add{q $8, %[a]| %[a], 8}\n\t"
                   "add{q $8, %[b]| %[b], 8}\n\t"
                   "add{q $8, %[out]| %[out], 8}\n\t"
                   "dec %[remaining]\n\t"
                   "jnz .Lmasked_xor_64_loop%=\n\t"
                   ".Lmasked_xor_64_done%=:"
                   : [out] "+&r"(out), [a] "+&r"(a), [b] "+&r"(b), [remaining] "+&r"(remaining),
                     [mask] "+&r"(mask)
                   :
                   : "rax", "cc", "memory");
#elif defined(__clang__) && (defined(__i386__) || defined(_M_IX86))
  size_t remaining = blocks;
  uint32_t mask    = mask_bit;
  __asm__ volatile("test{ %[remaining], %[remaining]| %[remaining], %[remaining]}\n\t"
                   "jz .Lmasked_xor_64_done%=\n\t"
                   "neg{l %[mask]| %[mask]}\n\t"
                   ".Lmasked_xor_64_loop%=:\n\t"
                   "mov{l (%[b]), %%eax| eax, DWORD PTR [%[b]]}\n\t"
                   "and{l %[mask], %%eax| eax, %[mask]}\n\t"
                   "xor{l (%[a]), %%eax| eax, DWORD PTR [%[a]]}\n\t"
                   "mov{l %%eax, (%[out])| DWORD PTR [%[out]], eax}\n\t"
                   "mov{l 4(%[b]), %%eax| eax, DWORD PTR [%[b] + 4]}\n\t"
                   "and{l %[mask], %%eax| eax, %[mask]}\n\t"
                   "xor{l 4(%[a]), %%eax| eax, DWORD PTR [%[a] + 4]}\n\t"
                   "mov{l %%eax, 4(%[out])| DWORD PTR [%[out] + 4], eax}\n\t"
                   "add{l $8, %[a]| %[a], 8}\n\t"
                   "add{l $8, %[b]| %[b], 8}\n\t"
                   "add{l $8, %[out]| %[out], 8}\n\t"
                   "dec %[remaining]\n\t"
                   "jnz .Lmasked_xor_64_loop%=\n\t"
                   ".Lmasked_xor_64_done%=:"
                   : [out] "+&r"(out), [a] "+&r"(a), [b] "+&r"(b), [remaining] "+&r"(remaining),
                     [mask] "+&r"(mask)
                   :
                   : "eax", "cc", "memory");
#else
#if defined(__clang__)
  __asm__("" : "+r"(mask_bit));
#endif
  const uint64_t mask = -(uint64_t)mask_bit;
  for (size_t idx = 0; idx != blocks;
       ++idx, a += sizeof(uint64_t), b += sizeof(uint64_t), out += sizeof(uint64_t)) {
    uint64_t lhs;
    uint64_t rhs;
    memcpy(&lhs, a, sizeof(lhs));
    memcpy(&rhs, b, sizeof(rhs));
    lhs ^= rhs & mask;
    memcpy(out, &lhs, sizeof(lhs));
  }
#endif

  masked_xor_small_u8_array(out, a, b, mask_bit, len - blocks * sizeof(uint64_t));
}

void xor_u8_array(uint8_t* out, const uint8_t* a, const uint8_t* b, size_t len) {
#if defined(HAVE_AVX512VL)
  if (CPU_SUPPORTS_AVX512VL) {
    xor_u8_array_512(out, a, b, len);
    return;
  }
#endif

#if defined(HAVE_AVX2)
  if (CPU_SUPPORTS_AVX2) {
    xor_u8_array_256(out, a, b, len);
    return;
  }
#endif

#if defined(HAVE_SSE2)
  if (CPU_SUPPORTS_SSE2) {
    xor_u8_array_128(out, a, b, len);
    return;
  }
#elif defined(HAVE_NEON)
  if (CPU_SUPPORTS_NEON) {
    xor_u8_array_128(out, a, b, len);
    return;
  }
#endif

  if (len >= sizeof(uint64_t)) {
    xor_u8_array_64(out, a, b, len);
    return;
  }

  for (size_t i = 0; i < len; i++) {
    out[i] = a[i] ^ b[i];
  }
}

void xor_u8_array_inplace(uint8_t* out, const uint8_t* a, size_t len) {
#if defined(HAVE_AVX512VL)
  if (CPU_SUPPORTS_AVX512VL) {
    xor_u8_array_inplace_512(out, a, len);
    return;
  }
#endif

#if defined(HAVE_AVX2)
  if (CPU_SUPPORTS_AVX2) {
    xor_u8_array_inplace_256(out, a, len);
    return;
  }
#endif

#if defined(HAVE_SSE2)
  if (CPU_SUPPORTS_SSE2) {
    xor_u8_array_inplace_128(out, a, len);
    return;
  }
#elif defined(HAVE_NEON)
  if (CPU_SUPPORTS_NEON) {
    xor_u8_array_inplace_128(out, a, len);
    return;
  }
#endif

  if (len >= sizeof(uint64_t)) {
    xor_u8_array_inplace_64(out, a, len);
    return;
  }

  for (size_t i = 0; i < len; i++) {
    out[i] ^= a[i];
  }
}

void masked_xor_u8_array(uint8_t* out, const uint8_t* a, const uint8_t* b, uint8_t mask_bit,
                         size_t len) {
  mask_bit &= 1u;

#if defined(HAVE_AVX512VL)
  if (CPU_SUPPORTS_AVX512VL) {
    masked_xor_u8_array_512(out, a, b, mask_bit, len);
    return;
  }
#endif

#if defined(HAVE_AVX2)
  if (CPU_SUPPORTS_AVX2) {
    masked_xor_u8_array_256(out, a, b, mask_bit, len);
    return;
  }
#endif

#if defined(HAVE_SSE2)
  if (CPU_SUPPORTS_SSE2) {
    masked_xor_u8_array_128(out, a, b, mask_bit, len);
    return;
  }
#elif defined(HAVE_NEON)
  if (CPU_SUPPORTS_NEON) {
    masked_xor_u8_array_128(out, a, b, mask_bit, len);
    return;
  }
#endif

  if (len >= sizeof(uint64_t)) {
    masked_xor_u8_array_64(out, a, b, mask_bit, len);
    return;
  }

  const uint8_t mask = -mask_bit;
  for (size_t i = 0; i < len; i++) {
    out[i] = a[i] ^ (b[i] & mask);
  }
}

#if 0
void print_u8_array(const char* label, const uint8_t* arr, size_t m) {
  printf("%s: ", label);
  for (size_t i = 0; i < m; i++) {
    printf("%02x ", arr[i]);
  }
  printf("\n");
}

void print_u8_array_bits(const char* label, const uint8_t* arr, size_t m) {
  printf("%s: ", label);
  for (size_t i = 0; i < m; i++) {
    for (int b = 0; b < 8; b++) {
      printf("%u", (arr[i] >> b) & 1u);
    }
    printf(" ");
  }
  printf("\n");
}
#endif

// Based on Henry S. Warren, Jr., Hacker's Delight, "Transposing a Bit Matrix":
// https://github.com/hcs0/Hackers-Delight/blob/master/transpose8.c.txt
static inline uint64_t transpose_8x8(uint64_t value) {
  uint64_t tmp = (value ^ (value >> 7)) & UINT64_C(0x00aa00aa00aa00aa);
  value ^= tmp ^ (tmp << 7);
  tmp = (value ^ (value >> 14)) & UINT64_C(0x0000cccc0000cccc);
  value ^= tmp ^ (tmp << 14);
  tmp = (value ^ (value >> 28)) & UINT64_C(0x00000000f0f0f0f0);
  return value ^ tmp ^ (tmp << 28);
}

// 64-bit generalization of the recursive 32x32 mask-and-swap transpose
// https://github.com/hcs0/Hackers-Delight/blob/master/transpose32.c.txt
static void transpose_64x64(uint64_t* value) {
  uint64_t mask = UINT64_C(0x00000000ffffffff);
  for (unsigned int shift = 32; shift != 0;) {
    for (unsigned int idx = 0; idx < 64; idx = (idx + shift + 1) & ~shift) {
      const uint64_t tmp = ((value[idx] >> shift) ^ value[idx + shift]) & mask;
      value[idx] ^= tmp << shift;
      value[idx + shift] ^= tmp;
    }
    shift >>= 1;
    mask ^= mask << shift;
  }
}

#if defined(HAVE_SSE2)
// Apply one stage of a 16x16 mask-and-swap transpose in all eight 16-bit lanes.
#define TRANSPOSE_SSE2_16X16_STAGE(value, shift, mask_value)                                       \
  do {                                                                                             \
    const __m128i mask = _mm_set1_epi16(mask_value);                                               \
    for (unsigned int idx = 0; idx < 16; idx = (idx + (shift) + 1) & ~(shift)) {                   \
      const __m128i tmp = _mm_and_si128(                                                           \
          _mm_xor_si128(_mm_srli_epi16((value)[idx], shift), (value)[idx + (shift)]), mask);       \
      (value)[idx]           = _mm_xor_si128((value)[idx], _mm_slli_epi16(tmp, shift));            \
      (value)[idx + (shift)] = _mm_xor_si128((value)[idx + (shift)], tmp);                         \
    }                                                                                              \
  } while (0)

ATTR_TARGET_SSE2 static void transpose_64x128(const byte_matrix_t* v,
                                              const byte_matrix_t* v_row_maj, unsigned int row,
                                              unsigned int col) {
  for (unsigned int row_offset = 0; row_offset < 64; row_offset += 16) {
    const unsigned int dst_byte = (row + row_offset) / 8;
    const unsigned int src_byte = col / 8;

    __m128i block[16];
    for (unsigned int idx = 0; idx < 16; ++idx) {
      block[idx] =
          _mm_loadu_si128((const __m128i_u*)(matrix_row(v, row + row_offset + idx) + src_byte));
    }

    TRANSPOSE_SSE2_16X16_STAGE(block, 8, 0x00ff);
    TRANSPOSE_SSE2_16X16_STAGE(block, 4, 0x0f0f);
    TRANSPOSE_SSE2_16X16_STAGE(block, 2, 0x3333);
    TRANSPOSE_SSE2_16X16_STAGE(block, 1, 0x5555);

    for (unsigned int idx = 0; idx < 16; ++idx) {
      ATTR_ALIGNED(16) uint16_t output[8];
      _mm_store_si128((__m128i*)output, block[idx]);
      for (unsigned int lane = 0; lane < 8; ++lane) {
        memcpy(matrix_row(v_row_maj, col + 16 * lane + idx) + dst_byte, &output[lane],
               sizeof(output[lane]));
      }
    }
  }
}

#undef TRANSPOSE_SSE2_16X16_STAGE
#endif

#if defined(HAVE_NEON)
// Apply one stage of a 16x16 mask-and-swap transpose in all eight 16-bit lanes.
#define TRANSPOSE_NEON_16X16_STAGE(value, shift, mask_value)                                       \
  do {                                                                                             \
    const uint16x8_t mask = vdupq_n_u16(mask_value);                                               \
    for (unsigned int idx = 0; idx < 16; idx = (idx + (shift) + 1) & ~(shift)) {                   \
      const uint16x8_t tmp =                                                                       \
          vandq_u16(veorq_u16(vshrq_n_u16((value)[idx], shift), (value)[idx + (shift)]), mask);    \
      (value)[idx]           = veorq_u16((value)[idx], vshlq_n_u16(tmp, shift));                   \
      (value)[idx + (shift)] = veorq_u16((value)[idx + (shift)], tmp);                             \
    }                                                                                              \
  } while (0)

ATTR_TARGET_NEON static void transpose_64x128(const byte_matrix_t* v,
                                              const byte_matrix_t* v_row_maj, unsigned int row,
                                              unsigned int col) {
  for (unsigned int row_offset = 0; row_offset < 64; row_offset += 16) {
    const unsigned int dst_byte = (row + row_offset) / 8;
    const unsigned int src_byte = col / 8;
    uint16x8_t block[16];

    for (unsigned int idx = 0; idx < 16; ++idx) {
      uint16_t input[8];
      memcpy(input, matrix_row(v, row + row_offset + idx) + src_byte, sizeof(input));
      for (unsigned int lane = 0; lane < 8; ++lane) {
        input[lane] = le16toh(input[lane]);
      }
      block[idx] = vld1q_u16(input);
    }

    TRANSPOSE_NEON_16X16_STAGE(block, 8, 0x00ff);
    TRANSPOSE_NEON_16X16_STAGE(block, 4, 0x0f0f);
    TRANSPOSE_NEON_16X16_STAGE(block, 2, 0x3333);
    TRANSPOSE_NEON_16X16_STAGE(block, 1, 0x5555);

    for (unsigned int idx = 0; idx < 16; ++idx) {
      uint16_t output[8];
      vst1q_u16(output, block[idx]);
      for (unsigned int lane = 0; lane < 8; ++lane) {
        output[lane] = htole16(output[lane]);
        memcpy(matrix_row(v_row_maj, col + 16 * lane + idx) + dst_byte, &output[lane],
               sizeof(output[lane]));
      }
    }
  }
}

#undef TRANSPOSE_NEON_16X16_STAGE
#endif

#if defined(HAVE_AVX2)
// Apply one stage of a 32x32 mask-and-swap transpose in all eight 32-bit lanes.
#define TRANSPOSE_AVX2_32X32_STAGE(value, shift, mask_value)                                       \
  do {                                                                                             \
    const __m256i mask = _mm256_set1_epi32(mask_value);                                            \
    for (unsigned int idx = 0; idx < 32; idx = (idx + (shift) + 1) & ~(shift)) {                   \
      const __m256i tmp = _mm256_and_si256(                                                        \
          _mm256_xor_si256(_mm256_srli_epi32((value)[idx], shift), (value)[idx + (shift)]), mask); \
      (value)[idx]           = _mm256_xor_si256((value)[idx], _mm256_slli_epi32(tmp, shift));      \
      (value)[idx + (shift)] = _mm256_xor_si256((value)[idx + (shift)], tmp);                      \
    }                                                                                              \
  } while (0)

// Vectorized generalization of the recursive 32x32 transpose
ATTR_TARGET_AVX2 static void transpose_64x256(const byte_matrix_t* v,
                                              const byte_matrix_t* v_row_maj, unsigned int row,
                                              unsigned int col) {
  for (unsigned int row_offset = 0; row_offset < 64; row_offset += 32) {
    const unsigned int dst_byte = (row + row_offset) / 8;
    const unsigned int src_byte = col / 8;

    __m256i block[32];
    for (unsigned int idx = 0; idx < 32; ++idx) {
      block[idx] =
          _mm256_loadu_si256((const __m256i_u*)(matrix_row(v, row + row_offset + idx) + src_byte));
    }

    TRANSPOSE_AVX2_32X32_STAGE(block, 16, 0x0000ffff);
    TRANSPOSE_AVX2_32X32_STAGE(block, 8, 0x00ff00ff);
    TRANSPOSE_AVX2_32X32_STAGE(block, 4, 0x0f0f0f0f);
    TRANSPOSE_AVX2_32X32_STAGE(block, 2, 0x33333333);
    TRANSPOSE_AVX2_32X32_STAGE(block, 1, 0x55555555);

    for (unsigned int idx = 0; idx < 32; ++idx) {
      ATTR_ALIGNED(32) uint32_t output[8];
      _mm256_store_si256((__m256i*)output, block[idx]);
      for (unsigned int lane = 0; lane < 8; ++lane) {
        memcpy(matrix_row(v_row_maj, col + 32 * lane + idx) + dst_byte, &output[lane],
               sizeof(output[lane]));
      }
    }
  }
}

#undef TRANSPOSE_AVX2_32X32_STAGE

#if defined(HAVE_GFNI)
// Transpose the bytes of eight rows independently in each 128-bit lane.
ATTR_TARGET_AVX2_GFNI static inline void transpose_8x32_bytes(const __m256i* in, __m256i* out) {
  const __m256i a0 = _mm256_unpacklo_epi8(in[0], in[1]);
  const __m256i a1 = _mm256_unpackhi_epi8(in[0], in[1]);
  const __m256i a2 = _mm256_unpacklo_epi8(in[2], in[3]);
  const __m256i a3 = _mm256_unpackhi_epi8(in[2], in[3]);
  const __m256i a4 = _mm256_unpacklo_epi8(in[4], in[5]);
  const __m256i a5 = _mm256_unpackhi_epi8(in[4], in[5]);
  const __m256i a6 = _mm256_unpacklo_epi8(in[6], in[7]);
  const __m256i a7 = _mm256_unpackhi_epi8(in[6], in[7]);

  const __m256i b0 = _mm256_unpacklo_epi16(a0, a2);
  const __m256i b1 = _mm256_unpackhi_epi16(a0, a2);
  const __m256i b2 = _mm256_unpacklo_epi16(a1, a3);
  const __m256i b3 = _mm256_unpackhi_epi16(a1, a3);
  const __m256i b4 = _mm256_unpacklo_epi16(a4, a6);
  const __m256i b5 = _mm256_unpackhi_epi16(a4, a6);
  const __m256i b6 = _mm256_unpacklo_epi16(a5, a7);
  const __m256i b7 = _mm256_unpackhi_epi16(a5, a7);

  out[0] = _mm256_unpacklo_epi32(b0, b4);
  out[1] = _mm256_unpackhi_epi32(b0, b4);
  out[2] = _mm256_unpacklo_epi32(b1, b5);
  out[3] = _mm256_unpackhi_epi32(b1, b5);
  out[4] = _mm256_unpacklo_epi32(b2, b6);
  out[5] = _mm256_unpackhi_epi32(b2, b6);
  out[6] = _mm256_unpacklo_epi32(b3, b7);
  out[7] = _mm256_unpackhi_epi32(b3, b7);
}

ATTR_TARGET_AVX2_GFNI static void transpose_64x256_gfni(const byte_matrix_t* v,
                                                        const byte_matrix_t* out, unsigned int row,
                                                        unsigned int col) {
  const __m256i basis = _mm256_set1_epi64x(UINT64_C(0x8040201008040201));
  __m256i block[8][8];
  const unsigned int src_byte = col / 8;
  for (unsigned int group = 0; group < 8; ++group) {
    __m256i in[8];
    for (unsigned int i = 0; i < 8; ++i) {
      in[i] =
          _mm256_loadu_si256((const __m256i_u*)(matrix_row(v, row + 8 * group + 7 - i) + src_byte));
    }

    __m256i transposed[8];
    transpose_8x32_bytes(in, transposed);
    for (unsigned int i = 0; i < 8; ++i) {
      block[i][group] = _mm256_gf2p8affine_epi64_epi8(basis, transposed[i], 0);
    }
  }

  const size_t stride = out->stride;
  uint8_t* dst        = matrix_row(out, col) + row / 8;
  for (unsigned int i = 0; i < 8; ++i) {
    __m256i transposed[8];
    transpose_8x32_bytes(block[i], transposed);

    for (unsigned int j = 0; j < 8; ++j) {
      // i selects a source byte pair, and j selects a bit pair within it.
      const unsigned int dst_col = 16 * i + 8 * (j / 4) + 2 * (j % 4);

      ATTR_ALIGNED(32) uint64_t lanes[4];
      _mm256_store_si256((__m256i*)lanes, transposed[j]);
      for (unsigned int lane = 0; lane < 4; ++lane) {
        memcpy(dst + (dst_col + 128 * (lane / 2) + lane % 2) * stride, &lanes[lane],
               sizeof(lanes[lane]));
      }
    }
  }
}
#endif
#endif

#if defined(HAVE_AVX512VL)
// Apply one stage of a 64x64 mask-and-swap transpose in all eight 64-bit lanes.
#define TRANSPOSE_AVX512_64X64_STAGE(value, shift, mask_value)                                     \
  do {                                                                                             \
    const __m512i mask = _mm512_set1_epi64(mask_value);                                            \
    for (unsigned int idx = 0; idx < 64; idx = (idx + (shift) + 1) & ~(shift)) {                   \
      const __m512i tmp = _mm512_and_si512(                                                        \
          _mm512_xor_si512(_mm512_srli_epi64((value)[idx], shift), (value)[idx + (shift)]), mask); \
      (value)[idx]           = _mm512_xor_si512((value)[idx], _mm512_slli_epi64(tmp, shift));      \
      (value)[idx + (shift)] = _mm512_xor_si512((value)[idx + (shift)], tmp);                      \
    }                                                                                              \
  } while (0)

ATTR_TARGET_AVX512VL static void transpose_64x512(const byte_matrix_t* v,
                                                  const byte_matrix_t* v_row_maj, unsigned int row,
                                                  unsigned int col) {
  const unsigned int dst_byte = row / 8;
  const unsigned int src_byte = col / 8;

  __m512i block[64];
  for (unsigned int idx = 0; idx < 64; ++idx) {
    block[idx] = _mm512_loadu_si512(matrix_row(v, row + idx) + src_byte);
  }

  TRANSPOSE_AVX512_64X64_STAGE(block, 32, UINT64_C(0x00000000ffffffff));
  TRANSPOSE_AVX512_64X64_STAGE(block, 16, UINT64_C(0x0000ffff0000ffff));
  TRANSPOSE_AVX512_64X64_STAGE(block, 8, UINT64_C(0x00ff00ff00ff00ff));
  TRANSPOSE_AVX512_64X64_STAGE(block, 4, UINT64_C(0x0f0f0f0f0f0f0f0f));
  TRANSPOSE_AVX512_64X64_STAGE(block, 2, UINT64_C(0x3333333333333333));
  TRANSPOSE_AVX512_64X64_STAGE(block, 1, UINT64_C(0x5555555555555555));

  for (unsigned int idx = 0; idx < 64; ++idx) {
    ATTR_ALIGNED(64) uint64_t output[8];
    _mm512_store_si512(output, block[idx]);
    for (unsigned int lane = 0; lane < 8; ++lane) {
      memcpy(matrix_row(v_row_maj, col + 64 * lane + idx) + dst_byte, &output[lane],
             sizeof(output[lane]));
    }
  }
}

#undef TRANSPOSE_AVX512_64X64_STAGE

#if defined(HAVE_AVX512BW) && defined(HAVE_GFNI)
// Transpose the bytes of eight rows independently in each 128-bit lane.
ATTR_TARGET_AVX512BW_GFNI static inline void transpose_8x64_bytes(const __m512i* in, __m512i* out) {
  const __m512i a0 = _mm512_unpacklo_epi8(in[0], in[1]);
  const __m512i a1 = _mm512_unpackhi_epi8(in[0], in[1]);
  const __m512i a2 = _mm512_unpacklo_epi8(in[2], in[3]);
  const __m512i a3 = _mm512_unpackhi_epi8(in[2], in[3]);
  const __m512i a4 = _mm512_unpacklo_epi8(in[4], in[5]);
  const __m512i a5 = _mm512_unpackhi_epi8(in[4], in[5]);
  const __m512i a6 = _mm512_unpacklo_epi8(in[6], in[7]);
  const __m512i a7 = _mm512_unpackhi_epi8(in[6], in[7]);

  const __m512i b0 = _mm512_unpacklo_epi16(a0, a2);
  const __m512i b1 = _mm512_unpackhi_epi16(a0, a2);
  const __m512i b2 = _mm512_unpacklo_epi16(a1, a3);
  const __m512i b3 = _mm512_unpackhi_epi16(a1, a3);
  const __m512i b4 = _mm512_unpacklo_epi16(a4, a6);
  const __m512i b5 = _mm512_unpackhi_epi16(a4, a6);
  const __m512i b6 = _mm512_unpacklo_epi16(a5, a7);
  const __m512i b7 = _mm512_unpackhi_epi16(a5, a7);

  out[0] = _mm512_unpacklo_epi32(b0, b4);
  out[1] = _mm512_unpackhi_epi32(b0, b4);
  out[2] = _mm512_unpacklo_epi32(b1, b5);
  out[3] = _mm512_unpackhi_epi32(b1, b5);
  out[4] = _mm512_unpacklo_epi32(b2, b6);
  out[5] = _mm512_unpackhi_epi32(b2, b6);
  out[6] = _mm512_unpacklo_epi32(b3, b7);
  out[7] = _mm512_unpackhi_epi32(b3, b7);
}

ATTR_TARGET_AVX512BW_GFNI static void transpose_64x512_gfni(const byte_matrix_t* v,
                                                            const byte_matrix_t* out,
                                                            unsigned int row, unsigned int col) {
  const __m512i basis = _mm512_set1_epi64(UINT64_C(0x8040201008040201));
  __m512i block[8][8];
  for (unsigned int group = 0; group < 8; ++group) {
    __m512i in[8];
    for (unsigned int i = 0; i < 8; ++i) {
      in[i] = _mm512_loadu_si512(matrix_row(v, row + 8 * group + 7 - i) + col / 8);
    }

    __m512i transposed[8];
    transpose_8x64_bytes(in, transposed);
    for (unsigned int i = 0; i < 8; ++i) {
      block[i][group] = _mm512_gf2p8affine_epi64_epi8(basis, transposed[i], 0);
    }
  }

  const size_t stride   = out->stride;
  const __m512i offsets = _mm512_setr_epi64(0, stride, 128 * stride, 129 * stride, 256 * stride,
                                            257 * stride, 384 * stride, 385 * stride);
  for (unsigned int i = 0; i < 8; ++i) {
    __m512i transposed[8];
    transpose_8x64_bytes(block[i], transposed);
    for (unsigned int j = 0; j < 8; ++j) {
      // i selects a source byte pair, and j selects a bit pair within it.
      const unsigned int dst_col = col + 16 * i + 8 * (j / 4) + 2 * (j % 4);
      uint8_t* dst               = matrix_row(out, dst_col) + row / 8;
      _mm512_i64scatter_epi64(dst, offsets, transposed[j], 1);
    }
  }
}
#endif
#endif

void transpose_matrix(const byte_matrix_t* v, const byte_matrix_t* v_row_maj,
                      unsigned int v_row_bits_len, unsigned int v_col_bits_len) {
  const unsigned int full_rows_64 = v_row_bits_len & ~63;
  unsigned int simd_cols          = 0;

  // All SIMD tiles cover 64 rows, leaving the same row boundary as the scalar
  // 64x64 transpose. Smaller kernels handle the remaining columns.
#if defined(HAVE_AVX512VL)
#if defined(HAVE_AVX512BW) && defined(HAVE_GFNI)
  if (CPU_SUPPORTS_AVX512BW && CPU_SUPPORTS_GFNI) {
    const unsigned int full_cols = v_col_bits_len & ~511;
    for (unsigned int row = 0; row < full_rows_64; row += 64) {
      for (unsigned int col = simd_cols; col < full_cols; col += 512) {
        transpose_64x512_gfni(v, v_row_maj, row, col);
      }
    }
    simd_cols = full_cols;
  }
#endif

  if (CPU_SUPPORTS_AVX512VL) {
    const unsigned int full_cols = v_col_bits_len & ~511;
    for (unsigned int row = 0; row < full_rows_64; row += 64) {
      for (unsigned int col = simd_cols; col < full_cols; col += 512) {
        transpose_64x512(v, v_row_maj, row, col);
      }
    }
    simd_cols = full_cols;
  }
#endif

#if defined(HAVE_AVX2)
#if defined(HAVE_GFNI)
  if (CPU_SUPPORTS_AVX2 && CPU_SUPPORTS_GFNI) {
    const unsigned int full_cols = v_col_bits_len & ~255;
    for (unsigned int row = 0; row < full_rows_64; row += 64) {
      for (unsigned int col = simd_cols; col < full_cols; col += 256) {
        transpose_64x256_gfni(v, v_row_maj, row, col);
      }
    }
    simd_cols = full_cols;
  }
#endif

  if (CPU_SUPPORTS_AVX2) {
    const unsigned int full_cols = v_col_bits_len & ~255;
    for (unsigned int row = 0; row < full_rows_64; row += 64) {
      for (unsigned int col = simd_cols; col < full_cols; col += 256) {
        transpose_64x256(v, v_row_maj, row, col);
      }
    }
    simd_cols = full_cols;
  }
#endif

#if defined(HAVE_SSE2) || defined(HAVE_NEON)
  if (CPU_SUPPORTS_SSE2 || CPU_SUPPORTS_NEON) {
    const unsigned int full_cols = v_col_bits_len & ~127;
    for (unsigned int row = 0; row < full_rows_64; row += 64) {
      for (unsigned int col = simd_cols; col < full_cols; col += 128) {
        transpose_64x128(v, v_row_maj, row, col);
      }
    }
    simd_cols = full_cols;
  }
#endif

  // transpose 64x64 blocks next
  const unsigned int full_cols_64 = v_col_bits_len & ~63;

  for (unsigned int row = 0; row < full_rows_64; row += 64) {
    const unsigned int dst_byte = row / 8;
    for (unsigned int col = simd_cols; col < full_cols_64; col += 64) {
      const unsigned int src_byte = col / 8;

      uint64_t block[64];
      for (unsigned int idx = 0; idx < 64; ++idx) {
        memcpy(&block[idx], matrix_row(v, row + idx) + src_byte, sizeof(block[idx]));
        block[idx] = le64toh(block[idx]);
      }
      transpose_64x64(block);
      for (unsigned int idx = 0; idx < 64; ++idx) {
        block[idx] = htole64(block[idx]);
        memcpy(matrix_row(v_row_maj, col + idx) + dst_byte, &block[idx], sizeof(block[idx]));
      }
    }
  }

  // then do 8x8 blocks
  const unsigned int full_rows_8 = v_row_bits_len & ~7;
  for (unsigned int row = 0; row < full_rows_8; row += 8) {
    const unsigned int dst_byte  = row / 8;
    const unsigned int first_col = row < full_rows_64 ? full_cols_64 : 0;
    for (unsigned int col = first_col; col < v_col_bits_len; col += 8) {
      const unsigned int src_byte = col / 8;
      const unsigned int columns  = MIN(v_col_bits_len - col, 8);

      uint64_t block = 0;
      for (unsigned int bit = 0; bit < 8; ++bit) {
        block |= (uint64_t)matrix_row(v, row + bit)[src_byte] << (bit * 8);
      }
      block = transpose_8x8(block);

      for (unsigned int bit = 0; bit < columns; ++bit) {
        matrix_row(v_row_maj, col + bit)[dst_byte] = (uint8_t)(block >> (bit * 8));
      }
    }
  }

  // for the rest, perform bit operations
  const unsigned int remaining_rows = v_row_bits_len - full_rows_8;
  if (remaining_rows != 0) {
    const unsigned int dst_byte = full_rows_8 / 8;
    const uint8_t mask          = bit_word_mask(remaining_rows);

    for (unsigned int col = 0; col < v_col_bits_len; ++col) {
      uint8_t value = 0;
      for (unsigned int bit = 0; bit < remaining_rows; ++bit) {
        value |= ptr_get_bit(matrix_row(v, full_rows_8 + bit), col) << bit;
      }
      matrix_row(v_row_maj, col)[dst_byte] = (matrix_row(v_row_maj, col)[dst_byte] & ~mask) | value;
    }
  }
}

byte_matrix_t alloc_matrix(size_t rows, size_t stride) {
  byte_matrix_t matrix;
  matrix.data   = faest_calloc(rows, stride);
  matrix.stride = stride;

  return matrix;
}

void clear_matrix(const byte_matrix_t* matrix, size_t rows) {
  faest_explicit_bzero(matrix->data, rows * matrix->stride);
}

void free_matrix(byte_matrix_t* matrix) {
  faest_free(matrix->data);
  matrix->data   = NULL;
  matrix->stride = 0;
}
