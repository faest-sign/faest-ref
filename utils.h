/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_UTILS_H
#define FAEST_UTILS_H

#include <stdlib.h>
#include <stdint.h>
#include <assert.h>

#include "compat.h"
#include "macros.h"
#include "instances.h"

FAEST_BEGIN_C_DECL

#define get_bit(value, index) (((value) >> (index)) & 1)
#define set_bit(value, index) ((value) << (index))
#define ptr_get_bit(value, index) (((value)[(index) / 8] >> ((index) % 8)) & 1)
#define ptr_set_bit(dst, index, value)                                                             \
  do {                                                                                             \
    const unsigned int ptr_set_bit_index_mod_8 = (index) % 8;                                      \
    (dst)[(index) / 8] = ((dst)[(index) / 8] & ~(1 << ptr_set_bit_index_mod_8)) |                  \
                         ((value) << ptr_set_bit_index_mod_8);                                     \
  } while (0)
#define ptr_xor_bit(dst, index, value) (dst)[(index) / 8] ^= ((value) & 1u) << ((index) % 8)

uint16_t extract_bit_slice(const uint8_t* src, unsigned int offset, unsigned int bits);

ATTR_CONST static inline uint64_t bit_word_mask(size_t bits) {
  return bits >= 64 ? UINT64_MAX : ((UINT64_C(1) << bits) - 1);
}

// caller is responsible that b is only 0 or 1
static inline uint32_t ct_select_if_u32(uint32_t v, uint32_t b) {
#if defined(__clang__) &&                                                                          \
    (defined(__x86_64__) || defined(__i386__) || defined(_M_X64) || defined(_M_IX86))
  uint32_t mask = (uint32_t)b;
  __asm__("neg{l %0| %0}\n\t"
          "and{l %0, %1| %1, %0}"
          : "+&r"(mask), "+r"(v)
          :
          : "cc");
  return v;
#else
  return v & (-(uint32_t)b);
#endif
}

// caller is responsible that b is only 0 or 1
static inline uint64_t ct_select_if_u64(uint64_t v, uint64_t b) {
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
  uint64_t mask = b;
  __asm__("neg{q %0| %0}\n\t"
          "and{q %0, %1| %1, %0}"
          : "+&r"(mask), "+r"(v)
          :
          : "cc");
  return v;
#elif defined(__clang__) && (defined(__i386__) || defined(_M_IX86))
  uint32_t mask = (uint32_t)b;
  uint32_t low = (uint32_t)v, high = (uint32_t)(v >> 32);
  __asm__("neg{l %0| %0}\n\t"
          "and{l %0, %1| %1, %0}\n\t"
          "and{l %0, %2| %2, %0}"
          : "+&r"(mask), "+r"(low), "+r"(high)
          :
          : "cc");
  return (uint64_t)low | ((uint64_t)high << 32);
#else
  return v & (-b);
#endif
}

// DecodeAllChall_3
int decode_all_chall_3(uint16_t* decoded_chall, const uint8_t* chall,
                       const faest_paramset_t* params);

// for cases where len is small and dynamic dispath does not pay off
static inline void xor_small_u8_array(uint8_t* out, const uint8_t* a, const uint8_t* b,
                                      size_t len) {
  for (size_t i = 0; i < len; ++i) {
    out[i] = a[i] ^ b[i];
  }
}

// for cases where len is small and dynamic dispath does not pay off
static inline void xor_small_u8_array_inplace(uint8_t* out, const uint8_t* a, size_t len) {
  for (size_t i = 0; i < len; ++i) {
    out[i] ^= a[i];
  }
}

// for cases where len is small and dynamic dispath does not pay off
static inline void masked_xor_small_u8_array(uint8_t* out, const uint8_t* a, const uint8_t* b,
                                             uint8_t mask_bit, size_t len) {
#if defined(__clang__) &&                                                                          \
    (defined(__x86_64__) || defined(__i386__) || defined(_M_X64) || defined(_M_IX86))
  uint8_t mask = mask_bit & 1u;
  __asm__ volatile("test{ %[len], %[len]| %[len], %[len]}\n\t"
                   "jz .Lmasked_xor_done%=\n\t"
                   "neg{b %[mask]| %[mask]}\n\t"
                   ".Lmasked_xor_loop%=:\n\t"
                   "mov{b (%[b]), %%al| al, BYTE PTR [%[b]]}\n\t"
                   "and{b %[mask], %%al| al, %[mask]}\n\t"
                   "xor{b (%[a]), %%al| al, BYTE PTR [%[a]]}\n\t"
                   "mov{b %%al, (%[out])| BYTE PTR [%[out]], al}\n\t"
                   "inc %[a]\n\t"
                   "inc %[b]\n\t"
                   "inc %[out]\n\t"
                   "dec %[len]\n\t"
                   "jnz .Lmasked_xor_loop%=\n\t"
                   ".Lmasked_xor_done%=:"
                   : [out] "+&r"(out), [a] "+&r"(a), [b] "+&r"(b), [len] "+&r"(len),
                     [mask] "+&q"(mask)
                   :
                   : "eax", "cc", "memory");
#else
  const uint8_t mask = -(mask_bit & 1u);
  for (size_t i = 0; i < len; ++i) {
    out[i] = a[i] ^ (b[i] & mask);
  }
#endif
}

void xor_u8_array(uint8_t* out, const uint8_t* a, const uint8_t* b, size_t len);
void xor_u8_array_inplace(uint8_t* out, const uint8_t* a, size_t len);

void masked_xor_u8_array(uint8_t* out, const uint8_t* a, const uint8_t* b, uint8_t mask_bit,
                         size_t len);

#if 0
void print_u8_array(const char* label, const uint8_t* arr, size_t m);

void print_u8_array_bits(const char* label, const uint8_t* arr, size_t m);
#endif

// A matrix with stored as a linear array with rows seperated by the stored stride.
typedef struct {
  uint8_t* data;
  size_t stride;
} byte_matrix_t;

ATTR_PURE static inline uint8_t* matrix_row(const byte_matrix_t* matrix, size_t row) {
  return matrix->data + row * matrix->stride;
}

byte_matrix_t alloc_matrix(size_t rows, size_t stride);
void clear_matrix(const byte_matrix_t* matrix, size_t rows);
void free_matrix(byte_matrix_t* matrix);

void transpose_matrix(const byte_matrix_t* v, const byte_matrix_t* v_row_maj,
                      unsigned int v_row_bits_len, unsigned int v_col_bits_len);

FAEST_END_C_DECL

#endif
