/*
 *  SPDX-License-Identifier: MIT
 */

#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "fields_bf2.h"
#include "compat.h"
#include "endian_compat.h"
#include "utils.h"

#include <string.h>

// GF2 polynomials

static inline uint64_t load_src_word(const uint8_t* src, size_t word_idx, size_t rows) {
  const size_t word_bit_offset = word_idx * 64;
  const size_t remaining_bits  = rows - word_bit_offset;
  const uint8_t* src_word      = src + word_idx * sizeof(uint64_t);

  uint64_t ret = 0;
  if (remaining_bits >= 64) {
    memcpy(&ret, src_word, sizeof(ret));
    return le64toh(ret);
  }

  const size_t remaining_bytes = (remaining_bits + 7) / 8;
  memcpy(&ret, src_word, remaining_bytes);
  return le64toh(ret) & bit_word_mask(remaining_bits);
}

static inline void xor_dst_word(uint8_t* dst, size_t word_idx, size_t dst_bits, uint64_t value) {
  if (word_idx >= (dst_bits + 63) / 64) {
    return;
  }

  const size_t remaining_bits = dst_bits - word_idx * 64;
  const size_t word_bits      = MIN(remaining_bits, 64);
  const size_t word_bytes     = (word_bits + 7) / 8;
  uint8_t* dst_word           = dst + word_idx * sizeof(uint64_t);

  uint64_t ret = 0;
  memcpy(&ret, dst_word, word_bytes);
#if defined(FAEST_IS_BIG_ENDIAN)
  ret = le64toh(ret);
#endif
  ret ^= value & bit_word_mask(word_bits);
#if defined(FAEST_IS_BIG_ENDIAN)
  ret = htole64(ret);
#endif
  memcpy(dst_word, &ret, word_bytes);
}

void bf2_matrix_mul_tbl(uint8_t* dst, const uint8_t* src, const uint64_t* table, size_t rows,
                        size_t columns, size_t table_words) {
  const size_t row_words = (rows + 63) / 64;

  for (size_t col = 0; col < columns; ++col) {
    uint64_t acc = 0;
    for (size_t word = 0; word < row_words; ++word) {
      acc ^= load_src_word(src, word, rows) & table[col * table_words + word];
    }
    ptr_set_bit(dst, col, parity64(acc));
  }
}

static inline void xor_shifted_table(uint8_t* dst, size_t dst_bits, const uint64_t* table,
                                     size_t table_bits, size_t shift, uint64_t mask) {
  const size_t table_words    = (table_bits + 63) / 64;
  const size_t dst_word_idx   = shift / 64;
  const size_t dst_bit_offset = shift % 64;

  uint64_t carry = 0;
  for (size_t table_word_idx = 0; table_word_idx < table_words; ++table_word_idx) {
    const uint64_t table_word = table[table_word_idx];
    uint64_t shifted          = table_word;
    if (dst_bit_offset != 0) {
      shifted = (table_word << dst_bit_offset) | carry;
      carry   = table_word >> (64 - dst_bit_offset);
    }
    xor_dst_word(dst, dst_word_idx + table_word_idx, dst_bits, shifted & mask);
  }

  if (dst_bit_offset != 0) {
    xor_dst_word(dst, dst_word_idx + table_words, dst_bits, carry & mask);
  }
}

void bf2_poly_mul(uint8_t* dst, const uint8_t* src, size_t src_bits, const uint64_t* table,
                  size_t table_bits) {
  const size_t src_words = (src_bits + 63) / 64;
  const size_t dst_bits  = src_bits + table_bits - 1;

  for (size_t src_word_idx = 0; src_word_idx < src_words; ++src_word_idx) {
    const uint64_t src_word      = load_src_word(src, src_word_idx, src_bits);
    const size_t remaining_bits  = src_bits - src_word_idx * 64;
    const size_t src_word_bits   = MIN(remaining_bits, 64);
    const size_t dst_word_offset = src_word_idx;

    for (size_t src_bit_idx = 0; src_bit_idx < src_word_bits; ++src_bit_idx) {
      const uint64_t src_mask = -((src_word >> src_bit_idx) & 1);
      xor_shifted_table(dst, dst_bits, table, table_bits, dst_word_offset * 64 + src_bit_idx,
                        src_mask);
    }
  }
}
