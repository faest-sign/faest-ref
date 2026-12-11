/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_FIELDS_BF64_H
#define FAEST_FIELDS_BF64_H

#include "macros.h"
#include "endian_compat.h"

#include <stdint.h>
#include <string.h>

FAEST_BEGIN_C_DECL

typedef uint64_t bf64_t;

// GF(2^64) implementation

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline bf64_t bf64_load(const uint8_t* src) {
  bf64_t ret;
  memcpy(&ret, src, sizeof(ret));
#if defined(FAEST_IS_BIG_ENDIAN)
  ret = le64toh(ret);
#endif
  return ret;
}

ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf64_store(uint8_t* dst, bf64_t src) {
#if defined(FAEST_IS_BIG_ENDIAN)
  src = htole64(src);
#endif
  memcpy(dst, &src, sizeof(src));
}

ATTR_CONST ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline bf64_t bf64_zero(void) {
  return 0;
}

ATTR_CONST ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline bf64_t bf64_one(void) {
  return 1;
}

ATTR_CONST ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline bf64_t bf64_add(bf64_t lhs,
                                                                            bf64_t rhs) {
  return lhs ^ rhs;
}

#if defined(FAEST_TESTS)
ATTR_CONST bf64_t bf64_mul(bf64_t lhs, bf64_t rhs);
#endif

ATTR_CONST ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline bf64_t bf64_from_bit(uint8_t bit) {
  return bit & 1;
}

FAEST_END_C_DECL

#endif
