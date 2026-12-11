/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_FIELDS_BF8_H
#define FAEST_FIELDS_BF8_H

#include "macros.h"

#include <stdint.h>

FAEST_BEGIN_C_DECL

typedef uint8_t bf8_t;

// GF(2^8) implementation

ATTR_PURE ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline bf8_t bf8_load(const uint8_t* src) {
  return *src;
}

ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline void bf8_store(uint8_t* dst, bf8_t src) {
  *dst = src;
}

ATTR_CONST ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline bf8_t bf8_zero(void) {
  return 0;
}

ATTR_CONST ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline bf8_t bf8_one(void) {
  return 1;
}

ATTR_CONST ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL inline bf8_t bf8_add(bf8_t lhs, bf8_t rhs) {
  return lhs ^ rhs;
}

ATTR_CONST bf8_t bf8_mul(bf8_t lhs, bf8_t rhs);
ATTR_CONST bf8_t bf8_mulX(bf8_t v);
ATTR_CONST bf8_t bf8_square(bf8_t lhs);
ATTR_CONST bf8_t bf8_inv(bf8_t lhs);

ATTR_CONST ATTR_ALWAYS_INLINE ATTR_ARTIFICIAL static inline bf8_t bf8_from_bit(uint8_t bit) {
  return bit & 1;
}

FAEST_END_C_DECL

#endif
