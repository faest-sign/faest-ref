/*
 *  SPDX-License-Identifier: MIT
 */

#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "fields_bf8.h"

// GF(2^8) with X^8 + X^4 + X^3 + X + 1
#define bf8_modulus (UINT8_C((1 << 4) | (1 << 3) | (1 << 1) | 1))

// GF(2^8) implementation

bf8_t bf8_mul(bf8_t lhs, bf8_t rhs) {
  bf8_t result = -(rhs & 1) & lhs;
  for (unsigned int idx = 1; idx < 8; ++idx) {
    const uint8_t mask = -((lhs >> 7) & 1);
    lhs                = (lhs << 1) ^ (mask & bf8_modulus);
    result ^= -((rhs >> idx) & 1) & lhs;
  }
  return result;
}

// Multiply by X modulo X^8 + X^4 + X^3 + X + 1.
bf8_t bf8_mulX(bf8_t value) {
  const uint8_t mask = -(value >> 7);
  return (bf8_t)((value << 1) ^ (mask & bf8_modulus));
}

bf8_t bf8_square(bf8_t lhs) {
  // In characteristic two, squaring inserts a zero between consecutive polynomial bits.
  uint16_t square = lhs;
  square          = (square | (square << 4)) & UINT16_C(0x0f0f);
  square          = (square | (square << 2)) & UINT16_C(0x3333);
  square          = (square | (square << 1)) & UINT16_C(0x5555);

  // Reduce using X^8 = X^4 + X^3 + X + 1. The second fold fits in one byte.
  const uint16_t high  = square >> 8;
  square               = (square & UINT16_C(0xff)) ^ high ^ (high << 1) ^ (high << 3) ^ (high << 4);
  const uint16_t carry = square >> 8;
  return (bf8_t)(square ^ carry ^ (carry << 1) ^ (carry << 3) ^ (carry << 4));
}

bf8_t bf8_inv(bf8_t in) {
  // Compute in^254 with four multiplications and seven squarings; zero maps to zero.
  const bf8_t t2   = bf8_square(in);
  const bf8_t t3   = bf8_mul(in, t2);
  const bf8_t t6   = bf8_square(t3);
  const bf8_t t12  = bf8_square(t6);
  const bf8_t t15  = bf8_mul(t12, t3);
  const bf8_t t30  = bf8_square(t15);
  const bf8_t t60  = bf8_square(t30);
  const bf8_t t120 = bf8_square(t60);
  const bf8_t t240 = bf8_square(t120);
  const bf8_t t252 = bf8_mul(t240, t12);
  return bf8_mul(t252, t2);
}
