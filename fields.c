/*
 *  SPDX-License-Identifier: MIT
 */

#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "fields.h"
#include "fields_constants.h"

#include "compat.h"
#include "utils.h"

// GF(2^128) implementation

#if defined(FAEST_TESTS)
void bf128_get_alpha(bf128_t* dst, unsigned int idx) {
  bf128_load(dst, bf128_alpha[idx]);
}
#endif

void bf128_byte_combine(bf128_t* dst, const bf128_t* x) {
  bf128_copy(dst, &x[0]);
  for (unsigned int i = 1; i < 8; ++i) {
    bf128_t tmp;
    bf128_load(&tmp, bf128_alpha[i - 1]);
    bf128_mul_inplace(&tmp, &x[i]);
    bf128_add_inplace(dst, &tmp);
  }
}

void bf128_sq_bit_inplace(bf128_t* tag) {
  bf128_add_inplace(&tag[0], &tag[4]);
  bf128_add_inplace(&tag[0], &tag[6]);
  bf128_t i1;
  bf128_copy(&i1, &tag[1]);
  bf128_add(&tag[1], &tag[4], &tag[6]);
  bf128_add_inplace(&tag[1], &tag[7]);
  bf128_t i2;
  bf128_copy(&i2, &tag[2]);
  bf128_add(&tag[2], &i1, &tag[5]);
  bf128_t i3;
  bf128_copy(&i3, &tag[3]);
  bf128_add(&tag[3], &tag[4], &tag[5]);
  bf128_add_inplace(&tag[3], &tag[6]);
  bf128_add_inplace(&tag[3], &tag[7]);
  bf128_add_inplace(&tag[4], &tag[7]);
  bf128_add_inplace(&tag[4], &i2);
  bf128_t i5;
  bf128_copy(&i5, &tag[5]);
  bf128_add_inplace(&tag[5], &tag[6]);
  bf128_t i6;
  bf128_copy(&i6, &tag[6]);
  bf128_add(&tag[6], &i3, &i5);
  bf128_add_inplace(&tag[7], &i6);
}

void bf128_byte_combine_sq(bf128_t* dst, const bf128_t* x) {
  bf128_t bf_tmp[8];
  bf128_sq_bit(bf_tmp, x);
  bf128_byte_combine(dst, bf_tmp);
}

void bf128_byte_combine_bits(bf128_t* dst, uint8_t x) {
  bf128_from_bit(dst, get_bit(x, 0));
  for (unsigned int i = 1; i < 8; ++i) {
    bf128_t tmp;
    bf128_t alpha;
    bf128_load(&alpha, bf128_alpha[i - 1]);
    bf128_mul_bit(&tmp, &alpha, get_bit(x, i));
    bf128_add_inplace(dst, &tmp);
  }
}

void bf128_sum_poly_bits(bf128_t* dst, const uint8_t* xs) {
  bf128_load(dst, xs);
}

// GF(2^192) implementation

#if defined(FAEST_TESTS)
void bf192_get_alpha(bf192_t* dst, unsigned int idx) {
  bf192_load(dst, bf192_alpha[idx]);
}
#endif

void bf192_byte_combine(bf192_t* dst, const bf192_t* x) {
  bf192_copy(dst, &x[0]);
  for (unsigned int i = 1; i < 8; ++i) {
    bf192_t tmp;
    bf192_load(&tmp, bf192_alpha[i - 1]);
    bf192_mul_inplace(&tmp, &x[i]);
    bf192_add_inplace(dst, &tmp);
  }
}

void bf192_sq_bit_inplace(bf192_t* tag) {
  bf192_add_inplace(&tag[0], &tag[4]);
  bf192_add_inplace(&tag[0], &tag[6]);
  bf192_t i1;
  bf192_copy(&i1, &tag[1]);
  bf192_add(&tag[1], &tag[4], &tag[6]);
  bf192_add_inplace(&tag[1], &tag[7]);
  bf192_t i2;
  bf192_copy(&i2, &tag[2]);
  bf192_add(&tag[2], &i1, &tag[5]);
  bf192_t i3;
  bf192_copy(&i3, &tag[3]);
  bf192_add(&tag[3], &tag[4], &tag[5]);
  bf192_add_inplace(&tag[3], &tag[6]);
  bf192_add_inplace(&tag[3], &tag[7]);
  bf192_add_inplace(&tag[4], &tag[7]);
  bf192_add_inplace(&tag[4], &i2);
  bf192_t i5;
  bf192_copy(&i5, &tag[5]);
  bf192_add_inplace(&tag[5], &tag[6]);
  bf192_t i6;
  bf192_copy(&i6, &tag[6]);
  bf192_add(&tag[6], &i3, &i5);
  bf192_add_inplace(&tag[7], &i6);
}

void bf192_byte_combine_sq(bf192_t* dst, const bf192_t* x) {
  bf192_t bf_tmp[8];
  bf192_sq_bit(bf_tmp, x);
  bf192_byte_combine(dst, bf_tmp);
}

void bf192_byte_combine_bits(bf192_t* dst, uint8_t x) {
  bf192_from_bit(dst, get_bit(x, 0));
  for (unsigned int i = 1; i < 8; ++i) {
    bf192_t tmp;
    bf192_t alpha;
    bf192_load(&alpha, bf192_alpha[i - 1]);
    bf192_mul_bit(&tmp, &alpha, get_bit(x, i));
    bf192_add_inplace(dst, &tmp);
  }
}

void bf192_sum_poly_bits(bf192_t* dst, const uint8_t* xs) {
  bf192_load(dst, xs);
}

// GF(2^256) implementation

#if defined(FAEST_TESTS)
void bf256_get_alpha(bf256_t* dst, unsigned int idx) {
  bf256_load(dst, bf256_alpha[idx]);
}
#endif

void bf256_byte_combine(bf256_t* dst, const bf256_t* x) {
  bf256_copy(dst, &x[0]);
  for (unsigned int i = 1; i < 8; ++i) {
    bf256_t tmp;
    bf256_load(&tmp, bf256_alpha[i - 1]);
    bf256_mul_inplace(&tmp, &x[i]);
    bf256_add_inplace(dst, &tmp);
  }
}

void bf256_sq_bit_inplace(bf256_t* tag) {
  bf256_add_inplace(&tag[0], &tag[4]);
  bf256_add_inplace(&tag[0], &tag[6]);
  bf256_t i1;
  bf256_copy(&i1, &tag[1]);
  bf256_add(&tag[1], &tag[4], &tag[6]);
  bf256_add_inplace(&tag[1], &tag[7]);
  bf256_t i2;
  bf256_copy(&i2, &tag[2]);
  bf256_add(&tag[2], &i1, &tag[5]);
  bf256_t i3;
  bf256_copy(&i3, &tag[3]);
  bf256_add(&tag[3], &tag[4], &tag[5]);
  bf256_add_inplace(&tag[3], &tag[6]);
  bf256_add_inplace(&tag[3], &tag[7]);
  bf256_add_inplace(&tag[4], &tag[7]);
  bf256_add_inplace(&tag[4], &i2);
  bf256_t i5;
  bf256_copy(&i5, &tag[5]);
  bf256_add_inplace(&tag[5], &tag[6]);
  bf256_t i6;
  bf256_copy(&i6, &tag[6]);
  bf256_add(&tag[6], &i3, &i5);
  bf256_add_inplace(&tag[7], &i6);
}

void bf256_byte_combine_sq(bf256_t* dst, const bf256_t* x) {
  bf256_t bf_tmp[8];
  bf256_sq_bit(bf_tmp, x);
  bf256_byte_combine(dst, bf_tmp);
}

void bf256_byte_combine_bits(bf256_t* dst, uint8_t x) {
  bf256_from_bit(dst, get_bit(x, 0));
  for (unsigned int i = 1; i < 8; ++i) {
    bf256_t tmp;
    bf256_t alpha;
    bf256_load(&alpha, bf256_alpha[i - 1]);
    bf256_mul_bit(&tmp, &alpha, get_bit(x, i));
    bf256_add_inplace(dst, &tmp);
  }
}

void bf256_sum_poly_bits(bf256_t* dst, const uint8_t* xs) {
  bf256_load(dst, xs);
}
