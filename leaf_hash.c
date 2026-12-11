/*
 *  SPDX-License-Identifier: MIT
 */

#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "leaf_hash.h"

#include "fields.h"

void leaf_hash_128(uint8_t* h, const uint8_t* uhash, const uint8_t* x) {
  bf384_t u;
  bf384_load(&u, uhash);
  {
    bf128_t x0;
    bf128_load(&x0, x);
    bf384_mul_128_inplace(&u, &x0);
  }
  {
    bf384_t x1;
    bf384_load(&x1, x + BF128_NUM_BYTES);
    bf384_add_inplace(&u, &x1);
  }
  bf384_store(h, &u);
}

void leaf_hash_192(uint8_t* h, const uint8_t* uhash, const uint8_t* x) {
  bf192_t x0;
  bf576_t x1;
  bf576_t u;
  bf192_load(&x0, x);
  bf576_load(&x1, x + BF192_NUM_BYTES);
  bf576_load(&u, uhash);

  bf576_mul_192_inplace(&u, &x0);
  bf576_add_inplace(&u, &x1);
  bf576_store(h, &u);
}

void leaf_hash_256(uint8_t* h, const uint8_t* uhash, const uint8_t* x) {
  bf256_t x0;
  bf768_t x1;
  bf768_t u;
  bf256_load(&x0, x);
  bf768_load(&x1, x + BF256_NUM_BYTES);
  bf768_load(&u, uhash);

  bf768_mul_256_inplace(&u, &x0);
  bf768_add_inplace(&u, &x1);
  bf768_store(h, &u);
}
