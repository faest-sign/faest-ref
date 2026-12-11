/*
 *  SPDX-License-Identifier: MIT
 */

#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "vole_hash.h"

#include "fields.h"
#include "instances.h"

#include <string.h>

ATTR_ALWAYS_INLINE static inline void vole_hash_128_impl(uint8_t* h, const uint8_t* sd,
                                                         const uint8_t* x, unsigned int ell,
                                                         const bf128_t* delta,
                                                         const uint8_t* u_tilde) {
  const unsigned int ell_prime = ell + D_ZK - 1;

  bf128_t bf_y[5];
  {
    const uint8_t* s0 = sd + 4 * BF128_NUM_BYTES;
    const uint8_t* t  = sd + 8 * BF128_NUM_BYTES;

    // line 5
    bf128_t bf_s[5];
    for (unsigned int i = 0; i != 4; ++i) {
      bf128_load(&bf_s[i], s0 + i * BF128_NUM_BYTES);
    }

    // line 6
    {
      uint8_t t_zero_padd[BF128_NUM_BYTES] = {0};
      memcpy(t_zero_padd, t, 8);
      bf128_load(&bf_s[4], t_zero_padd);
    }

    // line 7
    for (unsigned int j = 0; j < 5; j++) {
      bf128_load(&bf_y[j], x);
    }

    const unsigned int deg_max = ell_prime - 1;
    for (unsigned int i = 1; i <= deg_max; ++i) {
      bf128_t bf_x0;
      bf128_load(&bf_x0, x + i * BF128_NUM_BYTES);
      for (unsigned int j = 0; j < 5; j++) {
        bf128_mul_inplace(&bf_y[j], &bf_s[j]);
        bf128_add_inplace(&bf_y[j], &bf_x0);
      }
    }
  }

  // line 4
  for (unsigned int i = 0; i != 4; ++i) {
    bf128_t bf_h;
    bf128_load(&bf_h, sd + i * BF128_NUM_BYTES);

    // line 8
    bf128_mul_inplace(&bf_h, &bf_y[0]);
    bf128_add_inplace(&bf_h, &bf_y[i + 1]);

    bf128_t x1i;
    bf128_load(&x1i, x + (ell_prime + i) * BF128_NUM_BYTES);
    bf128_add_inplace(&bf_h, &x1i);

    if (delta) {
      bf128_t bf_u_tilde;
      bf128_load(&bf_u_tilde, u_tilde + i * BF128_NUM_BYTES);
      bf128_mul_inplace(&bf_u_tilde, delta);
      bf128_add_inplace(&bf_h, &bf_u_tilde);
    }

    bf128_store(h + i * BF128_NUM_BYTES, &bf_h);
  }
}

static void vole_hash_128(uint8_t* h, const uint8_t* sd, const uint8_t* x, unsigned int ell) {
  vole_hash_128_impl(h, sd, x, ell, NULL, NULL);
}

static void vole_hash_verifier_128(uint8_t* d, const uint8_t* sd, const uint8_t* x,
                                   const uint8_t* delta, const uint8_t* u_tilde, unsigned int ell) {
  bf128_t bf_delta;
  bf128_load(&bf_delta, delta);
  vole_hash_128_impl(d, sd, x, ell, &bf_delta, u_tilde);
}

ATTR_ALWAYS_INLINE static inline void vole_hash_192_impl(uint8_t* h, const uint8_t* sd,
                                                         const uint8_t* x, unsigned int ell,
                                                         const bf192_t* delta,
                                                         const uint8_t* u_tilde) {
  const unsigned int ell_prime = ell + D_ZK - 1;

  bf192_t bf_y[5];
  {
    const uint8_t* s0 = sd + 4 * BF192_NUM_BYTES;
    const uint8_t* t  = sd + 8 * BF192_NUM_BYTES;

    // line 5
    bf192_t bf_s[5];
    for (unsigned int i = 0; i != 4; ++i) {
      bf192_load(&bf_s[i], s0 + i * BF192_NUM_BYTES);
    }

    // line 6
    {
      uint8_t t_zero_padd[BF192_NUM_BYTES] = {0};
      memcpy(t_zero_padd, t, 8);
      bf192_load(&bf_s[4], t_zero_padd);
    }

    // line 7
    for (unsigned int j = 0; j < 5; j++) {
      bf192_load(&bf_y[j], x);
    }

    const unsigned int deg_max = ell_prime - 1;
    for (unsigned int i = 1; i <= deg_max; ++i) {
      bf192_t bf_x0;
      bf192_load(&bf_x0, x + i * BF192_NUM_BYTES);
      for (unsigned int j = 0; j < 5; j++) {
        bf192_mul_inplace(&bf_y[j], &bf_s[j]);
        bf192_add_inplace(&bf_y[j], &bf_x0);
      }
    }
  }

  // line 4
  for (unsigned int i = 0; i != 4; ++i) {
    bf192_t bf_h;
    bf192_load(&bf_h, sd + i * BF192_NUM_BYTES);

    // line 8
    bf192_mul_inplace(&bf_h, &bf_y[0]);
    bf192_add_inplace(&bf_h, &bf_y[i + 1]);

    bf192_t x1i;
    bf192_load(&x1i, x + (ell_prime + i) * BF192_NUM_BYTES);
    bf192_add_inplace(&bf_h, &x1i);

    if (delta) {
      bf192_t bf_u_tilde;
      bf192_load(&bf_u_tilde, u_tilde + i * BF192_NUM_BYTES);
      bf192_mul_inplace(&bf_u_tilde, delta);
      bf192_add_inplace(&bf_h, &bf_u_tilde);
    }

    bf192_store(h + i * BF192_NUM_BYTES, &bf_h);
  }
}

static void vole_hash_192(uint8_t* h, const uint8_t* sd, const uint8_t* x, unsigned int ell) {
  vole_hash_192_impl(h, sd, x, ell, NULL, NULL);
}

static void vole_hash_verifier_192(uint8_t* d, const uint8_t* sd, const uint8_t* x,
                                   const uint8_t* delta, const uint8_t* u_tilde, unsigned int ell) {
  bf192_t bf_delta;
  bf192_load(&bf_delta, delta);
  vole_hash_192_impl(d, sd, x, ell, &bf_delta, u_tilde);
}

ATTR_ALWAYS_INLINE static inline void vole_hash_256_impl(uint8_t* h, const uint8_t* sd,
                                                         const uint8_t* x, unsigned int ell,
                                                         const bf256_t* delta,
                                                         const uint8_t* u_tilde) {
  const unsigned int ell_prime = ell + D_ZK - 1;

  bf256_t bf_y[5];
  {
    const uint8_t* s0 = sd + 4 * BF256_NUM_BYTES;
    const uint8_t* t  = sd + 8 * BF256_NUM_BYTES;

    // line 5
    bf256_t bf_s[5];
    for (unsigned int i = 0; i != 4; ++i) {
      bf256_load(&bf_s[i], s0 + i * BF256_NUM_BYTES);
    }

    // line 6
    {
      uint8_t t_zero_padd[BF256_NUM_BYTES] = {0};
      memcpy(t_zero_padd, t, 8);
      bf256_load(&bf_s[4], t_zero_padd);
    }

    // line 7
    for (unsigned int j = 0; j < 5; j++) {
      bf256_load(&bf_y[j], x);
    }

    const unsigned int deg_max = ell_prime - 1;
    for (unsigned int i = 1; i <= deg_max; ++i) {
      bf256_t bf_x0;
      bf256_load(&bf_x0, x + i * BF256_NUM_BYTES);
      for (unsigned int j = 0; j < 5; j++) {
        bf256_mul_inplace(&bf_y[j], &bf_s[j]);
        bf256_add_inplace(&bf_y[j], &bf_x0);
      }
    }
  }

  // line 4
  for (unsigned int i = 0; i != 4; ++i) {
    bf256_t bf_h;
    bf256_load(&bf_h, sd + i * BF256_NUM_BYTES);

    // line 8
    bf256_mul_inplace(&bf_h, &bf_y[0]);
    bf256_add_inplace(&bf_h, &bf_y[i + 1]);

    bf256_t x1i;
    bf256_load(&x1i, x + (ell_prime + i) * BF256_NUM_BYTES);
    bf256_add_inplace(&bf_h, &x1i);

    if (delta) {
      bf256_t bf_u_tilde;
      bf256_load(&bf_u_tilde, u_tilde + i * BF256_NUM_BYTES);
      bf256_mul_inplace(&bf_u_tilde, delta);
      bf256_add_inplace(&bf_h, &bf_u_tilde);
    }

    bf256_store(h + i * BF256_NUM_BYTES, &bf_h);
  }
}

static void vole_hash_256(uint8_t* h, const uint8_t* sd, const uint8_t* x, unsigned int ell) {
  vole_hash_256_impl(h, sd, x, ell, NULL, NULL);
}

static void vole_hash_verifier_256(uint8_t* d, const uint8_t* sd, const uint8_t* x,
                                   const uint8_t* delta, const uint8_t* u_tilde, unsigned int ell) {
  bf256_t bf_delta;
  bf256_load(&bf_delta, delta);
  vole_hash_256_impl(d, sd, x, ell, &bf_delta, u_tilde);
}

void vole_hash(uint8_t* h, const uint8_t* sd, const uint8_t* x, unsigned int ell, uint32_t lambda) {
  switch (lambda) {
  case 256:
    vole_hash_256(h, sd, x, ell);
    break;
  case 192:
    vole_hash_192(h, sd, x, ell);
    break;
  default:
    vole_hash_128(h, sd, x, ell);
    break;
  }
}

void vole_hash_verifier(uint8_t* d, const uint8_t* sd, const uint8_t* x, const uint8_t* delta,
                        const uint8_t* u_tilde, unsigned int ell, uint32_t lambda) {
  switch (lambda) {
  case 256:
    vole_hash_verifier_256(d, sd, x, delta, u_tilde, ell);
    break;
  case 192:
    vole_hash_verifier_192(d, sd, x, delta, u_tilde, ell);
    break;
  default:
    vole_hash_verifier_128(d, sd, x, delta, u_tilde, ell);
    break;
  }
}
