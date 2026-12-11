/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_VOLE_HASH_H
#define FAEST_VOLE_HASH_H

#include "macros.h"

#include <stdint.h>

FAEST_BEGIN_C_DECL

void vole_hash_128(uint8_t* h, const uint8_t* sd, const uint8_t* x, unsigned int ell);
void vole_hash_192(uint8_t* h, const uint8_t* sd, const uint8_t* x, unsigned int ell);
void vole_hash_256(uint8_t* h, const uint8_t* sd, const uint8_t* x, unsigned int ell);
void vole_hash(uint8_t* h, const uint8_t* sd, const uint8_t* x, unsigned int ell, uint32_t lambda);

// Write the four field elements d_i = VOLEHash(sd, x)_i + delta * u_tilde_i.
void vole_hash_verifier(uint8_t* d, const uint8_t* sd, const uint8_t* x, const uint8_t* delta,
                        const uint8_t* u_tilde, unsigned int ell, uint32_t lambda);

FAEST_END_C_DECL

#endif
