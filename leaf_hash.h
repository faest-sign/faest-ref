/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_LEAF_HASH_H
#define FAEST_LEAF_HASH_H

#include "field_backend_namespace.h"

#include "macros.h"

#include <stdint.h>

FAEST_BEGIN_C_DECL

void leaf_hash_128(uint8_t* h, const uint8_t* uhash, const uint8_t* x);
void leaf_hash_192(uint8_t* h, const uint8_t* uhash, const uint8_t* x);
void leaf_hash_256(uint8_t* h, const uint8_t* uhash, const uint8_t* x);

FAEST_END_C_DECL

#endif
