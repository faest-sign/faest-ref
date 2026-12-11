/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_FIELDS_CONSTANTS_H
#define FAEST_FIELDS_CONSTANTS_H

#include "macros.h"

#include <stdint.h>

FAEST_BEGIN_C_DECL

extern ATTR_ALIGNED(16) const uint8_t bf128_alpha[7][128 / 8];
extern ATTR_ALIGNED(32) const uint8_t bf192_alpha[7][192 / 8];
extern ATTR_ALIGNED(32) const uint8_t bf256_alpha[7][256 / 8];

FAEST_END_C_DECL

#endif
