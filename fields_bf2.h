/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_FIELDS_BF2_H
#define FAEST_FIELDS_BF2_H

#include "macros.h"

#include <stddef.h>
#include <stdint.h>

FAEST_BEGIN_C_DECL

void bf2_matrix_mul_tbl(uint8_t* dst, const uint8_t* src, const uint64_t* table, size_t rows,
                        size_t columns, size_t table_words);

void bf2_poly_mul(uint8_t* dst, const uint8_t* src, size_t src_bits, const uint64_t* table,
                  size_t table_bits);

FAEST_END_C_DECL

#endif
