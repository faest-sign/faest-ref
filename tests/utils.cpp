/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "utils.h"

#include "catch2_helpers.hpp"

#include <array>
#include <vector>

namespace utils {

  namespace {
    void test_aligned_alloc(size_t alignment) {
      void* ptr      = faest_aligned_alloc(alignment, 3 * alignment);
      uintptr_t iptr = reinterpret_cast<uintptr_t>(ptr);
      CHECK((iptr & (alignment - 1)) == 0);
      faest_aligned_free(ptr);
    }
  } // namespace

  TEST_CASE("utils/faest_aligned_alloc", "[utils]") {
    const auto alignment = GENERATE(size_t{16}, size_t{32}, size_t{64});
    {
      INFO("alignment: " << alignment);
      test_aligned_alloc(alignment);
    }
  }

  TEST_CASE("utils/test_transpose_matrix", "[utils]") {
    constexpr unsigned int shapes[][2] = {
        {7, 13},     {64, 64},    {128, 128},  {256, 256},   {461, 459},  {511, 513},   {513, 511},
        {512, 512},  {512, 1024}, {1024, 512}, {1024, 1024}, {1023, 999}, {1025, 1027}, {63, 513},
        {64, 512},   {65, 513},   {127, 769},  {129, 769},   {191, 1025}, {193, 1025},  {255, 1025},
        {257, 1025}, {128, 640},  {128, 960},  {192, 1152},  {192, 1728}, {256, 1792},  {256, 2208},
        {10, 1025},  {1025, 10},  {15, 129},   {16, 128},    {17, 129},   {31, 257},    {32, 256},
        {33, 257},   {47, 385},   {48, 384},   {49, 385},    {95, 769},   {96, 768},    {97, 769},
        {128, 127},  {192, 255},  {256, 511},
    };
    for (const auto& shape : shapes) {
      const unsigned int rows    = shape[0];
      const unsigned int columns = shape[1];
      {
        INFO("Shape: " << rows << "x" << columns);
        const size_t input_stride  = (columns + 7) / 8 + 3;
        const size_t output_stride = (rows + 7) / 8 + 5;
        std::vector<uint8_t> input(rows * input_stride + 2);
        std::vector<uint8_t> output(columns * output_stride + 2, 0xa5);
        for (size_t i = 0; i < input.size(); ++i) {
          input[i] = static_cast<uint8_t>(17 * i + 29 * (i / input_stride) + 3);
        }
        const auto original_input = input;
        auto expected             = output;
        const byte_matrix_t src{input.data() + 1, input_stride};
        const byte_matrix_t dst{output.data() + 1, output_stride};
        for (unsigned int row = 0; row < rows; ++row) {
          for (unsigned int col = 0; col < columns; ++col) {
            ptr_set_bit(expected.data() + 1 + col * output_stride, row,
                        ptr_get_bit(matrix_row(&src, row), col));
          }
        }

        transpose_matrix(&src, &dst, rows, columns);

        CHECK(output == expected);
        CHECK(input == original_input);
      }
    }
  }

} // namespace utils
