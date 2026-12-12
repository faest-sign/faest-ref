/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "leaf_hash.h"
#include "utils.hpp"

#include <algorithm>
#include <array>
#include <random>
#include <vector>

int main() {
  std::mt19937_64 rd{0x5eed};
  std::uniform_int_distribution<unsigned int> distrib(0, 255);

  std::cout << "#ifndef TESTS_LEAF_HASH_TVS_HPP\n";
  std::cout << "#define TESTS_LEAF_HASH_TVS_HPP\n\n";
  std::cout << "#include <array>\n";
  std::cout << "#include <cstdint>\n\n";
  std::cout << "namespace leaf_hash_tvs {\n";
  for (const auto lambda : {128, 192, 256}) {
    std::vector<uint8_t> uhash, x, output;
    uhash.resize(lambda / 8 * 3);
    x.resize(lambda / 8 * 4);
    output.resize(lambda / 8 * 3, 0);

    std::generate(uhash.begin(), uhash.end(),
                  [&rd, &distrib] { return static_cast<uint8_t>(distrib(rd)); });
    std::generate(x.begin(), x.end(),
                  [&rd, &distrib] { return static_cast<uint8_t>(distrib(rd)); });

    if (lambda == 256) {
      leaf_hash_256(output.data(), uhash.data(), x.data());
    } else if (lambda == 192) {
      leaf_hash_192(output.data(), uhash.data(), x.data());
    } else {
      leaf_hash_128(output.data(), uhash.data(), x.data());
    }

    std::cout << "namespace leaf_hash_" << lambda << " {";
    print_named_array("uhash", "uint8_t", uhash);
    print_named_array("x", "uint8_t", x);
    print_named_array("expected_h", "uint8_t", output);
    std::cout << "}\n";
  }
  std::cout << "}\n\n#endif" << std::endl;
}
