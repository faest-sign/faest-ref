/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "vole_hash.h"
#include "utils.hpp"

#include <algorithm>
#include <array>
#include <random>
#include <vector>

int main() {
  std::mt19937_64 rd{0x5eed};
  std::uniform_int_distribution<unsigned int> distrib(0, 255);

  std::cout << "#ifndef TESTS_VOLE_HASH_TVS_HPP\n";
  std::cout << "#define TESTS_VOLE_HASH_TVS_HPP\n\n";
  std::cout << "#include <array>\n";
  std::cout << "#include <cstdint>\n\n";
  std::cout << "namespace vole_hash_tvs {\n";
  for (const auto lambda : {128, 192, 256}) {
    const unsigned int lambda_bytes = lambda / 8;

    constexpr unsigned int ell  = 5;
    constexpr unsigned int d_zk = 7;

    std::vector<uint8_t> uhash_sd;
    uhash_sd.resize(lambda_bytes * 8 + 8);
    std::generate(uhash_sd.begin(), uhash_sd.end(),
                  [&rd, &distrib] { return static_cast<uint8_t>(distrib(rd)); });

    std::vector<uint8_t> uhash_x, uhash_output;

    uhash_x.resize((ell + d_zk - 1 + 4) * lambda_bytes);
    uhash_output.resize(lambda_bytes * 4, 0);

    std::generate(uhash_x.begin(), uhash_x.end(),
                  [&rd, &distrib] { return static_cast<uint8_t>(distrib(rd)); });
    vole_hash(uhash_output.data(), uhash_sd.data(), uhash_x.data(), ell, lambda);

    std::cout << "namespace vole_hash_" << lambda << "_" << d_zk << "_tv {";
    std::cout << "constexpr unsigned int ell = " << ell << ";\n";
    std::cout << "constexpr unsigned int d_zk = " << d_zk << ";\n";
    std::cout << "constexpr unsigned int ell_prime = ell + d_zk - 1;\n\n";

    print_named_array("sd", "uint8_t", uhash_sd);
    print_named_array("x", "uint8_t", uhash_x);
    print_named_array("digest", "uint8_t", uhash_output);
    std::cout << "}\n";
  }
  std::cout << "}\n\n#endif" << std::endl;
}
