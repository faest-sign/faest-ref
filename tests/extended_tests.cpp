/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "catch2_helpers.hpp"

#if !defined(FAEST_BUNDLED_CATCH2)
int main(int argc, char* argv[]) {
  return Catch::Session().run(argc, argv);
}
#endif
