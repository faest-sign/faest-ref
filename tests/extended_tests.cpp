/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include <catch2/catch_session.hpp>

int main(int argc, char* argv[]) {
  const int result = Catch::Session().run(argc, argv);
  // Catch2 returns 4 when all tests are skipped; TAP already reports their status.
  return result == 4 ? 0 : result;
}
