/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#define BOOST_TEST_MODULE extended tests
#define BOOST_TEST_NO_MAIN
#include <boost/test/unit_test.hpp>
#include <boost/test/framework.hpp>
#include <boost/test/tree/observer.hpp>
#include <boost/test/tree/test_unit.hpp>

namespace {
  struct test_execution_observer : boost::unit_test::test_observer {
    bool ran_test     = false;
    bool skipped_test = false;

    void test_unit_start(const boost::unit_test::test_unit& test) override {
      if (test.p_type == boost::unit_test::TUT_CASE) {
        ran_test = true;
      }
    }

    void test_unit_skipped(const boost::unit_test::test_unit&,
                           boost::unit_test::const_string) override {
      skipped_test = true;
    }
  };
} // namespace

int main(int argc, char* argv[]) {
  test_execution_observer observer;
  boost::unit_test::framework::register_observer(observer);
  const int result = boost::unit_test::unit_test_main(&init_unit_test, argc, argv);
  // Meson's exitcode protocol reports 77 as skipped.
  return result == 0 && observer.skipped_test && !observer.ran_test ? 77 : result;
}
