/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "instances.hpp"

#include "catch2_helpers.hpp"
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_range.hpp>
#include <cmath>

namespace instances {

  TEST_CASE("instances/instance_parameters", "[instances]") {
    const auto param_id = GENERATE(Catch::Generators::from_range(all_parameters));
    {
      INFO("Parameter set: " << faest_get_param_name(param_id));
      const auto faest_param = *faest_get_paramset(param_id);

      CHECK(faest_param.lambda <= MAX_LAMBDA);
      CHECK((faest_param.lambda == 128 || faest_param.lambda == 192 || faest_param.lambda == 256));

      CHECK(faest_param.tau1 == (faest_param.lambda - faest_param.w_grind) % faest_param.tau);
      CHECK(faest_param.tau0 == faest_param.tau - faest_param.tau1);
      CHECK(faest_param.k == std::floor((faest_param.lambda - faest_param.w_grind) /
                                        (static_cast<double>(faest_param.tau))) +
                                 1);
      CHECK(faest_param.lambda - faest_param.w_grind ==
            (faest_param.k - 1) * faest_param.tau0 + faest_param.k * faest_param.tau1);
      CHECK(faest_param.L == faest_param.tau1 * (1u << faest_param.k) +
                                 faest_param.tau0 * (1u << (faest_param.k - 1)));
      CHECK(faest_param.Lke % 8 == 0);
      CHECK(faest_param.Lenc % 8 == 0);
      CHECK(faest_param.ell % 8 == 0);
      CHECK(faest_param.k <= sizeof(uint16_t) * 8);
      CHECK(faest_param.k <= MAX_DEPTH);
      CHECK(faest_param.tau <= MAX_TAU);

      const auto ell_bytes         = (faest_param.ell + 7) / 8;
      const auto lambda_bytes      = faest_param.lambda / 8;
      const auto n_leafcom         = faest_is_em(&faest_param) ? 2 : 3;
      const unsigned int hcom_size = lambda_bytes * n_leafcom;

      const auto sig_size =
          (((faest_param.tau - 1) * ell_bytes) + (N_MASK * ((faest_param.n_mult + 7) / 8)) +
           lambda_bytes * 4 + ell_bytes + (D_ZK - 1) * lambda_bytes + hcom_size * faest_param.tau +
           (faest_param.T_open * lambda_bytes) + lambda_bytes + IV_SIZE + sizeof(uint32_t));
      CHECK(sig_size == faest_param.sig_size);

      const auto beta = faest_is_em(&faest_param) ? 1 : (faest_param.lambda + 127) / 128;
      CHECK(faest_param.ell == faest_param.Lke + beta * faest_param.Lenc);
    }
  }

} // namespace instances
