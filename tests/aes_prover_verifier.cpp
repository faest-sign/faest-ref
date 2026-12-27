/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "field_test_backend.hpp"

#include "parameters.h"

#include "catch2_helpers.hpp"
#include <algorithm>
#include <array>
#include <cstring>
#include <random>
#include <vector>

#include "faest_tvs.hpp"
#include "utils.hpp"

FAEST_FIELD_TEST_BEGIN

namespace aes_prover_verifier {
  namespace {
    void check_constraints_match_expected() {
      std::mt19937_64 rd{0x5eed};

      const struct {
        faest_paramid_t id;
        const uint8_t* pk;
        const uint8_t* witness;
      } test_cases[] = {
          {FAEST_128S, faest_tvs::faest_128s::pk.data(), faest_tvs::faest_128s::witness.data()},
          {FAEST_192S, faest_tvs::faest_192s::pk.data(), faest_tvs::faest_192s::witness.data()},
          {FAEST_256S, faest_tvs::faest_256s::pk.data(), faest_tvs::faest_256s::witness.data()},
          {FAEST_EM_128S, faest_tvs::faest_em_128s::pk.data(),
           faest_tvs::faest_em_128s::witness.data()},
          {FAEST_EM_192S, faest_tvs::faest_em_192s::pk.data(),
           faest_tvs::faest_em_192s::witness.data()},
          {FAEST_EM_256S, faest_tvs::faest_em_256s::pk.data(),
           faest_tvs::faest_em_256s::witness.data()},
          {FAEST_192F, faest_tvs::faest_192f::pk.data(), faest_tvs::faest_192f::witness.data()},
      };

      for (const auto& tv : test_cases) {
        const auto id      = tv.id;
        const auto* params = faest_get_paramset(id);
        const size_t bytes = params->lambda / 8;

        std::vector<uint8_t> matrix_data(params->ell * bytes);
        std::vector<uint8_t> challenge(3 * bytes + 8);
        std::vector<uint8_t> delta(bytes);
        for (auto& buffer : {&matrix_data, &challenge, &delta}) {
          std::generate(buffer->begin(), buffer->end(),
                        [&rd] { return static_cast<uint8_t>(rd() >> 56); });
        }

        std::vector<uint8_t> witness((params->ell + 7) / 8);
        std::copy_n(tv.witness, witness.size(), witness.begin());
        std::vector<uint8_t> in(params->owf_input_size);
        std::copy_n(tv.pk, in.size(), in.begin());
        std::vector<uint8_t> out(params->owf_output_size);
        std::copy_n(tv.pk + in.size(), out.size(), out.begin());

        const byte_matrix_t matrix{matrix_data.data(), bytes};
        std::vector<uint8_t> u((D_ZK - 1) * bytes);
        std::vector<uint8_t> v(D_ZK * bytes);
        std::vector<uint8_t> a0(bytes);
        std::vector<uint8_t> coefficients((D_ZK - 1) * bytes);
        std::vector<uint8_t> expected_a0(bytes);
        std::vector<uint8_t> expected_coefficients((D_ZK - 1) * bytes);
        std::vector<uint8_t> actual(bytes);
        std::vector<uint8_t> expected(bytes);

        const auto prover = [params](const faest_field_backend_t& backend) {
          return params->lambda == 128   ? backend.aes_128_prover
                 : params->lambda == 192 ? backend.aes_192_prover
                                         : backend.aes_256_prover;
        };
        const auto verifier = [params](const faest_field_backend_t& backend) {
          return params->lambda == 128   ? backend.aes_128_verifier
                 : params->lambda == 192 ? backend.aes_192_verifier
                                         : backend.aes_256_verifier;
        };

        const auto& reference = FAEST_BACKEND_TABLE(FAEST_TEST_REFERENCE_BACKEND);
        const auto& backend   = FAEST_BACKEND_TABLE(FAEST_FIELD_BACKEND);
        INFO("reference " << reference.name << ", parameter set " << faest_get_param_name(id));
        REQUIRE(prover(reference)(expected_a0.data(), expected_coefficients.data(), witness.data(),
                                  &matrix, u.data(), v.data(), in.data(), out.data(),
                                  challenge.data(), params) == 0);
        REQUIRE(verifier(reference)(expected.data(), witness.data(), &matrix, v.data(), in.data(),
                                    out.data(), challenge.data(), delta.data(),
                                    expected_coefficients.data(), params) == 0);
        CHECK(expected == expected_a0);

        INFO("backend " FAEST_FIELD_TEST_STRING(FAEST_FIELD_BACKEND) " parameter set "
             << faest_get_param_name(id));
        REQUIRE(prover(backend)(a0.data(), coefficients.data(), witness.data(), &matrix, u.data(),
                                v.data(), in.data(), out.data(), challenge.data(), params) == 0);
        CHECK(a0 == expected_a0);
        for (unsigned int degree = 1; degree < D_ZK; ++degree) {
          const auto offset               = (degree - 1) * bytes;
          const auto coefficient          = coefficients.begin() + offset;
          const auto expected_coefficient = expected_coefficients.begin() + offset;
          INFO("coefficient a" << degree);
          CHECK(std::vector<uint8_t>(coefficient, coefficient + bytes) ==
                std::vector<uint8_t>(expected_coefficient, expected_coefficient + bytes));
        }

        REQUIRE(verifier(backend)(actual.data(), witness.data(), &matrix, v.data(), in.data(),
                                  out.data(), challenge.data(), delta.data(),
                                  expected_coefficients.data(), params) == 0);
        CHECK(actual == expected);
      }
    }
  } // namespace

  FAEST_FIELD_TEST_CASE("aes_prover_verifier/matches_expected", "aes_prover_verifier") {
    check_constraints_match_expected();
  }
} // namespace aes_prover_verifier

FAEST_FIELD_TEST_END
