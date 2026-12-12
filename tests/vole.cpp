/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "vole.h"
#include "instances.hpp"
#include "randomness.h"
#include "universal_hashing.h"
#include "utils.hpp"
#include "vole_tvs.hpp"

#include "catch2_helpers.hpp"
#include <catch2/generators/catch_generators.hpp>
#include <cmath>
#include <random>
#include <array>
#include <vector>

#define ptr_u64_get_bit(value, index) ((uint8_t)(((value)[(index) / 64] >> ((index) % 64)) & 1))
#define TBL_U8(base, words, i) ((base) + (size_t)(i) * (words))

namespace {
  constexpr std::array<uint8_t, 32> rootKey{
      0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x08, 0x09, 0x0a,
      0x0b, 0x0c, 0x0d, 0x0e, 0x0f, 0x10, 0x11, 0x12, 0x13, 0x14, 0x15,
      0x16, 0x17, 0x18, 0x19, 0x1a, 0x1b, 0x1c, 0x1d, 0x1e, 0x1f,
  };
  constexpr std::array<uint8_t, 16> iv{};

  constexpr unsigned int max_tries = 1000;
} // namespace

namespace vole {

  TEST_CASE("vole/vole_commit_verify", "[vole]") {
    const auto param_id = GENERATE(Catch::Generators::values(all_parameters));
    {
      INFO("Parameter set: " << faest_get_param_name(param_id));
      const auto params                = faest_get_paramset(param_id);
      const unsigned int lambda        = params->lambda;
      const unsigned int lambda_bytes  = lambda / 8;
      const unsigned int ell           = params->ell;
      const unsigned int ell_bytes     = ell / 8;
      const unsigned int k             = params->k;
      const unsigned int tau1          = params->tau1;
      const unsigned int d0            = bavc_max_node_depth(0, tau1, k);
      const unsigned int n_mask        = N_MASK;
      const unsigned int ell_hat       = ell + n_mask * d0;
      const unsigned int ell_hat_bytes = (ell_hat + 7) / 8;
      const auto com_size              = (faest_is_em(params) ? 2 : 3) * lambda_bytes;
      const auto n_mult                = params->n_mult;
      const auto n_mult_bytes          = (n_mult + 7) / 8;

      bavc_t bavc_com;

      std::vector<uint8_t> chal, c, c_mult_packed, u, u_bar, v_bar, q_bar, delta_prime, q_storage,
          v_storage;
      chal.resize(lambda_bytes);
      c.resize((params->tau - 1) * ell_bytes);
      c_mult_packed.resize(n_mask * n_mult_bytes);
      u.resize(ell_bytes * params->tau);
      u_bar.resize(n_mask * lambda_bytes);
      v_bar.resize(n_mask * lambda_bytes);
      q_bar.resize(n_mask * lambda_bytes);
      delta_prime.resize(lambda_bytes);

      q_storage.resize(lambda * ell_hat_bytes);
      v_storage.resize(lambda * ell_hat_bytes);

      const byte_matrix_t q{q_storage.data(), ell_hat_bytes};
      const byte_matrix_t v{v_storage.data(), ell_hat_bytes};

      vole_commit(rootKey.data(), iv.data(), ell_hat, params, &bavc_com, c.data(),
                  c_mult_packed.data(), u.data(), &v, u_bar.data(), v_bar.data());

      std::vector<uint8_t> hcom{bavc_com.h, bavc_com.h + lambda_bytes * 2};

      bool tested = false;
      for (unsigned int tries = 0; !tested && tries != max_tries; ++tries) {

        rand_bytes(chal.data(), chal.size());
        for (unsigned int i = lambda - params->w_grind; i != lambda; ++i) {
          ptr_set_bit(chal.data(), i, 0);
        }

        std::vector<uint16_t> i_delta;
        i_delta.resize(params->tau);

        std::vector<uint8_t> decom_i;
        decom_i.resize(com_size * params->tau + params->T_open * lambda_bytes);

        CHECK(decode_all_chall_3(i_delta.data(), chal.data(), params));
        if (!bavc_open(decom_i.data(), &bavc_com, i_delta.data(), params)) {
          continue;
        }
        tested = true;

        std::vector<uint8_t> hcom_rec;
        hcom_rec.resize(lambda_bytes * 2);
        CHECK(vole_reconstruct(hcom_rec.data(), &q, iv.data(), chal.data(), decom_i.data(),
                               c.data(), c_mult_packed.data(), q_bar.data(), delta_prime.data(),
                               ell_hat, params));
        CHECK(hcom == hcom_rec);
      }
      CHECK(tested);
      bavc_clear(&bavc_com, params);
    }
  }

  TEST_CASE("vole/test_convert_to_vole", "[vole]") {
    const auto param_id = GENERATE(Catch::Generators::values(all_parameters));
    std::mt19937_64 rd;
    {
      INFO("Parameter set: " << faest_get_param_name(param_id));
      const faest_paramset_t params    = *faest_get_paramset(param_id);
      const unsigned int lambda        = params.lambda;
      const unsigned int lambda_bytes  = lambda / 8;
      const unsigned int tau           = params.tau;
      const unsigned int k             = params.k;
      const unsigned int tau1          = params.tau1;
      const unsigned int d0            = bavc_max_node_depth(0, tau1, k);
      const unsigned int n_mask        = N_MASK;
      const unsigned int ell           = params.ell;
      const unsigned int ell_hat       = ell + n_mask * d0;
      const unsigned int ell_hat_bytes = (ell_hat + 7) / 8;
      const unsigned int max_depth     = k;
      const unsigned int max_nodes     = 1 << max_depth;

      std::vector<uint8_t> sd, u, v, q;
      sd.resize(max_nodes * lambda_bytes);
      rand_bytes(sd.data(), sd.size());
      u.resize(ell_hat_bytes);
      v.resize(ell_hat_bytes * max_depth);
      q.resize(ell_hat_bytes * max_depth);

      for (unsigned int i = 0; i != tau; ++i) {
        std::uniform_int_distribution<> distribution{
            0, static_cast<int>(bavc_max_node_index(i, params.tau1, max_depth)) - 1};
        const unsigned int idx = distribution(rd);

        unsigned int depth = bavc_max_node_depth(i, params.tau1, max_depth);
        unsigned int nodes = 1 << depth;

        convert_to_vole(iv.data(), sd.data(), false, i, ell_hat_bytes, u.data(), v.data(), &params);

        std::vector<uint8_t> sdprime;
        sdprime.resize(nodes * lambda_bytes, 0);
        for (unsigned int j = 1; j != nodes; ++j) {
          std::copy(sd.begin() + (j ^ idx) * lambda_bytes,
                    sd.begin() + ((j ^ idx) + 1) * lambda_bytes, &sdprime[j * lambda_bytes]);
        }

        convert_to_vole(iv.data(), sdprime.data(), true, i, ell_hat_bytes, nullptr, q.data(),
                        &params);

        for (unsigned int j = 0; j != depth; ++j) {
          if (idx & (1 << j)) {
            for (unsigned int inner = 0; inner != ell_hat_bytes; ++inner) {
              q[j * ell_hat_bytes + inner] ^= u[inner];
            }
          }
        }
        CHECK(q == v);
      }
    }
  }

  namespace {
    template <std::size_t HSize, std::size_t CSize>
    void test_tv(const faest_paramset_t* params, const std::array<uint8_t, CSize>& challenge,
                 const std::array<uint8_t, HSize>& expected_h,
                 const std::array<uint8_t, 64>& expected_hashed_c,
                 const std::array<uint8_t, 64>& expected_hashed_u,
                 const std::array<uint8_t, 64>& expected_hashed_c_mult,
                 const std::array<uint8_t, 64>& expected_hashed_v,
                 const std::array<uint8_t, 64>& expected_hashed_barU,
                 const std::array<uint8_t, 64>& expected_hashed_barV,
                 const std::array<uint8_t, 64>& expected_hashed_q,
                 const std::array<uint8_t, 64>& expected_hashed_barQ) {
      const unsigned int lambda                     = params->lambda;
      const unsigned int lambda_bytes               = lambda / 8;
      const unsigned int ell                        = params->ell;
      const unsigned int ell_bytes                  = ell / 8;
      const unsigned int tau                        = params->tau;
      const unsigned int k                          = params->k;
      const unsigned int tau1                       = params->tau1;
      const unsigned int d0                         = bavc_max_node_depth(0, tau1, k);
      const unsigned int n_mask                     = N_MASK;
      const unsigned int ell_hat                    = ell + n_mask * d0;
      const unsigned int ell_hat_bytes              = (ell_hat + 7) / 8;
      const auto com_size                           = (faest_is_em(params) ? 2 : 3) * lambda_bytes;
      const auto n_mult_bytes                       = (params->n_mult + 7) / 8;
      const unsigned int w_grind                    = params->w_grind;
      const unsigned int lambda_minus_w_grind       = lambda - w_grind;
      const unsigned int lambda_minus_w_grind_bytes = ((lambda_minus_w_grind) + 7) / 8;

      bavc_t bavc_com;

      std::vector<uint8_t> chal, c, c_mult_packed, decom_i, u, u_bar, v_bar, q_bar, delta_prime,
          q_storage, v_storage;
      chal.resize(lambda_bytes);
      c.resize((params->tau - 1) * ell_bytes);
      c_mult_packed.resize(n_mask * n_mult_bytes);
      decom_i.resize(com_size * params->tau + params->T_open * lambda_bytes);
      u.resize(ell_bytes);
      u_bar.resize(n_mask * lambda_bytes);
      v_bar.resize(n_mask * lambda_bytes);
      q_bar.resize(n_mask * lambda_bytes);
      delta_prime.resize(lambda_bytes);

      q_storage.resize(lambda * ell_hat_bytes);
      v_storage.resize(lambda * ell_hat_bytes);

      const byte_matrix_t q{q_storage.data(), ell_hat_bytes};
      const byte_matrix_t v{v_storage.data(), ell_hat_bytes};

      vole_commit(rootKey.data(), iv.data(), ell_hat, params, &bavc_com, c.data(),
                  c_mult_packed.data(), u.data(), &v, u_bar.data(), v_bar.data());

      std::vector<uint8_t> hcom{bavc_com.h, bavc_com.h + lambda_bytes * 2},
          expected_h_vec{expected_h.begin(), expected_h.end()};
      CHECK(hcom == expected_h_vec);

      CHECK(expected_hashed_c == hash_array(c));
      CHECK(expected_hashed_u == hash_array(u));
      CHECK(expected_hashed_barU == hash_array(u_bar));
      CHECK(expected_hashed_barV == hash_array(v_bar));
      CHECK(expected_hashed_c_mult == hash_array(c_mult_packed));

      size_t ncols = ell;
      std::vector<uint8_t> mV_bytes(ncols * lambda_bytes, 0);
      for (size_t ncols_idx = 0; ncols_idx < ncols; ++ncols_idx) {
        for (size_t r = 0; r < lambda; ++r) {
          const uint8_t* srow = v_storage.data() + r * ell_hat_bytes;
          uint8_t bit         = ptr_get_bit(srow, ncols_idx);
          size_t pos          = ncols_idx * lambda + r;
          ptr_set_bit(mV_bytes, pos, bit);
        }
      }

      CHECK(expected_hashed_v == hash_array(mV_bytes));

      std::vector<uint16_t> i_delta;
      i_delta.resize(params->tau);
      CHECK(decode_all_chall_3(i_delta.data(), challenge.data(), params));
      CHECK(bavc_open(decom_i.data(), &bavc_com, i_delta.data(), params));

      std::vector<uint8_t> hcom_rec;
      hcom_rec.resize(lambda_bytes * 2);
      CHECK(vole_reconstruct(hcom_rec.data(), &q, iv.data(), challenge.data(), decom_i.data(),
                             c.data(), c_mult_packed.data(), q_bar.data(), delta_prime.data(),
                             ell_hat, params));
      CHECK(hcom_rec == expected_h_vec);

      ncols = ell;
      std::vector<uint8_t> mQ_bytes(ncols * lambda_bytes, 0);
      for (size_t ncols_idx = 0; ncols_idx < ncols; ++ncols_idx) {
        for (size_t r = 0; r < lambda; ++r) {
          const uint8_t* srow = q_storage.data() + r * ell_hat_bytes;
          uint8_t bit         = ptr_get_bit(srow, ncols_idx);
          size_t pos          = ncols_idx * lambda + r;
          ptr_set_bit(mQ_bytes, pos, bit);
        }
      }
      CHECK(expected_hashed_q == hash_array(mQ_bytes));
      CHECK(expected_hashed_barQ == hash_array(q_bar));

      bavc_clear(&bavc_com, params);

      std::vector<uint8_t> Dp(lambda_minus_w_grind_bytes, 0);

      unsigned int off = 0;
      for (unsigned int i = 0; i < tau; ++i) {
        const uint32_t deg = bavc_max_node_depth(i, tau1, k); // == tree_deg[i]
        const auto delta   = i_delta[i];                      // == I[i]
        for (unsigned int t = 0; t < deg; ++t) {
          ptr_xor_bit(Dp, off + t, delta >> t); // Dp |= ((I[i]>>t)&1) << (off+t)
        }
        off += deg;
      }
      CHECK(off == lambda_minus_w_grind);

      std::vector<uint8_t> Delta(lambda_bytes, 0);
      for (unsigned int col = 0; col < lambda; ++col) { // Delta has lambda output bits
        uint8_t acc = 0;
        for (unsigned int row = 0; row < lambda_minus_w_grind; ++row) { // Dp has n_delta bits
          acc ^= ptr_get_bit(Dp, row) &
                 ptr_u64_get_bit(TBL_U8(params->W_CRT, params->w_crt_words, col), row);
        }
        ptr_xor_bit(Delta, col, acc);
      }

      for (unsigned int row = 0; row < ell; ++row) { // Python: for j in range(ell)
        // rhs = mV[row] ^ (Delta if (u>>row)&1 else 0)
        for (unsigned int b = 0; b < lambda_bytes; ++b) {
          uint8_t rhs_b = mV_bytes[row * lambda_bytes + b]; // however mV rows are laid out
          if ((ptr_get_bit(u.data(), row))) {
            rhs_b ^= Delta[b];
          }
          CHECK(mQ_bytes[row * lambda_bytes + b] == rhs_b);
        }
      }
    }
  } // namespace

  TEST_CASE("vole/vole_tv_128f", "[vole]") {
    vole::test_tv(faest_get_paramset(FAEST_128F), vole_tvs::FAEST_128F::chall,
                  vole_tvs::FAEST_128F::h, vole_tvs::FAEST_128F::hashed_c,
                  vole_tvs::FAEST_128F::hashed_u, vole_tvs::FAEST_128F::hashed_c_mult,
                  vole_tvs::FAEST_128F::hashed_v, vole_tvs::FAEST_128F::hashed_barU,
                  vole_tvs::FAEST_128F::hashed_barV, vole_tvs::FAEST_128F::hashed_q,
                  vole_tvs::FAEST_128F::hashed_barQ);
  }

  TEST_CASE("vole/vole_tv_128s", "[vole]") {
    vole::test_tv(faest_get_paramset(FAEST_128S), vole_tvs::FAEST_128S::chall,
                  vole_tvs::FAEST_128S::h, vole_tvs::FAEST_128S::hashed_c,
                  vole_tvs::FAEST_128S::hashed_u, vole_tvs::FAEST_128S::hashed_c_mult,
                  vole_tvs::FAEST_128S::hashed_v, vole_tvs::FAEST_128S::hashed_barU,
                  vole_tvs::FAEST_128S::hashed_barV, vole_tvs::FAEST_128S::hashed_q,
                  vole_tvs::FAEST_128S::hashed_barQ);
  }

  TEST_CASE("vole/vole_tv_em_128f", "[vole]") {
    vole::test_tv(faest_get_paramset(FAEST_EM_128F), vole_tvs::FAEST_EM_128F::chall,
                  vole_tvs::FAEST_EM_128F::h, vole_tvs::FAEST_EM_128F::hashed_c,
                  vole_tvs::FAEST_EM_128F::hashed_u, vole_tvs::FAEST_EM_128F::hashed_c_mult,
                  vole_tvs::FAEST_EM_128F::hashed_v, vole_tvs::FAEST_EM_128F::hashed_barU,
                  vole_tvs::FAEST_EM_128F::hashed_barV, vole_tvs::FAEST_EM_128F::hashed_q,
                  vole_tvs::FAEST_EM_128F::hashed_barQ);
  }

  TEST_CASE("vole/vole_tv_em_128s", "[vole]") {
    vole::test_tv(faest_get_paramset(FAEST_EM_128S), vole_tvs::FAEST_EM_128S::chall,
                  vole_tvs::FAEST_EM_128S::h, vole_tvs::FAEST_EM_128S::hashed_c,
                  vole_tvs::FAEST_EM_128S::hashed_u, vole_tvs::FAEST_EM_128S::hashed_c_mult,
                  vole_tvs::FAEST_EM_128S::hashed_v, vole_tvs::FAEST_EM_128S::hashed_barU,
                  vole_tvs::FAEST_EM_128S::hashed_barV, vole_tvs::FAEST_EM_128S::hashed_q,
                  vole_tvs::FAEST_EM_128S::hashed_barQ);
  }

  TEST_CASE("vole/vole_tv_192f", "[vole]") {
    vole::test_tv(faest_get_paramset(FAEST_192F), vole_tvs::FAEST_192F::chall,
                  vole_tvs::FAEST_192F::h, vole_tvs::FAEST_192F::hashed_c,
                  vole_tvs::FAEST_192F::hashed_u, vole_tvs::FAEST_192F::hashed_c_mult,
                  vole_tvs::FAEST_192F::hashed_v, vole_tvs::FAEST_192F::hashed_barU,
                  vole_tvs::FAEST_192F::hashed_barV, vole_tvs::FAEST_192F::hashed_q,
                  vole_tvs::FAEST_192F::hashed_barQ);
  }

  TEST_CASE("vole/vole_tv_192s", "[vole]") {
    vole::test_tv(faest_get_paramset(FAEST_192S), vole_tvs::FAEST_192S::chall,
                  vole_tvs::FAEST_192S::h, vole_tvs::FAEST_192S::hashed_c,
                  vole_tvs::FAEST_192S::hashed_u, vole_tvs::FAEST_192S::hashed_c_mult,
                  vole_tvs::FAEST_192S::hashed_v, vole_tvs::FAEST_192S::hashed_barU,
                  vole_tvs::FAEST_192S::hashed_barV, vole_tvs::FAEST_192S::hashed_q,
                  vole_tvs::FAEST_192S::hashed_barQ);
  }

  TEST_CASE("vole/vole_tv_em_192f", "[vole]") {
    vole::test_tv(faest_get_paramset(FAEST_EM_192F), vole_tvs::FAEST_EM_192F::chall,
                  vole_tvs::FAEST_EM_192F::h, vole_tvs::FAEST_EM_192F::hashed_c,
                  vole_tvs::FAEST_EM_192F::hashed_u, vole_tvs::FAEST_EM_192F::hashed_c_mult,
                  vole_tvs::FAEST_EM_192F::hashed_v, vole_tvs::FAEST_EM_192F::hashed_barU,
                  vole_tvs::FAEST_EM_192F::hashed_barV, vole_tvs::FAEST_EM_192F::hashed_q,
                  vole_tvs::FAEST_EM_192F::hashed_barQ);
  }

  TEST_CASE("vole/vole_tv_em_192s", "[vole]") {
    vole::test_tv(faest_get_paramset(FAEST_EM_192S), vole_tvs::FAEST_EM_192S::chall,
                  vole_tvs::FAEST_EM_192S::h, vole_tvs::FAEST_EM_192S::hashed_c,
                  vole_tvs::FAEST_EM_192S::hashed_u, vole_tvs::FAEST_EM_192S::hashed_c_mult,
                  vole_tvs::FAEST_EM_192S::hashed_v, vole_tvs::FAEST_EM_192S::hashed_barU,
                  vole_tvs::FAEST_EM_192S::hashed_barV, vole_tvs::FAEST_EM_192S::hashed_q,
                  vole_tvs::FAEST_EM_192S::hashed_barQ);
  }

  TEST_CASE("vole/vole_tv_256f", "[vole]") {
    vole::test_tv(faest_get_paramset(FAEST_256F), vole_tvs::FAEST_256F::chall,
                  vole_tvs::FAEST_256F::h, vole_tvs::FAEST_256F::hashed_c,
                  vole_tvs::FAEST_256F::hashed_u, vole_tvs::FAEST_256F::hashed_c_mult,
                  vole_tvs::FAEST_256F::hashed_v, vole_tvs::FAEST_256F::hashed_barU,
                  vole_tvs::FAEST_256F::hashed_barV, vole_tvs::FAEST_256F::hashed_q,
                  vole_tvs::FAEST_256F::hashed_barQ);
  }

  TEST_CASE("vole/vole_tv_256s", "[vole]") {
    vole::test_tv(faest_get_paramset(FAEST_256S), vole_tvs::FAEST_256S::chall,
                  vole_tvs::FAEST_256S::h, vole_tvs::FAEST_256S::hashed_c,
                  vole_tvs::FAEST_256S::hashed_u, vole_tvs::FAEST_256S::hashed_c_mult,
                  vole_tvs::FAEST_256S::hashed_v, vole_tvs::FAEST_256S::hashed_barU,
                  vole_tvs::FAEST_256S::hashed_barV, vole_tvs::FAEST_256S::hashed_q,
                  vole_tvs::FAEST_256S::hashed_barQ);
  }

  TEST_CASE("vole/vole_tv_em_256f", "[vole]") {
    vole::test_tv(faest_get_paramset(FAEST_EM_256F), vole_tvs::FAEST_EM_256F::chall,
                  vole_tvs::FAEST_EM_256F::h, vole_tvs::FAEST_EM_256F::hashed_c,
                  vole_tvs::FAEST_EM_256F::hashed_u, vole_tvs::FAEST_EM_256F::hashed_c_mult,
                  vole_tvs::FAEST_EM_256F::hashed_v, vole_tvs::FAEST_EM_256F::hashed_barU,
                  vole_tvs::FAEST_EM_256F::hashed_barV, vole_tvs::FAEST_EM_256F::hashed_q,
                  vole_tvs::FAEST_EM_256F::hashed_barQ);
  }

  TEST_CASE("vole/vole_tv_em_256s", "[vole]") {
    vole::test_tv(faest_get_paramset(FAEST_EM_256S), vole_tvs::FAEST_EM_256S::chall,
                  vole_tvs::FAEST_EM_256S::h, vole_tvs::FAEST_EM_256S::hashed_c,
                  vole_tvs::FAEST_EM_256S::hashed_u, vole_tvs::FAEST_EM_256S::hashed_c_mult,
                  vole_tvs::FAEST_EM_256S::hashed_v, vole_tvs::FAEST_EM_256S::hashed_barU,
                  vole_tvs::FAEST_EM_256S::hashed_barV, vole_tvs::FAEST_EM_256S::hashed_q,
                  vole_tvs::FAEST_EM_256S::hashed_barQ);
  }

} // namespace vole
