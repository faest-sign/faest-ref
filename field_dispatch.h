/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_FIELD_DISPATCH_H
#define FAEST_FIELD_DISPATCH_H

#include "instances.h"
#include "utils.h"

FAEST_BEGIN_C_DECL

#define FAEST_BACKEND_STRING_(name) #name
#define FAEST_BACKEND_STRING(name) FAEST_BACKEND_STRING_(name)

#define FAEST_BACKEND_TABLE_(name) faest_backend_##name
#define FAEST_BACKEND_TABLE(name) FAEST_BACKEND_TABLE_(name)

typedef int (*faest_aes_128_prover_fn)(uint8_t* a0_tilde, uint8_t* a1toi_tilde, const uint8_t* w,
                                       const byte_matrix_t* V, const uint8_t* u_bar,
                                       const uint8_t* v_bar, const uint8_t* owf_in,
                                       const uint8_t* owf_out, const uint8_t* chall_2,
                                       const faest_paramset_t* params);

typedef int (*faest_aes_192_prover_fn)(uint8_t* a0_tilde, uint8_t* a1toi_tilde, const uint8_t* w,
                                       const byte_matrix_t* V, const uint8_t* u_bar,
                                       const uint8_t* v_bar, const uint8_t* owf_in,
                                       const uint8_t* owf_out, const uint8_t* chall_2,
                                       const faest_paramset_t* params);

typedef int (*faest_aes_256_prover_fn)(uint8_t* a0_tilde, uint8_t* a1toi_tilde, const uint8_t* w,
                                       const byte_matrix_t* V, const uint8_t* u_bar,
                                       const uint8_t* v_bar, const uint8_t* owf_in,
                                       const uint8_t* owf_out, const uint8_t* chall_2,
                                       const faest_paramset_t* params);

typedef int (*faest_aes_128_verifier_fn)(uint8_t* a0_tilde, const uint8_t* d,
                                         const byte_matrix_t* Q, const uint8_t* q_bar,
                                         const uint8_t* owf_in, const uint8_t* owf_out,
                                         const uint8_t* chall_2, const uint8_t* chall_3,
                                         const uint8_t* a1toi_tilde,
                                         const faest_paramset_t* params);

typedef int (*faest_aes_192_verifier_fn)(uint8_t* a0_tilde, const uint8_t* d,
                                         const byte_matrix_t* Q, const uint8_t* q_bar,
                                         const uint8_t* owf_in, const uint8_t* owf_out,
                                         const uint8_t* chall_2, const uint8_t* chall_3,
                                         const uint8_t* a1toi_tilde,
                                         const faest_paramset_t* params);

typedef int (*faest_aes_256_verifier_fn)(uint8_t* a0_tilde, const uint8_t* d,
                                         const byte_matrix_t* Q, const uint8_t* q_bar,
                                         const uint8_t* owf_in, const uint8_t* owf_out,
                                         const uint8_t* chall_2, const uint8_t* chall_3,
                                         const uint8_t* a1toi_tilde,
                                         const faest_paramset_t* params);

typedef void (*faest_vole_hash_fn)(uint8_t* h, const uint8_t* sd, const uint8_t* x,
                                   unsigned int ell, uint32_t lambda);

typedef void (*faest_vole_hash_verifier_fn)(uint8_t* d, const uint8_t* sd, const uint8_t* x,
                                            const uint8_t* delta, const uint8_t* u_tilde,
                                            unsigned int ell, uint32_t lambda);

typedef void (*faest_leaf_hash_128_fn)(uint8_t* h, const uint8_t* uhash, const uint8_t* x);

typedef void (*faest_leaf_hash_192_fn)(uint8_t* h, const uint8_t* uhash, const uint8_t* x);

typedef void (*faest_leaf_hash_256_fn)(uint8_t* h, const uint8_t* uhash, const uint8_t* x);

typedef struct {
#if defined(FAEST_TESTS)
  const char* name;
#endif
  faest_aes_128_prover_fn aes_128_prover;
  faest_aes_192_prover_fn aes_192_prover;
  faest_aes_256_prover_fn aes_256_prover;
  faest_aes_128_verifier_fn aes_128_verifier;
  faest_aes_192_verifier_fn aes_192_verifier;
  faest_aes_256_verifier_fn aes_256_verifier;
  faest_vole_hash_fn vole_hash;
  faest_vole_hash_verifier_fn vole_hash_verifier;
  faest_leaf_hash_128_fn leaf_hash_128;
  faest_leaf_hash_192_fn leaf_hash_192;
  faest_leaf_hash_256_fn leaf_hash_256;
} faest_field_backend_t;

#if defined(FAEST_HAVE_BACKEND_U32)
extern const faest_field_backend_t faest_backend_u32;
#endif
#if defined(FAEST_HAVE_BACKEND_U64)
extern const faest_field_backend_t faest_backend_u64;
#endif
#if defined(FAEST_HAVE_BACKEND_VECTOR)
extern const faest_field_backend_t faest_backend_vector;
#endif
#if defined(FAEST_HAVE_BACKEND_SSE2)
extern const faest_field_backend_t faest_backend_sse2;
#endif
#if defined(FAEST_HAVE_BACKEND_AVX2)
extern const faest_field_backend_t faest_backend_avx2;
#endif
#if defined(FAEST_HAVE_BACKEND_AVX512)
extern const faest_field_backend_t faest_backend_avx512;
#endif
#if defined(FAEST_HAVE_BACKEND_NEON)
extern const faest_field_backend_t faest_backend_neon;
#endif

#if defined(FAEST_RUNTIME_FIELDS)
#if defined(FAEST_TESTS)
bool faest_is_field_backend_supported(const char* name);
#endif
const faest_field_backend_t* faest_get_field_backend(void);
#endif

FAEST_END_C_DECL

#endif
