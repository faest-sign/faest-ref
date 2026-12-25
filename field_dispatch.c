/*
 *  SPDX-License-Identifier: MIT
 */

#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#if defined(FAEST_RUNTIME_FIELDS)
#include "field_dispatch.h"
#include "cpu.h"

#if defined(FAEST_TESTS)
#include <string.h>

bool faest_is_field_backend_supported(const char* name) {
  if (!name) {
    return false;
  }
#if defined(FAEST_HAVE_BACKEND_U32)
  if (!strcmp(name, faest_backend_u32.name)) {
    return true;
  }
#endif
#if defined(FAEST_HAVE_BACKEND_U64)
  if (!strcmp(name, faest_backend_u64.name)) {
    return true;
  }
#endif
#if defined(FAEST_HAVE_BACKEND_VECTOR)
  if (!strcmp(name, faest_backend_vector.name)) {
    return true;
  }
#endif
#if defined(FAEST_HAVE_BACKEND_SSE2)
  if (!strcmp(name, faest_backend_sse2.name)) {
    return CPU_SUPPORTS_SSE2;
  }
#endif
#if defined(FAEST_HAVE_BACKEND_AVX2)
  if (!strcmp(name, faest_backend_avx2.name)) {
    return CPU_SUPPORTS_AVX2 && CPU_SUPPORTS_PCLMUL;
  }
#endif
#if defined(FAEST_HAVE_BACKEND_AVX512)
  if (!strcmp(name, faest_backend_avx512.name)) {
    return CPU_SUPPORTS_AVX512VL && CPU_SUPPORTS_VPCLMULQDQ && CPU_SUPPORTS_AVX2 &&
           CPU_SUPPORTS_PCLMUL;
  }
#endif
#if defined(FAEST_HAVE_BACKEND_NEON)
  if (!strcmp(name, faest_backend_neon.name)) {
    return CPU_SUPPORTS_NEON;
  }
#endif
  return false;
}
#endif

const faest_field_backend_t* faest_select_field_backend(void) {
#if defined(FAEST_HAVE_BACKEND_AVX512)
  if (CPU_SUPPORTS_AVX512VL && CPU_SUPPORTS_VPCLMULQDQ && CPU_SUPPORTS_AVX2 &&
      CPU_SUPPORTS_PCLMUL) {
    return &faest_backend_avx512;
  }
#endif
#if defined(FAEST_HAVE_BACKEND_AVX2)
  if (CPU_SUPPORTS_AVX2 && CPU_SUPPORTS_PCLMUL) {
    return &faest_backend_avx2;
  }
#endif
#if defined(FAEST_HAVE_BACKEND_SSE2) &&                                                            \
    (defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC)))
  // SSE2 is part of the x86-64 baseline
  return &faest_backend_sse2;
#elif defined(FAEST_HAVE_BACKEND_NEON) &&                                                          \
    (defined(__aarch64__) || defined(_M_ARM64) || defined(_M_ARM64EC))
  // NEON is part of the Aarch64 baseline
  return &faest_backend_neon;
#else
#if defined(FAEST_HAVE_BACKEND_SSE2)
  if (CPU_SUPPORTS_SSE2) {
    return &faest_backend_sse2;
  }
#endif
#if defined(FAEST_HAVE_BACKEND_NEON)
  if (CPU_SUPPORTS_NEON) {
    return &faest_backend_neon;
  }
#endif
#if defined(FAEST_HAVE_BACKEND_VECTOR)
  return &faest_backend_vector;
#elif defined(FAEST_HAVE_BACKEND_U32) && UINTPTR_MAX <= UINT32_MAX
  return &faest_backend_u32;
#elif defined(FAEST_HAVE_BACKEND_U64)
  return &faest_backend_u64;
#elif defined(FAEST_HAVE_BACKEND_U32)
  return &faest_backend_u32;
#else
#error "unsupported build configuration"
#endif
#endif
}

#if defined(_WIN32)
#include <windows.h>

static INIT_ONCE backend_once = INIT_ONCE_STATIC_INIT;
static const faest_field_backend_t* selected_backend;

static BOOL CALLBACK initialize_field_backend(PINIT_ONCE once, PVOID parameter, PVOID* context) {
  (void)once;
  (void)parameter;
  (void)context;
  selected_backend = faest_select_field_backend();
  return TRUE;
}

const faest_field_backend_t* faest_get_field_backend(void) {
  InitOnceExecuteOnce(&backend_once, initialize_field_backend, NULL, NULL);
  return selected_backend;
}
#else
#if defined(HAVE_STDATOMIC)
#include <stdatomic.h>
static _Atomic(const faest_field_backend_t*) selected_backend;
#else
static const faest_field_backend_t* selected_backend;
#endif

const faest_field_backend_t* faest_get_field_backend(void) {
#if defined(HAVE_STDATOMIC)
  const faest_field_backend_t* backend =
      atomic_load_explicit(&selected_backend, memory_order_acquire);
#else
  const faest_field_backend_t* backend = selected_backend;
#endif
  if (!backend) {
    backend = faest_select_field_backend();
#if defined(HAVE_STDATOMIC)
    atomic_store_explicit(&selected_backend, backend, memory_order_release);
#else
    selected_backend = backend;
#endif
  }
  return backend;
}
#endif

#if defined(ATTR_CONSTRUCTOR)
ATTR_CONSTRUCTOR static void init_field_backend(void) {
  faest_get_field_backend();
}
#endif

int aes_128_prover(uint8_t* a0_tilde, uint8_t* a1toi_tilde, const uint8_t* w,
                   const byte_matrix_t* V, const uint8_t* u_bar, const uint8_t* v_bar,
                   const uint8_t* owf_in, const uint8_t* owf_out, const uint8_t* chall_2,
                   const faest_paramset_t* params) {
  return faest_get_field_backend()->aes_128_prover(a0_tilde, a1toi_tilde, w, V, u_bar, v_bar,
                                                   owf_in, owf_out, chall_2, params);
}

int aes_192_prover(uint8_t* a0_tilde, uint8_t* a1toi_tilde, const uint8_t* w,
                   const byte_matrix_t* V, const uint8_t* u_bar, const uint8_t* v_bar,
                   const uint8_t* owf_in, const uint8_t* owf_out, const uint8_t* chall_2,
                   const faest_paramset_t* params) {
  return faest_get_field_backend()->aes_192_prover(a0_tilde, a1toi_tilde, w, V, u_bar, v_bar,
                                                   owf_in, owf_out, chall_2, params);
}

int aes_256_prover(uint8_t* a0_tilde, uint8_t* a1toi_tilde, const uint8_t* w,
                   const byte_matrix_t* V, const uint8_t* u_bar, const uint8_t* v_bar,
                   const uint8_t* owf_in, const uint8_t* owf_out, const uint8_t* chall_2,
                   const faest_paramset_t* params) {
  return faest_get_field_backend()->aes_256_prover(a0_tilde, a1toi_tilde, w, V, u_bar, v_bar,
                                                   owf_in, owf_out, chall_2, params);
}

int aes_128_verifier(uint8_t* a0_tilde, const uint8_t* d, const byte_matrix_t* Q,
                     const uint8_t* q_bar, const uint8_t* owf_in, const uint8_t* owf_out,
                     const uint8_t* chall_2, const uint8_t* chall_3, const uint8_t* a1toi_tilde,
                     const faest_paramset_t* params) {
  return faest_get_field_backend()->aes_128_verifier(a0_tilde, d, Q, q_bar, owf_in, owf_out,
                                                     chall_2, chall_3, a1toi_tilde, params);
}

int aes_192_verifier(uint8_t* a0_tilde, const uint8_t* d, const byte_matrix_t* Q,
                     const uint8_t* q_bar, const uint8_t* owf_in, const uint8_t* owf_out,
                     const uint8_t* chall_2, const uint8_t* chall_3, const uint8_t* a1toi_tilde,
                     const faest_paramset_t* params) {
  return faest_get_field_backend()->aes_192_verifier(a0_tilde, d, Q, q_bar, owf_in, owf_out,
                                                     chall_2, chall_3, a1toi_tilde, params);
}

int aes_256_verifier(uint8_t* a0_tilde, const uint8_t* d, const byte_matrix_t* Q,
                     const uint8_t* q_bar, const uint8_t* owf_in, const uint8_t* owf_out,
                     const uint8_t* chall_2, const uint8_t* chall_3, const uint8_t* a1toi_tilde,
                     const faest_paramset_t* params) {
  return faest_get_field_backend()->aes_256_verifier(a0_tilde, d, Q, q_bar, owf_in, owf_out,
                                                     chall_2, chall_3, a1toi_tilde, params);
}

void vole_hash(uint8_t* h, const uint8_t* sd, const uint8_t* x, unsigned int ell, uint32_t lambda) {
  faest_get_field_backend()->vole_hash(h, sd, x, ell, lambda);
}

void vole_hash_verifier(uint8_t* d, const uint8_t* sd, const uint8_t* x, const uint8_t* delta,
                        const uint8_t* u_tilde, unsigned int ell, uint32_t lambda) {
  faest_get_field_backend()->vole_hash_verifier(d, sd, x, delta, u_tilde, ell, lambda);
}

void leaf_hash_128(uint8_t* h, const uint8_t* uhash, const uint8_t* x) {
  faest_get_field_backend()->leaf_hash_128(h, uhash, x);
}

void leaf_hash_192(uint8_t* h, const uint8_t* uhash, const uint8_t* x) {
  faest_get_field_backend()->leaf_hash_192(h, uhash, x);
}

void leaf_hash_256(uint8_t* h, const uint8_t* uhash, const uint8_t* x) {
  faest_get_field_backend()->leaf_hash_256(h, uhash, x);
}

#endif
