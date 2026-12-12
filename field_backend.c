/*
 *  SPDX-License-Identifier: MIT
 */

#if defined(HAVE_CONFIG_H)
#include <config.h>
#endif

#include "field_dispatch.h"

#if defined(FAEST_FIELD_BACKEND)
#include "faest_aes.h"
#include "vole_hash.h"
#include "leaf_hash.h"

#define FAEST_BACKEND_STRING_(name) #name
#define FAEST_BACKEND_STRING(name) FAEST_BACKEND_STRING_(name)

#define FAEST_BACKEND_TABLE_(name) faest_backend_##name
#define FAEST_BACKEND_TABLE(name) FAEST_BACKEND_TABLE_(name)

const faest_field_backend_t FAEST_BACKEND_TABLE(FAEST_FIELD_BACKEND) = {
#if defined(FAEST_TESTS)
    FAEST_BACKEND_STRING(FAEST_FIELD_BACKEND),
#endif
    aes_128_prover,
    aes_192_prover,
    aes_256_prover,
    aes_128_verifier,
    aes_192_verifier,
    aes_256_verifier,
    vole_hash,
    vole_hash_verifier,
    leaf_hash_128,
    leaf_hash_192,
    leaf_hash_256,
};
#endif
