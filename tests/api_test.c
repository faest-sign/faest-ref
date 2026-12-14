/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "api.h"
#include "faest_defines.h"
#include "macros.h"

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <stdint.h>
#include <limits.h>

#if defined(__WIN32__)
#define LL_FMT "%I64u"
#else
#define LL_FMT "%llu"
#endif

#if defined(WITH_VALGRIND)
#include <valgrind/memcheck.h>
#else
#define VALGRIND_MAKE_MEM_UNDEFINED(p, size)
#define VALGRIND_MAKE_MEM_DEFINED(p, size)
#endif

static int test_invalid_parameters(unsigned char* pk, unsigned char* sk, unsigned char* sm,
                                   unsigned long long smlen) {
  const unsigned char message[32] = {0};
  unsigned char output[sizeof(message)];
  unsigned long long length = 0;

#define CHECK_ERROR(call, expected)                                                                \
  do {                                                                                             \
    const int ret = (call);                                                                        \
    if (ret != (expected)) {                                                                       \
      printf("%s returned %d, expected %d\n", #call, ret, (expected));                             \
      return -1;                                                                                   \
    }                                                                                              \
  } while (0)

  CHECK_ERROR(crypto_sign_keypair(NULL, sk), FAEST_ERROR_INVALID_PARAMS);
  CHECK_ERROR(crypto_sign_keypair(pk, NULL), FAEST_ERROR_INVALID_PARAMS);

  CHECK_ERROR(crypto_sign(NULL, &length, message, sizeof(message), sk), FAEST_ERROR_INVALID_PARAMS);
  CHECK_ERROR(crypto_sign(sm, NULL, message, sizeof(message), sk), FAEST_ERROR_INVALID_PARAMS);
  CHECK_ERROR(crypto_sign(sm, &length, NULL, sizeof(message), sk), FAEST_ERROR_INVALID_PARAMS);
  CHECK_ERROR(crypto_sign(sm, &length, message, sizeof(message), NULL), FAEST_ERROR_INVALID_PARAMS);

  CHECK_ERROR(crypto_sign_open(NULL, &length, sm, smlen, pk), FAEST_ERROR_INVALID_PARAMS);
  CHECK_ERROR(crypto_sign_open(output, NULL, sm, smlen, pk), FAEST_ERROR_INVALID_PARAMS);
  CHECK_ERROR(crypto_sign_open(output, &length, NULL, smlen, pk), FAEST_ERROR_INVALID_PARAMS);
  CHECK_ERROR(crypto_sign_open(output, &length, sm, smlen, NULL), FAEST_ERROR_INVALID_PARAMS);
  CHECK_ERROR(crypto_sign_open(output, &length, sm, 0, pk), FAEST_ERROR_INVALID_SIGNATURE);
  CHECK_ERROR(crypto_sign_open(output, &length, sm, CRYPTO_BYTES - 1, pk),
              FAEST_ERROR_INVALID_SIGNATURE);

#undef CHECK_ERROR
  return 0;
}

int main(void) {
  unsigned char pk[CRYPTO_PUBLICKEYBYTES] = {0};
  unsigned char sk[CRYPTO_SECRETKEYBYTES] = {0};
  const unsigned char message[32]         = {0};
  unsigned char omessage[sizeof(message)] = {0};

  unsigned char* sm = calloc(sizeof(message) + CRYPTO_BYTES, sizeof(unsigned char));
  if (!sm) {
    return -1;
  }

  int ret = crypto_sign_keypair(pk, sk);
  VALGRIND_MAKE_MEM_DEFINED(&ret, sizeof(ret));
  if (ret != 0) {
    printf("Failed to generate key pair\n");
    free(sm);
    return -1;
  }

  VALGRIND_MAKE_MEM_UNDEFINED(sk, sizeof(sk));
  VALGRIND_MAKE_MEM_UNDEFINED(message, sizeof(message));

  unsigned long long smlen = sizeof(sm);
  ret                      = crypto_sign(sm, &smlen, message, sizeof(message), sk);
  if (ret != 0) {
    printf("Failed to sign\n");
    free(sm);
    return -1;
  }

  VALGRIND_MAKE_MEM_DEFINED(sm, smlen);
  VALGRIND_MAKE_MEM_DEFINED(sk, sizeof(sk));
  VALGRIND_MAKE_MEM_DEFINED(message, sizeof(message));

  unsigned long long mlen = sizeof(omessage);
  ret                     = crypto_sign_open(omessage, &mlen, sm, smlen, pk);
  if (ret != 0) {
    printf("Failed to verify (ret = %d)\n", ret);
    free(sm);
    return -1;
  }

  if (mlen != sizeof(message)) {
    printf("length of message after verify incorrect, got " LL_FMT ", expected " SIZET_FMT "\n",
           mlen, sizeof(message));
    free(sm);
    return -1;
  }
  if (memcmp(message, omessage, sizeof(message)) != 0) {
    printf("message mismatch after verification\n");
    free(sm);
    return -1;
  }

  if (test_invalid_parameters(pk, sk, sm, smlen) != 0) {
    free(sm);
    return -1;
  }

  // test special case where message and signature overlap
  memcpy(sm, message, sizeof(message));

  smlen = sizeof(sm);
  ret   = crypto_sign(sm, &smlen, sm, sizeof(message), sk);
  if (ret != 0) {
    printf("Failed to sign\n");
    free(sm);
    return -1;
  }

  mlen = smlen;
  ret  = crypto_sign_open(sm, &mlen, sm, smlen, pk);
  if (ret != 0) {
    printf("Failed to verify (ret = %d)\n", ret);
    free(sm);
    return -1;
  }

  if (mlen != sizeof(message)) {
    printf("length of message after verify incorrect, got " LL_FMT ", expected " SIZET_FMT "\n",
           mlen, sizeof(message));
    free(sm);
    return -1;
  }
  if (memcmp(message, sm, sizeof(message)) != 0) {
    printf("message mismatch after verification\n");
    free(sm);
    return -1;
  }

  printf("Sign/Verify test passed\n");
  free(sm);

  return 0;
}
