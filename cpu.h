/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef CPU_H
#define CPU_H

#include "macros.h"

#include <stdbool.h>

#if !defined(OQS)
/* Check if support for __builtin_cpu_supports is available and known to be working. Support on Mac
 * OS X and MinGW is not reliable. */
#if (GNUC_CHECK(4, 8) || __has_builtin(__builtin_cpu_supports)) && !defined(__APPLE__) &&          \
    !defined(__MINGW32__) && !defined(__MINGW64__)
#define BUILTIN_CPU_SUPPORTED
#endif

/* CPU supports SSE2 */
#define CPU_CAP_SSE2 0x00000001
/* CPU supports AVX2 */
#define CPU_CAP_AVX2 0x00000004
/* CPU supports NEON */
#define CPU_CAP_NEON 0x00000001
/* CPU supports AES-NI */
#define CPU_CAP_AESNI 0x00000008
/* CPU supports ARM AES extension */
#define CPU_CAP_ARM_AES 0x00000008
/* CPU supports VAES */
#define CPU_CAP_VAES 0x00000010
/* CPU support AVX-512F */
#define CPU_CAP_AVX512F 0x00000020
/* CPU supports carry-less multiplication. */
#define CPU_CAP_PCLMUL 0x00000040
#define CPU_CAP_VPCLMULQDQ 0x00000080
/* CPU supports GFNI extension */
#define CPU_CAP_GFNI 0x00000100
/* CPU supports AVX-512BW */
#define CPU_CAP_AVX512BW 0x00000200
/* CPU supports AVX-512VL */
#define CPU_CAP_AVX512VL 0x00000400

/**
 * Helper function in case __builtin_cpu_supports is not available or not usable.
 */
bool cpu_supports(unsigned int caps);

/* Macros for runtime CPU feature detection
 * These macros use __builtin_cpu_supports, cpu_supports or OQS_CPU_has_extension. When decidable
 * during compile time (e.g., SSE2 on x86-64), the macros are compile-time constants.
 */

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC))
// X86-64 CPUs always support SSE2
#define CPU_SUPPORTS_SSE2 1
#elif defined(__i386__) || defined(_M_IX86)
#if defined(__SSE2__)
// building with -msse2
#define CPU_SUPPORTS_SSE2 2
#elif defined(BUILTIN_CPU_SUPPORTED)
#define CPU_SUPPORTS_SSE2 __builtin_cpu_supports("sse2")
#else
#define CPU_SUPPORTS_SSE2 cpu_supports(CPU_CAP_SSE2)
#endif
#endif

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC)) ||      \
    defined(__i386__) || defined(_M_IX86)
#if defined(__AVX2__)
// building with -mavx2
#define CPU_SUPPORTS_AVX2 1
#elif defined(BUILTIN_CPU_SUPPORTED)
#define CPU_SUPPORTS_AVX2 __builtin_cpu_supports("avx2")
#else
#define CPU_SUPPORTS_AVX2 cpu_supports(CPU_CAP_AVX2)
#endif
#endif

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC)) ||      \
    defined(__i386__) || defined(_M_IX86)
#if defined(__AVX512F__) && defined(__AVX512VL__)
// building with -mavx512vl -mavx512f
#define CPU_SUPPORTS_AVX512VL 1
#elif defined(BUILTIN_CPU_SUPPORTED)
#define CPU_SUPPORTS_AVX512VL                                                                      \
  (__builtin_cpu_supports("avx512vl") && __builtin_cpu_supports("avx512f"))
#else
#define CPU_SUPPORTS_AVX512VL cpu_supports(CPU_CAP_AVX512VL | CPU_CAP_AVX512F)
#endif
#endif

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC)) ||      \
    defined(__i386__) || defined(_M_IX86)
#if defined(__AVX512BW__)
// building with -mavx512bw
#define CPU_SUPPORTS_AVX512BW 1
#elif defined(BUILTIN_CPU_SUPPORTED)
#define CPU_SUPPORTS_AVX512BW __builtin_cpu_supports("avx512bw")
#else
#define CPU_SUPPORTS_AVX512BW cpu_supports(CPU_CAP_AVX512BW)
#endif
#endif

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC)) ||      \
    defined(__i386__) || defined(_M_IX86)
#if defined(__AES__)
// building with -maes
#define CPU_SUPPORTS_AESNI CPU_SUPPORTS_SSE2
#define CPU_SUPPORTS_AESNI_AVX2 CPU_SUPPORTS_AVX2
#elif defined(BUILTIN_CPU_SUPPORTED)
#define CPU_SUPPORTS_AESNI (CPU_SUPPORTS_SSE2 && __builtin_cpu_supports("aes"))
#define CPU_SUPPORTS_AESNI_AVX2 (CPU_SUPPORTS_AVX2 && __builtin_cpu_supports("aes"))
#else
#define CPU_SUPPORTS_AESNI cpu_supports(CPU_CAP_SSE2 | CPU_CAP_AESNI)
#define CPU_SUPPORTS_AESNI_AVX2 cpu_supports(CPU_CAP_AVX2 | CPU_CAP_AESNI)
#endif
#endif

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC)) ||      \
    defined(__i386__) || defined(_M_IX86)
#if defined(__VAES__)
// building with -mvaes
#define CPU_SUPPORTS_VAES_256 CPU_SUPPORTS_AESNI_AVX2
#define CPU_SUPPORTS_VAES_512 (CPU_SUPPORTS_AESNI_AVX2 && CPU_SUPPORTS_AVX512VL)
#elif defined(BUILTIN_CPU_SUPPORTED) && (CLANG_CHECK(19, 1) || GNUC_CHECK(11, 1))
#define CPU_SUPPORTS_VAES_256 (CPU_SUPPORTS_AESNI_AVX2 && __builtin_cpu_supports("vaes"))
#define CPU_SUPPORTS_VAES_512                                                                      \
  (CPU_SUPPORTS_AESNI_AVX2 && CPU_SUPPORTS_AVX512VL && __builtin_cpu_supports("vaes"))
#else
#define CPU_SUPPORTS_VAES_256 cpu_supports(CPU_CAP_VAES | CPU_CAP_AVX2 | CPU_CAP_AESNI)
#define CPU_SUPPORTS_VAES_512                                                                      \
  cpu_supports(CPU_CAP_VAES | CPU_CAP_AVX2 | CPU_CAP_AESNI | CPU_CAP_AVX512VL | CPU_CAP_AVX512F)
#endif
#endif

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC)) ||      \
    defined(__i386__) || defined(_M_IX86)
#if defined(__PCLMUL__)
#define CPU_SUPPORTS_PCLMUL 1
#elif defined(BUILTIN_CPU_SUPPORTED)
#define CPU_SUPPORTS_PCLMUL __builtin_cpu_supports("pclmul")
#else
#define CPU_SUPPORTS_PCLMUL cpu_supports(CPU_CAP_PCLMUL)
#endif
#endif

#if defined(__GFNI__)
#define CPU_SUPPORTS_GFNI 1
#elif defined(HAVE_GFNI) && defined(BUILTIN_CPU_SUPPORTED)
#define CPU_SUPPORTS_GFNI __builtin_cpu_supports("gfni")
#else
#define CPU_SUPPORTS_GFNI cpu_supports(CPU_CAP_GFNI)
#endif

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC)) ||      \
    defined(__i386__) || defined(_M_IX86)
#if defined(__VPCLMULQDQ__)
#define CPU_SUPPORTS_VPCLMULQDQ 1
#elif defined(BUILTIN_CPU_SUPPORTED)
#define CPU_SUPPORTS_VPCLMULQDQ __builtin_cpu_supports("vpclmulqdq")
#else
#define CPU_SUPPORTS_VPCLMULQDQ cpu_supports(CPU_CAP_VPCLMULQDQ)
#endif
#endif

#if defined(__aarch64__) || defined(__arm__) || defined(_M_ARM64) || defined(_M_ARM64EC) ||        \
    defined(_M_ARM)
#if defined(__ARM_FEATURE_AES) || defined(__ARM_FEATURE_CRYPTO)
// building with +crypto
#define CPU_SUPPORTS_ARM_AES 1
#else
#define CPU_SUPPORTS_ARM_AES cpu_supports(CPU_CAP_ARM_AES)
#endif
#endif

#if defined(__aarch64__) || defined(_M_ARM64) || defined(_M_ARM64EC) || defined(__ARM_NEON) ||     \
    defined(__ARM_NEON__)
// 64-bit ARM always has NEON, otherwise building with -mfpu=neon
#define CPU_SUPPORTS_NEON 1
#elif defined(__arm__) || defined(_M_ARM)
#define CPU_SUPPORTS_NEON cpu_supports(CPU_CAP_NEON)
#endif
#else
/* Use OQS function to determine supported CPU features */
#include <oqs/common.h>

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC))
// X86-64 CPUs always support SSE2
#define CPU_SUPPORTS_SSE2 1
#elif defined(__i386__) || defined(_M_IX86)
#if defined(__SSE2__)
// building with -msse2
#define CPU_SUPPORTS_SSE2 1
#else
#define CPU_SUPPORTS_SSE2 OQS_CPU_has_extension(OQS_CPU_EXT_SSE2)
#endif
#endif

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC)) ||      \
    defined(__i386__) || defined(_M_IX86)
#if defined(__AVX2__)
// building with -mavx2
#define CPU_SUPPORTS_AVX2 1
#else
#define CPU_SUPPORTS_AVX2 OQS_CPU_has_extension(OQS_CPU_EXT_AVX2)
#endif
#endif

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC)) ||      \
    defined(__i386__) || defined(_M_IX86)
#if defined(__AVX512VL__) && defined(__AVX512F__)
// building with -mavx512f -mavx512vl
#define CPU_SUPPORTS_AVX512VL 1
#else
#define CPU_SUPPORTS_AVX512VL OQS_CPU_has_extension(OQS_CPU_EXT_AVX512VL)
#endif
#endif

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC)) ||      \
    defined(__i386__) || defined(_M_IX86)
#if defined(__AES__)
// building with -maes
#define CPU_SUPPORTS_AESNI CPU_SUPPORTS_SSE2
#define CPU_SUPPORTS_AESNI_AVX2 CPU_SUPPORTS_AVX2
#else
#define CPU_SUPPORTS_AESNI (CPU_SUPPORTS_SSE2 && OQS_CPU_has_extension(OQS_CPU_EXT_AES))
#define CPU_SUPPORTS_AESNI_AVX2 (CPU_SUPPORTS_AVX2 && OQS_CPU_has_extension(OQS_CPU_EXT_AES))
#endif
#endif

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC)) ||      \
    defined(__i386__) || defined(_M_IX86)
#if defined(__VAES__)
// building with -mvaes
#define CPU_SUPPORTS_VAES_256 CPU_SUPPORTS_AESNI_AVX2
#define CPU_SUPPORTS_VAES_512 (CPU_SUPPORTS_AESNI_AVX2 && CPU_SUPPORTS_AVX512VL)
#else
// FIXME: OQS currently does not detect VAES
// #define CPU_SUPPORTS_VAES_256 cpu_supports(CPU_CAP_VAES | CPU_CAP_AVX2 | CPU_CAP_AESNI)
// #define CPU_SUPPORTS_VAES_512 \ cpu_supports(CPU_CAP_VAES | CPU_CAP_AVX2 | CPU_CAP_AESNI |
// CPU_CAP_AVX512F)
#endif
#endif

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC)) ||      \
    defined(__i386__) || defined(_M_IX86)
#if defined(__PCLMUL__)
#define CPU_SUPPORTS_PCLMUL 1
#else
#define CPU_SUPPORTS_PCLMUL OQS_CPU_has_extension(OQS_CPU_EXT_PCLMULQDQ)
#endif
#endif

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC)) ||      \
    defined(__i386__) || defined(_M_IX86)
#if defined(__VPCLMULQDQ__)
#define CPU_SUPPORTS_VPCLMULQDQ 1
#else
#define CPU_SUPPORTS_VPCLMULQDQ OQS_CPU_has_extension(OQS_CPU_EXT_VPCLMULQDQ)
#endif
#endif

#if defined(__aarch64__) || defined(__arm__) || defined(_M_ARM64) || defined(_M_ARM64EC) ||        \
    defined(_M_ARM)
#if defined(__ARM_FEATURE_AES) || defined(__ARM_FEATURE_CRYPTO)
// building with +crypto
#define CPU_SUPPORTS_ARM_AES 1
#else
#define CPU_SUPPORTS_ARM_AES OQS_CPU_has_extension(OQS_CPU_EXT_ARM_AES)
#endif
#endif

#if defined(__aarch64__) || defined(_M_ARM64) || defined(_M_ARM64EC) || defined(__ARM_NEON) ||     \
    defined(__ARM_NEON__)
#define CPU_SUPPORTS_NEON 1
#elif defined(__arm__) || defined(_M_ARM)
#define CPU_SUPPORTS_NEON OQS_CPU_has_extension(OQS_CPU_EXT_ARM_NEON)
#endif
#endif

#if !defined(CPU_SUPPORTS_SSE2)
#define CPU_SUPPORTS_SSE2 0
#endif
#if !defined(CPU_SUPPORTS_AVX2)
#define CPU_SUPPORTS_AVX2 0
#endif
#if !defined(CPU_SUPPORTS_AVX512VL)
#define CPU_SUPPORTS_AVX512VL 0
#endif
#if !defined(CPU_SUPPORTS_AVX512BW)
#define CPU_SUPPORTS_AVX512BW 0
#endif
#if !defined(CPU_SUPPORTS_AESNI)
#define CPU_SUPPORTS_AESNI 0
#endif
#if !defined(CPU_SUPPORTS_AESNI_AVX2)
#define CPU_SUPPORTS_AESNI_AVX2 0
#endif
#if !defined(CPU_SUPPORTS_VAES_256)
#define CPU_SUPPORTS_VAES_256 0
#endif
#if !defined(CPU_SUPPORTS_VAES_512)
#define CPU_SUPPORTS_VAES_512 0
#endif
#if !defined(CPU_SUPPORTS_GFNI)
#define CPU_SUPPORTS_GFNI 0
#endif
#if !defined(CPU_SUPPORTS_NEON)
#define CPU_SUPPORTS_NEON 0
#endif
#if !defined(CPU_SUPPORTS_ARM_AES)
#define CPU_SUPPORTS_ARM_AES 0
#endif
#if !defined(CPU_SUPPORTS_PCLMUL)
#define CPU_SUPPORTS_PCLMUL 0
#endif
#if !defined(CPU_SUPPORTS_VPCLMULQDQ)
#define CPU_SUPPORTS_VPCLMULQDQ 0
#endif

#endif
