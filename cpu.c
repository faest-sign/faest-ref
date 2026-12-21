/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#else
#if !defined(HAVE_SYS_AUXV_H) && defined(__linux__)
#define HAVE_SYS_AUXV_H
#endif

#if !defined(HAVE_ASM_HWCAP_H) && defined(__linux__) && (defined(__arm__) || defined(__aarch64__))
#define HAVE_ASM_HWCAP_H
#endif
#endif

#include "cpu.h"

#if (defined(__arm__) || defined(__aarch64__)) && defined(HAVE_SYS_AUXV_H) &&                      \
    defined(HAVE_ASM_HWCAP_H)
#include <asm/hwcap.h>
#include <sys/auxv.h>

static unsigned int init_caps(void) {
  unsigned int caps         = 0;
  const unsigned long hwcap = getauxval(AT_HWCAP);
#if defined(__aarch64__)
  if (hwcap & HWCAP_ASIMD) {
    caps |= CPU_CAP_NEON;
  }
  if (hwcap & HWCAP_AES) {
    caps |= CPU_CAP_ARM_AES;
  }
#else
  if (hwcap & HWCAP_NEON) {
    caps |= CPU_CAP_NEON;
  }
#if defined(HWCAP2_AES)
  if ((hwcap & HWCAP_NEON) && (getauxval(AT_HWCAP2) & HWCAP2_AES)) {
    caps |= CPU_CAP_ARM_AES;
  }
#endif
#endif
  return caps;
}

#elif defined(_M_ARM64) || defined(_M_ARM64EC) || defined(_M_ARM)
#include <windows.h>

static unsigned int init_caps(void) {
  unsigned int caps = 0;
  if (IsProcessorFeaturePresent(PF_ARM_NEON_INSTRUCTIONS_AVAILABLE)) {
    caps |= CPU_CAP_NEON;
  }
  if (IsProcessorFeaturePresent(PF_ARM_V8_CRYPTO_INSTRUCTIONS_AVAILABLE)) {
    caps |= CPU_CAP_ARM_AES;
  }
  return caps;
}

#elif (defined(__x86_64__) || defined(__i386__) || defined(_M_IX86) ||                             \
       (defined(_M_X64) && !defined(_M_ARM64) && !defined(_M_ARM64EC))) &&                         \
    (defined(__GNUC__) || defined(__clang__) || defined(_MSC_VER))

static unsigned int x86_leaf7_caps(unsigned int ebx, unsigned int ecx, unsigned int xcr0) {
  unsigned int caps = 0;
  if (ecx & (1u << 8)) {
    caps |= CPU_CAP_GFNI;
  }
  if ((xcr0 & 0x06u) == 0x06u) {
    if (ebx & (1u << 5)) {
      caps |= CPU_CAP_AVX2;
    }
    if (ecx & (1u << 10)) {
      caps |= CPU_CAP_VPCLMULQDQ;
    }
    if (ecx & (1u << 9)) {
      caps |= CPU_CAP_VAES;
    }
    if ((ebx & (1u << 16)) && (xcr0 & 0xe0u) == 0xe0u) {
      caps |= CPU_CAP_AVX512F;
      if (ebx & (1u << 30)) {
        caps |= CPU_CAP_AVX512BW;
      }
      if (ebx & (1u << 31)) {
        caps |= CPU_CAP_AVX512VL;
      }
    }
  }
  return caps;
}

#ifdef _MSC_VER
#include <intrin.h>

static unsigned init_caps(void) {
  unsigned int caps = 0;
  unsigned int xcr0 = 0;

  union {
    struct {
      unsigned int eax, ebx, ecx, edx;
    };
    int data[4];
  } regs = {0};

  __cpuid(regs.data, 0);
  unsigned int max = regs.eax;

  if (max >= 1) {
    __cpuid(regs.data, 1);
    if (regs.edx & (1u << 26)) {
      caps |= CPU_CAP_SSE2;
    }
    if (regs.ecx & (1u << 1)) {
      caps |= CPU_CAP_PCLMUL;
    }
    if (regs.ecx & (1u << 25)) {
      caps |= CPU_CAP_AESNI;
    }
    const unsigned int avx_flags = (1u << 27) | (1u << 28);
    if ((regs.ecx & avx_flags) == avx_flags) {
      xcr0 = (unsigned int)_xgetbv(0);
    }
  }

  if (max >= 7) {
    __cpuidex(regs.data, 7, 0);
    caps |= x86_leaf7_caps(regs.ebx, regs.ecx, xcr0);
  }

  return caps;
}
#else
#include <cpuid.h>

static unsigned init_caps(void) {
  unsigned int caps = 0;
  unsigned int xcr0 = 0;
  unsigned int eax, ebx, ecx, edx;

  if (__get_cpuid(1, &eax, &ebx, &ecx, &edx)) {
    if (edx & (1u << 26)) {
      caps |= CPU_CAP_SSE2;
    }
    if (ecx & (1u << 1)) {
      caps |= CPU_CAP_PCLMUL;
    }
    if (ecx & (1u << 25)) {
      caps |= CPU_CAP_AESNI;
    }
    const unsigned int avx_flags = (1u << 27) | (1u << 28);
    if ((ecx & avx_flags) == avx_flags) {
      unsigned int xcr0_high;
      __asm__ volatile("xgetbv" : "=a"(xcr0), "=d"(xcr0_high) : "c"(0));
    }
  }

  if (__get_cpuid_count(7, 0, &eax, &ebx, &ecx, &edx)) {
    caps |= x86_leaf7_caps(ebx, ecx, xcr0);
  }

  return caps;
}
#endif

#else

static unsigned init_caps(void) {
  return 0;
}

#endif

#if defined(_WIN32)
#include <windows.h>

static INIT_ONCE cpu_caps_once = INIT_ONCE_STATIC_INIT;
static unsigned int cpu_caps;

static BOOL CALLBACK initialize_cpu_caps(PINIT_ONCE once, PVOID parameter, PVOID* context) {
  (void)once;
  (void)parameter;
  (void)context;
  cpu_caps = init_caps();
  return TRUE;
}

unsigned int cpu_capabilities(void) {
  InitOnceExecuteOnce(&cpu_caps_once, initialize_cpu_caps, NULL, NULL);
  return cpu_caps;
}
#else
#if defined(HAVE_STDATOMIC)
#include <stdatomic.h>
static atomic_uint cpu_caps;
#else
static unsigned int cpu_caps;
#endif

// The extra bit distinguishes an initialized, featureless CPU from the initial state.
#define CPU_CAP_INITIALIZED (1u << 31)

static unsigned int cpu_capabilities(void) {
#if defined(HAVE_STDATOMIC)
  unsigned int caps = atomic_load_explicit(&cpu_caps, memory_order_relaxed);
#else
  unsigned int caps = cpu_caps;
#endif
  if (!(caps & CPU_CAP_INITIALIZED)) {
    caps = init_caps() | CPU_CAP_INITIALIZED;
#if defined(HAVE_STDATOMIC)
    atomic_store_explicit(&cpu_caps, caps, memory_order_relaxed);
#else
    cpu_caps = caps;
#endif
  }
  return caps & ~CPU_CAP_INITIALIZED;
}
#endif

#if defined(ATTR_CONSTRUCTOR)
ATTR_CONSTRUCTOR static void do_init_caps(void) {
  cpu_capabilities();
}
#endif

bool cpu_supports(unsigned int caps) {
  return (cpu_capabilities() & caps) == caps;
}
