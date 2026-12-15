project(
  'faest-ref',
  ['c', 'cpp'],
  version: '3.0.4',
  meson_version: '>=1.1',
  default_options: [
    'c_std=c11',
    'cpp_std=c++17',
    'warning_level=3',
    'b_lto=true',
    'b_ndebug=if-release',
  ],
)

cc = meson.get_compiler('c')
cpp = meson.get_compiler('cpp')
conf_data = configuration_data()

if cc.get_id() == 'clang' and get_option('b_sanitize') == 'address' and get_option('b_lundef') == true
  error(
    'Using the address sanitizier and building with clang requires \'b_lundef\' set to \'false\'. See https://mesonbuild.com/howtox.html#use-address-sanitizer',
  )
endif

# compile flags and defines
flags = []
c_flags = []
cpp_flags = []
defines = []

if cc.get_id() != 'msvc'
  c_flags += [
    '-Werror=implicit-function-declaration',
    '-Werror=vla',
    '-Werror=incompatible-pointer-types',
  ]
  flags += ['-Wshadow', '-Wno-psabi']
  defines += ['-D_GNU_SOURCE']

  if get_option('march-native').enabled()
    flags += ['-march=native']
    if get_option('buildtype') != 'debug'
      flags += ['-O3']
    endif
  endif
  # we need fat LTO objects for linking with the static libraries
  if get_option('b_lto') == true and host_machine.system() != 'darwin'
    flags += ['-ffat-lto-objects']
  endif
else
  # function inlining: 4710, 4711
  # padding of structs: 4820, 4324
  # .. in include paths: 4464
  # undefined macros evaluating to 0 in MSVC headers: 4668
  # Spectre mitigation: 5045
  # initialization of aggregate types with non-constant values is valid C99: 4204
  # nameless structs/unions are part of C11: 4201
  # conditional expression is constant: 4127
  # unary minus of unsigned types: 4146
  # 'inline' used more than once: 4141
  flags += [
    '/wd4710',
    '/wd4711',
    '/wd4820',
    '/wd4324',
    '/wd4464',
    '/wd4668',
    '/wd5045',
    '/wd4204',
    '/wd4201',
    '/wd4127',
    '/wd4146',
    '/wd4141',
  ]

  defines += ['-D_CRT_SECURE_NO_WARNINGS']
endif
c_flags = cc.get_supported_arguments(flags) + cc.get_supported_arguments(c_flags)
cpp_flags = cpp.get_supported_arguments(flags) + cpp.get_supported_arguments(cpp_flags)
linker_flags = cc.get_supported_link_arguments(flags)

# check if compiler supports __builtin_cpu_supports
has_usable_builtin = cc.compiles(
  '''
#include "cpu.h"

#if !defined(BUILTIN_CPU_SUPPORTED)
#error "__builtin_cpu_supports is not supported"
#endif
''',
  name: 'compiler supports __builtin_cpu_supports',
  include_directories: include_directories('.'),
)

# check if compiler supports __attribute__((vector_size(...)))
supports_vector = cc.compiles(
  '''
#include <stdint.h>
typedef uint64_t field_vector __attribute__((vector_size(32)));
int main(void) {
  field_vector a = {1, 2, 3, 4};
  field_vector b = a ^ (a << 1);
  return (int)b[0];
}
''',
  name: 'compiler supports __attribute__((vector_size(...)))',
)
if not supports_vector
  supports_vector = cc.compiles(
    '''
  #include <stdint.h>
  typedef uint64_t field_vector __attribute__((__vector_size__(32)));
  int main(void) {
    field_vector a = {1, 2, 3, 4};
    field_vector b = a ^ (a << 1);
    return (int)b[0];
  }
  ''',
    name: 'compiler supports __attribute__((__vector_size__(...)))',
  )
endif

# check if compiler supports SSE2
sse2_flag = cc.get_supported_arguments('-msse2')
supports_sse2 = cc.links(
  '''
#include <emmintrin.h>

int main() {
  __m128i value = _mm_setzero_si128();
  return _mm_cvtsi128_si32(_mm_xor_si128(value, value));
}
''',
  name: 'compiler supports SSE2',
  args: [sse2_flag],
)
conf_data.set('HAVE_SSE2', supports_sse2)

# check if compiler supports AVX2
avx2_flag = cc.get_supported_arguments('-mavx2') + sse2_flag
supports_avx2 = cc.links(
  '''
#include <immintrin.h>

int main() {
  _mm256_xor_si256(_mm256_setzero_si256(), _mm256_setzero_si256());
  return 0;
}
''',
  name: 'compiler supports AVX2',
  args: [avx2_flag],
)
conf_data.set('HAVE_AVX2', supports_avx2)

# check if compiler supports AVX-512F
avx512f_flag = cc.get_supported_arguments('-mavx512f') + avx2_flag
supports_avx512f = cc.links(
  '''
#include <immintrin.h>

int main() {
  __m512i value = _mm512_set1_epi64(1);
  value = _mm512_xor_si512(value, value);
  return _mm_cvtsi128_si32(_mm512_castsi512_si128(value));
}
''',
  name: 'compiler supports AVX-512F',
  args: [avx512f_flag],
)
conf_data.set('HAVE_AVX512F', supports_avx512f)

# check if compiler supports AVX-512BW
avx512bw_flag = cc.get_supported_arguments('-mavx512bw') + avx512f_flag
supports_avx512bw = cc.links(
  '''
  #include <immintrin.h>

  int main() {
    __m512i v = _mm512_set1_epi8(1);
    v = _mm512_unpacklo_epi8(v, v);
    return _mm_cvtsi128_si32(_mm512_castsi512_si128(v));
  }
  ''',
  name: 'compiler supports AVX-512BW',
  args: [avx512bw_flag],
)
conf_data.set('HAVE_AVX512BW', supports_avx512bw)

# check if compiler supports AES-NI
aesni_flag = cc.get_supported_arguments('-maes')
supports_aesni = cc.links(
  '''
#include <wmmintrin.h>

int main() {
  _mm_aesenc_si128(_mm_setzero_si128(), _mm_setzero_si128());
  return 0;
}
''',
  name: 'compiler supports AES-NI',
  args: [aesni_flag],
)
conf_data.set(
  'HAVE_AESNI',
  get_option('aesni').require(supports_aesni, error_message: 'AES-NI support enabled but not available').allowed(),
)

# check if compiler supports VAES
vaes_flag = cc.get_supported_arguments('-mvaes') + aesni_flag
supports_vaes_256 = cc.links(
  '''
#include <immintrin.h>

int main() {
  __m256i state = _mm256_setzero_si256();
  state = _mm256_aesenc_epi128(state, state);
  state = _mm256_aesenclast_epi128(state, state);
  return _mm_cvtsi128_si32(_mm256_castsi256_si128(state));
}
''',
  name: 'compiler supports 256-bit VAES',
  args: [vaes_flag, avx2_flag],
)
conf_data.set(
  'HAVE_VAES_256',
  get_option('aesni').require(supports_vaes_256, error_message: 'VAES support enabled but not available').allowed(),
)

supports_vaes_512 = cc.links(
  '''
#include <immintrin.h>

int main() {
  __m512i state = _mm512_set1_epi32(0);
  state = _mm512_aesenc_epi128(state, state);
  state = _mm512_aesenclast_epi128(state, state);
  return _mm_cvtsi128_si32(_mm512_castsi512_si128(state));
}
''',
  name: 'compiler supports 512-bit VAES',
  args: [vaes_flag, avx512f_flag],
)
conf_data.set(
  'HAVE_VAES_512',
  get_option('aesni').require(supports_vaes_512, error_message: 'VAES support enabled but not available').allowed(),
)

# check if compiler supports PCLMUL
pclmul_flag = cc.get_supported_arguments('-mpclmul') + sse2_flag
supports_pclmul = cc.links(
  '''
#include <wmmintrin.h>

int main() {
  __m128i value = _mm_setzero_si128();
  return _mm_cvtsi128_si32(_mm_clmulepi64_si128(value, value, 0x00));
}
''',
  name: 'compiler supports PCLMUL',
  args: [pclmul_flag, sse2_flag],
)
conf_data.set('HAVE_PCLMUL', supports_pclmul)

# check if compiler supports VPCLMULQDQ
vpclmulqdq_flag = cc.get_supported_arguments('-mvpclmulqdq') + pclmul_flag + avx2_flag
supports_vpclmulqdq = cc.links(
  '''
#include <immintrin.h>

int main() {
  __m256i value = _mm256_setzero_si256();
  value = _mm256_clmulepi64_epi128(value, value, 0x00);
  return _mm_cvtsi128_si32(_mm256_castsi256_si128(value));
}
''',
  name: 'compiler supports VPCLMULQDQ',
  args: vpclmulqdq_flag,
)
conf_data.set('HAVE_VPCLMULQDQ', supports_vpclmulqdq)

# check if compiler supports GFNI
gfni_flag = cc.get_supported_arguments('-mgfni') + sse2_flag
supports_gfni = cc.links(
  '''
  #include <immintrin.h>

  int main() {
    __m128i v = _mm_setzero_si128();
    v = _mm_gf2p8affineinv_epi64_epi8(v, v, 0);
    return _mm_cvtsi128_si32(v);
  }
  ''',
  name: 'compiler supports GFNI',
  args: [gfni_flag],
)
conf_data.set('HAVE_GFNI', supports_gfni)

supports_loadu_si64 = cc.links(
  '''
#include <immintrin.h>
#include <stdint.h>

int main() {
  uint64_t v = 0;
  void* p = &v;
  _mm_loadu_si64(p);
}
''',
  name: 'compiler supports _mm_loadu_si64',
  args: [sse2_flag],
)
conf_data.set('HAVE_MM_LOADU_SI64', supports_loadu_si64)

supports_cvtsi128_si64 = cc.links(
  '''
#include <emmintrin.h>

int main(void) {
  __m128i value = _mm_setr_epi32(1, 2, 3, 4);
  return (int)_mm_cvtsi128_si64(value);
}
''',
  name: 'compiler supports _mm_cvtsi128_si64',
  args: [sse2_flag],
)
conf_data.set('HAVE_MM_CVTSI128_SI64', supports_cvtsi128_si64)

# check if compiler supports NEON
neon_flag = cc.get_supported_arguments('-mfpu=neon')
supports_neon = cc.links(
  '''
#if defined(_MSC_VER) && !defined(__clang__) && (defined(_M_ARM64) || defined(_M_ARM64EC))
#include <arm64_neon.h>
#else
#include <arm_neon.h>
#endif

int main() {
  uint16x8_t value = vdupq_n_u16(1);
  return vgetq_lane_u16(vshrq_n_u16(value, 1), 0);
}
''',
  name: 'compiler supports NEON',
  args: [neon_flag],
)
conf_data.set('HAVE_NEON', supports_neon)

# Check if compiler supports AES crypto extension on ARM64
arm_aes_flag = cc.get_supported_arguments('-march=armv8-a+crypto')
supports_arm_aes = cc.links(
  '''
#if defined(_MSC_VER) && !defined(__clang__) && (defined(_M_ARM64) || defined(_M_ARM64EC))
#include <arm64_neon.h>
#else
#include <arm_neon.h>
#endif

#if !defined(__aarch64__) && !defined(_M_ARM64) && !defined(_M_ARM64EC)
#error "Code-based currently supports ARM AES extensions only on 64 bit ARM."
#endif

int main() {
  uint8x16_t value = vaeseq_u8(vdupq_n_u8(0), vdupq_n_u8(0));
  value = vaesmcq_u8(value);
  return vgetq_lane_u8(value, 0);
}
''',
  name: 'compiler supports ARM AES',
  args: [arm_aes_flag],
)
conf_data.set(
  'HAVE_ARM_AES',
  get_option('arm-aes').require(
    supports_arm_aes and host_machine.endian() == 'little',
    error_message: 'AES ARM support requires compiler support and little-endian mode',
  ).allowed(),
)

# check availability of some headers
conf_data.set('HAVE_ASM_HWCAP_H', cc.has_header('asm/hwcap.h'))
conf_data.set('HAVE_SYS_RANDOM_H', cc.has_header('sys/random.h'))
conf_data.set('HAVE_SYS_AUXV_H', cc.has_header('sys/auxv.h'))

# check availability of some functions
conf_data.set(
  'HAVE_ALIGNED_ALLOC',
  cc.has_header_symbol('stdlib.h', 'aligned_alloc', args: defines),
)
conf_data.set(
  'HAVE_POSIX_MEMALIGN',
  cc.has_header_symbol('stdlib.h', 'posix_memalign', args: defines),
)
conf_data.set('HAVE_MEMALIGN', cc.has_header_symbol('malloc.h', 'memalign', args: defines))
conf_data.set(
  'HAVE_GETRANDOM',
  cc.has_header_symbol('sys/random.h', 'getrandom', args: defines),
)
conf_data.set(
  'HAVE_ARC4RANDOM_BUF',
  cc.has_header_symbol('stdlib.h', 'arc4random_buf', args: defines),
)
conf_data.set(
  'HAVE_EXPLICIT_BZERO',
  cc.has_header_symbol('string.h', 'explicit_bzero', args: defines),
)
conf_data.set(
  'HAVE_MEMSET_EXPLICIT',
  cc.has_header_symbol('string.h', 'memset_explicit', args: defines),
)
conf_data.set(
  'HAVE_CONSTTIME_MEMEQUAL',
  cc.has_header_symbol('string.h', 'consttime_memequal', args: defines),
)
conf_data.set(
  'HAVE_TIMINGSAFE_BCMP',
  cc.has_header_symbol('string.h', 'timingsafe_bcmp', args: defines),
)
conf_data.set(
  'HAVE_PTHREAD_SETAFFINITY_NP',
  cc.has_header_symbol('pthread.h', 'pthread_setaffinity_np', args: defines),
)
conf_data.set(
  'HAVE_MEMPCPY',
  cc.has_header_symbol('string.h', 'mempcpy', args: defines),
)

# parameter sets
# After changing the parameter sets, be sure to run crypto_sign_generator.py to create the corresponding meson files.
parameter_sets = []

# parameter set: FAEST-128s
param_128s = configuration_data()
param_128s.set('PARAM', '128S')
param_128s.set('PARAM_L', '128s')
param_128s.set('LAMBDA', 128)
param_128s.set('Nst', 4)
param_128s.set('Ske', 40)
param_128s.set('R', 10)
param_128s.set('BETA', 1)
param_128s.set('ELL', 960)
param_128s.set('Lke', 448)
param_128s.set('Lenc', 512)
param_128s.set('TAU', 11)
param_128s.set('W_GRIND', 7)
param_128s.set('T_OPEN', 102)
param_128s.set('SIG_SIZE', 4066)
param_128s.set('PK_SIZE', 32)
param_128s.set('SK_SIZE', 32)
param_128s.set('OWF_INPUT_SIZE', 16)
param_128s.set('OWF_OUTPUT_SIZE', 16)
param_128s.set('N_MULT', 312)
parameter_sets += param_128s

# parameter set: FAEST-128f
param_128f = configuration_data()
param_128f.set('PARAM', '128F')
param_128f.set('PARAM_L', '128f')
param_128f.set('LAMBDA', 128)
param_128f.set('Nst', 4)
param_128f.set('Ske', 40)
param_128f.set('R', 10)
param_128f.set('BETA', 1)
param_128f.set('ELL', 960)
param_128f.set('Lke', 448)
param_128f.set('Lenc', 512)
param_128f.set('TAU', 17)
param_128f.set('W_GRIND', 8)
param_128f.set('T_OPEN', 108)
param_128f.set('SIG_SIZE', 5170)
param_128f.set('PK_SIZE', 32)
param_128f.set('SK_SIZE', 32)
param_128f.set('OWF_INPUT_SIZE', 16)
param_128f.set('OWF_OUTPUT_SIZE', 16)
param_128f.set('N_MULT', 312)
parameter_sets += param_128f

# parameter set: FAEST-EM-128s
param_em_128s = configuration_data()
param_em_128s.set('PARAM', 'EM_128S')
param_em_128s.set('PARAM_L', 'em_128s')
param_em_128s.set('LAMBDA', 128)
param_em_128s.set('Nst', 4)
param_em_128s.set('Ske', 0)
param_em_128s.set('R', 10)
param_em_128s.set('BETA', 1)
param_em_128s.set('ELL', 640)
param_em_128s.set('Lke', 128)
param_em_128s.set('Lenc', 512)
param_em_128s.set('TAU', 11)
param_em_128s.set('W_GRIND', 7)
param_em_128s.set('T_OPEN', 103)
param_em_128s.set('SIG_SIZE', 3466)
param_em_128s.set('PK_SIZE', 32)
param_em_128s.set('SK_SIZE', 32)
param_em_128s.set('OWF_INPUT_SIZE', 16)
param_em_128s.set('OWF_OUTPUT_SIZE', 16)
param_em_128s.set('N_MULT', 312)
parameter_sets += param_em_128s

# parameter set: FAEST-EM-128f
param_em_128f = configuration_data()
param_em_128f.set('PARAM', 'EM_128F')
param_em_128f.set('PARAM_L', 'em_128f')
param_em_128f.set('LAMBDA', 128)
param_em_128f.set('Nst', 4)
param_em_128f.set('Ske', 0)
param_em_128f.set('R', 10)
param_em_128f.set('BETA', 1)
param_em_128f.set('ELL', 640)
param_em_128f.set('Lke', 128)
param_em_128f.set('Lenc', 512)
param_em_128f.set('TAU', 17)
param_em_128f.set('W_GRIND', 8)
param_em_128f.set('T_OPEN', 105)
param_em_128f.set('SIG_SIZE', 4170)
param_em_128f.set('PK_SIZE', 32)
param_em_128f.set('SK_SIZE', 32)
param_em_128f.set('OWF_INPUT_SIZE', 16)
param_em_128f.set('OWF_OUTPUT_SIZE', 16)
param_em_128f.set('N_MULT', 312)
parameter_sets += param_em_128f

# parameter set: FAEST-192s
param_192s = configuration_data()
param_192s.set('PARAM', '192S')
param_192s.set('PARAM_L', '192s')
param_192s.set('LAMBDA', 192)
param_192s.set('Nst', 4)
param_192s.set('Ske', 32)
param_192s.set('R', 12)
param_192s.set('BETA', 2)
param_192s.set('ELL', 1728)
param_192s.set('Lke', 448)
param_192s.set('Lenc', 640)
param_192s.set('TAU', 16)
param_192s.set('W_GRIND', 12)
param_192s.set('T_OPEN', 162)
param_192s.set('SIG_SIZE', 9410)
param_192s.set('PK_SIZE', 48)
param_192s.set('SK_SIZE', 40)
param_192s.set('OWF_INPUT_SIZE', 16)
param_192s.set('OWF_OUTPUT_SIZE', 32)
param_192s.set('N_MULT', 504)
parameter_sets += param_192s

# parameter set: FAEST-192f
param_192f = configuration_data()
param_192f.set('PARAM', '192F')
param_192f.set('PARAM_L', '192f')
param_192f.set('LAMBDA', 192)
param_192f.set('Nst', 4)
param_192f.set('Ske', 32)
param_192f.set('R', 12)
param_192f.set('BETA', 2)
param_192f.set('ELL', 1728)
param_192f.set('Lke', 448)
param_192f.set('Lenc', 640)
param_192f.set('TAU', 24)
param_192f.set('W_GRIND', 8)
param_192f.set('T_OPEN', 163)
param_192f.set('SIG_SIZE', 11738)
param_192f.set('PK_SIZE', 48)
param_192f.set('SK_SIZE', 40)
param_192f.set('OWF_INPUT_SIZE', 16)
param_192f.set('OWF_OUTPUT_SIZE', 32)
param_192f.set('N_MULT', 504)
parameter_sets += param_192f

# parameter set: FAEST-EM-192s
param_em_192s = configuration_data()
param_em_192s.set('PARAM', 'EM_192S')
param_em_192s.set('PARAM_L', 'em_192s')
param_em_192s.set('LAMBDA', 192)
param_em_192s.set('Nst', 6)
param_em_192s.set('Ske', 0)
param_em_192s.set('R', 12)
param_em_192s.set('BETA', 1)
param_em_192s.set('ELL', 1152)
param_em_192s.set('Lke', 192)
param_em_192s.set('Lenc', 960)
param_em_192s.set('TAU', 16)
param_em_192s.set('W_GRIND', 8)
param_em_192s.set('T_OPEN', 162)
param_em_192s.set('SIG_SIZE', 7874)
param_em_192s.set('PK_SIZE', 48)
param_em_192s.set('SK_SIZE', 48)
param_em_192s.set('OWF_INPUT_SIZE', 24)
param_em_192s.set('OWF_OUTPUT_SIZE', 24)
param_em_192s.set('N_MULT', 504)
parameter_sets += param_em_192s

# parameter set: FAEST-EM-192f
param_em_192f = configuration_data()
param_em_192f.set('PARAM', 'EM_192F')
param_em_192f.set('PARAM_L', 'em_192f')
param_em_192f.set('LAMBDA', 192)
param_em_192f.set('Nst', 6)
param_em_192f.set('Ske', 0)
param_em_192f.set('R', 12)
param_em_192f.set('BETA', 1)
param_em_192f.set('ELL', 1152)
param_em_192f.set('Lke', 192)
param_em_192f.set('Lenc', 960)
param_em_192f.set('TAU', 25)
param_em_192f.set('W_GRIND', 8)
param_em_192f.set('T_OPEN', 171)
param_em_192f.set('SIG_SIZE', 9818)
param_em_192f.set('PK_SIZE', 48)
param_em_192f.set('SK_SIZE', 48)
param_em_192f.set('OWF_INPUT_SIZE', 24)
param_em_192f.set('OWF_OUTPUT_SIZE', 24)
param_em_192f.set('N_MULT', 504)
parameter_sets += param_em_192f

# parameter set: FAEST-256s
param_256s = configuration_data()
param_256s.set('PARAM', '256S')
param_256s.set('PARAM_L', '256s')
param_256s.set('LAMBDA', 256)
param_256s.set('Nst', 4)
param_256s.set('Ske', 52)
param_256s.set('R', 14)
param_256s.set('BETA', 2)
param_256s.set('ELL', 2208)
param_256s.set('Lke', 672)
param_256s.set('Lenc', 768)
param_256s.set('TAU', 22)
param_256s.set('W_GRIND', 6)
param_256s.set('T_OPEN', 225)
param_256s.set('SIG_SIZE', 16626)
param_256s.set('PK_SIZE', 48)
param_256s.set('SK_SIZE', 48)
param_256s.set('OWF_INPUT_SIZE', 16)
param_256s.set('OWF_OUTPUT_SIZE', 32)
param_256s.set('N_MULT', 696)
parameter_sets += param_256s

# parameter set: FAEST-256f
param_256f = configuration_data()
param_256f.set('PARAM', '256F')
param_256f.set('PARAM_L', '256f')
param_256f.set('LAMBDA', 256)
param_256f.set('Nst', 4)
param_256f.set('Ske', 52)
param_256f.set('R', 14)
param_256f.set('BETA', 2)
param_256f.set('ELL', 2208)
param_256f.set('Lke', 672)
param_256f.set('Lenc', 768)
param_256f.set('TAU', 33)
param_256f.set('W_GRIND', 8)
param_256f.set('T_OPEN', 229)
param_256f.set('SIG_SIZE', 20856)
param_256f.set('PK_SIZE', 48)
param_256f.set('SK_SIZE', 48)
param_256f.set('OWF_INPUT_SIZE', 16)
param_256f.set('OWF_OUTPUT_SIZE', 32)
param_256f.set('N_MULT', 704)
parameter_sets += param_256f

# parameter set: FAEST-EM-256s
param_em_256s = configuration_data()
param_em_256s.set('PARAM', 'EM_256S')
param_em_256s.set('PARAM_L', 'em_256s')
param_em_256s.set('LAMBDA', 256)
param_em_256s.set('Nst', 8)
param_em_256s.set('Ske', 0)
param_em_256s.set('R', 14)
param_em_256s.set('BETA', 1)
param_em_256s.set('ELL', 1792)
param_em_256s.set('Lke', 256)
param_em_256s.set('Lenc', 1536)
param_em_256s.set('TAU', 22)
param_em_256s.set('W_GRIND', 6)
param_em_256s.set('T_OPEN', 218)
param_em_256s.set('SIG_SIZE', 14554)
param_em_256s.set('PK_SIZE', 64)
param_em_256s.set('SK_SIZE', 64)
param_em_256s.set('OWF_INPUT_SIZE', 32)
param_em_256s.set('OWF_OUTPUT_SIZE', 32)
param_em_256s.set('N_MULT', 696)
parameter_sets += param_em_256s

# parameter set: FAEST-EM-256f
param_em_256f = configuration_data()
param_em_256f.set('PARAM', 'EM_256F')
param_em_256f.set('PARAM_L', 'em_256f')
param_em_256f.set('LAMBDA', 256)
param_em_256f.set('Nst', 8)
param_em_256f.set('Ske', 0)
param_em_256f.set('R', 14)
param_em_256f.set('BETA', 1)
param_em_256f.set('ELL', 1792)
param_em_256f.set('Lke', 256)
param_em_256f.set('Lenc', 1536)
param_em_256f.set('TAU', 33)
param_em_256f.set('W_GRIND', 8)
param_em_256f.set('T_OPEN', 229)
param_em_256f.set('SIG_SIZE', 18084)
param_em_256f.set('PK_SIZE', 64)
param_em_256f.set('SK_SIZE', 64)
param_em_256f.set('OWF_INPUT_SIZE', 32)
param_em_256f.set('OWF_OUTPUT_SIZE', 32)
param_em_256f.set('N_MULT', 704)
parameter_sets += param_em_256f

# also make data from all parameter sets available "globally"
parameter_data = configuration_data()
foreach parameter_set : parameter_sets
  parameter_set_prefix = 'FAEST_@0@'.format(parameter_set.get('PARAM'))
  foreach key : parameter_set.keys()
    parameter_data.set('@0@_@1@'.format(parameter_set_prefix, key), parameter_set.get(key))
  endforeach
endforeach
parameter_data.set('FAEST_128_LAMBDA', 128)
parameter_data.set('FAEST_192_LAMBDA', 192)
parameter_data.set('FAEST_256_LAMBDA', 256)

# dependencies
openssl = dependency('openssl', required: get_option('openssl'))
valgrind = dependency('valgrind', required: get_option('valgrind'))
valgrind_exec = find_program('valgrind', required: valgrind.found())
keccak = cc.find_library('XKCP', has_headers: ['KeccakHash.h'], required: false)

build_dependencies = []
if openssl.found()
  build_dependencies += [openssl]
  defines += '-DHAVE_OPENSSL'
endif

valgrind_defines = []
if valgrind.found() and valgrind_exec.found()
  valgrind_defines += '-DWITH_VALGRIND'
endif

pymod = import('python')
python = pymod.find_installation('python3', required: true)

if host_machine.system() == 'windows'
  # require new enough Windows for bcrypt to be available with automatic memory management (Windows 7)
  defines += '-D_WIN32_WINNT=0x0601'
  build_dependencies += cc.find_library('bcrypt')
endif

# check if Catch2 is available
catch2_tests = dependency('catch2', version: '>=3.3', required: false)
if not catch2_tests.found()
  catch2_tests = dependency(
    'Catch2',
    version: '>=3.3',
    modules: ['Catch2::Catch2'],
    required: false,
  )
endif
if not catch2_tests.found()
  fs = import('fs')
  catch2_source = join_paths(
    meson.project_source_root(),
    'catch2',
    'extras',
    'catch_amalgamated.cpp',
  )
  if fs.exists(catch2_source)
    libcatch2 = static_library(
      'catch2',
      files(catch2_source),
    )
    catch2_tests = declare_dependency(
      link_with: libcatch2,
      include_directories: include_directories(join_paths('catch2', 'extras')),
      compile_args: ['-DFAEST_BUNDLED_CATCH2'],
    )
  else
    catch2_tests = dependency('', required: false)
  endif
endif

# use bundlded Catch2 as a fallback for benchmarks
if get_option('benchmarks').enabled()
  catch2 = dependency('catch2-with-main', version: '>=3', required: false)
  if not catch2.found()
    catch2 = dependency(
      'Catch2',
      version: '>=3',
      modules: ['Catch2::Catch2WithMain'],
      required: false,
    )
  endif
  if not catch2.found()
    catch2 = catch2_tests
  endif
endif

have_stdatomic = false
if host_machine.system() != 'windows'
  atomic_test = '''
#include <stdatomic.h>
static atomic_uint caps;
static _Atomic(const void*) backend;
int main(void) {
  atomic_store_explicit(&caps, 1u, memory_order_relaxed);
  unsigned int value = atomic_load_explicit(&caps, memory_order_relaxed);
  atomic_store_explicit(&backend, &caps, memory_order_release);
  const void* pointer = atomic_load_explicit(&backend, memory_order_acquire);
  return value != 1u || pointer != &caps;
}
'''
  have_stdatomic = cc.links(atomic_test, name: 'C11 integer and pointer atomics')
  if not have_stdatomic
    atomic_library = cc.find_library('atomic', required: false)
    if atomic_library.found()
      have_stdatomic = cc.links(
        atomic_test,
        dependencies: atomic_library,
        name: 'C11 integer and pointer atomics with libatomic',
      )
      if have_stdatomic
        build_dependencies += atomic_library
      endif
    endif
  endif
endif
conf_data.set('HAVE_STDATOMIC', have_stdatomic)

# generate config.h
config_header = configure_file(output: 'config.h', output_format: 'c', configuration: conf_data)
defines += '-DHAVE_CONFIG_H'

# generate parameters.h
parameters_header = configure_file(output: 'parameters.h', output_format: 'c', configuration: parameter_data)

faest_128_data = configuration_data()
faest_128_data.set('SSS', '128')
faest_aes_128 = configure_file(
  output: 'faest_aes_128.c',
  input: 'faest_aes.c.in',
  configuration: faest_128_data,
)
faest_192_data = configuration_data()
faest_192_data.set('SSS', '192')
faest_aes_192 = configure_file(
  output: 'faest_aes_192.c',
  input: 'faest_aes.c.in',
  configuration: faest_192_data,
)
faest_256_data = configuration_data()
faest_256_data.set('SSS', '256')
faest_aes_256 = configure_file(
  output: 'faest_aes_256.c',
  input: 'faest_aes.c.in',
  configuration: faest_256_data,
)

include_directories = [include_directories('.')]

# generate tables
table_presets = ['128s', '128f', '192s', '192f', '256s', '256f', 'em_192s', 'em_192f']
tables = []

generator = executable(
  'vole_mult_tables',
  files('tables/vole_mult_tables.cpp') + [parameters_header],
  native: true,
  override_options: ['b_lto=false', 'buildtype=release'],
)

foreach preset : table_presets
  tables += custom_target(
    'generate_tables_@0@'.format(preset),
    command: [
      generator,
      '--preset', preset,
      '--emit-c', join_paths('@OUTDIR@', 'tables_@0@.h'.format(preset)),
    ],
    output: [
      'tables_@0@.h'.format(preset),
    ],
    console: false,
  )
endforeach

# Sources whose field types and ZK contexts must agree within a backend.
field_backend_sources = files(
  'fields.c',
  'leaf_hash.c',
  'universal_hashing.c',
  'vole_hash.c',
) + [
  faest_aes_128,
  faest_aes_192,
  faest_aes_256,
]

# source files
faest_sources = files(
  'aes.c',
  'bavc.c',
  'cpu.c',
  'faest_impl.c',
  'fields_bf2.c',
  'fields_bf64.c',
  'fields_bf8.c',
  'fields_constants.c',
  'instances.c',
  'owf.c',
  'random_oracle.c',
  'utils.c',
  'vole.c',
) + [
  config_header,
  parameters_header,
  tables,
]

if get_option('fields') != 'auto'
  faest_sources += field_backend_sources
endif

if conf_data.get('HAVE_ALIGNED_ALLOC') == false
  faest_sources += files('compat_aligned_alloc.c')
endif
if conf_data.get('HAVE_EXPLICIT_BZERO') == false and conf_data.get('HAVE_MEMSET_EXPLICIT') == false
  faest_sources += files('compat_explicit_bzero.c')
endif
if conf_data.get('HAVE_MEMPCPY') == false
  faest_sources += files('compat_mempcpy.c')
endif
if conf_data.get('HAVE_TIMINGSAFE_BCMP') == false
  faest_sources += files('compat_timingsafe_bcmp.c')
endif

# header files to install
headers = files(
  'faest.h',
  'faest_defines.h',
)

# SHA3 implementation
sha3 = get_option('SHA3')
size_of_voidp = cc.sizeof('void*')
if sha3 == 'auto' and openssl.found() and openssl.version().version_compare('>=3.2')
  # use OpenSSL as default implementation
  if size_of_voidp < 8
    sha3 = 'openssl'
  elif host_machine.cpu_family() == 's390x'
    sha3 = 'openssl'
  endif
endif
if sha3 == 'auto' and keccak.found()
  sha3 = 'XKCP'
endif
if sha3 == 'auto'
  if host_machine.cpu_family() == 'aarch64' and cc.get_id() == 'gcc'
    sha3 = 'armv8a-neon'
  elif size_of_voidp < 8
    sha3 = 'plain32'
  else
    sha3 = 'opt64'
  endif
endif

if sha3 == 'openssl'
  if not openssl.found() or openssl.version().version_compare('<3.2')
    error(
      'OpenSSL-based SHA3 implementation requested, but openssl was not found or is too old.',
    )
  endif
  defines += '-DWITH_SHAKE_OPENSSL'
elif sha3 == 'XKCP'
  if not keccak.found()
    error('XKCP-based SHA3 implementation requested, but XKCP was not found.')
  endif
  build_dependencies += keccak
  defines += '-DWITH_SHAKE_XKCP'
else
  include_directories += [include_directories('sha3'), include_directories('sha3/' + sha3)]
  faest_sources += files(
    'sha3/KeccakHash.c',
    'sha3/KeccakSponge.c',
  )

  if sha3 == 'avx2'
    faest_sources += files(
      'sha3/avx2/KeccakP-1600-AVX2.s',
    )
  elif sha3 == 'opt64'
    faest_sources += files(
      'sha3/opt64/KeccakP-1600-opt64.c',
    )
  elif sha3 == 'plain32'
    faest_sources += files(
      'sha3/plain32/KeccakP-1600-inplace32BI.c',
    )
  elif sha3 == 'armv8a-neon'
    faest_sources += files(
      'sha3/armv8a-neon/KeccakP-1600-armv8a-neon.s',
    )
  endif
endif

# additional flags required for backends
field_backend_flags = {
  'u64': [],
  'vector': [],
  'sse2': sse2_flag,
  'avx2': avx2_flag + pclmul_flag,
  'avx512': avx512f_flag + vpclmulqdq_flag,
  'neon': neon_flag,
}

# select fields implementation if a specific implementation was requested
fields_impl = get_option('fields')
if fields_impl == 'avx512'
  if size_of_voidp < 8
    error('The AVX-512 field implementation requires a 64-bit target.')
  endif
  if cc.get_id() == 'msvc'
    error('MSVC and the avx512 backend currently suffer from an unknown bug.')
  endif
  if not supports_avx512f or not supports_vpclmulqdq
    error(
      'avx512 selected as fields implementation, but AVX-512F or VPCLMULQDQ is not supported.',
    )
  endif
  defines += ['-DFAEST_FIELDS=FAEST_FIELDS_USE_AVX512']
  faest_sources += files('fields_avx512.c')
elif fields_impl == 'avx2'
  if not supports_avx2 or not supports_pclmul
    error(
      'avx2 selected as fields implementation, but AVX2 or PCLMUL is not supported.',
    )
  endif
  defines += ['-DFAEST_FIELDS=FAEST_FIELDS_USE_AVX2']
  faest_sources += files('fields_avx2.c')
elif fields_impl == 'sse2'
  if not supports_sse2
    error('sse2 selected as fields implementation, but SSE2 is not supported.')
  endif
  defines += ['-DFAEST_FIELDS=FAEST_FIELDS_USE_SSE2']
  faest_sources += files('fields_sse2.c')
elif fields_impl == 'neon'
  if not supports_neon
    error('neon selected as fields implementation, but NEON is not supported.')
  endif
  defines += ['-DFAEST_FIELDS=FAEST_FIELDS_USE_NEON']
  faest_sources += files('fields_neon.c')
elif fields_impl == 'vector'
  defines += ['-DFAEST_FIELDS=FAEST_FIELDS_USE_VECTOR']
  faest_sources += files('fields_vector.c')
elif fields_impl == 'u64'
  defines += ['-DFAEST_FIELDS=FAEST_FIELDS_USE_U64']
  faest_sources += files('fields_u64.c')
endif

# if automatic selection of the fields was requested, build supported backends
field_backend_test_objects = []
field_backend_objects = []
field_backend_defines = []
field_backend_test_defines = []
if fields_impl == 'auto'
  defines += ['-DFAEST_RUNTIME_FIELDS']
  faest_sources += files('field_dispatch.c')

  field_baseline = 'u64'
  if host_machine.cpu_family() == 'x86_64' and supports_sse2
    # SSE2 is part of the x86-64 baseline
    field_baseline = 'sse2'
  elif host_machine.cpu_family() == 'aarch64' and host_machine.endian() == 'little' and supports_neon
    # NEON is part of the Aarch64 baseline
    field_baseline = 'neon'
  elif supports_vector
    field_baseline = 'vector'
  endif

  field_platform_backends = []
  if host_machine.cpu_family() in ['x86', 'x86_64']
    if supports_sse2
      field_platform_backends += ['sse2']
    endif
    if supports_avx2 and supports_pclmul
      field_platform_backends += ['avx2']
    endif
    if size_of_voidp >= 8 and supports_avx512f and supports_vpclmulqdq and cc.get_id() != 'msvc'
      field_platform_backends += ['avx512']
    endif
  elif host_machine.cpu_family() in ['arm', 'aarch64'] and supports_neon
    if host_machine.endian() == 'little'
      field_platform_backends += ['neon']
    endif
  endif

  field_backends = [field_baseline]
  field_test_backends = ['u64']
  if supports_vector
    field_test_backends += ['vector']
  endif
  field_test_backends += field_platform_backends
  foreach backend : field_platform_backends
    if backend != field_baseline
      field_backends += [backend]
    endif
  endforeach

  summary(
    {
      'Enabled backends': field_backends,
      'Test backends': field_test_backends,
    },
    section: 'Field implementation',
  )

  foreach backend : field_backends
    field_backend_defines += '-DFAEST_HAVE_BACKEND_@0@'.format(backend.to_upper())
  endforeach
  foreach backend : field_test_backends
    field_backend_test_defines += '-DFAEST_HAVE_BACKEND_@0@'.format(backend.to_upper())
  endforeach

  foreach mode : ['test', 'notest']
    mode_backends = mode == 'test' ? field_test_backends : field_backends
    mode_defines = mode == 'test' ? field_backend_test_defines + ['-DFAEST_TESTS'] : field_backend_defines
    foreach backend : mode_backends
      backend_defines = defines + mode_defines + [
        '-DFAEST_FIELDS=FAEST_FIELDS_USE_@0@'.format(backend.to_upper()),
        '-DFAEST_FIELD_BACKEND=@0@'.format(backend),
        '-DFAEST_EXPORT=',
      ]
      backend_library = static_library(
        'faest_fields_@0@_@1@'.format(backend, mode),
        field_backend_sources
        + files('fields_@0@.c'.format(backend), 'field_backend.c'),
        dependencies: build_dependencies + [valgrind],
        include_directories: include_directories,
        c_args: backend_defines
        + c_flags
        + field_backend_flags[backend]
        + valgrind_defines,
        gnu_symbol_visibility: 'hidden',
        pic: true,
      )
      if mode == 'test'
        field_backend_test_objects += backend_library.extract_all_objects(recursive: false)
      else
        field_backend_objects += backend_library.extract_all_objects(recursive: false)
      endif
    endforeach
  endforeach
else
  # if a specific implementation was selected, set the corresponding flags
  c_flags += field_backend_flags[fields_impl]
  cpp_flags += field_backend_flags[fields_impl]
endif

# generate files for parameter sets
foreach parameter_set : parameter_sets
  headers += configure_file(
    input: 'faest_param.h.in',
    output: 'faest_@0@.h'.format(parameter_set.get('PARAM_L')),
    configuration: parameter_set,
  )
  faest_sources += configure_file(
    input: 'faest_param.c.in',
    output: 'faest_@0@.c'.format(parameter_set.get('PARAM_L')),
    configuration: parameter_set,
  )
endforeach

# static faest library
libfaest_no_random_static = static_library(
  'faest_no_random',
  faest_sources,
  objects: field_backend_test_objects,
  dependencies: build_dependencies + [valgrind],
  include_directories: include_directories,
  c_args: defines
  + field_backend_test_defines
  + c_flags
  + ['-DFAEST_STATIC', '-DFAEST_EXPORT=', '-DFAEST_TESTS']
  + valgrind_defines,
)
libfaest_no_random_static_dependency = declare_dependency(
  link_with: libfaest_no_random_static,
  dependencies: build_dependencies,
  include_directories: include_directories,
  compile_args: ['-DFAEST_EXPORT='] + field_backend_test_defines,
)

libfaest_static = static_library(
  'faest',
  files('randomness.c'),
  dependencies: build_dependencies + [libfaest_no_random_static_dependency, valgrind],
  include_directories: include_directories,
  c_args: defines
  + c_flags
  + ['-DFAEST_STATIC', '-DFAEST_EXPORT=', '-DFAEST_TESTS']
  + valgrind_defines,
)
libfaest_static_dependency = declare_dependency(
  link_with: libfaest_static,
  dependencies: build_dependencies,
  include_directories: include_directories,
  compile_args: ['-DFAEST_EXPORT='],
)

# shared library
visibility_define = []
if host_machine.system() == 'windows'
  visibility_define += '-DFAEST_EXPORT=__declspec(dllexport)'
elif cc.has_function_attribute('visibility:default')
  visibility_define += '-DFAEST_EXPORT=__attribute__((visibility("default")))'
endif
libfaest = shared_library(
  'faest',
  faest_sources + files('randomness.c'),
  objects: field_backend_objects,
  dependencies: build_dependencies,
  include_directories: include_directories,
  c_args: defines + field_backend_defines + c_flags + visibility_define,
  link_args: linker_flags,
  install: true,
  version: '2.0.0',
  gnu_symbol_visibility: 'hidden',
)
libfaest_dependency = declare_dependency(link_with: libfaest, include_directories: include_directories)

# install headers
install_headers(headers)

# install pkg config file
pkg = import('pkgconfig')
pkg.generate(name: 'faest', description: 'FAEST signature scheme', libraries: [libfaest])

# SUPERCOP / NIST files
all_names = []
foreach parameter_set : parameter_sets
  all_names += 'faest_@0@'.format(parameter_set.get('PARAM_L'))
  subdir('faest_@0@'.format(parameter_set.get('PARAM_L')))
endforeach
run_target(
  'prepare_nist',
  command: [
    python,
    [
      join_paths(meson.project_source_root(), 'tools', 'prepare_nist.py'),
      meson.project_source_root(),
      meson.project_build_root(),
      join_paths(meson.project_build_root(), 'submission'),
    ]
    + all_names,
  ],
  depends: tables,
)

subdir('doc')
subdir('tests')
subdir('tools')
