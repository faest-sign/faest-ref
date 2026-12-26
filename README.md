# FAEST - Reference Implementation

This implementation of FAEST is the reference implementation of FAEST
specification version 3.0.

## Dependencies

For building:
* `meson` version 1.1 or newer
* `ninja` (depending on the build system generator selected via `meson`)

For tests (all optional):
* `Catch2` version 3.3. or newer for additional tests
* `NTL` for additional tests

On Debian-based Linux distributions:
```sh
apt install meson ninja-build # for build dependencies
apt install pkgconf catch2 libntl-dev # for test dependencies
```

Both `meson` and `ninja` are also available via PyPI:
```sh
pip install meson ninja
```

## Building

```sh
mkdir build
cd build
meson setup ..
ninja
ninja test
```

## Notes on Benchmarking

This implementation represents the reference implementation of FAEST. While it
aims to be as efficient as possible, its main goal is to provide an
implementation that is mapped from the specification. A optimized implementation
is available [here](https://github.com/faest-sign/faest-arch-opt). For
benchmarking and comparisons we recommend the optimized implementation.

For the reference implementation, all benchmarks can be executed via `bench.sh`.

## Implementations of AES and SHA3

For AES, the following implementations will be used (in order of preference and
availability):

* VAES on x86 and x86-64 for PRG and multi-block OWF operations
* AES-NI (on x86 and x86-64) and ARM cryptographic extension (on AArch64)
* OpenSSL
* bcrypt (on Windows)
* unoptimized fallback implementation

For SHA3/SHAKE, the following implementation are available:

* `opt64` (optimized 64 bit implementation from the XKCP code package)
* `plain32` (32 bit implementation from the XKCP code package)
* `avx2` (AVX2 implementation from the XKCP code package)
* `armv8a-neon` (NEON implementation from the XKCP code package)
* `openssl` (for version >= 3.2)
* `XKCP` (build of the library of the XKCP project)

The default on 64 bit architectures is `opt64` and on 32 bit architectures it is
`openssl` if available (and `plain32` otherwise). On aarch64 (if building under
gcc), the default implementation is `armv8a-neon`. On s390x, the default
implementation is `openssl` if available.

The SHA3 implementation does not peform runtime dispatching based on the
available CPU features. If, however, the target is known to support AVX2, `avx2`
is the recommended implementation on x86-64.

## Implementation of finite fields

Multiple implementations of finite field arithmetic are included in the
reference implementations:

* `avx512`: Uses AVX-512F/AVX-512VL and VPCLMULQDQ instructions
* `avx2`: Uses AVX2 and PCLMUL instructions (all hardware supporting AVX2 also
  supports PCLMUL, but in virtual environments this may not be the case)
* `sse2`: Uses SSE2 instructions
* `neon`: Uses ARM NEON instructions
* `vector`: Uses GCC vector extensions
* `u64`: Uses `uint64_t`
* `u32`: Uses `uint32_t`

With Meson's default `-Dfields=auto`, the library builds a baseline backend and
supported backends for the target architecture. At runtime it selects `avx512`,
`avx2`, `sse2`, or `neon` according to CPU capabilities, with `vector` as a
fallback when available. The scalar fallback is `u32` on 32-bit targets and
`u64` on 64-bit targets. Tests include both scalar backends on either target.

Use `-Dfields=u32`, `u64`, `vector`, `sse2`, `avx2`, `avx512`, or `neon` to build a
single implementation without runtime dispatch.

The `u32` and `u64` backends assume that native-width integer multiplication is
constant-time. Define `FAEST_FIELDS_NO_CT_INTEGER_MUL` when compiling for targets
where this assumption does not hold.
