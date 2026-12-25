CC?=gcc
CFLAGS+=-g -O3 -std=gnu11 {CFLAGS}
CPPFLAGS+=-I. -Isha3 -DNDEBUG -DHAVE_OPENSSL -DFAEST_EXPORT= {CPPFLAGS}

SOURCES=$(filter-out randomness.c,$(wildcard *.c)) $(wildcard sha3/*.c)
EXECUTABLE_APITEST=tests/api_test
EXECUTABLE_NISTKAT=NIST-KATs/PQCgenKAT_sign
LIBFAEST=libfaest.a
LIBFAEST_RUNTIME_DISPATCH=libfaest-runtime-dispatch.a
NISTKAT_SOURCES=$(wildcard NIST-KATs/*.c)

.PHONY: all clean
all: $(LIBFAEST) $(LIBFAEST_RUNTIME_DISPATCH) $(EXECUTABLE_APITEST) $(EXECUTABLE_NISTKAT)

$(LIBFAEST): $(addsuffix .o, $(SOURCES))
	$(RM) $@.tmp
	$(AR) rcs $@.tmp $^
	mv -f $@.tmp $@

%.c.o: %.c
	$(CC) -c $(CPPFLAGS) $(CFLAGS) -march=native $< -o $@

RUNTIME_DIR=.runtime-dispatch

# Only probe the compiler when the runtime-dispatch archive is requested.
ifneq ($(filter all $(LIBFAEST_RUNTIME_DISPATCH),$(or $(MAKECMDGOALS),all)),)
RUNTIME_CFLAGS=$(filter-out -march=native -mcpu=native,$(CFLAGS))
RUNTIME_CPPFLAGS=$(CPPFLAGS) -DFAEST_RUNTIME_FIELDS
BACKEND_SOURCES=field_backend.c fields.c leaf_hash.c universal_hashing.c vole_hash.c \
	faest_aes_128.c faest_aes_192.c faest_aes_256.c
FIELD_IMPLEMENTATIONS=$(wildcard fields_u32.c fields_u64.c fields_vector.c fields_sse2.c fields_avx2.c fields_avx512.c fields_neon.c)
RUNTIME_SOURCES=$(filter-out $(BACKEND_SOURCES) $(FIELD_IMPLEMENTATIONS),$(SOURCES))
RUNTIME_OBJECTS=$(addprefix $(RUNTIME_DIR)/,$(RUNTIME_SOURCES:.c=.o))

# Compile the implementation to check instruction support, then check whether the
# baseline dispatcher can query the corresponding CPU features.
backend_defines = -DFAEST_FIELDS=FAEST_FIELDS_USE_$(2) -DFAEST_FIELD_BACKEND=$(1)
probe_backend = $(shell \
	$(CC) $(RUNTIME_CPPFLAGS) $(RUNTIME_CFLAGS) $(3) $(call backend_defines,$(1),$(2)) \
		-O0 -Werror=implicit-function-declaration -c fields_$(1).c -o /dev/null >/dev/null 2>&1 && \
	$(CC) $(RUNTIME_CPPFLAGS) $(RUNTIME_CFLAGS) -DFAEST_HAVE_BACKEND_U64 -DFAEST_HAVE_BACKEND_$(2) \
		-fsyntax-only field_dispatch.c >/dev/null 2>&1 && printf yes)

SSE2_FLAGS=-msse2
AVX2_FLAGS=-mavx2 -mpclmul $(SSE2_FLAGS)
AVX512_FLAGS=-mavx512vl -mavx512f -mvpclmulqdq $(AVX2_FLAGS)

BACKENDS=U32 U64
ifeq ($(call probe_backend,vector,VECTOR),yes)
BACKENDS+=VECTOR
endif
ifeq ($(call probe_backend,sse2,SSE2,$(SSE2_FLAGS)),yes)
BACKENDS+=SSE2
endif
ifeq ($(call probe_backend,avx2,AVX2,$(AVX2_FLAGS)),yes)
BACKENDS+=AVX2
endif
ifeq ($(call probe_backend,avx512,AVX512,$(AVX512_FLAGS)),yes)
BACKENDS+=AVX512
endif

# AArch64 normally enables NEON by default. Some 32-bit ARM targets need -mfpu=neon.
LITTLE_ENDIAN := $(shell printf '%s\n' '#include "endian_compat.h"' '#ifdef FAEST_IS_LITTLE_ENDIAN' \
	'yes' '#endif' | $(CC) $(RUNTIME_CPPFLAGS) $(RUNTIME_CFLAGS) -E -P -x c - 2>/dev/null | sed -n '/^yes$$/p')
ifeq ($(LITTLE_ENDIAN),yes)
ifeq ($(call probe_backend,neon,NEON),yes)
BACKENDS+=NEON
else ifeq ($(call probe_backend,neon,NEON,-mfpu=neon),yes)
NEON_FLAGS=-mfpu=neon
BACKENDS+=NEON
endif
endif

DISPATCH_DEFINES=$(addprefix -DFAEST_HAVE_BACKEND_,$(BACKENDS))

# Give each backend distinct archive member names.
define build_backend
$(1)_OBJECTS := $(addprefix $(RUNTIME_DIR)/$(1)_,$(BACKEND_SOURCES:.c=.o) fields_$(1).o)
RUNTIME_OBJECTS += $$($(1)_OBJECTS)

$$($(1)_OBJECTS): $(RUNTIME_DIR)/$(1)_%.o: %.c
	mkdir -p $$(@D)
	$$(CC) $$(RUNTIME_CPPFLAGS) $$(RUNTIME_CFLAGS) $(call backend_defines,$(1),$(2)) $$($(2)_FLAGS) -c $$< -o $$@
endef

add_backend = $(if $(filter $(2),$(BACKENDS)),$(eval $(call build_backend,$(1),$(2))))
$(call add_backend,u32,U32)
$(call add_backend,u64,U64)
$(call add_backend,vector,VECTOR)
$(call add_backend,sse2,SSE2)
$(call add_backend,avx2,AVX2)
$(call add_backend,avx512,AVX512)
$(call add_backend,neon,NEON)

$(LIBFAEST_RUNTIME_DISPATCH): $(RUNTIME_OBJECTS)
	$(RM) $@.tmp
	$(AR) rcs $@.tmp $^
	mv -f $@.tmp $@

$(RUNTIME_DIR)/%.o: %.c
	mkdir -p $(@D)
	$(CC) $(RUNTIME_CPPFLAGS) $(DISPATCH_DEFINES) $(RUNTIME_CFLAGS) -c $< -o $@

endif

$(EXECUTABLE_NISTKAT): CPPFLAGS+=-DHAVE_RANDOMBYTES
$(EXECUTABLE_NISTKAT): CFLAGS+=-Wno-sign-compare -Wno-unused-but-set-variable -Wno-unused-parameter -Wno-unused-result

$(EXECUTABLE_APITEST): $(EXECUTABLE_APITEST).c.o $(LIBFAEST) randomness.c.o
	$(CC) $(CPPFLAGS) $(LDFLAGS) $^ -lcrypto -o $@

$(EXECUTABLE_NISTKAT): $(addsuffix .o, $(NISTKAT_SOURCES)) $(LIBFAEST) randomness.c
	$(CC) $(CPPFLAGS) $(LDFLAGS) $^ -lcrypto -o $@

clean:
	rm -f $(wildcard *.o) $(wildcard sha3/*.o) $(wildcard NIST-KATs/*.o) $(wildcard tests/*.o) \
		$(LIBFAEST) $(LIBFAEST).tmp \
		$(LIBFAEST_RUNTIME_DISPATCH) $(LIBFAEST_RUNTIME_DISPATCH).tmp \
		$(EXECUTABLE_APITEST) $(EXECUTABLE_NISTKAT)
	rm -rf $(RUNTIME_DIR)
