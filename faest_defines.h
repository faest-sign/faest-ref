/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef FAEST_DEFINES_H
#define FAEST_DEFINES_H

/* Error codes returned by fallible FAEST functions. */

/** Error: invalid signature */
#define FAEST_ERROR_INVALID_SIGNATURE (-1)
/** Error: invalid parameters */
#define FAEST_ERROR_INVALID_PARAMS (-2)
/** Error: memory allocation failure */
#define FAEST_ERROR_MEMORY (-3)
/** Error: unknown error */
#define FAEST_ERROR_UNKNOWN (-4)
/** Error: AES backend failure */
#define FAEST_ERROR_AES_BACKEND (-5)
/** Error: rand_bytes backend failure */
#define FAEST_ERROR_RAND_BACKEND (-6)
/** Error: BAVC opening failure  */
#define FAEST_ERROR_BAVC_OPEN (-7)

#if !defined(FAEST_EXPORT)
#if !defined(FAEST_STATIC) && (defined(_WIN16) || defined(_WIN32) || defined(_WIN64))
#define FAEST_EXPORT __declspec(dllimport)
#else
#define FAEST_EXPORT
#endif
#endif

#if defined(_WIN16) || defined(_WIN32)
#define FAEST_CALLING_CONVENTION __stdcall
#else
#define FAEST_CALLING_CONVENTION
#endif

#if defined(__cplusplus)
#define FAEST_BEGIN_C_DECL extern "C" {
#define FAEST_END_C_DECL }
#else
#define FAEST_BEGIN_C_DECL
#define FAEST_END_C_DECL
#endif

#endif
