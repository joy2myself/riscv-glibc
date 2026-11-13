/* Test for vector ABI with 2 arguments.
   Copyright (C) 2026 Free Software Foundation, Inc.
   This file is part of the GNU C Library.

   The GNU C Library is free software; you can redistribute it and/or
   modify it under the terms of the GNU Lesser General Public
   License as published by the Free Software Foundation; either
   version 2.1 of the License, or (at your option) any later version.

   The GNU C Library is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
   Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public
   License along with the GNU C Library; if not, see
   <https://www.gnu.org/licenses/>.  */

#include <test-vector-abi-common.h>

_Static_assert (sizeof (libmvec_test_input) == sizeof (libmvec_test_input2),
                "input fixture sizes differ");

#define LIBMVEC_DECLARE_VARIANT(lmul, simdlen, fun) \
  _Static_assert (simdlen <= LIBMVEC_MAX_LANES, "lane buffer too small"); \
  extern LIBMVEC_VTYPE (lmul) V_NAME_D2 (lmul, simdlen, fun) \
    (LIBMVEC_VTYPE (lmul), LIBMVEC_VTYPE (lmul))

#define X(lmul, simdlen) \
  LIBMVEC_DECLARE_VARIANT (lmul, simdlen, LIBMVEC_FUNC);
LIBMVEC_VARIANTS (X)
#undef X
#ifdef LIBMVEC_ORIGINAL
# define X(lmul, simdlen) \
  LIBMVEC_DECLARE_VARIANT (lmul, simdlen, LIBMVEC_ORIGINAL);
LIBMVEC_VARIANTS (X)
# undef X
#endif

#define LIBMVEC_CALL_VARIANT(lmul, simdlen, fun) \
  do \
    { \
      const char *symbol = LIBMVEC_STRINGIFY (V_NAME_D2 (lmul, simdlen, fun)); \
      size_t vl = LIBMVEC_VSETVL (lmul) (simdlen); \
      if (vl != simdlen) \
        { \
          printf ("SKIP %s: requested VL %u, available %zu\n", \
                  symbol, (unsigned int) simdlen, vl); \
          break; \
        } \
      libmvec_abi_calls++; \
      for (size_t first = 0; first < LIBMVEC_NSAMPLES; first += simdlen) \
        { \
          LIBMVEC_TYPE input[LIBMVEC_MAX_LANES]; \
          LIBMVEC_TYPE input2[LIBMVEC_MAX_LANES]; \
          LIBMVEC_TYPE output[LIBMVEC_MAX_LANES + 2]; \
          for (size_t i = 0; i < simdlen; i++) \
            { \
              size_t sample = (first + i) % LIBMVEC_NSAMPLES; \
              input[i] = libmvec_test_input[sample]; \
              input2[i] = libmvec_test_input2[sample]; \
            } \
          for (size_t i = 0; i < LIBMVEC_MAX_LANES + 2; i++) \
            output[i] = 12345; \
          vl = LIBMVEC_VSETVL (lmul) (simdlen); \
          LIBMVEC_VTYPE (lmul) vx = LIBMVEC_VLE (lmul) (input, vl); \
          LIBMVEC_VTYPE (lmul) vy = LIBMVEC_VLE (lmul) (input2, vl); \
          LIBMVEC_VTYPE (lmul) vr = V_NAME_D2 (lmul, simdlen, fun) (vx, vy); \
          LIBMVEC_VSE (lmul) (output + 1, vr, vl); \
          libmvec_check_output (output, libmvec_test_expected, first, \
                                simdlen, symbol); \
        } \
    } \
  while (0)

int
test_vector_abi (void)
{
#define X(lmul, simdlen) LIBMVEC_CALL_VARIANT (lmul, simdlen, LIBMVEC_FUNC);
  LIBMVEC_VARIANTS (X)
#undef X
#ifdef LIBMVEC_ORIGINAL
# define X(lmul, simdlen) \
  LIBMVEC_CALL_VARIANT (lmul, simdlen, LIBMVEC_ORIGINAL);
  LIBMVEC_VARIANTS (X)
# undef X
#endif
  return libmvec_abi_result ();
}

#include <test-vector-abi.h>
