/* Vector ABI test for RISC-V libmvec fastpowf.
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

#define LIBMVEC_TYPE float
#define LIBMVEC_FUNC fastpowf
/* Finite ABI fixtures generated independently with 256-bit MPFR.
   This is an entry/lane smoke check, not the full accuracy suite.  */
static const LIBMVEC_TYPE libmvec_test_input[] =
  {
    0x1.4000000000000p+0f, 0x1.6000000000000p+0f,
    0x1.8000000000000p+0f, 0x1.a000000000000p+0f,
    0x1.c000000000000p+0f, 0x1.e000000000000p+0f,
    0x1.0000000000000p+1f, 0x1.1000000000000p+1f,
  };

static const LIBMVEC_TYPE libmvec_test_input2[] =
  {
    0x1.0000000000000p-2f, 0x1.8000000000000p-2f,
    0x1.0000000000000p-1f, 0x1.4000000000000p-1f,
    0x1.8000000000000p-1f, 0x1.c000000000000p-1f,
    0x1.0000000000000p+0f, 0x1.2000000000000p+0f,
  };

static const LIBMVEC_TYPE libmvec_test_expected[] =
  {
    0x1.0eafe20000000p+0f, 0x1.2078cc0000000p+0f,
    0x1.3988e20000000p+0f, 0x1.5ac1660000000p+0f,
    0x1.8582880000000p+0f, 0x1.bbba2c0000000p+0f,
    0x1.0000000000000p+1f, 0x1.2adfdc0000000p+1f,
  };

#define LIBMVEC_ABI_TOLERANCE 0x1.4f8b588e368f1p-17
#define LIBMVEC_ORIGINAL fastpowf_original
#include "test-vector-abi-arg2.h"
