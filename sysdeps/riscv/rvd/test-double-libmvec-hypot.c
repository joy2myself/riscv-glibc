/* Vector ABI test for RISC-V libmvec hypot.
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

#define LIBMVEC_TYPE double
#define LIBMVEC_FUNC hypot
/* Finite ABI fixtures generated independently with 256-bit MPFR.
   This is an entry/lane smoke check, not the full accuracy suite.  */
static const LIBMVEC_TYPE libmvec_test_input[] =
  {
    0x1.0000000000000p-5, 0x1.0000000000000p-4,
    0x1.8000000000000p-4, 0x1.0000000000000p-3,
    0x1.4000000000000p-3, 0x1.8000000000000p-3,
    0x1.c000000000000p-3, 0x1.0000000000000p-2,
  };

static const LIBMVEC_TYPE libmvec_test_input2[] =
  {
    0x1.0000000000000p-2, 0x1.8000000000000p-2,
    0x1.0000000000000p-1, 0x1.4000000000000p-1,
    0x1.8000000000000p-1, 0x1.c000000000000p-1,
    0x1.0000000000000p+0, 0x1.2000000000000p+0,
  };

static const LIBMVEC_TYPE libmvec_test_expected[] =
  {
    0x1.01fe03f61bad0p-2, 0x1.854bfb363dc39p-2,
    0x1.04760c95db310p-1, 0x1.465655f122ff6p-1,
    0x1.883eac9f53140p-1, 0x1.ca2b9714180f7p-1,
    0x1.060dad910e74dp+0, 0x1.2706821902e9ap+0,
  };

#define LIBMVEC_ABI_TOLERANCE 0x1.6849b86a12b9bp-46
#define LIBMVEC_ORIGINAL hypot_original
#include "test-vector-abi-arg2.h"
