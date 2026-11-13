/* Vector ABI test for RISC-V libmvec acosh.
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
#define LIBMVEC_FUNC acosh
/* Finite ABI fixtures generated independently with 256-bit MPFR.
   This is an entry/lane smoke check, not the full accuracy suite.  */
static const LIBMVEC_TYPE libmvec_test_input[] =
  {
    0x1.4000000000000p+0, 0x1.8000000000000p+0,
    0x1.c000000000000p+0, 0x1.0000000000000p+1,
    0x1.2000000000000p+1, 0x1.4000000000000p+1,
    0x1.6000000000000p+1, 0x1.8000000000000p+1,
  };

static const LIBMVEC_TYPE libmvec_test_expected[] =
  {
    0x1.62e42fefa39efp-1, 0x1.ecc2caec5160ap-1,
    0x1.28a7cbb850063p+0, 0x1.5124271980435p+0,
    0x1.7358d9f14771fp+0, 0x1.9119c13a31bb0p+0,
    0x1.ab7fd04757addp+0, 0x1.c34366179d427p+0,
  };

#define LIBMVEC_ABI_TOLERANCE 0x1.6849b86a12b9bp-46
#include "test-vector-abi-arg1.h"
