/* Vector ABI test for RISC-V libmvec tgamma.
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
#define LIBMVEC_FUNC tgamma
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
    0x1.d013fc47eeeeap-1, 0x1.c5bf891b4ef6bp-1,
    0x1.d68f5d0f97142p-1, 0x1.0000000000000p+0,
    0x1.220c7dacf5552p+0, 0x1.544fa6d47b390p+0,
    0x1.9bbd716da431ap+0, 0x1.0000000000000p+1,
  };

#define LIBMVEC_ABI_TOLERANCE 0x1.6849b86a12b9bp-46
#include "test-vector-abi-arg1.h"
