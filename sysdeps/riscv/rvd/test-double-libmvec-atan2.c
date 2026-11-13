/* Vector ABI test for RISC-V libmvec atan2.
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
#define LIBMVEC_FUNC atan2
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
    0x1.fd5ba9aac2f6ep-4, 0x1.52397843c9addp-3,
    0x1.7b97b4bce5b02p-3, 0x1.94441f8f7260bp-3,
    0x1.a4a6567a8dcf3p-3, 0x1.b051b394c33aap-3,
    0x1.b90d7529260a2p-3, 0x1.bfd581196f5c1p-3,
  };

#define LIBMVEC_ABI_TOLERANCE 0x1.6849b86a12b9bp-46
#include "test-vector-abi-arg2.h"
