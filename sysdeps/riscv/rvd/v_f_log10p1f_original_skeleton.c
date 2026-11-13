/* Single-precision SLEEF-component composite for log10p1f.

   SLEEF has xlog10f and xlog1pf, but no native whole-routine log10p1f.  The
   comparison contract used here is deliberately the simple source-shaped
   composition: round dp1 = x + 1 in binary32, then run the target-owned
   xlog10f translation on dp1.  This makes the rounded-1+x and -0 behavior
   visible in comparison results instead of silently claiming a direct port.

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

#include <vecmath_config.h>
#include <v_math.h>

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  /* Composite boundary: this is a binary32 add, as it would be at the
     caller boundary before invoking the source xlog10f component.  */
  VFLOAT dp1 = VFADD_VF (x, 1.0f, vlen);
  VFLOAT result = RVV_LIBMVEC_IMPL_NAME (log10f_original_kernel, LMUL) (dp1, vlen);

  return result;
}

#undef LMUL
#undef SIMDLEN
