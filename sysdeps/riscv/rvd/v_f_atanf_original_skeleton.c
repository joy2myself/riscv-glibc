/* Single-precision source-original SLEEF atan-family skeleton.

   The finite path follows SLEEF xatanf_u1.  The *_original wrappers are
   comparison-only symbols and deliberately do not inherit clean's early EH
   quarantine, fallback, or endpoint repair layer.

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
  VFLOAT x_orig = x;
  VFLOAT r_hi, r_lo;
  /* xatanf passes (|d|, 0) as y and (1, 0) as x. */
  RVV_LIBMVEC_IMPL_NAME (atan2f_original_finite_pair, LMUL)
    (__riscv_vfabs (x_orig, vlen), VFMV_VF (0.0f, vlen),
     VFMV_VF (1.0f, vlen), VFMV_VF (0.0f, vlen),
     &r_hi, &r_lo, vlen);

#if defined(COMPILE_FOR_ATANPI_ORIGINAL)
  /* atanpif is a target-side normalized-pi composition.  Preserve the
     source double-float angle until after the split 1/pi multiply; collapsing
     first loses two ULPs for a small ordinary finite subset. */
  VFLOAT scaled_hi, scaled_lo;
  RVV_DFMUL_VF2_VF2
     (r_hi, r_lo,
     VFMV_VF (RVV_ONE_OVER_PI_F, vlen),
     VFMV_VF (RVV_ONE_OVER_PI_LO_F, vlen),
     scaled_hi, scaled_lo, vlen);
  VFLOAT r = VFADD_VV (scaled_hi, scaled_lo, vlen);
#else
  VFLOAT r = VFADD_VV (r_hi, r_lo, vlen);
#endif
  VUINT abs_bits = __riscv_vand (F_AS_U (x_orig), 0x7fffffff, vlen);
  VBOOL x_inf = __riscv_vmseq (abs_bits, 0x7f800000, vlen);
#if defined(COMPILE_FOR_ATANPI_ORIGINAL)
  r = __riscv_vmerge (r, VFMV_VF (RVV_ATANF_NORM_PI2_F, vlen), x_inf, vlen);
#else
  r = __riscv_vmerge (r, VFMV_VF (RVV_PIBY2_F, vlen),
                      x_inf, vlen);
#endif
  r = __riscv_vfsgnjx (r, x_orig, vlen);

  return r;
}

#undef LMUL
#undef SIMDLEN
