/* Single-precision SLEEF-component composite for asinpif.

   SLEEF supplies xasinf_u1, but not a native asinpif routine.  This
   comparator runs the target-owned xasinf_u1 translation and applies a
   target-side split 1/pi multiplication.  It deliberately does not import
   the clean implementation's EH quarantine or endpoint repair.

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
  VFLOAT d = x;
  VFLOAT abs_d = __riscv_vfabs (d, vlen);
  VBOOL small = __riscv_vmflt (abs_d, 0.5f, vlen);

  VFLOAT d2 = VFMUL_VV (d, d, vlen);
  VFLOAT z = VFMUL_VF
    (VFSUB_VV (VFMV_VF (1.0f, vlen), abs_d, vlen), 0.5f, vlen);
  VFLOAT x2 = VMERGE_VVM_F (z, d2, small, vlen);

  VFLOAT sqrt_hi, sqrt_lo;
  /* Evaluate the source square-root refinement before selection.  */
  {
    VFLOAT t = __riscv_vfsqrt (x2, vlen);

    VFLOAT tsq_hi, tsq_lo;
    RVV_DFMUL_VF_VF (t, t, tsq_hi, tsq_lo, vlen);

    VFLOAT sum_hi, sum_lo;
    RVV_DFADD2_VF_VF2
      (x2, tsq_hi, tsq_lo, sum_hi, sum_lo, vlen);

    VFLOAT rec_hi, rec_lo;
    RVV_DFREC_VF2_VF (t, rec_hi, rec_lo, vlen);

    VFLOAT q_hi, q_lo;
    RVV_DFMUL_VF2_VF2
      (sum_hi, sum_lo, rec_hi, rec_lo, q_hi, q_lo, vlen);

    sqrt_hi = VFMUL_VF (q_hi, 0.5f, vlen);
    sqrt_lo = VFMUL_VF (q_lo, 0.5f, vlen);
  }

  VFLOAT x_hi = VMERGE_VVM_F (sqrt_hi, abs_d, small, vlen);
  VFLOAT x_lo = VMERGE_VVM_F
    (sqrt_lo, VFMV_VF (0.0f, vlen), small, vlen);

  VBOOL abs_one = __riscv_vmfeq (abs_d, 1.0f, vlen);
  x_hi = VFMERGE_VFM (x_hi, fp_posZero, abs_one, vlen);
  x_lo = VFMERGE_VFM (x_lo, fp_posZero, abs_one, vlen);

  VFLOAT u = VFMV_VF (RVV_ASIN_U1_C4_D, vlen);
  u = VFMADD_VV (u, x2,
                 VFMV_VF (RVV_ASIN_U1_C3_D, vlen), vlen);
  u = VFMADD_VV (u, x2,
                 VFMV_VF (RVV_ASIN_U1_C2_D, vlen), vlen);
  u = VFMADD_VV (u, x2,
                 VFMV_VF (RVV_ASIN_U1_C1_D, vlen), vlen);
  u = VFMADD_VV (u, x2,
                 VFMV_VF (RVV_ASIN_U1_C0_D, vlen), vlen);
  u = VFMUL_VV (u, VFMUL_VV (x2, x_hi, vlen), vlen);

  VFLOAT pi4_hi = VFMV_VF (RVV_PIBY4_F, vlen);
  VFLOAT pi4_lo = VFMV_VF (RVV_PIBY4_LO_F, vlen);
  VFLOAT y1_hi, y1_lo;
  RVV_DFSUB_VF2_VF2 (pi4_hi, pi4_lo, x_hi, x_lo,
                     y1_hi, y1_lo, vlen);

  VFLOAT y_hi, y_lo;
  /* Apply the source compensated scalar subtraction.  */
  {
    VFLOAT s = VFSUB_VV (y1_hi, u, vlen);
    VFLOAT t = VFSUB_VV (y1_hi, s, vlen);
    t = VFSUB_VV (t, u, vlen);
    y_hi = s;
    y_lo = VFADD_VV (t, y1_lo, vlen);
  }

  VFLOAT small_result = VFADD_VV (u, x_hi, vlen);
  VFLOAT large_result = VFMUL_VF
    (VFADD_VV (y_hi, y_lo, vlen), 2.0f, vlen);
  VFLOAT asin_value = VMERGE_VVM_F (large_result, small_result, small, vlen);
  asin_value = __riscv_vfsgnjx (asin_value, d, vlen);

  VFLOAT product_hi, product_lo;
  RVV_DFMUL_VF_VF
    (asin_value, VFMV_VF (RVV_ONE_OVER_PI_F, vlen),
     product_hi, product_lo, vlen);
  product_lo = VFADD_VV
    (product_lo,
     VFMUL_VF (asin_value, RVV_ONE_OVER_PI_LO_F, vlen),
     vlen);
  VFLOAT result = VFADD_VV (product_hi, product_lo, vlen);
  /* The source component preserves the sign of its input.  The positive
     normalized-1/pi composite must preserve it too; in particular, the
     split-product residual can otherwise turn asin(-0) into +0 when the
     pair is collapsed.  */
  return __riscv_vfsgnj (result, x, vlen);
}

#undef LMUL
#undef SIMDLEN
