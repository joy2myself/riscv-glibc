/* Single-precision SLEEF-component composite for acospif.

   SLEEF supplies xacosf_u1, but not a native acospif routine.  The comparator
   consequently runs the target-owned xacosf_u1 translation and applies a
   target-side split 1/pi multiplication.  The source kernel remains
   independent of the clean EH path; the composition contract is explicit
   rather than being presented as a direct SLEEF acospif port.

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
  VFLOAT acos_value;
  {
    /* Inline the single-use xacosf component.  Keep its source double
       literals at the original scalar-to-vector conversion sites.  */
    VFLOAT abs_d = __riscv_vfabs (x, vlen);
    VBOOL small = __riscv_vmflt (abs_d, 0.5f, vlen);

    VFLOAT d2 = VFMUL_VV (x, x, vlen);
    VFLOAT z = VFMUL_VV
      (VFSUB_VV (VFMV_VF (1.0f, vlen), abs_d, vlen),
       VFMV_VF (0.5f, vlen), vlen);
    VFLOAT x2 = __riscv_vmerge (z, d2, small, vlen);

    VFLOAT sqrt_hi, sqrt_lo;
    {
      VFLOAT t = __riscv_vfsqrt (x2, vlen);

      VFLOAT tsq_hi, tsq_lo;
      RVV_DFMUL_VF_VF
        (t, t, tsq_hi, tsq_lo, vlen);

      VFLOAT sum_hi, sum_lo;
      RVV_DFADD2_VF_VF2
        (x2, tsq_hi, tsq_lo, sum_hi, sum_lo, vlen);

      VFLOAT rec_hi, rec_lo;
      RVV_DFREC_VF2_VF
        (t, rec_hi, rec_lo, vlen);

      VFLOAT q_hi, q_lo;
      RVV_DFMUL_VF2_VF2
        (sum_hi, sum_lo, rec_hi, rec_lo, q_hi, q_lo, vlen);

      RVV_DFSCALE_VF2_VF
        (q_hi, q_lo, VFMV_VF (0.5f, vlen), sqrt_hi, sqrt_lo, vlen);
    }

    VFLOAT x_hi = __riscv_vmerge (sqrt_hi, abs_d, small, vlen);
    VFLOAT x_lo = __riscv_vmerge
      (sqrt_lo, VFMV_VF (0.0f, vlen), small, vlen);

    VBOOL abs_one = __riscv_vmfeq (abs_d, 1.0f, vlen);
    x_hi = __riscv_vfmerge (x_hi, fp_posZero, abs_one, vlen);
    x_lo = __riscv_vfmerge (x_lo, fp_posZero, abs_one, vlen);

    VFLOAT u = VFMV_VF (RVV_ASIN_U1_C4_D, vlen);
    u = VFMADD_VV (u, x2, VFMV_VF (RVV_ASIN_U1_C3_D, vlen), vlen);
    u = VFMADD_VV (u, x2, VFMV_VF (RVV_ASIN_U1_C2_D, vlen), vlen);
    u = VFMADD_VV (u, x2, VFMV_VF (RVV_ASIN_U1_C1_D, vlen), vlen);
    u = VFMADD_VV (u, x2, VFMV_VF (RVV_ASIN_U1_C0_D, vlen), vlen);
    u = VFMUL_VV (u, VFMUL_VV (x2, x_hi, vlen), vlen);

    VFLOAT signed_x_hi = __riscv_vfsgnjx (x_hi, x, vlen);
    VFLOAT signed_u = __riscv_vfsgnjx (u, x, vlen);
    VFLOAT small_term_hi, small_term_lo;
    RVV_DFADD_VF_VF
      (signed_x_hi, signed_u, small_term_hi, small_term_lo, vlen);

    VFLOAT y_small_hi, y_small_lo;
    RVV_DFSUB_VF2_VF2
      (VFMV_VF (3.1415927410125732422f / 2, vlen),
       VFMV_VF (-8.7422776573475857731e-08f / 2, vlen),
       small_term_hi, small_term_lo, y_small_hi, y_small_lo, vlen);

    VFLOAT x_plus_u_hi, x_plus_u_lo;
    RVV_DFADD_VF2_VF2_VF
      (x_hi, x_lo, u, x_plus_u_hi, x_plus_u_lo, vlen);

    VFLOAT y_large_hi, y_large_lo;
    RVV_DFSCALE_VF2_VF
      (x_plus_u_hi, x_plus_u_lo, VFMV_VF (2.0f, vlen),
       y_large_hi, y_large_lo, vlen);

    VBOOL neg_large = __riscv_vmandn
      (__riscv_vmflt (x, fp_posZero, vlen), small, vlen);
    VFLOAT y_neg_hi, y_neg_lo;
    RVV_DFSUB_VF2_VF2
      (VFMV_VF (3.1415927410125732422f, vlen),
       VFMV_VF (-8.7422776573475857731e-08f, vlen),
       y_large_hi, y_large_lo, y_neg_hi, y_neg_lo, vlen);
    y_large_hi = __riscv_vmerge (y_large_hi, y_neg_hi, neg_large, vlen);
    y_large_lo = __riscv_vmerge (y_large_lo, y_neg_lo, neg_large, vlen);

    VFLOAT y_hi = __riscv_vmerge (y_large_hi, y_small_hi, small, vlen);
    VFLOAT y_lo = __riscv_vmerge (y_large_lo, y_small_lo, small, vlen);
    acos_value = VFADD_VV (y_hi, y_lo, vlen);
  }

  /* Multiply the source component result by a split target-side 1/pi.  The
     high product's roundoff and the low constant contribution are retained
     until the final binary32 collapse.  */
  VFLOAT product_hi, product_lo;
  RVV_DFMUL_VF_VF
    (acos_value, VFMV_VF (RVV_ONE_OVER_PI_F, vlen),
     product_hi, product_lo, vlen);
  product_lo = VFADD_VV
    (product_lo,
     VFMUL_VF (acos_value, RVV_ONE_OVER_PI_LO_F, vlen),
     vlen);
  return VFADD_VV (product_hi, product_lo, vlen);
}

#undef LMUL
#undef SIMDLEN
