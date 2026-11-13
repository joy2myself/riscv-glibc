/* Double-precision source-original SLEEF hypot skeleton.

   This is a target-owned translation of SLEEF xhypot_u05.  The source
   double-float operation order is kept independent from the clean entry's
   exceptional-lane quarantine, denominator guard, and final merge.  SLEEF
   source files are evidence only; this file has no SLEEF include or link
   dependency.

   The public argument order is adapted by v_math_importer_arg2.h: the glibc
   wrapper passes (y, x), while the source kernel below receives those values
   as its two operands and computes the symmetric hypot operation.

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

/* Coefficients private to this routine.  */
#define RVV_HYPOT_SCALE_UP_D 0x1.0p54

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

/* Private source boundary; the canonical scale is shared.  */
#define RVV_HYPOT_SOURCE_MIN_D 0x1.0p-1022

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT vx, VFLOAT vy,
                                           size_t vlen)
{
  /* The source RVV path uses the target's normal RNE/FMA arithmetic; no
     clean-side special-lane quarantine is inserted into this comparison.  */
  VFLOAT x = __riscv_vfabs (vx, vlen);
  VFLOAT y = __riscv_vfabs (vy, vlen);
  VFLOAT vmin = __riscv_vfmin (x, y, vlen);
  VFLOAT vmax = __riscv_vfmax (x, y, vlen);

  VBOOL scale = __riscv_vmflt (vmax, RVV_HYPOT_SOURCE_MIN_D, vlen);
  VFLOAT n_scaled = VFMUL_VF
    (vmin, RVV_HYPOT_SCALE_UP_D, vlen);
  VFLOAT d_scaled = VFMUL_VF
    (vmax, RVV_HYPOT_SCALE_UP_D, vlen);
  VFLOAT n = VMERGE_VVM_F (vmin, n_scaled, scale, vlen);
  VFLOAT d = VMERGE_VVM_F (vmax, d_scaled, scale, vlen);

  VFLOAT zero = VFMV_VF (0.0, vlen);
  /* SLEEF dddiv_vd2_vd2_vd2, common/dd.h:191--197 (FMA branch).  */
  VFLOAT inv_d = VFDIV_VV (VFMV_VF (1.0, vlen), d, vlen);
  VFLOAT t_hi = VFMUL_VV (n, inv_d, vlen);
  VFLOAT div_error = VFMSUB_VV (inv_d, n, t_hi, vlen);
  VFLOAT div_residual = VFNMSUB_VV
    (zero, inv_d,
     VFNMSUB_VV (d, inv_d, VFMV_VF (1.0, vlen), vlen), vlen);
  VFLOAT div_correction = VFMADD_VV (zero, inv_d, div_error, vlen);
  VFLOAT t_lo = VFMADD_VV (t_hi, div_residual, div_correction, vlen);

  /* SLEEF ddsqu_vd2_vd2, common/dd.h:204--207.  */
  VFLOAT t2_hi = VFMUL_VV (t_hi, t_hi, vlen);
  VFLOAT t2_lo = VFMSUB_VV (t_hi, t_hi, t2_hi, vlen);
  t2_lo = VFMADD_VV (VFADD_VV (t_hi, t_hi, vlen), t_lo, t2_lo, vlen);

  /* SLEEF ddadd2_vd2_vd, common/dd.h:140--144.  */
  VFLOAT one = VFMV_VF (1.0, vlen);
  VFLOAT sum_hi = VFADD_VV (t2_hi, one, vlen);
  VFLOAT sum_v = VFSUB_VV (sum_hi, t2_hi, vlen);
  VFLOAT sum_error = VFADD_VV
    (VFSUB_VV (t2_hi, VFSUB_VV (sum_hi, sum_v, vlen), vlen),
     VFSUB_VV (one, sum_v, vlen), vlen);
  VFLOAT sum_lo = VFADD_VV (sum_error, t2_lo, vlen);

  /* SLEEF ddsqrt_vd2_vd2, common/dd.h:312--315.  Keep the low
     part of sqrt_t * sqrt_t in the compensated sum before multiplying
     by the reciprocal; the generic DF square-root graph differs.  */
  VFLOAT sqrt_t = __riscv_vfsqrt (VFADD_VV (sum_hi, sum_lo, vlen), vlen);

  /* SLEEF ddmul_vd_vd, common/dd.h:199--202.  */
  VFLOAT tsq_hi = VFMUL_VV (sqrt_t, sqrt_t, vlen);
  VFLOAT tsq_lo = VFMSUB_VV (sqrt_t, sqrt_t, tsq_hi, vlen);

  /* SLEEF ddadd2_vd2_vd2_vd2, common/dd.h:166--170.  */
  VFLOAT sqrt_sum_hi = VFADD_VV (sum_hi, tsq_hi, vlen);
  VFLOAT sqrt_sum_v = VFSUB_VV (sqrt_sum_hi, sum_hi, vlen);
  VFLOAT sqrt_sum_error = VFADD_VV
    (VFSUB_VV (sum_hi, VFSUB_VV (sqrt_sum_hi, sqrt_sum_v, vlen), vlen),
     VFSUB_VV (tsq_hi, sqrt_sum_v, vlen), vlen);
  VFLOAT sqrt_sum_lo
    = VFADD_VV (sqrt_sum_error, VFADD_VV (sum_lo, tsq_lo, vlen), vlen);

  /* SLEEF ddrec_vd2_vd, common/dd.h:227--230.  */
  VFLOAT rec_hi = VFDIV_VV (VFMV_VF (1.0, vlen), sqrt_t, vlen);
  VFLOAT rec_error
    = VFNMSUB_VV (sqrt_t, rec_hi, VFMV_VF (1.0, vlen), vlen);
  VFLOAT rec_lo = VFMUL_VV (rec_hi, rec_error, vlen);

  /* SLEEF ddmul_vd2_vd2_vd2, common/dd.h:209--212.  */
  VFLOAT q_hi = VFMUL_VV (sqrt_sum_hi, rec_hi, vlen);
  VFLOAT q_lo = VFMSUB_VV (sqrt_sum_hi, rec_hi, q_hi, vlen);
  q_lo = VFMADD_VV (sqrt_sum_lo, rec_hi, q_lo, vlen);
  q_lo = VFMADD_VV (sqrt_sum_hi, rec_lo, q_lo, vlen);
  VFLOAT root_hi = VFMUL_VF (q_hi, 0.5, vlen);
  VFLOAT root_lo = VFMUL_VF (q_lo, 0.5, vlen);

  /* SLEEF ddmul_vd2_vd, common/dd.h:222--225.  */
  VFLOAT result_hi = VFMUL_VV (root_hi, vmax, vlen);
  VFLOAT result_lo = VFMSUB_VV (root_hi, vmax, result_hi, vlen);
  result_lo = VFMADD_VV (root_lo, vmax, result_lo, vlen);
  VFLOAT result = VFADD_VV (result_hi, result_lo, vlen);

  /* Preserve xhypot_u05's late selection order.  Exceptional behavior here
     is intentionally source-native; clean's EH path belongs to the clean
     implementation and is not copied into _original.  */
  VBOOL result_nan = __riscv_vmfne (result, result, vlen);
  result = VFMERGE_VFM (result, fp_posInf, result_nan, vlen);

  VBOOL min_zero = __riscv_vmfeq (vmin, fp_posZero, vlen);
  result = VMERGE_VVM_F (result, vmax, min_zero, vlen);

  VBOOL any_nan = __riscv_vmor
    (__riscv_vmfne (x, x, vlen), __riscv_vmfne (y, y, vlen), vlen);
  result = VFMERGE_VFM (result, fp_qNaN, any_nan, vlen);

  VBOOL any_inf = __riscv_vmor
    (__riscv_vmfeq (x, fp_posInf, vlen),
     __riscv_vmfeq (y, fp_posInf, vlen), vlen);
  result = VFMERGE_VFM (result, fp_posInf, any_inf, vlen);

  return result;
}

#undef RVV_HYPOT_SOURCE_MIN_D

#undef RVV_HYPOT_SCALE_UP_D

#undef LMUL
#undef SIMDLEN
