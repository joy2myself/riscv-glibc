/* Double-precision vector hypot function.
   hypot(x, y) computes sqrt(x^2 + y^2) without overflow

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

/* Private clean rescaling controls; the canonical scale is shared.  */
#define RVV_HYPOT_CLEAN_SCALE_UP_LIMIT_D 0x1.0p-968
#define RVV_HYPOT_CLEAN_SCALE_DOWN_LIMIT_D 0x1.0p+970
#define RVV_HYPOT_CLEAN_SCALE_DOWN_D 0x1.0p-54

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT vx_orig, VFLOAT vy_orig,
                                           size_t vlen)
{
  VFLOAT vx, vy, vz, vz_special;
  VBOOL special_args;

  SET_ROUNDTONEAREST;
  vx = vx_orig;
  vy = vy_orig;

  /* Handle NaN/Inf early to match scalar libm behavior.
     For lanes with Inf and no sNaN inputs, hypot(x, y) returns +Inf even if
     the other operand is a qNaN.  Otherwise, propagate via x + y.  */
  VUINT vclass_x = __riscv_vfclass (vx_orig, vlen);
  VUINT vclass_y = __riscv_vfclass (vy_orig, vlen);
  VBOOL special_x, special_y;
  IDENTIFY (vclass_x, class_NaN | class_Inf, special_x, vlen);
  IDENTIFY (vclass_y, class_NaN | class_Inf, special_y, vlen);
  special_args = __riscv_vmor (special_x, special_y, vlen);

  UINT nb_special_args = __riscv_vcpop (special_args, vlen);
  vz_special = VFMV_VF (fp_posZero, vlen);
  if (nb_special_args > 0)
    {
      /* Default: propagate NaNs and raise invalid for sNaN.  */
      vz_special = VFADD_VV_M (special_args, vx_orig, vy_orig, vlen);

      VBOOL x_snan, y_snan, any_snan;
      IDENTIFY (vclass_x, class_sNaN, x_snan, vlen);
      IDENTIFY (vclass_y, class_sNaN, y_snan, vlen);
      any_snan = __riscv_vmor (x_snan, y_snan, vlen);

      VBOOL x_inf, y_inf, any_inf;
      IDENTIFY (vclass_x, class_Inf, x_inf, vlen);
      IDENTIFY (vclass_y, class_Inf, y_inf, vlen);
      any_inf = __riscv_vmor (x_inf, y_inf, vlen);

      VBOOL inf_no_snan
          = __riscv_vmand (any_inf, __riscv_vmnot (any_snan, vlen), vlen);
      vz_special = VFMERGE_VFM (vz_special, fp_posInf, inf_no_snan, vlen);

      /* Sanitize lanes that will be overridden later, avoiding 0/0 in the
         ratio core.  */
      vx = VFMERGE_VFM (vx, fp_posOne, special_args, vlen);
      vy = VFMERGE_VFM (vy, fp_posZero, special_args, vlen);
    }

  /* Take absolute values and order them.  */
  VFLOAT ax = __riscv_vfabs (vx, vlen);
  VFLOAT ay = __riscv_vfabs (vy, vlen);
  VFLOAT vmin = __riscv_vfmin (ax, ay, vlen);
  VFLOAT vmax = __riscv_vfmax (ax, ay, vlen);

  VFLOAT d = vmax;
  VBOOL all_zero = __riscv_vmfeq (vmax, fp_posZero, vlen);
  d = VFMERGE_VFM (d, fp_posOne, all_zero, vlen);

  /* Scale both operands before entering the double-double graph.  At the
     low end this prevents the final low product from underflowing before it
     is combined with a normal high result.  At the high end it prevents the
     reciprocal of max from underflowing and lets the final rescale raise
     only the public overflow/inexact pair when the result really overflows.
     The scale factors are exact powers of two, so they do not themselves
     add an exception.  */
  VBOOL is_tiny
    = __riscv_vmflt (vmax, RVV_HYPOT_CLEAN_SCALE_UP_LIMIT_D, vlen);
  VBOOL is_large
    = __riscv_vmfge (vmax, RVV_HYPOT_CLEAN_SCALE_DOWN_LIMIT_D, vlen);
  VBOOL scale_mask = __riscv_vmor (is_tiny, is_large, vlen);
  UINT nb_scaled = __riscv_vcpop (scale_mask, vlen);

  VFLOAT core_scale = VFMV_VF (1.0, vlen);
  core_scale = VFMERGE_VFM (core_scale, RVV_HYPOT_SCALE_UP_D, is_tiny,
                            vlen);
  core_scale = VFMERGE_VFM (core_scale, RVV_HYPOT_CLEAN_SCALE_DOWN_D, is_large,
                            vlen);

  VFLOAT n = __riscv_vfmul (vmin, core_scale, vlen);
  d = __riscv_vfmul (d, core_scale, vlen);
  VFLOAT vmax_core = __riscv_vfmul (vmax, core_scale, vlen);

  VFLOAT zero = VFMV_VF (fp_posZero, vlen);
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
  VFLOAT sqrt_hi = VFMUL_VF (q_hi, 0.5, vlen);
  VFLOAT sqrt_lo = VFMUL_VF (q_lo, 0.5, vlen);

  /* SLEEF ddmul_vd2_vd, common/dd.h:222--225.  */
  VFLOAT result_hi = VFMUL_VV (sqrt_hi, vmax_core, vlen);
  VFLOAT result_lo = VFMSUB_VV (sqrt_hi, vmax_core, result_hi, vlen);
  result_lo = VFMADD_VV (sqrt_lo, vmax_core, result_lo, vlen);

  if (nb_scaled > 0)
    {
      VFLOAT result_scale = VFMV_VF (1.0, vlen);
      result_scale = VFMERGE_VFM
        (result_scale, RVV_HYPOT_CLEAN_SCALE_DOWN_D, is_tiny, vlen);
      result_scale = VFMERGE_VFM
        (result_scale, RVV_HYPOT_SCALE_UP_D, is_large, vlen);

      /* Do not multiply the low correction by the inverse scale separately:
         that product may underflow even when the final rescaled result is
         normal.  Conversely, when the high result overflows, adding a
         separately scaled low term could create Inf-Inf and leak invalid.
         One FMA preserves the public scalar exception behavior.  */
      VFLOAT result_hi_scaled
        = __riscv_vfmul (result_hi, result_scale, vlen);
      VUINT result_hi_class = __riscv_vfclass (result_hi_scaled, vlen);
      VBOOL result_hi_inf;
      IDENTIFY (result_hi_class, class_Inf, result_hi_inf, vlen);
      VFLOAT low_for_scale
        = VFMERGE_VFM (result_lo, fp_posZero, result_hi_inf, vlen);
      VFLOAT result_scaled
        = VFMADD_VV (low_for_scale, result_scale, result_hi_scaled, vlen);

      result_hi = __riscv_vmerge (result_hi, result_scaled, scale_mask,
                                  vlen);
      result_lo = VFMERGE_VFM (result_lo, fp_posZero, scale_mask, vlen);
    }
  vz = __riscv_vfadd (result_hi, result_lo, vlen);

  VBOOL is_nan_result = __riscv_vmfne (vz, vz, vlen);
  vz = __riscv_vfmerge (vz, fp_posInf, is_nan_result, vlen);

  VBOOL min_is_zero = __riscv_vmfeq (vmin, fp_posZero, vlen);
  vz = __riscv_vmerge (vz, vmax, min_is_zero, vlen);

  /* Merge special lanes back in.  */
  vz = VMERGE_VVM_F (vz, vz_special, special_args, vlen);

  RESTORE_FRM;
  return vz;
}

#undef RVV_HYPOT_CLEAN_SCALE_UP_LIMIT_D
#undef RVV_HYPOT_CLEAN_SCALE_DOWN_LIMIT_D
#undef RVV_HYPOT_CLEAN_SCALE_DOWN_D

#undef RVV_HYPOT_SCALE_UP_D

#undef LMUL
#undef SIMDLEN
