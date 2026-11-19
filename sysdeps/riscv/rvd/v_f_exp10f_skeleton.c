/* Single-precision vector exp10 function.
   exp10f(x) computes 10^x

   Based on SLEEF xexp10f (u10 = 1.0 ULP precision).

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
#define RVV_LOG10_2_SPLIT_HI_F 0x1.344000p-2f
#define RVV_LOG10_2_SPLIT_LO_F 0x1.3509f8p-18f

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

/* Private clean reduction, polynomial and helper names.  The ln(10) split
   and range thresholds remain shared with their existing consumers.  */
#define RVV_EXP10F_CLEAN_LOG10_2_F 0x1.a934f0p+1f
#define RVV_EXP10F_CLEAN_POLY0_F 0.6802555919e-1f
#define RVV_EXP10F_CLEAN_POLY1_F 0.2078080326e+0f
#define RVV_EXP10F_CLEAN_POLY2_F 0.5393903852e+0f
#define RVV_EXP10F_CLEAN_POLY3_F 0.1171245337e+1f
#define RVV_EXP10F_CLEAN_POLY4_F 0.2034678698e+1f
#define RVV_EXP10F_CLEAN_POLY5_F 0.2650949001e+1f

static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (exp10f_power_of_two, LMUL) (VINT e, size_t vlen)
{
  VINT biased = __riscv_vadd (e, EXP_BIAS_F, vlen);
  return I_AS_F (__riscv_vsll (biased, MAN_LEN_F, vlen));
}

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx = x;
  VFLOAT vy, vy_special;
  VBOOL special_args, range_args, overflow, underflow;

  SET_ROUNDTONEAREST;

  VFLOAT vx_orig = vx;

  /* Handle NaN/Inf and out-of-range inputs (align with v_f_logf_skeleton).  */
  VUINT vclass = __riscv_vfclass (vx, vlen);
  IDENTIFY (vclass, class_NaN | class_Inf, special_args, vlen);
  VFLOAT vx_cmp = __riscv_vfmerge (vx_orig, fp_posZero, special_args, vlen);

  overflow = __riscv_vmfgt (vx_cmp, RVV_EXP10F_MAX_INPUT_F, vlen);
  underflow = __riscv_vmflt (vx_cmp, RVV_EXP10F_MIN_INPUT_F, vlen);
  range_args = __riscv_vmor (overflow, underflow, vlen);

  vy_special = VFMV_VF (fp_posZero, vlen);

  UINT nb_special_args = __riscv_vcpop (special_args, vlen);
  if (nb_special_args > 0)
    {
      /* Substitute -Inf with +0 and propagate NaNs via x+x.  */
      VBOOL id_mask;
      IDENTIFY (vclass, class_negInf, id_mask, vlen);
      vx = __riscv_vfmerge (vx, fp_posZero, id_mask, vlen);
      VFLOAT special_value = __riscv_vfadd (special_args, vx, vx, vlen);
      vy_special = __riscv_vmerge (vy_special, special_value,
                                   special_args, vlen);
      vx = __riscv_vfmerge (vx, fp_posZero, special_args, vlen);
    }

  /* Generate the finite range results arithmetically so their required
     overflow/underflow and inexact flags survive the final special merge.  */
  if (__riscv_vcpop (range_args, vlen) > 0)
    {
      VFLOAT range_value = VFMV_VF (RVV_FLT_MAX_F, vlen);
      range_value = VFMUL_VF_M (overflow, range_value, 2.0f, vlen);
      vy_special = VMERGE_VVM_F (vy_special, range_value, overflow, vlen);

      range_value = VFMV_VF (RVV_FLT_MIN_F, vlen);
      range_value = VFMUL_VF_M
        (underflow, range_value, RVV_FLT_MIN_F, vlen);
      vy_special = VMERGE_VVM_F (vy_special, range_value, underflow, vlen);
    }

  VBOOL special_total = __riscv_vmor (special_args, range_args, vlen);
  vx = __riscv_vfmerge (vx, fp_posZero, range_args, vlen);

  /* Range reduction: 10^x = 2^q * 10^s, with s in [-log10(2)/2, log10(2)/2]. */
  VFLOAT n_flt = __riscv_vfmul (vx, RVV_EXP10F_CLEAN_LOG10_2_F, vlen);
  VINT rounded_n = __riscv_vfcvt_x (n_flt, vlen);
  VFLOAT u = __riscv_vfcvt_f (rounded_n, vlen);
  VINT q = __riscv_vfcvt_x (u, vlen);

  VFLOAT s = __riscv_vfmacc (vx, -RVV_LOG10_2_SPLIT_HI_F, u, vlen);
  s = __riscv_vfmacc (s, -RVV_LOG10_2_SPLIT_LO_F, u, vlen);

  /* Polynomial approximation for exp10(s): 1 + s*(ln10 + s*P(s)).  */
  VFLOAT poly = VFMV_VF (RVV_EXP10F_CLEAN_POLY0_F, vlen);
  poly = __riscv_vfmadd (poly, s,
                         VFMV_VF (RVV_EXP10F_CLEAN_POLY1_F, vlen), vlen);
  poly = __riscv_vfmadd (poly, s,
                         VFMV_VF (RVV_EXP10F_CLEAN_POLY2_F, vlen), vlen);
  poly = __riscv_vfmadd (poly, s,
                         VFMV_VF (RVV_EXP10F_CLEAN_POLY3_F, vlen), vlen);
  poly = __riscv_vfmadd (poly, s,
                         VFMV_VF (RVV_EXP10F_CLEAN_POLY4_F, vlen), vlen);
  poly = __riscv_vfmadd (poly, s,
                         VFMV_VF (RVV_EXP10F_CLEAN_POLY5_F, vlen), vlen);

  VFLOAT us = __riscv_vfmul (poly, s, vlen);

  VFLOAT x_hi, x_lo;
  RVV_DFADD_VF2_VF2_VF (VFMV_VF (RVV_LN10_HI_F, vlen),
                        VFMV_VF (RVV_LN10_LO_F, vlen), us,
                        x_hi, x_lo, vlen);

  VFLOAT t_hi, t_lo;
  DFMUL_VF2_VF2_VF (x_hi, x_lo, s, t_hi, t_lo, vlen);

  VFLOAT sum_hi, sum_lo;
  DFADD_VF2_VF_VF2 (VFMV_VF (1.0f, vlen), t_hi, t_lo, sum_hi, sum_lo, vlen);
  RVV_DFNORMALIZE_VF2 (sum_hi, sum_lo, sum_hi, sum_lo, vlen);

  vy = sum_hi;

  /* Scale by the source two-multiply reconstruction.  */
  {
    VINT e_half = __riscv_vsra (q, 1, vlen);
    VINT e_rest = __riscv_vsub (q, e_half, vlen);
    VFLOAT p_half = RVV_LIBMVEC_IMPL_NAME (exp10f_power_of_two, LMUL) (e_half, vlen);
    VFLOAT p_rest = RVV_LIBMVEC_IMPL_NAME (exp10f_power_of_two, LMUL) (e_rest, vlen);
    vy = VFMUL_VV (VFMUL_VV (vy, p_half, vlen), p_rest, vlen);
  }

  /* Incorporate special results.  */
  vy = __riscv_vmerge (vy, vy_special, special_total, vlen);

  RESTORE_FRM;
  return vy;
}

#undef RVV_EXP10F_CLEAN_LOG10_2_F
#undef RVV_EXP10F_CLEAN_POLY0_F
#undef RVV_EXP10F_CLEAN_POLY1_F
#undef RVV_EXP10F_CLEAN_POLY2_F
#undef RVV_EXP10F_CLEAN_POLY3_F
#undef RVV_EXP10F_CLEAN_POLY4_F
#undef RVV_EXP10F_CLEAN_POLY5_F

#undef RVV_LOG10_2_SPLIT_HI_F
#undef RVV_LOG10_2_SPLIT_LO_F

#undef LMUL
#undef SIMDLEN
