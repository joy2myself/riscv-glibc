/* Single-precision source-original SLEEF tgammaf skeleton.

   This is a target-owned translation of SLEEF gammafk/xtgammaf_u1.  The
   finite kernel, double-float operation order, explicit RTZ/RNE conversions,
   and source final-selection order are kept independent from the clean
   implementation's EH quarantine and finite-tail repairs.  The SLEEF source
   files are evidence only; this translation has no SLEEF include or link
   dependency.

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
#define RVV_TGAMMAF_SOURCE_NEG_FLT_MIN_F -0x1.0p-126f
#define RVV_TGAMMAF_SOURCE_X_GT_36_F 36.0f

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

/* Gamma's source-specific exponential is used only by this comparator.
   The reduction shared with lgammaf_original remains in v_math.h.  */
static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT a, size_t vlen)
{
  VFLOAT clc_hi, clc_lo, clln_hi, clln_lo, clld_hi, clld_lo;
  RVV_LIBMVEC_IMPL_NAME (tgammaf_original_reduction, LMUL)
    (a, &clc_hi, &clc_lo, &clln_hi, &clln_lo, &clld_hi, &clld_lo, vlen);

  VFLOAT exp_hi, exp_lo;
  /* Source gamma exponential, preserving each conversion and DF operation.  */
  {
    VFLOAT u = VFMUL_VF
      (VFADD_VV (clc_hi, clc_lo, vlen), RVV_LN2_INV_F, vlen);
    VINT q = RVV_VFCVT_X_F_RNE (u, vlen);
    VFLOAT q_f = __riscv_vfcvt_f (q, vlen);

    VFLOAT s_hi, s_lo;
    VFLOAT q_l2u = VFMUL_VV
      (q_f, VFMV_VF (-RVV_LN2_SPLIT_HI_F, vlen), vlen);
    RVV_DFADD2_VF2_VF
      (clc_hi, clc_lo, q_l2u, s_hi, s_lo, vlen);
    VFLOAT q_l2l = VFMUL_VV
      (q_f, VFMV_VF (-RVV_LN2_SPLIT_LO_F, vlen), vlen);
    RVV_DFADD2_VF2_VF
      (s_hi, s_lo, q_l2l, s_hi, s_lo, vlen);

    u = VFMV_VF (RVV_EXPM1F_POLY0, vlen);
    u = VFMADD_VV
      (u, s_hi, VFMV_VF (RVV_EXPM1F_POLY1, vlen), vlen);
    u = VFMADD_VV
      (u, s_hi, VFMV_VF (RVV_EXPM1F_POLY2, vlen), vlen);
    u = VFMADD_VV
      (u, s_hi, VFMV_VF (RVV_EXPM1F_POLY3, vlen), vlen);

    VFLOAT t_hi, t_lo;
    RVV_DFMUL_VF2_VF
      (s_hi, s_lo, u, t_hi, t_lo, vlen);
    RVV_DFADD2_VF2_VF_S
      (t_hi, t_lo, RVV_EXPM1F_TAYLOR_C, t_hi, t_lo, vlen);
    RVV_DFMUL_VF2_VF2
      (s_hi, s_lo, t_hi, t_lo, t_hi, t_lo, vlen);
    RVV_DFADD2_VF2_VF_S
      (t_hi, t_lo, RVV_HALF_F, t_hi, t_lo, vlen);

    VFLOAT s2_hi, s2_lo;
    RVV_DFSQU_VF2 (s_hi, s_lo, s2_hi, s2_lo, vlen);
    VFLOAT s2t_hi, s2t_lo;
    RVV_DFMUL_VF2_VF2
      (s2_hi, s2_lo, t_hi, t_lo, s2t_hi, s2t_lo, vlen);
    RVV_DFADD2_VF2_VF2
      (s_hi, s_lo, s2t_hi, s2t_lo, t_hi, t_lo, vlen);
    RVV_DFADD_VF_VF2
      (VFMV_VF (1.0f, vlen), t_hi, t_lo, t_hi, t_lo, vlen);

    VFLOAT scaled_hi = RVV_LIBMVEC_IMPL_NAME (sleef_f32_scale_two_steps, LMUL) (t_hi, q, vlen);
    VFLOAT scaled_lo = RVV_LIBMVEC_IMPL_NAME (sleef_f32_scale_two_steps, LMUL) (t_lo, q, vlen);
    VBOOL too_small = __riscv_vmflt
      (clc_hi, RVV_EXPF_MIN_INPUT_F, vlen);
    exp_hi = VMERGE_VVM_F
      (scaled_hi, VFMV_VF (0.0f, vlen), too_small, vlen);
    exp_lo = VMERGE_VVM_F
      (scaled_lo, VFMV_VF (0.0f, vlen), too_small, vlen);
  }
  VFLOAT y_hi, y_lo;
  VFLOAT b_hi, b_lo;
  RVV_DFDIV_VF2_VF2
    (clln_hi, clln_lo, clld_hi, clld_lo, b_hi, b_lo, vlen);
  RVV_DFMUL_VF2_VF2
    (exp_hi, exp_lo, b_hi, b_lo, y_hi, y_lo, vlen);
  VFLOAT r = VFADD_VV (y_hi, y_lo, vlen);

  VUINT aclass = __riscv_vfclass (a, vlen);
  VBOOL a_inf, a_nan;
  IDENTIFY_F (aclass, class_Inf, a_inf, vlen);
  IDENTIFY_F (aclass, class_NaN, a_nan, vlen);
  VBOOL a_number = __riscv_vmnot (__riscv_vmor (a_inf, a_nan, vlen), vlen);

  /* This deliberately mirrors source visint_vo_vf: conversion is RTZ and is
     not replaced by clean's special-lane conversion quarantine.  */
  VINT a_trunc_i = __riscv_vfcvt_rtz_x (a, vlen);
  VFLOAT a_trunc = __riscv_vfcvt_f (a_trunc_i, vlen);
  VBOOL a_is_int = __riscv_vmfeq (a_trunc, a, vlen);
  VBOOL a_neg = __riscv_vmflt (a, fp_posZero_f, vlen);
  VBOOL r_nan;

  VBOOL pole = __riscv_vmand (a_neg, a_is_int, vlen);
  VBOOL neg_inf = __riscv_vmfeq (a, -fp_posInf_f, vlen);
  VBOOL neg_number_nan = __riscv_vmand
    (__riscv_vmand (a_number, a_neg, vlen),
     __riscv_vmfne (r, r, vlen), vlen);
  VBOOL nan_out = __riscv_vmor (neg_inf, pole, vlen);
  nan_out = __riscv_vmor (nan_out, neg_number_nan, vlen);
  r = VMERGE_VVM_F (r, VFMV_VF (fp_qNaN_f, vlen), nan_out, vlen);

  r_nan = __riscv_vmfne (r, r, vlen);
  VBOOL pos_inf = __riscv_vmfeq (a, fp_posInf_f, vlen);
  VBOOL first = __riscv_vmor (pos_inf, a_number, vlen);
  VBOOL above_min
    = __riscv_vmfge (a, RVV_TGAMMAF_SOURCE_NEG_FLT_MIN_F, vlen);
  VBOOL zero = __riscv_vmfeq (a, fp_posZero_f, vlen);
  VBOOL above_36 = __riscv_vmfgt
    (a, RVV_TGAMMAF_SOURCE_X_GT_36_F, vlen);
  VBOOL second = __riscv_vmor (zero, above_36, vlen);
  second = __riscv_vmor (second, r_nan, vlen);
  VBOOL inf_out = __riscv_vmand
    (__riscv_vmand (first, above_min, vlen), second, vlen);
  VFLOAT inf_signed = VFSGNJ_VV
    (VFMV_VF (fp_posInf_f, vlen), a, vlen);
  r = VMERGE_VVM_F (r, inf_signed, inf_out, vlen);

  return r;
}
#undef RVV_TGAMMAF_SOURCE_NEG_FLT_MIN_F
#undef RVV_TGAMMAF_SOURCE_X_GT_36_F

#undef LMUL
#undef SIMDLEN
