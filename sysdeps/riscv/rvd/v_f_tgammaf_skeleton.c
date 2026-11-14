/* Single-precision vector tgammaf function.
   tgammaf(x) computes the gamma function

   Based on SLEEF implementation adapted for single precision.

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

/* Large-argument coefficients rounded for the clean gamma graph.
   The small/medium gamma and reflection polynomials are shared with the
   source graph, but its large-argument double literals remain distinct.  */

#define RVV_TGAMMAF_CLEAN_GAMMA_POLY_0_0_F +0.00083949872067208728f
#define RVV_TGAMMAF_CLEAN_GAMMA_POLY_1_0_F -5.1717909082605922e-05f
#define RVV_TGAMMAF_CLEAN_GAMMA_POLY_2_0_F -0.00059216643735369388f
#define RVV_TGAMMAF_CLEAN_GAMMA_POLY_3_0_F +6.9728137583658578e-05f
#define RVV_TGAMMAF_CLEAN_GAMMA_POLY_4_0_F +0.00078403922172006663f
#define RVV_TGAMMAF_CLEAN_GAMMA_POLY_5_0_F -0.00022947209362139918f
#define RVV_TGAMMAF_CLEAN_GAMMA_POLY_6_0_F -0.0026813271604938272f
#define RVV_TGAMMAF_CLEAN_GAMMA_POLY_7_0_F +0.0034722222222222222f
#define RVV_TGAMMAF_CLEAN_GAMMA_POLY_8_0_F +0.083333333333333333f
#define RVV_TGAMMAF_CLEAN_FIXUP_SHIFT_D 55.451774444795624753378569716654125
#define RVV_TGAMMAF_CLEAN_LOG_SCALE_F (1.0f / 0.75f)
#define RVV_TGAMMAF_CLEAN_FIXUP_THRESHOLD_F 0x1.0p-123f
#define RVV_TGAMMAF_CLEAN_FIXUP_SCALE_F 0x1.0p-80f

/* Private stages preserve the DF graph, RTZ conversion and reflection
   quarantine.  Reused stages use direct routine-owned names.  */
static inline void
RVV_LIBMVEC_IMPL_NAME (tgammaf_divide_pairs, LMUL)
  (VFLOAT n_hi, VFLOAT n_lo, VFLOAT d_hi, VFLOAT d_lo,
   VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  VFLOAT reciprocal = VFDIV_VV (VFMV_VF (1.0f, vlen), d_hi, vlen);
  VFLOAT quotient = VFMUL_VV (n_hi, reciprocal, vlen);
  VFLOAT residual = VFMSUB_VV (reciprocal, n_hi, quotient, vlen);
  residual = VFMACC_VV (residual, n_lo, reciprocal, vlen);
  VFLOAT correction = VFMV_VF (1.0f, vlen);
  correction = VFNMSAC_VV (correction, d_hi, reciprocal, vlen);
  correction = VFNMSAC_VV (correction, d_lo, reciprocal, vlen);
  *r_hi = quotient;
  *r_lo = VFMACC_VV (residual, quotient, correction, vlen);
}

static inline VINT
RVV_LIBMVEC_IMPL_NAME (tgammaf_truncate_rtz, LMUL) (VFLOAT x, size_t vlen)
{
  return __riscv_vfcvt_rtz_x (x, vlen);
}

static inline void
RVV_LIBMVEC_IMPL_NAME (tgammaf_exp_pair, LMUL)
  (VFLOAT d_hi, VFLOAT d_lo, VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  VFLOAT u = __riscv_vfmul
    (__riscv_vfadd (d_hi, d_lo, vlen), RVV_LN2_INV_F, vlen);
  VINT q = __riscv_vfcvt_x (u, vlen);
  VFLOAT q_flt = __riscv_vfcvt_f (q, vlen);

  VFLOAT s_hi, s_lo;
  VFLOAT tmp = __riscv_vfmul
    (q_flt, -RVV_LN2_SPLIT_HI_F, vlen);
  VFLOAT s1 = __riscv_vfadd (d_hi, tmp, vlen);
  VFLOAT v1 = __riscv_vfsub (s1, d_hi, vlen);
  s_hi = s1;
  s_lo = __riscv_vfadd
    (__riscv_vfadd (__riscv_vfsub (d_hi, __riscv_vfsub (s1, v1, vlen), vlen),
                   __riscv_vfsub (tmp, v1, vlen), vlen),
     d_lo, vlen);

  tmp = __riscv_vfmul
    (q_flt, -RVV_LN2_SPLIT_LO_F, vlen);
  VFLOAT s2 = __riscv_vfadd (s_hi, tmp, vlen);
  VFLOAT v2 = __riscv_vfsub (s2, s_hi, vlen);
  VFLOAT old_s_hi = s_hi;
  s_hi = s2;
  s_lo = __riscv_vfadd
    (__riscv_vfadd
       (__riscv_vfsub (old_s_hi, __riscv_vfsub (s2, v2, vlen), vlen),
        __riscv_vfsub (tmp, v2, vlen), vlen),
     s_lo, vlen);

  u = VFMV_VF_F (RVV_EXPM1F_POLY0, vlen);
  u = __riscv_vfmadd
    (u, s_hi, VFMV_VF_F (RVV_EXPM1F_POLY1, vlen), vlen);
  u = __riscv_vfmadd
    (u, s_hi, VFMV_VF_F (RVV_EXPM1F_POLY2, vlen), vlen);
  u = __riscv_vfmadd
    (u, s_hi, VFMV_VF_F (RVV_EXPM1F_POLY3, vlen), vlen);

  VFLOAT t_hi, t_lo;
  DFMUL_VF2_VF2_VF (s_hi, s_lo, u, t_hi, t_lo, vlen);
  DFADD2_VF2_VF_S
    (t_hi, t_lo, RVV_EXPM1F_TAYLOR_C, t_hi, t_lo, vlen);
  DFMUL_VF2_VF2_VF2 (s_hi, s_lo, t_hi, t_lo, t_hi, t_lo, vlen);
  DFADD2_VF2_VF_S
    (t_hi, t_lo, RVV_HALF_F, t_hi, t_lo, vlen);

  VFLOAT s2_hi, s2_lo;
  DFSQU_VF2_VF2 (s_hi, s_lo, s2_hi, s2_lo, vlen);
  VFLOAT tmp_hi, tmp_lo;
  DFMUL_VF2_VF2_VF2 (s2_hi, s2_lo, t_hi, t_lo, tmp_hi, tmp_lo, vlen);
  RVV_DFADD2_VF2_VF2 (s_hi, s_lo, tmp_hi, tmp_lo, t_hi, t_lo, vlen);
  DFADD2_VF2_VF_S (t_hi, t_lo, 1.0f, t_hi, t_lo, vlen);

  VFLOAT x = t_hi;
  FAST_LDEXP_F (x, q, vlen);
  VFLOAT y = t_lo;
  FAST_LDEXP_F (y, q, vlen);

  VBOOL too_small
    = __riscv_vmflt (d_hi, RVV_EXPF_MIN_INPUT_F, vlen);
  x = VMERGE_VVM_F (x, VFMV_VF_F (0.0f, vlen), too_small, vlen);
  y = VMERGE_VVM_F (y, VFMV_VF_F (0.0f, vlen), too_small, vlen);

  *r_hi = x;
  *r_lo = y;
}

static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (tgammaf_select, LMUL)
  (VBOOL mask, float t, float f, size_t vlen)
{
  VFLOAT r = VFMV_VF_F (f, vlen);
  return VFMERGE_VFM (r, t, mask, vlen);
}

static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (tgammaf_select_three, LMUL)
  (VBOOL o2, VBOOL o0, float c2, float c0, float c1, size_t vlen)
{
  VFLOAT r = VFMV_VF_F (c1, vlen);
  r = VFMERGE_VFM (r, c0, o0, vlen);
  r = VFMERGE_VFM (r, c2, o2, vlen);
  return r;
}

static inline void
RVV_LIBMVEC_IMPL_NAME (tgammaf_select_pair, LMUL)
  (VBOOL mask, float t_hi, float t_lo, float f_hi, float f_lo,
   VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  *r_hi = RVV_LIBMVEC_IMPL_NAME (tgammaf_select, LMUL) (mask, t_hi, f_hi, vlen);
  *r_lo = RVV_LIBMVEC_IMPL_NAME (tgammaf_select, LMUL) (mask, t_lo, f_lo, vlen);
}

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx_orig = x;
  VFLOAT vy, vy_special;

  SET_ROUNDTONEAREST;

  /* Classify input lanes up front so post-kernel fixups only run on the main
     path; final special-case selection still follows the existing SLEEF-based
     policy below.  */
  VUINT vclass = __riscv_vfclass (vx_orig, vlen);
  VBOOL x_is_posinf, x_is_neginf, x_is_inf, x_is_nan;
  IDENTIFY_F (vclass, class_posInf, x_is_posinf, vlen);
  IDENTIFY_F (vclass, class_negInf, x_is_neginf, vlen);
  IDENTIFY_F (vclass, class_Inf, x_is_inf, vlen);
  IDENTIFY_F (vclass, class_NaN, x_is_nan, vlen);
  VBOOL x_is_number = VMNOT (VMOR (x_is_nan, x_is_inf, vlen), vlen);

  VFLOAT ax = __riscv_vfabs (vx_orig, vlen);
  /* Keep unordered lanes out of the comparisons used to prepare the
     integer/pole masks.  The class operation is non-signaling; using a
     sanitized comparison operand keeps sNaN lanes out of the EH path too.  */
  VFLOAT ax_cmp = VFMERGE_VFM
    (ax, 1.0f, VMOR (x_is_nan, x_is_inf, vlen), vlen);
  VFLOAT vx_cmp = VFMERGE_VFM
    (vx_orig, 1.0f, VMOR (x_is_nan, x_is_inf, vlen), vlen);
  VBOOL x_is_zero = __riscv_vmfeq (ax_cmp, 0.0f, vlen);
  VBOOL ax_ge_2p24
    = __riscv_vmfge (ax_cmp, RVV_FLT_EXACT_INT_LIMIT_F, vlen);
  VBOOL ax_lt_2p24
    = __riscv_vmflt (ax_cmp, RVV_FLT_EXACT_INT_LIMIT_F, vlen);
  VBOOL safe_int = __riscv_vmand (ax_lt_2p24, x_is_number, vlen);
  VFLOAT x_for_int
      = VFMERGE_VFM (vx_orig, fp_posZero_f, VMNOT (safe_int, vlen), vlen);
  VINT xi = RVV_LIBMVEC_IMPL_NAME (tgammaf_truncate_rtz, LMUL) (x_for_int, vlen);
  VFLOAT x_trunc = __riscv_vfcvt_f (xi, vlen);
  VBOOL x_is_int_small = __riscv_vmfeq (x_trunc, x_for_int, vlen);
  x_is_int_small = __riscv_vmand (x_is_int_small, safe_int, vlen);
  VBOOL x_is_int_large = __riscv_vmand (ax_ge_2p24, x_is_number, vlen);
  VBOOL x_is_int = VMOR (x_is_int_small, x_is_int_large, vlen);

  VUINT x_sign = __riscv_vand (F_AS_U_F (vx_orig), 0x80000000u, vlen);
  VBOOL x_is_neg
      = __riscv_vmseq (U_AS_I_F (x_sign), VMVI_VX_F (0x80000000, vlen),
                       vlen);
  x_is_neg = __riscv_vmand (x_is_neg, x_is_number, vlen);
  VBOOL x_is_neg_int = __riscv_vmand (x_is_neg, x_is_int, vlen);
  x_is_neg_int = __riscv_vmand (x_is_neg_int, VMNOT (x_is_zero, vlen), vlen);
  VBOOL x_gt_36
    = __riscv_vmfgt (vx_cmp, RVV_TGAMMAF_SOURCE_X_GT_36_F, vlen);
  x_gt_36 = __riscv_vmand (x_gt_36, x_is_number, vlen);
  VBOOL x_tiny
    = __riscv_vmflt (ax_cmp, RVV_TGAMMAF_TINY_F, vlen);
  x_tiny = __riscv_vmand (x_tiny, x_is_number, vlen);
  x_tiny = __riscv_vmand (x_tiny, VMNOT (x_is_zero, vlen), vlen);
  VBOOL front_special = VMOR (VMOR (x_is_nan, x_is_inf, vlen),
                              VMOR (x_is_zero, x_is_neg_int, vlen), vlen);
  front_special = VMOR (front_special, VMOR (x_gt_36, x_tiny, vlen), vlen);
  VBOOL main_args = VMNOT (front_special, vlen);

  vy_special = VFMV_VF_F (0.0f, vlen);
  if (__riscv_vcpop (front_special, vlen) > 0)
    {
      /* Keep NaN quieting/invalid generation confined to NaN lanes.  An
         unmasked add of the raw vector can overflow an unrelated FLT_MAX
         lane even though its result is discarded below.  */
      VFLOAT nan_input = VFMERGE_VFM
        (vx_orig, fp_posZero_f, VMNOT (x_is_nan, vlen), vlen);
      VFLOAT nan_val = __riscv_vfadd (nan_input, nan_input, vlen);
      vy_special = VMERGE_VVM_F (vy_special, nan_val, x_is_nan, vlen);

      /* Negative poles and -Inf require FE_INVALID.  The masked sNaN add is
         the same EH provider used by the other clean VECLIBM kernels.  */
      VBOOL invalid_args = VMOR (x_is_neginf, x_is_neg_int, vlen);
      VFLOAT invalid_input = VFMERGE_VFM
        (VFMV_VF_F (0.0f, vlen), fp_sNaN_f, invalid_args, vlen);
      VFLOAT invalid_val = __riscv_vfadd (invalid_input, invalid_input, vlen);
      vy_special = VMERGE_VVM_F (vy_special, invalid_val, invalid_args, vlen);

      /* Zero is a pole: preserve its sign while making the divide-by-zero
         side effect explicit.  Inactive lanes divide 1 by 1 exactly.  */
      VFLOAT pole_denom = VFMERGE_VFM
        (VFMV_VF_F (1.0f, vlen), fp_posZero_f, x_is_zero, vlen);
      VFLOAT pole_val = __riscv_vfdiv
        (VFMV_VF_F (1.0f, vlen), pole_denom, vlen);
      VFLOAT pole_signed = VFSGNJ_VV (pole_val, vx_orig, vlen);
      vy_special = VMERGE_VVM_F (vy_special, pole_signed, x_is_zero, vlen);

      /* For |x| < 1e-30, gamma(x) is 1/x to binary32 precision.  Keeping
         this reciprocal out of gammafk avoids invalid/divide-by-zero noise
         from the source tiny branch while retaining overflow/inexact flags
         from the reciprocal itself.  */
      VFLOAT tiny_input = VFMERGE_VFM
        (vx_orig, 1.0f, VMNOT (x_tiny, vlen), vlen);
      VFLOAT tiny_val = __riscv_vfdiv
        (VFMV_VF_F (1.0f, vlen), tiny_input, vlen);
      vy_special = VMERGE_VVM_F (vy_special, tiny_val, x_tiny, vlen);

      /* Positive overflow-range inputs require the scalar overflow side
         effect even though the result is selected as +Inf below.  */
      VFLOAT overflow_probe
        = VFMV_VF_F (RVV_FLT_MAX_F, vlen);
      overflow_probe = VFMUL_VF_M (x_gt_36, overflow_probe, 2.0f, vlen);
      vy_special = VMERGE_VVM_F (vy_special, overflow_probe, x_gt_36, vlen);

      VBOOL inf_special = VMOR (x_is_posinf, x_gt_36, vlen);
      VFLOAT inf_signed
          = VFSGNJ_VV (VFMV_VF_F (fp_posInf_f, vlen), vx_orig, vlen);
      vy_special = VMERGE_VVM_F (vy_special, inf_signed, inf_special, vlen);
    }

  /* Do not run discarded arithmetic when every lane is exceptional.  This is
     important for qNaN/+Inf/zero/pole-only vectors: sanitized finite-kernel
     arithmetic would otherwise add FE_INEXACT after the EH providers above.  */
  if (__riscv_vcpop (main_args, vlen) == 0)
    {
      RESTORE_FRM;
      return vy_special;
    }

  VFLOAT clc_hi, clc_lo, b_hi, b_lo;
  VFLOAT vx_core = VFMERGE_VFM (vx_orig, 1.0f, front_special, vlen);
  /* Gamma reduction after the entry EH preparation and sanitization.  */
  {
    clc_hi = VFMV_VF_F (0.0f, vlen);
    clc_lo = VFMV_VF_F (0.0f, vlen);
    VFLOAT clln_hi = VFMV_VF_F (1.0f, vlen);
    VFLOAT clln_lo = VFMV_VF_F (0.0f, vlen);
    VFLOAT clld_hi = VFMV_VF_F (1.0f, vlen);
    VFLOAT clld_lo = VFMV_VF_F (0.0f, vlen);

    VFLOAT x_hi, x_lo, y_hi, y_lo, z_hi, z_lo;
    VFLOAT t, u;

    /* Entry EH replaces zero and |x| < 1e-30f by 1 in vx_core.  */
    VBOOL oref = __riscv_vmflt
      (vx_core, VFMV_VF_F (RVV_HALF_F, vlen), vlen);

    x_hi = vx_core;
    x_lo = VFMV_VF_F (0.0f, vlen);
    VFLOAT one_minus_a_hi, one_minus_a_lo;
    RVV_DFADD2_VF2_VF
      (VFMV_VF_F (1.0f, vlen), VFMV_VF_F (0.0f, vlen),
       __riscv_vfneg (vx_core, vlen), one_minus_a_hi, one_minus_a_lo, vlen);
    x_hi = VMERGE_VVM_F (x_hi, one_minus_a_hi, oref, vlen);
    x_lo = VMERGE_VVM_F (x_lo, one_minus_a_lo, oref, vlen);

    VBOOL o0 = __riscv_vmand
      (__riscv_vmfge (x_hi, RVV_HALF_F, vlen),
       __riscv_vmfle (x_hi, RVV_TGAMMAF_GAMMA_O0_HI_F, vlen), vlen);
    VBOOL o2 = __riscv_vmfge
      (x_hi, RVV_TGAMMAF_GAMMA_O2_LO_F, vlen);

    VFLOAT tmp_hi, tmp_lo;
    DFADD2_VF2_VF_S (x_hi, x_lo, 1.0f, tmp_hi, tmp_lo, vlen);
    DFMUL_VF2_VF2_VF2 (tmp_hi, tmp_lo, x_hi, x_lo, y_hi, y_lo, vlen);
    RVV_DFNORMALIZE_VF2 (y_hi, y_lo, y_hi, y_lo, vlen);

    DFADD2_VF2_VF_S (x_hi, x_lo, 2.0f, tmp_hi, tmp_lo, vlen);
    DFMUL_VF2_VF2_VF2 (tmp_hi, tmp_lo, y_hi, y_lo, y_hi, y_lo, vlen);
    RVV_DFNORMALIZE_VF2 (y_hi, y_lo, y_hi, y_lo, vlen);

    VBOOL o = __riscv_vmand
      (o2, __riscv_vmfle
         (x_hi, RVV_TGAMMAF_GAMMA_O2_HI_F, vlen), vlen);
    clln_hi = VMERGE_VVM_F (clln_hi, y_hi, o, vlen);
    clln_lo = VMERGE_VVM_F (clln_lo, y_lo, o, vlen);

    VFLOAT x3_hi, x3_lo;
    DFADD2_VF2_VF_S (x_hi, x_lo, 3.0f, x3_hi, x3_lo, vlen);
    x_hi = VMERGE_VVM_F (x_hi, x3_hi, o, vlen);
    x_lo = VMERGE_VVM_F (x_lo, x3_lo, o, vlen);

    VFLOAT t1 = __riscv_vfdiv (VFMV_VF_F (1.0f, vlen), x_hi, vlen);
    VFLOAT add = VFMV_VF_F (-2.0f, vlen);
    add = VFMERGE_VFM (add, -1.0f, o0, vlen);
    RVV_DFADD2_VF2_VF
      (x_hi, x_lo, add, tmp_hi, tmp_lo, vlen);
    RVV_DFNORMALIZE_VF2 (tmp_hi, tmp_lo, tmp_hi, tmp_lo, vlen);
    VFLOAT t2 = tmp_hi;
    t = VMERGE_VVM_F (t2, t1, o2, vlen);

    u = RVV_LIBMVEC_IMPL_NAME (tgammaf_select_three, LMUL)
      (o2, o0, RVV_TGAMMAF_CLEAN_GAMMA_POLY_0_0_F,
       RVV_GAMMA_O0_POLY0_F,
       RVV_GAMMA_O1_POLY0_F, vlen);
    u = __riscv_vfmadd (u, t, RVV_LIBMVEC_IMPL_NAME (tgammaf_select_three, LMUL)
      (o2, o0, RVV_TGAMMAF_CLEAN_GAMMA_POLY_1_0_F,
       RVV_GAMMA_O0_POLY1_F,
       RVV_GAMMA_O1_POLY1_F, vlen), vlen);
    u = __riscv_vfmadd (u, t, RVV_LIBMVEC_IMPL_NAME (tgammaf_select_three, LMUL)
      (o2, o0, RVV_TGAMMAF_CLEAN_GAMMA_POLY_2_0_F,
       RVV_GAMMA_O0_POLY2_F,
       RVV_GAMMA_O1_POLY2_F, vlen), vlen);
    u = __riscv_vfmadd (u, t, RVV_LIBMVEC_IMPL_NAME (tgammaf_select_three, LMUL)
      (o2, o0, RVV_TGAMMAF_CLEAN_GAMMA_POLY_3_0_F,
       RVV_GAMMA_O0_POLY3_F,
       RVV_GAMMA_O1_POLY3_F, vlen), vlen);
    u = __riscv_vfmadd (u, t, RVV_LIBMVEC_IMPL_NAME (tgammaf_select_three, LMUL)
      (o2, o0, RVV_TGAMMAF_CLEAN_GAMMA_POLY_4_0_F,
       RVV_GAMMA_O0_POLY4_F,
       RVV_GAMMA_O1_POLY4_F, vlen), vlen);
    u = __riscv_vfmadd (u, t, RVV_LIBMVEC_IMPL_NAME (tgammaf_select_three, LMUL)
      (o2, o0, RVV_TGAMMAF_CLEAN_GAMMA_POLY_5_0_F,
       RVV_GAMMA_O0_POLY5_F,
       RVV_GAMMA_O1_POLY5_F, vlen), vlen);
    u = __riscv_vfmadd (u, t, RVV_LIBMVEC_IMPL_NAME (tgammaf_select_three, LMUL)
      (o2, o0, RVV_TGAMMAF_CLEAN_GAMMA_POLY_6_0_F,
       RVV_GAMMA_O0_POLY6_F,
       RVV_GAMMA_O1_POLY6_F, vlen), vlen);
    u = __riscv_vfmadd (u, t, RVV_LIBMVEC_IMPL_NAME (tgammaf_select_three, LMUL)
      (o2, o0, RVV_TGAMMAF_CLEAN_GAMMA_POLY_7_0_F,
       RVV_GAMMA_O0_POLY7_F,
       RVV_GAMMA_O1_POLY7_F, vlen), vlen);
    u = __riscv_vfmadd (u, t, RVV_LIBMVEC_IMPL_NAME (tgammaf_select_three, LMUL)
      (o2, o0, RVV_TGAMMAF_CLEAN_GAMMA_POLY_8_0_F,
       RVV_GAMMA_O0_POLY8_F,
       RVV_GAMMA_O1_POLY8_F, vlen), vlen);

    VFLOAT logx_hi, logx_lo;
    /* Log pair for the gamma reduction.  */
    {
      VFLOAT input_d_hi = x_hi;

      VFLOAT scaled = __riscv_vfmul
        (input_d_hi, RVV_TGAMMAF_CLEAN_LOG_SCALE_F, vlen);
      VINT e = __riscv_vsra (F_AS_I_F (scaled), MAN_LEN_F, vlen);
      e = __riscv_vsub (e, EXP_BIAS_F, vlen);

      VINT neg_e = __riscv_vneg (e, vlen);
      VINT scale_bits
          = __riscv_vsll (__riscv_vadd (neg_e, EXP_BIAS_F, vlen), MAN_LEN_F, vlen);
      VFLOAT scale = I_AS_F_F (scale_bits);

      VFLOAT m_hi, m_lo;
      DFSCALE_VF2_VF2_S (input_d_hi, x_lo, 1.0f, m_hi, m_lo, vlen);
      m_hi = __riscv_vfmul (m_hi, scale, vlen);
      m_lo = __riscv_vfmul (m_lo, scale, vlen);

      VFLOAT num_hi, num_lo;
      DFADD2_VF2_VF_S (m_hi, m_lo, -1.0f, num_hi, num_lo, vlen);
      VFLOAT den_hi, den_lo;
      DFADD2_VF2_VF_S (m_hi, m_lo, 1.0f, den_hi, den_lo, vlen);

      VFLOAT x_hi, x_lo;
      RVV_LIBMVEC_IMPL_NAME (tgammaf_divide_pairs, LMUL)
        (num_hi, num_lo, den_hi, den_lo, &x_hi, &x_lo, vlen);

      VFLOAT x2_hi, x2_lo;
      DFSQU_VF2_VF2 (x_hi, x_lo, x2_hi, x2_lo, vlen);

      VFLOAT poly = VFMV_VF_F (RVV_LOGK2F_POLY0_F, vlen);
      poly = __riscv_vfmadd
        (poly, x2_hi, VFMV_VF_F (RVV_LOGK2F_POLY1_F, vlen), vlen);
      poly = __riscv_vfmadd
        (poly, x2_hi, VFMV_VF_F (RVV_LOGK2F_POLY2_F, vlen), vlen);
      poly = __riscv_vfmadd
        (poly, x2_hi, VFMV_VF_F (RVV_LOGK2F_POLY3_F, vlen), vlen);

      VFLOAT e_flt = __riscv_vfcvt_f (e, vlen);
      VFLOAT s_hi = __riscv_vfmul
        (e_flt, RVV_LN2_HI_F, vlen);
      VFLOAT s_lo = __riscv_vfmul
        (e_flt, RVV_LN2_LO_F, vlen);

      VFLOAT two_x_hi, two_x_lo;
      DFSCALE_VF2_VF2_S (x_hi, x_lo, 2.0f, two_x_hi, two_x_lo, vlen);

      /* Preserve SLEEF dfadd_vf2_vf2's sequential low-part association.  */
      VFLOAT sum_hi = __riscv_vfadd (s_hi, two_x_hi, vlen);
      VFLOAT sum_lo = __riscv_vfadd (__riscv_vfsub (s_hi, sum_hi, vlen),
                                     two_x_hi, vlen);
      sum_lo = __riscv_vfadd (sum_lo, s_lo, vlen);
      sum_lo = __riscv_vfadd (sum_lo, two_x_lo, vlen);

      VFLOAT x2x_hi, x2x_lo;
      DFMUL_VF2_VF2_VF2 (x2_hi, x2_lo, x_hi, x_lo, x2x_hi, x2x_lo, vlen);
      VFLOAT term_hi, term_lo;
      DFMUL_VF2_VF2_VF (x2x_hi, x2x_lo, poly, term_hi, term_lo, vlen);

      DFADD_VF2_VF2_VF2
        (sum_hi, sum_lo, term_hi, term_lo, logx_hi, logx_lo, vlen);
    }
    VFLOAT xm_hi, xm_lo;
    DFADD2_VF2_VF_S (x_hi, x_lo, -0.5f, xm_hi, xm_lo, vlen);
    DFMUL_VF2_VF2_VF2 (xm_hi, xm_lo, logx_hi, logx_lo, y_hi, y_lo, vlen);
    RVV_DFADD2_VF2_VF2
      (y_hi, y_lo, __riscv_vfneg (x_hi, vlen),
       __riscv_vfneg (x_lo, vlen), y_hi, y_lo, vlen);
    VFLOAT logsqrt2pi_hi = VFMV_VF_F
      ((float) RVV_TGAMMAF_LOG_SQRT_2PI_D, vlen);
    VFLOAT logsqrt2pi_lo = VFMV_VF_F
      ((float) (RVV_TGAMMAF_LOG_SQRT_2PI_D
                - (double) (float) RVV_TGAMMAF_LOG_SQRT_2PI_D), vlen);
    RVV_DFADD2_VF2_VF2
      (y_hi, y_lo, logsqrt2pi_hi, logsqrt2pi_lo, y_hi, y_lo, vlen);

    VFLOAT ut_hi, ut_lo;
    RVV_DFMUL_VF_VF (u, t, ut_hi, ut_lo, vlen);
    VFLOAT c = RVV_LIBMVEC_IMPL_NAME (tgammaf_select, LMUL)
      (o0, RVV_GAMMA_C_0_0_F,
       RVV_GAMMA_C_0_1_F, vlen);
    RVV_DFADD2_VF2_VF (ut_hi, ut_lo, c, z_hi, z_lo, vlen);

    DFMUL_VF2_VF2_VF (z_hi, z_lo, t, z_hi, z_lo, vlen);
    c = RVV_LIBMVEC_IMPL_NAME (tgammaf_select, LMUL)
      (o0, RVV_GAMMA_C_1_0_F,
       RVV_GAMMA_C_1_1_F, vlen);
    RVV_DFADD2_VF2_VF (z_hi, z_lo, c, z_hi, z_lo, vlen);

    DFMUL_VF2_VF2_VF (z_hi, z_lo, t, z_hi, z_lo, vlen);
    c = RVV_LIBMVEC_IMPL_NAME (tgammaf_select, LMUL)
      (o0, RVV_GAMMA_C_2_0_F,
       RVV_GAMMA_C_2_1_F, vlen);
    RVV_DFADD2_VF2_VF (z_hi, z_lo, c, z_hi, z_lo, vlen);

    DFMUL_VF2_VF2_VF (z_hi, z_lo, t, z_hi, z_lo, vlen);
    clc_hi = VMERGE_VVM_F (z_hi, y_hi, o2, vlen);
    clc_lo = VMERGE_VVM_F (z_lo, y_lo, o2, vlen);

    VFLOAT one_ut_hi, one_ut_lo;
    DFADD2_VF2_VF_S (ut_hi, ut_lo, 1.0f, one_ut_hi, one_ut_lo, vlen);
    clld_hi = VMERGE_VVM_F (clld_hi, one_ut_hi, o2, vlen);
    clld_lo = VMERGE_VVM_F (clld_lo, one_ut_lo, o2, vlen);

    VFLOAT logpi_hi = VFMV_VF_F
      ((float) RVV_TGAMMAF_LOG_PI_D, vlen);
    VFLOAT logpi_lo = VFMV_VF_F
      ((float) (RVV_TGAMMAF_LOG_PI_D
                - (double) (float) RVV_TGAMMAF_LOG_PI_D), vlen);

    VFLOAT clc_ref_hi, clc_ref_lo;
    RVV_DFADD2_VF2_VF2
      (logpi_hi, logpi_lo, __riscv_vfneg (clc_hi, vlen),
       __riscv_vfneg (clc_lo, vlen), clc_ref_hi, clc_ref_lo, vlen);
    clc_hi = VMERGE_VVM_F (clc_hi, clc_ref_hi, oref, vlen);
    clc_lo = VMERGE_VVM_F (clc_lo, clc_ref_lo, oref, vlen);

    VFLOAT ysave_hi = clln_hi;
    VFLOAT ysave_lo = clln_lo;
    clln_hi = VMERGE_VVM_F (clld_hi, clln_hi, oref, vlen);
    clln_lo = VMERGE_VVM_F (clld_lo, clln_lo, oref, vlen);
    VFLOAT xsin_hi = VFMV_VF_F (0.0f, vlen);
    VFLOAT xsin_lo = VFMV_VF_F (0.0f, vlen);
    if (__riscv_vcpop (oref, vlen) > 0)
      {
        VFLOAT a_ref = VFMERGE_VFM (vx_core, fp_posZero_f, VMNOT (oref, vlen), vlen);
        VFLOAT u4096 = __riscv_vfmul
          (a_ref, RVV_TGAMMAF_SIN_SCALE_F, vlen);
        VINT k = RVV_LIBMVEC_IMPL_NAME (tgammaf_truncate_rtz, LMUL) (u4096, vlen);
        VFLOAT kf = __riscv_vfcvt_f (k, vlen);
        VFLOAT t_rem = __riscv_vfsub
          (a_ref, __riscv_vfmul
             (kf, RVV_TGAMMAF_SIN_UNSCALE_F, vlen), vlen);
        VFLOAT sin_hi, sin_lo;
        /* Reflection sine pair, evaluated only on sanitized reflection lanes.  */
        {
          VFLOAT u = __riscv_vfmul (t_rem, 4.0f, vlen);
          VINT q = RVV_LIBMVEC_IMPL_NAME (tgammaf_truncate_rtz, LMUL) (u, vlen);

          VUINT q_u = I_AS_U_F (q);
          VUINT qsign = __riscv_vsrl (q_u, 31, vlen);
          VUINT qsign_x1 = VXOR_VV (qsign, VMVU_VX_F (1, vlen), vlen);
          q = __riscv_vadd (q, U_AS_I_F (qsign_x1), vlen);
          q = __riscv_vand (q, VMVI_VX_F (~1, vlen), vlen);

          VINT q_and2 = __riscv_vand (q, 2, vlen);
          VBOOL o = __riscv_vmseq (q_and2, VMVI_VX_F (2, vlen), vlen);

          VFLOAT qf = __riscv_vfcvt_f (q, vlen);
          VFLOAT s = __riscv_vfsub (u, qf, vlen);
          VFLOAT t = s;
          s = __riscv_vfmul (s, s, vlen);

          VFLOAT s2_hi, s2_lo;
          RVV_DFMUL_VF_VF (t, t, s2_hi, s2_lo, vlen);

          VFLOAT uu = RVV_LIBMVEC_IMPL_NAME (tgammaf_select, LMUL)
            (o, RVV_TRIGPI_POLY_SIN0_F,
             RVV_TRIGPI_POLY_COS0_F, vlen);
          uu = __riscv_vfmadd
            (uu, s, RVV_LIBMVEC_IMPL_NAME (tgammaf_select, LMUL)
               (o, RVV_TRIGPI_POLY_SIN1_F,
                RVV_TRIGPI_POLY_COS1_F, vlen), vlen);
          uu = __riscv_vfmadd
            (uu, s, RVV_LIBMVEC_IMPL_NAME (tgammaf_select, LMUL)
               (o, RVV_TRIGPI_POLY_SIN2_F,
                RVV_TRIGPI_POLY_COS2_F, vlen), vlen);

          VFLOAT x_hi, x_lo;
          VFLOAT tmp_hi, tmp_lo;
          RVV_DFMUL_VF_VF (uu, s, tmp_hi, tmp_lo, vlen);
          VFLOAT c_hi, c_lo;
          RVV_LIBMVEC_IMPL_NAME (tgammaf_select_pair, LMUL)
            (o, RVV_TRIGPI_DF_FIRST_SIN_HI_F,
             RVV_TRIGPI_DF_FIRST_SIN_LO_F,
             RVV_TRIGPI_DF_FIRST_COS_HI_F,
             RVV_TRIGPI_DF_FIRST_COS_LO_F,
             &c_hi, &c_lo, vlen);
          RVV_DFADD2_VF2_VF2 (tmp_hi, tmp_lo, c_hi, c_lo, x_hi, x_lo, vlen);

          VFLOAT y_hi, y_lo;
          DFMUL_VF2_VF2_VF2 (s2_hi, s2_lo, x_hi, x_lo, tmp_hi, tmp_lo, vlen);
          RVV_LIBMVEC_IMPL_NAME (tgammaf_select_pair, LMUL)
            (o, RVV_TRIGPI_DF_SECOND_SIN_HI_F,
             RVV_TRIGPI_DF_SECOND_SIN_LO_F,
             RVV_TRIGPI_DF_SECOND_COS_HI_F,
             RVV_TRIGPI_DF_SECOND_COS_LO_F,
             &c_hi, &c_lo, vlen);
          RVV_DFADD2_VF2_VF2 (tmp_hi, tmp_lo, c_hi, c_lo, y_hi, y_lo, vlen);

          VFLOAT m_hi = VMERGE_VVM_F (t, s2_hi, o, vlen);
          VFLOAT m_lo = VMERGE_VVM_F (VFMV_VF_F (0.0f, vlen), s2_lo, o, vlen);
          DFMUL_VF2_VF2_VF2 (y_hi, y_lo, m_hi, m_lo, x_hi, x_lo, vlen);

          VFLOAT x1_hi, x1_lo;
          DFADD2_VF2_VF_S (x_hi, x_lo, 1.0f, x1_hi, x1_lo, vlen);
          x_hi = VMERGE_VVM_F (x_hi, x1_hi, o, vlen);
          x_lo = VMERGE_VVM_F (x_lo, x1_lo, o, vlen);

          VINT q_and4 = __riscv_vand (q, 4, vlen);
          VBOOL flip = __riscv_vmseq (q_and4, VMVI_VX_F (4, vlen), vlen);
          VINT flip_bits
              = VMERGE_VVM_I (VMVI_VX_F (0, vlen), VMVI_VX_F (0x80000000, vlen),
                              flip, vlen);
          VFLOAT flip_f = I_AS_F_F (flip_bits);
          x_hi = __riscv_vfsgnjx (x_hi, flip_f, vlen);
          x_lo = __riscv_vfsgnjx (x_lo, flip_f, vlen);

          sin_hi = x_hi;
          sin_lo = x_lo;
        }
        DFMUL_VF2_VF2_VF2
          (clld_hi, clld_lo, sin_hi, sin_lo, xsin_hi, xsin_lo, vlen);
      }

    clld_hi = VMERGE_VVM_F (ysave_hi, xsin_hi, oref, vlen);
    clld_lo = VMERGE_VVM_F (ysave_lo, xsin_lo, oref, vlen);
    RVV_LIBMVEC_IMPL_NAME (tgammaf_divide_pairs, LMUL)
      (clln_hi, clln_lo, clld_hi, clld_lo, &b_hi, &b_lo, vlen);
  }

  VFLOAT e_hi, e_lo;
  RVV_LIBMVEC_IMPL_NAME (tgammaf_exp_pair, LMUL)
    (clc_hi, clc_lo, &e_hi, &e_lo, vlen);

  VFLOAT y_hi, y_lo;
  DFMUL_VF2_VF2_VF2 (e_hi, e_lo, b_hi, b_lo, y_hi, y_lo, vlen);
  /* Compensated summation improves correct rounding in the subnormal tail
     where y_hi and y_lo can have similar magnitude.  */
  VFLOAT sum = __riscv_vfadd (y_hi, y_lo, vlen);
  VFLOAT err = __riscv_vfadd (__riscv_vfsub (y_hi, sum, vlen), y_lo, vlen);
  vy = __riscv_vfadd (sum, err, vlen);

  /* Special-case policy: match SLEEF xtgammaf_u1.  */
  VUINT yclass = __riscv_vfclass (vy, vlen);

  /* Fix-up: when the unscaled exp(clc) falls into the low bins, tiny relative
     errors can be amplified by the reflection denominator. Recompute a scaled
     value in the normal range and scale it back in one rounded operation.  */
  VBOOL y_is_denorm, y_is_zero;
  IDENTIFY_F (yclass, class_Denorm, y_is_denorm, vlen);
  IDENTIFY_F (yclass, class_Zero, y_is_zero, vlen);
  VBOOL y_tiny
      = __riscv_vmflt (__riscv_vfabs (vy, vlen),
                       RVV_TGAMMAF_CLEAN_FIXUP_THRESHOLD_F, vlen);
  /* The reflection factor can make the final result normal even when
     exp(clc) has already lost low bits before multiplication.  */
  VBOOL exp_tiny
      = __riscv_vmflt (__riscv_vfabs (e_hi, vlen),
                       RVV_TGAMMAF_CLEAN_FIXUP_THRESHOLD_F, vlen);
  VBOOL y_needs_fixup = VMOR (VMOR (y_is_denorm, y_is_zero, vlen),
                              VMOR (y_tiny, exp_tiny, vlen), vlen);
  y_needs_fixup = __riscv_vmand (y_needs_fixup, main_args, vlen);
  if (__riscv_vcpop (y_needs_fixup, vlen) > 0)
    {
      /* Scale by 2^S without leaving the normal range: exp(clc + S*ln2) * b
         == tgamma(x) * 2^S, then scale the result back in one final rounded
         vector operation.  */
      const double shift = RVV_TGAMMAF_CLEAN_FIXUP_SHIFT_D; /* 80*ln2 */
      VFLOAT shift_hi = VFMV_VF_F ((float) shift, vlen);
      VFLOAT shift_lo = VFMV_VF_F ((float) (shift - (double) (float) shift),
                                     vlen);

      /* Compute clc + shift only on denorm lanes; others use 0 to avoid
         spurious exceptions/flags.  */
      VFLOAT clc_m_hi = VFMERGE_VFM (clc_hi, fp_posZero_f,
                                      VMNOT (y_needs_fixup, vlen), vlen);
      VFLOAT clc_m_lo = VFMERGE_VFM (clc_lo, fp_posZero_f,
                                      VMNOT (y_needs_fixup, vlen), vlen);
      VFLOAT tmp_hi, tmp_lo;
      RVV_DFADD2_VF2_VF2 (clc_m_hi, clc_m_lo, shift_hi, shift_lo, tmp_hi,
                          tmp_lo, vlen);
      VFLOAT clc_s_hi = VFMV_VF_F (0.0f, vlen);
      VFLOAT clc_s_lo = VFMV_VF_F (0.0f, vlen);
      clc_s_hi = VMERGE_VVM_F (clc_s_hi, tmp_hi, y_needs_fixup, vlen);
      clc_s_lo = VMERGE_VVM_F (clc_s_lo, tmp_lo, y_needs_fixup, vlen);

      VFLOAT e_s_hi, e_s_lo;
      RVV_LIBMVEC_IMPL_NAME (tgammaf_exp_pair, LMUL)
        (clc_s_hi, clc_s_lo, &e_s_hi, &e_s_lo, vlen);

      VFLOAT b_m_hi = VFMERGE_VFM (b_hi, fp_posZero_f,
                                    VMNOT (y_needs_fixup, vlen), vlen);
      VFLOAT b_m_lo = VFMERGE_VFM (b_lo, fp_posZero_f,
                                    VMNOT (y_needs_fixup, vlen), vlen);

      VFLOAT ys_hi, ys_lo;
      DFMUL_VF2_VF2_VF2 (e_s_hi, e_s_lo, b_m_hi, b_m_lo, ys_hi, ys_lo, vlen);
      VFLOAT ys_sum = __riscv_vfadd (ys_hi, ys_lo, vlen);
      VFLOAT ys_err = __riscv_vfadd (
          __riscv_vfsub (ys_hi, ys_sum, vlen), ys_lo, vlen);
      VFLOAT ys = __riscv_vfadd (ys_sum, ys_err, vlen);

      VFLOAT vy_scaled = __riscv_vfmul
        (ys, RVV_TGAMMAF_CLEAN_FIXUP_SCALE_F, vlen);

      vy = VMERGE_VVM_F (vy, vy_scaled, y_needs_fixup, vlen);
      yclass = __riscv_vfclass (vy, vlen);
    }

  /* For negative non-integer inputs, sign(gamma(x)) alternates by interval:
     gamma(x) is negative when trunc(x) is even, positive when it is odd.
     Reapply that sign only on zero/subnormal fixup lanes so underflow signs
     do not depend on tiny reflection-rounding noise.  */
  VBOOL neg_main_args = __riscv_vmand (x_is_neg, main_args, vlen);
  VBOOL sign_fixup = __riscv_vmand (neg_main_args, y_needs_fixup, vlen);
  VUINT ax_bits = F_AS_U_F (ax);
  VINT ax_exp = U_AS_I_F (__riscv_vand (__riscv_vsrl (ax_bits, MAN_LEN_F, vlen),
                                        0xffu, vlen));
  ax_exp = __riscv_vsub (ax_exp, EXP_BIAS_F, vlen);
  VBOOL ax_exp_lt_zero = __riscv_vmslt (ax_exp, 0, vlen);
  VBOOL ax_exp_ge_man = __riscv_vmsge (ax_exp, MAN_LEN_F, vlen);
  VBOOL ax_exp_out = VMOR (ax_exp_lt_zero, ax_exp_ge_man, vlen);
  VINT floor_lsb_shift = __riscv_vrsub (ax_exp, MAN_LEN_F, vlen);
  floor_lsb_shift = __riscv_vmerge (floor_lsb_shift, 0, ax_exp_out, vlen);
  VUINT significand = __riscv_vor (__riscv_vand (ax_bits, 0x7fffffu, vlen),
                                   0x800000u, vlen);
  VUINT floor_lsb
      = __riscv_vand (__riscv_vsrl (significand, I_AS_U_F (floor_lsb_shift),
                                    vlen),
                      1u, vlen);
  floor_lsb = __riscv_vmerge (floor_lsb, 0u, ax_exp_lt_zero, vlen);
  VBOOL floor_even = __riscv_vmseq (floor_lsb, VMVU_VX_F (0, vlen), vlen);
  VBOOL gamma_neg = __riscv_vmand (neg_main_args, floor_even, vlen);
  VUINT gamma_sign_u
      = __riscv_vmerge (VMVU_VX_F (0, vlen), 0x80000000u, gamma_neg, vlen);
  VFLOAT signed_vy = __riscv_vfsgnj (vy, U_AS_F_F (gamma_sign_u), vlen);
  vy = VMERGE_VVM_F (vy, signed_vy, sign_fixup, vlen);

  VBOOL y_is_nan;
  IDENTIFY_F (yclass, class_NaN, y_is_nan, vlen);

  /* mask1: (-Inf) OR (x < 0 && integer) OR (number && x < 0 && isnan(y))
     => NaN.  */
  VBOOL nan_out = VMOR (x_is_neginf, x_is_neg_int, vlen);
  VBOOL nan_neg_num = __riscv_vmand (x_is_number, x_is_neg, vlen);
  nan_neg_num = __riscv_vmand (nan_neg_num, y_is_nan, vlen);
  nan_out = VMOR (nan_out, nan_neg_num, vlen);
  vy = VMERGE_VVM_F (vy, VFMV_VF_F (fp_qNaN_f, vlen), nan_out, vlen);

  /* mask2: (x == +Inf || number) && (x >= -FLT_MIN) &&
              (x == 0 || x > 36 || isnan(y))
            => vmulsign(+Inf, x).  */
  /* Keep the late comparison on the sanitized operand as well.  The mask is
     only meaningful for numeric lanes, but comparing raw sNaN lanes here
     would still be an observable signaling operation before that mask is
     applied.  */
  VBOOL x_ge_neg_flt_min = __riscv_vmfge
    (vx_cmp, RVV_TGAMMAF_SOURCE_NEG_FLT_MIN_F, vlen);
  VBOOL condA = VMOR (x_is_posinf, x_is_number, vlen);
  VBOOL condB = VMOR (x_is_zero, x_gt_36, vlen);
  condB = VMOR (condB, y_is_nan, vlen);

  VBOOL inf_out = __riscv_vmand (condA, x_ge_neg_flt_min, vlen);
  inf_out = __riscv_vmand (inf_out, condB, vlen);
  VFLOAT inf_signed
      = VFSGNJ_VV (VFMV_VF_F (fp_posInf_f, vlen), vx_orig, vlen);
  vy = VMERGE_VVM_F (vy, inf_signed, inf_out, vlen);
  vy = VMERGE_VVM_F (vy, vy_special, front_special, vlen);

  RESTORE_FRM;
  return vy;
}
#undef RVV_TGAMMAF_CLEAN_GAMMA_POLY_0_0_F
#undef RVV_TGAMMAF_CLEAN_GAMMA_POLY_1_0_F
#undef RVV_TGAMMAF_CLEAN_GAMMA_POLY_2_0_F
#undef RVV_TGAMMAF_CLEAN_GAMMA_POLY_3_0_F
#undef RVV_TGAMMAF_CLEAN_GAMMA_POLY_4_0_F
#undef RVV_TGAMMAF_CLEAN_GAMMA_POLY_5_0_F
#undef RVV_TGAMMAF_CLEAN_GAMMA_POLY_6_0_F
#undef RVV_TGAMMAF_CLEAN_GAMMA_POLY_7_0_F
#undef RVV_TGAMMAF_CLEAN_GAMMA_POLY_8_0_F
#undef RVV_TGAMMAF_CLEAN_FIXUP_SHIFT_D
#undef RVV_TGAMMAF_CLEAN_LOG_SCALE_F
#undef RVV_TGAMMAF_CLEAN_FIXUP_THRESHOLD_F
#undef RVV_TGAMMAF_CLEAN_FIXUP_SCALE_F

#undef RVV_TGAMMAF_SOURCE_NEG_FLT_MIN_F
#undef RVV_TGAMMAF_SOURCE_X_GT_36_F

#undef LMUL
#undef SIMDLEN
