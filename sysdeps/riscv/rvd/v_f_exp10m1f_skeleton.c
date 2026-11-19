/* Single-precision vector exp10m1f function.
   exp10m1f(x) computes 10^x - 1

   Implemented via expm1f(x * ln(10)) using a SLEEF-derived expm1f kernel.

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

/* Private reconstruction, polynomial and EH constants.  */
#define RVV_EXP10M1F_SOURCE_EXPM1_TINY_F 0x1.0p-24f
#define RVV_EXP10M1F_CLEAN_MIN_INPUT_F -0x1.e1a5e2p+2f
#define RVV_EXP10M1F_CLEAN_MAX_INPUT_F 0x1.344134p+5f
/* Shared float-float helpers live in v_math.h.  */

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx = x;
  VFLOAT vy;
  VBOOL special_args, overflow_x, underflow_x;

  SET_ROUNDTONEAREST;

  VFLOAT x_orig = vx;


  /* Handle NaN/Inf and range shortcuts (align with v_f_logf_skeleton style).  */
  VUINT vclass = __riscv_vfclass (x_orig, vlen);
  IDENTIFY (vclass, class_NaN | class_Inf, special_args, vlen);
  VFLOAT x_cmp = VFMERGE_VFM (x_orig, fp_posZero_f, special_args, vlen);
  VFLOAT abs_x = __riscv_vfabs (x_cmp, vlen);
  overflow_x = __riscv_vmfgt (x_cmp, RVV_EXP10M1F_CLEAN_MAX_INPUT_F, vlen);
  underflow_x = __riscv_vmflt (x_cmp, RVV_EXP10M1F_CLEAN_MIN_INPUT_F, vlen);
  VBOOL special_total = VMOR (special_args, VMOR (overflow_x, underflow_x, vlen), vlen);

  UINT nb_special_total = __riscv_vcpop (special_total, vlen);
  if (nb_special_total > 0)
    {
      /* Remove special lanes from core computation.  */
      vx = VFMERGE_VFM (vx, fp_posZero_f, special_total, vlen);
    }

  /* Scale x -> t = x * ln(10) in double-float to preserve accuracy when
     |x| is large (avoids large ULP error from rounding t to float early).  */
  VFLOAT ln10_hi = VFMV_VF (RVV_LN10_HI_F, vlen);
  VFLOAT ln10_lo = VFMV_VF (RVV_LN10_LO_F, vlen);
  VFLOAT t_hi, t_lo;
  DFMUL_VF2_VF2_VF (ln10_hi, ln10_lo, vx, t_hi, t_lo, vlen);

  /* Float-rounded t for classification and tiny/overflow/underflow checks.  */
  VFLOAT t_orig = VFADD_VV (t_hi, t_lo, vlen);

  /* expm1(t) = expk2f(t) - 1 using double-float arithmetic.  */
  VFLOAT exp_hi, exp_lo;
  VBOOL upper_scale;
  /* Evaluate exp(x*ln(10)) as a float pair.  */
  {
    VFLOAT input_d_hi = t_hi;

    /* Argument reduction: exp(d) = 2^q * exp(s) where |s| <= ln(2)/2.  */
    VFLOAT u = VFMUL_VF
      (VFADD_VV (input_d_hi, t_lo, vlen), RVV_LN2_INV_F, vlen);
    VINT q = __riscv_vfcvt_x (u, vlen);
    VFLOAT q_flt = __riscv_vfcvt_f (q, vlen);

    /* s = d - q * ln(2) using double-float arithmetic.  */
    VFLOAT s_hi, s_lo;
    VFLOAT tmp = VFMUL_VF (q_flt, -RVV_LN2_SPLIT_HI_F, vlen);
    RVV_DFADD2_VF2_VF (input_d_hi, t_lo, tmp, s_hi, s_lo, vlen);
    tmp = VFMUL_VF (q_flt, -RVV_LN2_SPLIT_LO_F, vlen);
    RVV_DFADD2_VF2_VF (s_hi, s_lo, tmp, s_hi, s_lo, vlen);

    /* Polynomial approximation for exp(s) - 1.  */
    u = VFMV_VF (RVV_EXPM1F_POLY0, vlen);
    u = VFMADD_VV
      (u, s_hi, VFMV_VF (RVV_EXPM1F_POLY1, vlen), vlen);
    u = VFMADD_VV
      (u, s_hi, VFMV_VF (RVV_EXPM1F_POLY2, vlen), vlen);
    u = VFMADD_VV
      (u, s_hi, VFMV_VF (RVV_EXPM1F_POLY3, vlen), vlen);

    /* t = s * u + 0.166666659414234244790680580464.  */
    VFLOAT t_hi, t_lo;
    DFMUL_VF2_VF2_VF (s_hi, s_lo, u, t_hi, t_lo, vlen);
    DFADD2_VF2_VF_S (t_hi, t_lo, RVV_EXPM1F_TAYLOR_C,
                     t_hi, t_lo, vlen);

    /* t = s * t + 0.5.  */
    VFLOAT tmp_hi, tmp_lo;
    DFMUL_VF2_VF2_VF2 (s_hi, s_lo, t_hi, t_lo, tmp_hi, tmp_lo, vlen);
    DFADD2_VF2_VF_S (tmp_hi, tmp_lo, 0.5f, t_hi, t_lo, vlen);

    /* t = s + s^2 * t.  */
    VFLOAT s2_hi, s2_lo;
    DFSQU_VF2_VF2 (s_hi, s_lo, s2_hi, s2_lo, vlen);
    DFMUL_VF2_VF2_VF2 (s2_hi, s2_lo, t_hi, t_lo, tmp_hi, tmp_lo, vlen);
    RVV_DFADD2_VF2_VF2 (s_hi, s_lo, tmp_hi, tmp_lo, t_hi, t_lo, vlen);

    /* t = 1 + t.  */
    DFADD2_VF2_VF_S (t_hi, t_lo, 1.0f, t_hi, t_lo, vlen);

    /* The unnormalized pair can have t_hi >= 1 while its sum is
       below 1.  Keep both components finite when q == 128, then restore
       the last factor of two after adding the pair and subtracting 1/2.  */
    upper_scale = __riscv_vmseq (q, 128, vlen);
    VINT scale_q = VMERGE_VXM_I (q, 127, upper_scale, vlen);
    FAST_LDEXP (t_hi, scale_q, vlen);
    FAST_LDEXP (t_lo, scale_q, vlen);

    /* Handle underflow: if d.x < -104, return 0.  */
    VBOOL underflow = __riscv_vmflt
      (input_d_hi, RVV_EXPF_MIN_INPUT_F, vlen);
    t_hi = __riscv_vfmerge (t_hi, fp_posZero, underflow, vlen);
    t_lo = __riscv_vfmerge (t_lo, fp_posZero, underflow, vlen);

    exp_hi = t_hi;
    exp_lo = t_lo;
  }
  VFLOAT y_hi, y_lo;
  VFLOAT subtract = VFMERGE_VFM
    (VFMV_VF (-1.0f, vlen), -0.5f, upper_scale, vlen);
  RVV_DFADD2_VF2_VF (exp_hi, exp_lo, subtract, y_hi, y_lo, vlen);
  vy = __riscv_vfadd (y_hi, y_lo, vlen);
  VFLOAT upper_y = VFMUL_VF_M (upper_scale, vy, 2.0f, vlen);
  vy = VMERGE_VVM_F (vy, upper_y, upper_scale, vlen);

  /* Use t for tiny inputs to avoid cancellation.  */
  VFLOAT abs_t = __riscv_vfabs (t_orig, vlen);
  VBOOL tiny = __riscv_vmflt
    (abs_t, RVV_EXP10M1F_SOURCE_EXPM1_TINY_F, vlen);
  vy = __riscv_vmerge (vy, t_orig, tiny, vlen);

  /* For subnormals and signed zero, exp10m1f(x) rounds to x * ln(10).  */
  VBOOL tiny_input = __riscv_vmflt
    (abs_x, RVV_FLT_MIN_F, vlen);
  if (__riscv_vcpop (tiny_input, vlen) > 0)
    {
      VFLOAT tiny_y = __riscv_vfmul
        (vx, RVV_LN10_HI_F, vlen);
      tiny_y = __riscv_vfmadd
        (vx, RVV_LN10_LO_F, tiny_y, vlen);
      vy = __riscv_vmerge (vy, tiny_y, tiny_input, vlen);
    }

  /* Handle overflow and -0.0; the negative tail is selected in x-domain.  */
  VBOOL overflow = __riscv_vmfgt
    (t_orig, RVV_EXPM1F_MAX, vlen);
  vy = __riscv_vfmerge (vy, fp_posInf_f, overflow, vlen);
  VBOOL negzero = __riscv_vmseq (F_AS_U_F (x_orig), VMVU_VX_F (0x80000000, vlen),
                                 vlen);
  vy = __riscv_vfmerge (vy, fp_negZero_f, negzero, vlen);

  /* Incorporate special results after the finite core.  Keep these merges in
     the destination vector instead of carrying a separate special-result
     vector across the core.  Besides shortening the live vector state, this
     avoids a GCC RVV LMUL spill/reload failure where the long-lived vector
     was reloaded as zero for m2/m4/m8.  The EH classification and sanitized
     core path remain unchanged.  */
  if (nb_special_total > 0)
    {
      VBOOL id_mask;

      /* +Inf or overflow -> +Inf.  */
      IDENTIFY (vclass, class_posInf, id_mask, vlen);
      vy = VFMERGE_VFM (vy, fp_posInf_f, id_mask, vlen);
      VFLOAT overflow_result = VFMUL_VF_M
        (overflow_x, VFMV_VF (0x1.0p127f, vlen), 0x1.0p127f, vlen);
      vy = VMERGE_VVM_F (vy, overflow_result, overflow_x, vlen);

      /* -Inf or underflow -> -1.  */
      IDENTIFY (vclass, class_negInf, id_mask, vlen);
      vy = VFMERGE_VFM (vy, fp_negOne_f, id_mask, vlen);
      VFLOAT negative_tail = VFADD_VF_M
        (underflow_x, VFMV_VF (fp_negOne_f, vlen), 0x1.0p-149f, vlen);
      vy = VMERGE_VVM_F (vy, negative_tail, underflow_x, vlen);

      /* NaNs: propagate via x + x.  */
      IDENTIFY (vclass, class_NaN, id_mask, vlen);
      VFLOAT nan_result = VFADD_VV_M (id_mask, x_orig, x_orig, vlen);
      vy = VMERGE_VVM_F (vy, nan_result, id_mask, vlen);
    }

  /* Once 10^x drops below half an ULP at 1.0f, exp10m1f(x) rounds to -1.  */
  VBOOL round_to_neg_one = __riscv_vmflt
    (x_cmp, RVV_EXP10M1F_CLEAN_MIN_INPUT_F, vlen);
  VBOOL finite_x = __riscv_vmnot (special_args, vlen);
  round_to_neg_one = __riscv_vmand (round_to_neg_one, finite_x, vlen);
  vy = __riscv_vfmerge (vy, fp_negOne_f, round_to_neg_one, vlen);

  RESTORE_FRM;
  return vy;
}
#undef RVV_EXP10M1F_SOURCE_EXPM1_TINY_F
#undef RVV_EXP10M1F_CLEAN_MIN_INPUT_F
#undef RVV_EXP10M1F_CLEAN_MAX_INPUT_F

#undef LMUL
#undef SIMDLEN
