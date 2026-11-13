/* Single-precision vector erf function.
   erff(x) computes the error function

   Based on SLEEF xerff_u1 implementation.
   Uses two-range polynomial approximation with formula:
   erf(x) ~= sign(x) * (1 - 1/(1 + p(|x|))^16)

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
#define RVV_ERFF_POLY25_0_F -0.4360447008e-6f
#define RVV_ERFF_POLY25_1_F +0.6867515367e-5f
#define RVV_ERFF_POLY25_2_F -0.3045156700e-4f
#define RVV_ERFF_POLY25_3_F +0.9808536561e-4f
#define RVV_ERFF_POLY25_4_F +0.2395523916e-3f
#define RVV_ERFF_POLY25_5_F +0.1459901541e-3f
#define RVV_ERFF_POLY_GT_0_F -0.1130012848e-6f
#define RVV_ERFF_POLY_GT_1_F +0.4115272986e-5f
#define RVV_ERFF_POLY_GT_2_F -0.6928304356e-4f
#define RVV_ERFF_POLY_GT_3_F +0.7172692567e-3f
#define RVV_ERFF_POLY_GT_4_F -0.5131045356e-2f
#define RVV_ERFF_POLY_GT_5_F +0.2708637156e-1f
#define RVV_ERFF_DF25_0_0_F 0.0092883445322513580322f
#define RVV_ERFF_DF25_0_1_F -2.7863745897025330755e-11f
#define RVV_ERFF_DF25_1_0_F 0.042275499552488327026f
#define RVV_ERFF_DF25_1_1_F 1.3461399289988106057e-09f
#define RVV_ERFF_DF25_2_0_F 0.070523701608180999756f
#define RVV_ERFF_DF25_2_1_F -3.6616309318707365163e-09f
#define RVV_ERFF_DF_GT_0_0_F -0.11064319312572479248f
#define RVV_ERFF_DF_GT_0_1_F 3.7050452777225283007e-09f
#define RVV_ERFF_DF_GT_1_0_F -0.63192230463027954102f
#define RVV_ERFF_DF_GT_1_1_F -2.0200432585073177859e-08f
#define RVV_ERFF_DF_GT_2_0_F -1.1296638250350952148f
#define RVV_ERFF_DF_GT_2_1_F 2.5515120196453259252e-08f
#define RVV_ERFF_EXP_POLY_0_F 0.00136324646882712841033936f
#define RVV_ERFF_EXP_POLY_1_F 0.00836596917361021041870117f
#define RVV_ERFF_EXP_POLY_2_F 0.0416710823774337768554688f
#define RVV_ERFF_EXP_POLY_3_F 0.166665524244308471679688f
#define RVV_ERFF_EXP_POLY_4_F 0.499999850988388061523438f
#define RVV_ERFF_TWO_OVER_SQRT_PI_F -1.1283792257308959961f
#define RVV_ERFF_TWO_OVER_SQRT_PI_LO_F 5.8635383422197591097e-08f
#define RVV_ERFF_RANGE_SPLIT_F 2.5f
#define RVV_ERFF_SATURATION_THRESHOLD_F 6.0f

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

/* The error function erf is an odd function: erf(-x) = -erf(x)
   For x >= 6, erf(x) rounds to 1.0 in single precision
   Uses SLEEF's two-range polynomial approximation. */

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx_orig = x;
  VFLOAT vx, vy;

  SET_ROUNDTONEAREST;

  /* Handle Inf and NaN */
  VUINT vclass = __riscv_vfclass (vx_orig, vlen);
  VBOOL is_nan;
  VBOOL is_inf;
  IDENTIFY (vclass, class_NaN, is_nan, vlen);
  IDENTIFY (vclass, class_Inf, is_inf, vlen);
  VBOOL special_args = VMOR (is_nan, is_inf, vlen);
  VFLOAT inf_val = __riscv_vfsgnj (VFMV_VF (fp_posOne_f, vlen), vx_orig, vlen);
  VFLOAT nan_val = VFADD_VV_M (is_nan, vx_orig, vx_orig, vlen);

  /* Keep NaN and Inf lanes out of the range comparisons.  This is the
     classify -> prepare -> sanitize boundary of the vector EH path.  */
  VFLOAT class_input
      = VFMERGE_VFM (vx_orig, fp_posZero_f, special_args, vlen);
  VFLOAT abs_orig = __riscv_vfabs (class_input, vlen);
  VBOOL eq_0 = __riscv_vmfeq (abs_orig, fp_posZero_f, vlen);
  VBOOL ge_6 = __riscv_vmfge (abs_orig, RVV_ERFF_SATURATION_THRESHOLD_F,
                              vlen);
  VBOOL core_skip = VMOR (special_args, ge_6, vlen);
  core_skip = VMOR (core_skip, eq_0, vlen);
  VFLOAT vx_safe = VFMERGE_VFM (vx_orig, fp_posZero_f, core_skip, vlen);

  /* Work with |x| */
  vx = __riscv_vfabs (vx_safe, vlen);

  /* Determine which range: x <= 2.5 or x > 2.5 */
  VBOOL le_25 = __riscv_vmfle (vx, RVV_ERFF_RANGE_SPLIT_F, vlen);

  /* Compute x^2 */
  VFLOAT x2 = __riscv_vfmul (vx, vx, vlen);
  VFLOAT x4 = __riscv_vfmul (x2, x2, vlen);

  /* Use conditional selection for coefficients based on range */
  VFLOAT p5 = VFMERGE_VFM (VFMV_VF (RVV_ERFF_POLY_GT_0_F, vlen),
                           RVV_ERFF_POLY25_0_F, le_25, vlen);
  VFLOAT p4 = VFMERGE_VFM (VFMV_VF (RVV_ERFF_POLY_GT_1_F, vlen),
                           RVV_ERFF_POLY25_1_F, le_25, vlen);
  VFLOAT p3 = VFMERGE_VFM (VFMV_VF (RVV_ERFF_POLY_GT_2_F, vlen),
                           RVV_ERFF_POLY25_2_F, le_25, vlen);
  VFLOAT p2 = VFMERGE_VFM (VFMV_VF (RVV_ERFF_POLY_GT_3_F, vlen),
                           RVV_ERFF_POLY25_3_F, le_25, vlen);
  VFLOAT p1 = VFMERGE_VFM (VFMV_VF (RVV_ERFF_POLY_GT_4_F, vlen),
                           RVV_ERFF_POLY25_4_F, le_25, vlen);
  VFLOAT p0 = VFMERGE_VFM (VFMV_VF (RVV_ERFF_POLY_GT_5_F, vlen),
                           RVV_ERFF_POLY25_5_F, le_25, vlen);

  /* Estrin-style polynomial for t */
  VFLOAT poly2 = __riscv_vfmadd (vx, p5, p4, vlen);
  VFLOAT poly4 = __riscv_vfmadd (vx, p3, p2, vlen);
  poly4 = __riscv_vfmadd (x2, poly4, __riscv_vfmadd (vx, p1, p0, vlen), vlen);
  VFLOAT t = __riscv_vfmadd (x4, poly2, poly4, vlen);

  VFLOAT c2_hi = VFMERGE_VFM (VFMV_VF (RVV_ERFF_DF_GT_0_0_F, vlen),
                              RVV_ERFF_DF25_0_0_F, le_25, vlen);
  VFLOAT c2_lo = VFMERGE_VFM (VFMV_VF (RVV_ERFF_DF_GT_0_1_F, vlen),
                              RVV_ERFF_DF25_0_1_F, le_25, vlen);
  VFLOAT c1_hi = VFMERGE_VFM (VFMV_VF (RVV_ERFF_DF_GT_1_0_F, vlen),
                              RVV_ERFF_DF25_1_0_F, le_25, vlen);
  VFLOAT c1_lo = VFMERGE_VFM (VFMV_VF (RVV_ERFF_DF_GT_1_1_F, vlen),
                              RVV_ERFF_DF25_1_1_F, le_25, vlen);
  VFLOAT c0_hi = VFMERGE_VFM (VFMV_VF (RVV_ERFF_DF_GT_2_0_F, vlen),
                              RVV_ERFF_DF25_2_0_F, le_25, vlen);
  VFLOAT c0_lo = VFMERGE_VFM (VFMV_VF (RVV_ERFF_DF_GT_2_1_F, vlen),
                              RVV_ERFF_DF25_2_1_F, le_25, vlen);

  VFLOAT t2_hi, t2_lo;
  /* Evaluate the float-pair reconstruction polynomial.  */
  {
    VFLOAT x2 = VFMUL_VV (vx, vx, vlen);
    VFLOAT p1_hi, p1_lo;
    VFLOAT p0_hi, p0_lo;
    /* Evaluate the high-order linear term as a float pair.  */
    {
      VFLOAT t_hi, t_lo;
      DFMUL_VF2_VF2_VF (t, VFMV_VF (0.0f, vlen), vx, t_hi, t_lo, vlen);
      DFADD_VF2_VF2_VF2 (c2_hi, c2_lo, t_hi, t_lo, p1_hi, p1_lo, vlen);
    }
    /* Evaluate the low-order linear term as a float pair.  */
    {
      VFLOAT t_hi, t_lo;
      DFMUL_VF2_VF2_VF (c1_hi, c1_lo, vx, t_hi, t_lo, vlen);
      DFADD_VF2_VF2_VF2 (c0_hi, c0_lo, t_hi, t_lo, p0_hi, p0_lo, vlen);
    }
    VFLOAT t_hi, t_lo;
    DFMUL_VF2_VF2_VF (p1_hi, p1_lo, x2, t_hi, t_lo, vlen);
    DFADD_VF2_VF2_VF2 (p0_hi, p0_lo, t_hi, t_lo, t2_hi, t2_lo, vlen);
  }

  DFMUL_VF2_VF2_VF (t2_hi, t2_lo, vx, t2_hi, t2_lo, vlen);

  VFLOAT s2_hi, s2_lo;
  VFLOAT one = VFMV_VF (fp_posOne_f, vlen);
  DFADD_VF2_VF_VF2 (one, t2_hi, t2_lo, s2_hi, s2_lo, vlen);
  VFLOAT sq_hi, sq_lo;
  DFSQU_VF2_VF2 (s2_hi, s2_lo, sq_hi, sq_lo, vlen);
  s2_hi = sq_hi;
  s2_lo = sq_lo;
  DFSQU_VF2_VF2 (s2_hi, s2_lo, sq_hi, sq_lo, vlen);
  s2_hi = sq_hi;
  s2_lo = sq_lo;
  DFSQU_VF2_VF2 (s2_hi, s2_lo, sq_hi, sq_lo, vlen);
  s2_hi = sq_hi;
  s2_lo = sq_lo;
  DFSQU_VF2_VF2 (s2_hi, s2_lo, sq_hi, sq_lo, vlen);
  s2_hi = sq_hi;
  s2_lo = sq_lo;
  VFLOAT rec_hi, rec_lo;
  DFREC_VF2_VF2 (s2_hi, s2_lo, rec_hi, rec_lo, vlen);
  s2_hi = rec_hi;
  s2_lo = rec_lo;

  UINT nb_le_25 = __riscv_vcpop (le_25, vlen);
  if (nb_le_25 == vlen)
    {
      t2_hi = s2_hi;
      t2_lo = s2_lo;
    }
  else
    {
      /* Evaluate the exponential in this range.  */
      VFLOAT exp_val;
      {
        VFLOAT u = VFMUL_VV (VFADD_VV (t2_hi, t2_lo, vlen),
                             VFMV_VF (RVV_LN2_INV_F, vlen), vlen);
        VINT q = __riscv_vfcvt_x (u, vlen);
        VFLOAT q_flt = __riscv_vfcvt_f (q, vlen);

        VFLOAT s_hi, s_lo;
        VFLOAT tmp = VFMUL_VV (q_flt, VFMV_VF (-RVV_LN2_SPLIT_HI_F, vlen), vlen);
        RVV_DFADD2_VF2_VF (t2_hi, t2_lo, tmp, s_hi, s_lo, vlen);
        tmp = VFMUL_VV (q_flt, VFMV_VF (-RVV_LN2_SPLIT_LO_F, vlen), vlen);
        VFLOAT s_norm_hi, s_norm_lo;
        RVV_DFADD2_VF2_VF (s_hi, s_lo, tmp, s_norm_hi, s_norm_lo, vlen);
        RVV_DFNORMALIZE_VF2 (s_norm_hi, s_norm_lo, s_hi, s_lo, vlen);

        u = VFMV_VF (RVV_ERFF_EXP_POLY_0_F, vlen);
        u = VFMADD_VV (u, s_hi, VFMV_VF (RVV_ERFF_EXP_POLY_1_F, vlen), vlen);
        u = VFMADD_VV (u, s_hi, VFMV_VF (RVV_ERFF_EXP_POLY_2_F, vlen), vlen);
        u = VFMADD_VV (u, s_hi, VFMV_VF (RVV_ERFF_EXP_POLY_3_F, vlen), vlen);
        u = VFMADD_VV (u, s_hi, VFMV_VF (RVV_ERFF_EXP_POLY_4_F, vlen), vlen);

        VFLOAT s2_hi, s2_lo;
        DFSQU_VF2_VF2 (s_hi, s_lo, s2_hi, s2_lo, vlen);
        VFLOAT t_hi, t_lo;
        DFMUL_VF2_VF2_VF (s2_hi, s2_lo, u, t_hi, t_lo, vlen);
        VFLOAT sum_hi, sum_lo;
        DFADD_VF2_VF2_VF2 (s_hi, s_lo, t_hi, t_lo, sum_hi, sum_lo, vlen);
        t_hi = sum_hi;
        t_lo = sum_lo;
        VFLOAT one_hi, one_lo;
        DFADD_VF2_VF_VF2 (VFMV_VF (fp_posOne_f, vlen), t_hi, t_lo,
                          one_hi, one_lo, vlen);

        u = VFADD_VV (one_hi, one_lo, vlen);
        /* Apply the source split-exponent scaling in order.  */
        {
          VFLOAT input_x = u;
          VINT input_q = q;

          VINT m = __riscv_vsra (input_q, 31, vlen);
          VINT tmp = __riscv_vadd (m, input_q, vlen);
          tmp = __riscv_vsra (tmp, 6, vlen);
          tmp = __riscv_vsub (tmp, m, vlen);
          m = __riscv_vsll (tmp, 4, vlen);
          input_q = __riscv_vsub (input_q, __riscv_vsll (m, 2, vlen), vlen);

          m = __riscv_vadd (m, EXP_BIAS_F, vlen);
          VBOOL m_positive = __riscv_vmsgt (m, 0, vlen);
          m = __riscv_vmerge (VMVI_VX (0, vlen), m, m_positive, vlen);
          VBOOL m_too_large = __riscv_vmsgt (m, 0xff, vlen);
          m = __riscv_vmerge (m, 0xff, m_too_large, vlen);

          VFLOAT scale = I_AS_F (__riscv_vsll (m, MAN_LEN_F, vlen));
          input_x = VFMUL_VV (input_x, scale, vlen);
          input_x = VFMUL_VV (input_x, scale, vlen);
          input_x = VFMUL_VV (input_x, scale, vlen);
          input_x = VFMUL_VV (input_x, scale, vlen);

          scale = I_AS_F (__riscv_vsll
                          (__riscv_vadd (input_q, EXP_BIAS_F, vlen), MAN_LEN_F, vlen));
          u = VFMUL_VV (input_x, scale, vlen);
        }

        VBOOL underflow = __riscv_vmflt (t2_hi, RVV_EXPF_MIN_INPUT_F, vlen);
        u = VFMERGE_VFM (u, fp_posZero_f, underflow, vlen);
        exp_val = u;
      }
      t2_hi = VMERGE_VVM_F (exp_val, s2_hi, le_25, vlen);
      t2_lo = VMERGE_VVM_F (VFMV_VF (0.0f, vlen), s2_lo, le_25, vlen);
    }

  VFLOAT t3_hi, t3_lo;
  DFADD2_VF2_VF_S (t2_hi, t2_lo, -1.0f, t3_hi, t3_lo, vlen);
  t2_hi = t3_hi;
  t2_lo = t3_lo;

  /* For very small |x| < 1e-4, use erf(x) ≈ (2/sqrt(pi)) * x */
  VBOOL very_small = __riscv_vmflt (vx, RVV_ERFF_TINY_THRESHOLD_F, vlen);
  VFLOAT small_hi, small_lo;
  DFMUL_VF2_VF2_VF (VFMV_VF (RVV_ERFF_TWO_OVER_SQRT_PI_F, vlen),
                    VFMV_VF (RVV_ERFF_TWO_OVER_SQRT_PI_LO_F, vlen),
                    vx, small_hi, small_lo, vlen);
  t2_hi = VMERGE_VVM_F (t2_hi, small_hi, very_small, vlen);
  t2_lo = VMERGE_VVM_F (t2_lo, small_lo, very_small, vlen);

  vy = VFNEG_V (VFADD_VV (t2_hi, t2_lo, vlen), vlen);

  /* For x >= 6, return 1.0 */
  vy = VFMERGE_VFM (vy, fp_posOne_f, ge_6, vlen);

  /* For x == 0, return 0.0 */
  vy = VFMERGE_VFM (vy, fp_posZero_f, eq_0, vlen);

  /* Apply sign from original x */
  vy = __riscv_vfsgnj (vy, vx_orig, vlen);

  vy = VMERGE_VVM_F (vy, inf_val, is_inf, vlen);
  vy = VMERGE_VVM_F (vy, nan_val, is_nan, vlen);

  RESTORE_FRM;
  return vy;
}

#undef RVV_ERFF_POLY25_0_F
#undef RVV_ERFF_POLY25_1_F
#undef RVV_ERFF_POLY25_2_F
#undef RVV_ERFF_POLY25_3_F
#undef RVV_ERFF_POLY25_4_F
#undef RVV_ERFF_POLY25_5_F
#undef RVV_ERFF_POLY_GT_0_F
#undef RVV_ERFF_POLY_GT_1_F
#undef RVV_ERFF_POLY_GT_2_F
#undef RVV_ERFF_POLY_GT_3_F
#undef RVV_ERFF_POLY_GT_4_F
#undef RVV_ERFF_POLY_GT_5_F
#undef RVV_ERFF_DF25_0_0_F
#undef RVV_ERFF_DF25_0_1_F
#undef RVV_ERFF_DF25_1_0_F
#undef RVV_ERFF_DF25_1_1_F
#undef RVV_ERFF_DF25_2_0_F
#undef RVV_ERFF_DF25_2_1_F
#undef RVV_ERFF_DF_GT_0_0_F
#undef RVV_ERFF_DF_GT_0_1_F
#undef RVV_ERFF_DF_GT_1_0_F
#undef RVV_ERFF_DF_GT_1_1_F
#undef RVV_ERFF_DF_GT_2_0_F
#undef RVV_ERFF_DF_GT_2_1_F
#undef RVV_ERFF_EXP_POLY_0_F
#undef RVV_ERFF_EXP_POLY_1_F
#undef RVV_ERFF_EXP_POLY_2_F
#undef RVV_ERFF_EXP_POLY_3_F
#undef RVV_ERFF_EXP_POLY_4_F
#undef RVV_ERFF_TWO_OVER_SQRT_PI_F
#undef RVV_ERFF_TWO_OVER_SQRT_PI_LO_F
#undef RVV_ERFF_RANGE_SPLIT_F
#undef RVV_ERFF_SATURATION_THRESHOLD_F

#undef LMUL
#undef SIMDLEN
