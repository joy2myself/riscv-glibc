/* Double-precision vector tgamma function.
   tgamma(x) computes the gamma function.

   Based on RISC-V Vector Library for Math (rvvlm) implementation.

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
#include <float.h>

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

/* Private fixed-point coefficients.  The log polynomial is shared with
   lgamma in v_math.h, alongside the common DF and fixed-point primitives.  */

/* Approximate exp(R) by 1 + R + R^2*poly(R) */
#define RVV_TGAMMA_P_EXP0 0x400000000000004e
#define RVV_TGAMMA_P_EXP1 0x1555555555555b6e
#define RVV_TGAMMA_P_EXP2 0x555555555553378
#define RVV_TGAMMA_P_EXP3 0x1111111110ec10d
#define RVV_TGAMMA_P_EXP4 0x2d82d82d87a9b5
#define RVV_TGAMMA_P_EXP5 0x6806806ce6d6f
#define RVV_TGAMMA_P_EXP6 0xd00d00841fcf
#define RVV_TGAMMA_P_EXP7 0x171ddefda54b
#define RVV_TGAMMA_P_EXP8 0x24fcc01d627
#define RVV_TGAMMA_P_EXP9 0x35ed8bbd24
#define RVV_TGAMMA_P_EXP10 0x477745b6c

/* Approximate Stirling correction by P(t)/Q(t) */
#define RVV_TGAMMA_P_CORR0 0x599ecf7a9368327
#define RVV_TGAMMA_P_CORR1 0x120a4be8e3d8673d
#define RVV_TGAMMA_P_CORR2 0x2ab73aec63e90213
#define RVV_TGAMMA_P_CORR3 0x32f903e18454e088
#define RVV_TGAMMA_P_CORR4 0x29f463d533d0a4b5
#define RVV_TGAMMA_P_CORR5 0x1212989fdf61f6c1
#define RVV_TGAMMA_P_CORR6 0x48706d4f75a0491
#define RVV_TGAMMA_P_CORR7 0x5591439d2d51a6

#define RVV_TGAMMA_Q_CORR0 0x75e5053ce715a76
#define RVV_TGAMMA_Q_CORR1 0x171e2068d3ef7453
#define RVV_TGAMMA_Q_CORR2 0x363d736690f2373f
#define RVV_TGAMMA_Q_CORR3 0x3e793a1cc19bbc32
#define RVV_TGAMMA_Q_CORR4 0x31dc2fbf92ec978c
#define RVV_TGAMMA_Q_CORR5 0x138c2244d1c1e0b1
#define RVV_TGAMMA_Q_CORR6 0x450a7392d81c20f
#define RVV_TGAMMA_Q_CORR7 0x1ed9c605221435

/* Approximate sin(pi x)/pi as x + x^3 poly(x^2) */
#define RVV_TGAMMA_P_SIN0 -0x694699894c1f4ae7
#define RVV_TGAMMA_P_SIN1 0x33f396805788034f
#define RVV_TGAMMA_P_SIN2 -0xc3547239048c220
#define RVV_TGAMMA_P_SIN3 0x1ac6805cc1cecf4
#define RVV_TGAMMA_P_SIN4 -0x26702d2fd5a3e6
#define RVV_TGAMMA_P_SIN5 0x26e8d360232c6
#define RVV_TGAMMA_P_SIN6 -0x1d3e4d9787ba
#define RVV_TGAMMA_P_SIN7 0x107298fc107

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx, vx_orig, vx_input, vy, vy_special;
  VBOOL special_args;

  SET_ROUNDTONEAREST;

  vx = x;
  vx_input = x;
  vy_special = VFMV_VF (fp_posZero, vlen);

  /* Classify special lanes up front, following the log/logf skeleton style:
     +Inf stays +Inf, -Inf raises invalid via sNaN, NaNs propagate, zeros
     and tiny inputs use the reciprocal path, and the main kernel only sees
     sanitized positive inputs.  */
  VUINT expo_x
    = __riscv_vand (__riscv_vsrl (F_AS_U (vx), MAN_LEN, vlen), 0x7FF, vlen);
  VBOOL x_small = __riscv_vmsltu (expo_x, EXP_BIAS - 60, vlen);
  VBOOL x_inf_nan = __riscv_vmseq (expo_x, 0x7FF, vlen);
  special_args = __riscv_vmor (x_small, x_inf_nan, vlen);
  UINT nb_special_args = __riscv_vcpop (special_args, vlen);

  if (nb_special_args > 0)
    {
      VUINT vclass = __riscv_vfclass (vx, vlen);
      VBOOL x_neg_inf;
      IDENTIFY (vclass, class_negInf, x_neg_inf, vlen);
      vx = __riscv_vfmerge (vx, fp_sNaN, x_neg_inf, vlen);

      VFLOAT y_tmp = __riscv_vfadd (x_inf_nan, vx, vx, vlen);
      vy_special = __riscv_vmerge (vy_special, y_tmp, x_inf_nan, vlen);

      y_tmp = __riscv_vfrdiv (x_small, vx, fp_posOne, vlen);
      vy_special = __riscv_vmerge (vy_special, y_tmp, x_small, vlen);

      vx = __riscv_vfmerge (vx, fp_posOne, special_args, vlen);
    }
  vx_orig = vx;

  /* Negative integers are poles: return NaN (mpfr_gamma reference).  */
  VUINT x_u = F_AS_U (x);
  VUINT x_exp = __riscv_vand (__riscv_vsrl (x_u, MAN_LEN, vlen), 0x7FF, vlen);
  VBOOL x_is_InfNaN = __riscv_vmseq (x_exp, 0x7FF, vlen);
  VBOOL x_is_finite = __riscv_vmnot (x_is_InfNaN, vlen);

  /* For |x| >= 2^52 all finite binary64 values are integers.  */
  VBOOL x_abs_ge_2p52 = __riscv_vmsgeu (x_exp, EXP_BIAS + MAN_LEN, vlen);
  x_abs_ge_2p52 = __riscv_vmand (x_abs_ge_2p52, x_is_finite, vlen);

  VBOOL x_need_int_check = __riscv_vmnot (x_abs_ge_2p52, vlen);
  x_need_int_check = __riscv_vmand (x_need_int_check, x_is_finite, vlen);
  VFLOAT x_for_int = __riscv_vfmerge (x, fp_posZero, __riscv_vmnot (x_need_int_check, vlen), vlen);
  VINT x_i = __riscv_vfcvt_x (x_for_int, vlen);
  VFLOAT x_back = __riscv_vfcvt_f (x_i, vlen);
  VBOOL x_is_int = __riscv_vmfeq (x_back, x_for_int, vlen);
  x_is_int = __riscv_vmand (x_is_int, x_need_int_check, vlen);
  x_is_int = __riscv_vmor (x_is_int, x_abs_ge_2p52, vlen);

  /* Classify the sign without comparing NaNs.  A floating less-than
     comparison would raise invalid even for a quiet NaN.  */
  VBOOL x_lt_0_input = __riscv_vmslt (F_AS_I (x), 0, vlen);
  VUINT x_abs = __riscv_vand (x_u, 0x7fffffffffffffff, vlen);
  VBOOL x_is_zero = __riscv_vmseq (x_abs, 0, vlen);
  VBOOL x_neg_int = __riscv_vmand (x_lt_0_input, x_is_int, vlen);
  x_neg_int = __riscv_vmandn (x_neg_int, x_is_zero, vlen);
  if (__riscv_vcpop (x_neg_int, vlen) > 0)
    {
      /* Poles require both a quiet NaN result and the invalid flag.  */
      VFLOAT pole_input = VFMV_VF (fp_sNaN, vlen);
      VFLOAT pole_result
        = __riscv_vfadd (x_neg_int, pole_input, pole_input, vlen);
      vy_special = __riscv_vmerge (vy_special, pole_result, x_neg_int, vlen);
      special_args = __riscv_vmor (special_args, x_neg_int, vlen);
      vx = __riscv_vfmerge (vx, fp_posOne, x_neg_int, vlen);
      vx_orig = __riscv_vfmerge (vx_orig, fp_posOne, x_neg_int, vlen);
    }

  vx = __riscv_vfabs (vx, vlen);
  /* Only clamp for |x| >= 184. For very large negative |x| (non-integers),
     gamma(x) tends to 0, so clamping to 179.5 avoids mapping into an integer
     pole. But keeping values in [0, 184) improves accuracy near -180.  */
  VBOOL abs_ge_184 = __riscv_vmfge (vx, 0x1.7p+7, vlen);
  vx = __riscv_vfmerge (vx, 0x1.67p+7, abs_ge_184, vlen);
  vx_orig = __riscv_vfsgnj (vx, vx_orig, vlen);

  VFLOAT vx_hi = vx;
  VFLOAT vx_lo = VFMV_VF (fp_posZero, vlen);
  VBOOL x_lt_0 = __riscv_vmflt (vx_orig, fp_posZero, vlen);

  if (__riscv_vcpop (x_lt_0, vlen) > 0)
    {
      VFLOAT a_tmp_hi = __riscv_vfadd (vx_hi, fp_posOne, vlen);
      VFLOAT a_tmp_lo = __riscv_vfrsub (a_tmp_hi, fp_posOne, vlen);
      a_tmp_lo = __riscv_vfadd (a_tmp_lo, vx_hi, vlen);
      vx_hi = __riscv_vmerge (vx_hi, a_tmp_hi, x_lt_0, vlen);
      vx_lo = __riscv_vmerge (vx_lo, a_tmp_lo, x_lt_0, vlen);
    }

  VINT n, EXP;

  VINT XF = __riscv_vsll (VMVI_VX (1, vlen), 61, vlen);
  VINT XF_scale = VMVI_VX (61, vlen);

  VBOOL x_lt_2 = __riscv_vmflt (vx_hi, 0x1.0p1, vlen);

  if (__riscv_vcpop (x_lt_2, vlen) > 0)
    {
      VINT m = __riscv_vsra (F_AS_I (vx_hi), MAN_LEN, vlen);
      m = __riscv_vrsub (__riscv_vand (m, 0x7FF, vlen), EXP_BIAS, vlen);
      VINT XF_scale_1 = __riscv_vadd (m, 61, vlen);
      VINT scale_m = __riscv_vsll (
          __riscv_vadd (XF_scale_1, EXP_BIAS, vlen), MAN_LEN, vlen);
      VFLOAT x_tmp = __riscv_vfmul (vx_hi, I_AS_F (scale_m), vlen);
      VINT X = __riscv_vfcvt_x (x_tmp, vlen);
      x_tmp = __riscv_vfmul (vx_lo, I_AS_F (scale_m), vlen);
      X = __riscv_vadd (X, __riscv_vfcvt_x (x_tmp, vlen), vlen);
      VINT One_plus_X
          = __riscv_vadd (XF, __riscv_vsra (X, I_AS_U (m), vlen), vlen);
      VFLOAT b = VFMV_VF (fp_posZero, vlen);

      VBOOL x_ge_1 = __riscv_vmfge (vx_hi, fp_posOne, vlen);
      VBOOL cond = __riscv_vmand (x_lt_2, x_ge_1, vlen);
      XF_scale = __riscv_vmerge (XF_scale, XF_scale_1, cond, vlen);
      XF = __riscv_vmerge (XF, X, cond, vlen);
      b = __riscv_vfmerge (b, fp_posOne, cond, vlen);

      cond = __riscv_vmandn (x_lt_2, x_ge_1, vlen);
      X = __riscv_vsmul (X, One_plus_X, 1, vlen);
      XF_scale_1 = __riscv_vadd (m, 59, vlen);
      XF_scale = __riscv_vmerge (XF_scale, XF_scale_1, cond, vlen);
      XF = __riscv_vmerge (XF, X, cond, vlen);
      b = __riscv_vfmerge (b, 0x1.0p1, cond, vlen);

      x_tmp = __riscv_vfadd (b, vx_hi, vlen);
      VFLOAT x_tmp2 = __riscv_vfsub (b, x_tmp, vlen);
      x_tmp2 = __riscv_vfadd (x_tmp2, vx_hi, vlen);
      vx_hi = x_tmp;
      vx_lo = __riscv_vfadd (vx_lo, x_tmp2, vlen);
    }

  /* Compute (x/e)^(x-1/2) for the reduced argument.  */
  {
    VFLOAT y_hi, y_lo;
    /* Compute log(x/e) to 2^(-65) absolute accuracy.  */
    {
      VFLOAT x_in_hi = vx_hi;
      VFLOAT x_in_lo = vx_lo;
      VINT n = __riscv_vadd (
          __riscv_vsra (F_AS_I (x_in_hi), MAN_LEN - 8, vlen), 0x96, vlen);
      n = __riscv_vsub (__riscv_vsra (n, 8, vlen), EXP_BIAS, vlen);
      VFLOAT scale = I_AS_F (
          __riscv_vsll (__riscv_vrsub (n, EXP_BIAS, vlen), MAN_LEN, vlen));
      x_in_hi = __riscv_vfmul (x_in_hi, scale, vlen);
      x_in_lo = __riscv_vfmul (x_in_lo, scale, vlen);
      /* x is scaled, and log(x) is 2 atanh(w/2); w = 2(x-1)/(x+1) */

      VFLOAT numer, denom, denom_delta;
      numer = __riscv_vfsub (x_in_hi, fp_posOne, vlen);
      denom = __riscv_vfadd (x_in_hi, fp_posOne, vlen);
      denom_delta
          = __riscv_vfadd (__riscv_vfrsub (denom, fp_posOne, vlen),
                            x_in_hi, vlen);
      denom_delta = __riscv_vfadd (denom_delta, x_in_lo, vlen);
      VFLOAT w_hi, w_lo;
      ACC_DIV2_N2D2 (numer, x_in_lo, denom, denom_delta, w_hi, w_lo, vlen);
      /* w_hi + w_lo is at this point (x-1)/(x+1) */
      /* Next get 2(x-1)/(x+1) in Q64 fixed point */
      VINT W
          = __riscv_vfcvt_x (__riscv_vfmul (w_hi, 0x1.0p65, vlen), vlen);
      W = __riscv_vadd (
          W, __riscv_vfcvt_x (__riscv_vfmul (w_lo, 0x1.0p65, vlen), vlen),
          vlen);
      /* W is in Q64 because W is 2(x-1)/(x+1) */

      VFLOAT n_flt = __riscv_vfcvt_f (n, vlen);
      VINT W2 = __riscv_vsmul (W, W, 1, vlen);

      VINT P_right, P_left, W8;
      P_right = PSTEP_I_SRA (RVV_GAMMA_LOG_P6_I, RVV_GAMMA_LOG_P7_I, 4, W2,
                              vlen);
      P_right = PSTEP_I_SRA (RVV_GAMMA_LOG_P5_I, W2, 4, P_right, vlen);
      P_right = PSTEP_I_SRA (RVV_GAMMA_LOG_P4_I, W2, 4, P_right, vlen);
      P_left = PSTEP_I_SRA (RVV_GAMMA_LOG_P2_I, RVV_GAMMA_LOG_P3_I, 5, W2,
                             vlen);
      P_left = PSTEP_I_SRA (RVV_GAMMA_LOG_P1_I, W2, 4, P_left, vlen);
      P_left = PSTEP_I_SRA (RVV_GAMMA_LOG_P0_I, W2, 5, P_left, vlen);
      W8 = __riscv_vsmul (W2, W2, 1, vlen);
      W8 = __riscv_vsmul (W8, W8, 1, vlen);
      P_right = __riscv_vsmul (P_right, W8, 1, vlen);
      P_right = __riscv_vsra (P_right, 18, vlen);
      P_left = __riscv_vadd (P_left, P_right, vlen);

      VINT W3 = __riscv_vsmul (W2, W, 1, vlen);
      P_left = __riscv_vsmul (P_left, W3, 1, vlen);
      VFLOAT poly_hi = __riscv_vfcvt_f (P_left, vlen);
      P_left
          = __riscv_vsub (P_left, __riscv_vfcvt_x (poly_hi, vlen), vlen);
      VFLOAT poly_lo = __riscv_vfcvt_f (P_left, vlen);
      poly_hi = __riscv_vfmul (poly_hi, 0x1.0p-69, vlen);
      poly_lo = __riscv_vfmul (poly_lo, 0x1.0p-69, vlen);

      /* n*log(2) - 1 + w + poly is the desired result */
      VFLOAT A, B;
      A = __riscv_vfmul (n_flt, RVV_LOG2_HI_D, vlen);
      A = __riscv_vfsub (A, fp_posOne, vlen);
      w_hi = __riscv_vfadd (w_hi, w_hi, vlen);
      w_lo = __riscv_vfadd (w_lo, w_lo, vlen);
      FAST2SUM (A, w_hi, B, (y_lo), vlen);
      w_lo = __riscv_vfadd ((y_lo), w_lo, vlen);
      w_lo = __riscv_vfmacc (w_lo, RVV_LOG2_LO_D, n_flt, vlen);
      poly_lo = __riscv_vfadd (poly_lo, w_lo, vlen);
      FAST2SUM (B, poly_hi, (y_hi), (y_lo), vlen);
      (y_lo) = __riscv_vfadd ((y_lo), poly_lo, vlen);
    }
    VFLOAT x_m_half = __riscv_vfsub (vx_hi, 0x1.0p-1, vlen);
    VFLOAT z_hi, z_lo;
    PROD_X1Y1 (x_m_half, y_hi, z_hi, z_lo, vlen);
    z_lo = __riscv_vfmacc (z_lo, x_m_half, y_lo, vlen);
    z_lo = __riscv_vfmacc (z_lo, vx_lo, y_hi, vlen);
    /* Compute exp(z_hi + z_lo) as 2^n times EXP in Q62.  */
    {
      VFLOAT n_flt = __riscv_vfmul ((z_hi), 0x1.71547652b82fep+0, vlen);
      n = __riscv_vfcvt_x (n_flt, vlen);
      n_flt = __riscv_vfcvt_f (n, vlen);
      VFLOAT r_hi = __riscv_vfnmsub (n_flt, RVV_LOG2_HI_D, (z_hi),
                                      vlen);
      VFLOAT r_lo = __riscv_vfnmsub (n_flt, RVV_LOG2_LO_D, (z_lo),
                                      vlen);
      r_hi = __riscv_vfmul (r_hi, 0x1.0p63, vlen);
      r_lo = __riscv_vfmul (r_lo, 0x1.0p63, vlen);
      VINT R = __riscv_vfcvt_x (r_hi, vlen);
      R = __riscv_vadd (R, __riscv_vfcvt_x (r_lo, vlen), vlen);

      VINT P_right
          = PSTEP_I (RVV_TGAMMA_P_EXP5, R,
                     PSTEP_I (RVV_TGAMMA_P_EXP6, R,
                              PSTEP_I (RVV_TGAMMA_P_EXP7, R,
                                       PSTEP_I (RVV_TGAMMA_P_EXP8, R,
                                                PSTEP_I (RVV_TGAMMA_P_EXP9,
                                                         RVV_TGAMMA_P_EXP10,
                                                         R, vlen),
                                                vlen),
                                       vlen),
                              vlen),
                     vlen);
      VINT R_sq = __riscv_vsmul (R, R, 1, vlen);
      VINT R_to_5 = __riscv_vsmul (R_sq, R_sq, 1, vlen);
      R_to_5 = __riscv_vsmul (R_sq, R_sq, 1, vlen);
      R_to_5 = __riscv_vsmul (R_to_5, R, 1, vlen);
      VINT P_left
          = PSTEP_I (RVV_TGAMMA_P_EXP0, R,
                     PSTEP_I (RVV_TGAMMA_P_EXP1, R,
                              PSTEP_I (RVV_TGAMMA_P_EXP2, R,
                                       PSTEP_I (RVV_TGAMMA_P_EXP3,
                                                RVV_TGAMMA_P_EXP4, R, vlen),
                                       vlen),
                              vlen),
                     vlen);
      P_right = __riscv_vsmul (P_right, R_to_5, 1, vlen);
      P_left = __riscv_vadd (P_right, P_left, vlen);
      P_left = __riscv_vsmul (P_left, R_sq, 1, vlen);
      P_left = __riscv_vadd (P_left, R, vlen);
      EXP = __riscv_vsra (P_left, 1, vlen);
      INT ONE = (1LL) << 62;
      EXP = __riscv_vadd (EXP, ONE, vlen);
    }
  }

  VINT P_SC, Q_SC, Numer_tail, Denom_tail;
  /* Stirling correction P(t)/Q(t), with t = 1/x.  */
  {
    VFLOAT y_hi = __riscv_vfrdiv (vx_hi, fp_posOne, vlen);
    VFLOAT y_lo = VFMV_VF (fp_posOne, vlen);
    y_lo = __riscv_vfnmsub (vx_hi, y_hi, y_lo, vlen);
    y_lo = __riscv_vfnmsac (y_lo, vx_lo, y_hi, vlen);
    y_lo = __riscv_vfmul (y_hi, y_lo, vlen);
    y_hi = __riscv_vfmul (y_hi, 0x1.0p62, vlen);
    y_lo = __riscv_vfmul (y_lo, 0x1.0p62, vlen);
    VINT R = __riscv_vfcvt_x (y_hi, vlen);
    R = __riscv_vadd (R, __riscv_vfcvt_x (y_lo, vlen), vlen);
    P_SC = PSTEP_I_SLL (RVV_TGAMMA_P_CORR6, RVV_TGAMMA_P_CORR7, 1, R,
                           vlen);
    P_SC = PSTEP_I_SLL (RVV_TGAMMA_P_CORR5, R, 1, P_SC, vlen);
    P_SC = PSTEP_I_SLL (RVV_TGAMMA_P_CORR4, R, 1, P_SC, vlen);
    P_SC = PSTEP_I_SLL (RVV_TGAMMA_P_CORR3, R, 1, P_SC, vlen);
    P_SC = PSTEP_I_SLL (RVV_TGAMMA_P_CORR2, R, 1, P_SC, vlen);
    P_SC = PSTEP_I_SLL (RVV_TGAMMA_P_CORR1, R, 1, P_SC, vlen);
    P_SC = PSTEP_I_SLL (RVV_TGAMMA_P_CORR0, R, 1, P_SC, vlen);

    Q_SC = PSTEP_I_SLL (RVV_TGAMMA_Q_CORR6, RVV_TGAMMA_Q_CORR7, 1, R,
                           vlen);
    Q_SC = PSTEP_I_SLL (RVV_TGAMMA_Q_CORR5, R, 1, Q_SC, vlen);
    Q_SC = PSTEP_I_SLL (RVV_TGAMMA_Q_CORR4, R, 1, Q_SC, vlen);
    Q_SC = PSTEP_I_SLL (RVV_TGAMMA_Q_CORR3, R, 1, Q_SC, vlen);
    Q_SC = PSTEP_I_SLL (RVV_TGAMMA_Q_CORR2, R, 1, Q_SC, vlen);
    Q_SC = PSTEP_I_SLL (RVV_TGAMMA_Q_CORR1, R, 1, Q_SC, vlen);
    Q_SC = PSTEP_I_SLL (RVV_TGAMMA_Q_CORR0, R, 1, Q_SC, vlen);
  }

  VINT P = __riscv_vsmul (EXP, P_SC, 1, vlen);
  VINT Q = __riscv_vsmul (XF, Q_SC, 1, vlen);

  XF_scale = __riscv_vsub (XF_scale, 61, vlen);
  n = __riscv_vadd (n, XF_scale, vlen);

  VINT Numer = P;
  VINT Denom = Q;
  VINT vy_sign = VMVI_VX (0, vlen);

  if (__riscv_vcpop (x_lt_0, vlen) > 0)
    {
      Numer = __riscv_vmerge (Numer, Q, x_lt_0, vlen);
      Denom = __riscv_vmerge (Denom, P, x_lt_0, vlen);

      VINT P_SIN, SIN_scale, lsb;
      /* Only lanes with x_lt_0 should affect special-case state.  */
      VFLOAT x_sin = __riscv_vfmerge (vx_input, fp_posHalf,
				      __riscv_vmnot (x_lt_0, vlen), vlen);
      /* Reflection term sin(pi x)/pi, retaining the late pole update.  */
      {
        VFLOAT n_flt;
        lsb = __riscv_vfcvt_x (x_sin, vlen);
        n_flt = __riscv_vfcvt_f (lsb, vlen);
        VFLOAT r = __riscv_vfsub (x_sin, n_flt, vlen);
        VINT m = __riscv_vsra (F_AS_I (r), MAN_LEN, vlen);
        m = __riscv_vrsub (__riscv_vand (m, 0x7FF, vlen), EXP_BIAS, vlen);
        VFLOAT scale = I_AS_F (
            __riscv_vsll (__riscv_vadd (m, EXP_BIAS + 61, vlen), MAN_LEN,
                           vlen));
        VINT R
            = __riscv_vfcvt_x (__riscv_vfmul (r, scale, vlen), vlen);
        VFLOAT rsq = __riscv_vfmul (r, r, vlen);
        VFLOAT rsq_lo = __riscv_vfmsub (r, r, rsq, vlen);
        VINT Rsq
            = __riscv_vfcvt_x (__riscv_vfmul (rsq, 0x1.0p63, vlen), vlen);
        Rsq = __riscv_vadd (
            Rsq, __riscv_vfcvt_x (__riscv_vfmul (rsq_lo, 0x1.0p63, vlen),
                                  vlen),
            vlen);
        VINT P_right = PSTEP_I (
            RVV_TGAMMA_P_SIN4, Rsq,
            PSTEP_I (RVV_TGAMMA_P_SIN5, Rsq,
                     PSTEP_I (RVV_TGAMMA_P_SIN6, RVV_TGAMMA_P_SIN7, Rsq,
                              vlen),
                     vlen),
            vlen);
        VINT R8 = __riscv_vsmul (Rsq, Rsq, 1, vlen);
        R8 = __riscv_vsmul (R8, R8, 1, vlen);
        VINT P_left = PSTEP_I (
            RVV_TGAMMA_P_SIN0, Rsq,
            PSTEP_I (RVV_TGAMMA_P_SIN1, Rsq,
                     PSTEP_I (RVV_TGAMMA_P_SIN2, RVV_TGAMMA_P_SIN3, Rsq,
                              vlen),
                     vlen),
            vlen);
        P_right = __riscv_vsmul (P_right, R8, 1, vlen);
        P_left = __riscv_vadd (P_left, P_right, vlen);
        P_left = __riscv_vsmul (P_left, Rsq, 1, vlen);
        P_left = __riscv_vsmul (P_left, R, 1, vlen);
        P_SIN = __riscv_vadd (R, __riscv_vsll (P_left, 1, vlen), vlen);
        SIN_scale = __riscv_vadd (m, 61, vlen);
        /* Exact pole only when r==0 (negative integer).  */
        VBOOL pole = __riscv_vmfeq (r, fp_posZero, vlen);
        if (__riscv_vcpop (pole, vlen) > 0)
          {
            /* Gamma(x) has a pole at negative integers; mpfr_gamma reports NaN.  */
            VFLOAT nan_val = VFMV_VF (fp_sNaN, vlen);
            vy_special = __riscv_vmerge (vy_special, nan_val, pole, vlen);
            special_args = __riscv_vmor (special_args, pole, vlen);
            P_SIN = __riscv_vmerge (P_SIN, 0x8000, pole, vlen);
          }
      }

      vy_sign = __riscv_vmerge (vy_sign, lsb, x_lt_0, vlen);

      P_SIN = __riscv_vsmul (P_SIN, Denom, 1, vlen);
      Denom = __riscv_vmerge (Denom, P_SIN, x_lt_0, vlen);

      SIN_scale = __riscv_vsub (SIN_scale, 63, vlen);
      VINT n_prime = __riscv_vrsub (n, 0, vlen);
      n_prime = __riscv_vadd (n_prime, SIN_scale, vlen);
      n = __riscv_vmerge (n, n_prime, x_lt_0, vlen);
    }

  VFLOAT numer_hi, numer_lo, denom_hi, denom_lo;
  numer_hi = __riscv_vfcvt_f (Numer, vlen);
  Numer_tail = __riscv_vsub (Numer, __riscv_vfcvt_x (numer_hi, vlen), vlen);
  numer_lo = __riscv_vfcvt_f (Numer_tail, vlen);

  denom_hi = __riscv_vfcvt_f (Denom, vlen);
  Denom_tail = __riscv_vsub (Denom, __riscv_vfcvt_x (denom_hi, vlen), vlen);
  denom_lo = __riscv_vfcvt_f (Denom_tail, vlen);

  DIV_N2D2 (numer_hi, numer_lo, denom_hi, denom_lo, vy, vlen);
  FAST_LDEXP (vy, n, vlen);

  vy_sign = __riscv_vsll (vy_sign, 63, vlen);
  vy = __riscv_vfsgnjx (vy, I_AS_F (vy_sign), vlen);
  VBOOL neg_large_underflow
      = __riscv_vmand (x_lt_0_input, abs_ge_184, vlen);
  neg_large_underflow = __riscv_vmand (
      neg_large_underflow, __riscv_vmflt (__riscv_vfabs (vy, vlen), DBL_MIN,
                                          vlen),
      vlen);
  VFLOAT vy_zero = __riscv_vfsgnj (VFMV_VF (fp_posZero, vlen), vy, vlen);
  vy = __riscv_vmerge (vy, vy_zero, neg_large_underflow, vlen);

  vy = __riscv_vmerge (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

#undef RVV_TGAMMA_P_EXP0
#undef RVV_TGAMMA_P_EXP1
#undef RVV_TGAMMA_P_EXP2
#undef RVV_TGAMMA_P_EXP3
#undef RVV_TGAMMA_P_EXP4
#undef RVV_TGAMMA_P_EXP5
#undef RVV_TGAMMA_P_EXP6
#undef RVV_TGAMMA_P_EXP7
#undef RVV_TGAMMA_P_EXP8
#undef RVV_TGAMMA_P_EXP9
#undef RVV_TGAMMA_P_EXP10
#undef RVV_TGAMMA_P_CORR0
#undef RVV_TGAMMA_P_CORR1
#undef RVV_TGAMMA_P_CORR2
#undef RVV_TGAMMA_P_CORR3
#undef RVV_TGAMMA_P_CORR4
#undef RVV_TGAMMA_P_CORR5
#undef RVV_TGAMMA_P_CORR6
#undef RVV_TGAMMA_P_CORR7
#undef RVV_TGAMMA_Q_CORR0
#undef RVV_TGAMMA_Q_CORR1
#undef RVV_TGAMMA_Q_CORR2
#undef RVV_TGAMMA_Q_CORR3
#undef RVV_TGAMMA_Q_CORR4
#undef RVV_TGAMMA_Q_CORR5
#undef RVV_TGAMMA_Q_CORR6
#undef RVV_TGAMMA_Q_CORR7
#undef RVV_TGAMMA_P_SIN0
#undef RVV_TGAMMA_P_SIN1
#undef RVV_TGAMMA_P_SIN2
#undef RVV_TGAMMA_P_SIN3
#undef RVV_TGAMMA_P_SIN4
#undef RVV_TGAMMA_P_SIN5
#undef RVV_TGAMMA_P_SIN6
#undef RVV_TGAMMA_P_SIN7

#undef LMUL
#undef SIMDLEN
