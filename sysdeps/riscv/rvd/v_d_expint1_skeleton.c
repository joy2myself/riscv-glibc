/* Double-precision vector expint1 function.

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

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

/* Private fixed-point, EH and polynomial operations for this LMUL.  */
#define RVV_EXPINT1_DELTA_P0_D -0x1.991be2150638dp-91
#define RVV_EXPINT1_DELTA_Q0_D 0x1.91d57a67cdde2p-91
#define RVV_EXPINT1_P_HALF_Q62 0x2000000000000000LL
#define RVV_EXPINT1_NEG_LOG2_INV_D -0x1.71547652b82fep+0
#define RVV_EXPINT1_NEAR0_INV_SCALE_D 0x1.0p-62
#define RVV_EXPINT1_RAT_SCALE_P75_D 0x1.0p-75
#define RVV_EXPINT1_RAT_SCALE_81_D 0x1.0p-81
#define RVV_EXPINT1_RAT_SCALE_Q74_D 0x1.0p-74
#define RVV_EXPINT1_RAT_SCALE_89_D 0x1.0p-89
#define RVV_EXPINT1_X_GE_ONE_SUBSTITUTE_D 0x1.0p1
#define RVV_EXPINT1_X_GE_ONE_MAX_D 0x1.77p+9
#define RVV_EXPINT1_DENORM_SCALE_D 0x1.0p64
#define RVV_EXPINT1_DENORM_ADJUST 64
#define RVV_EXPINT1_EXPONENT_OFFSET 0x96
#define RVV_EXPINT1_RAT_SCALE_D 0x1.0p62
#define RVV_EXPINT1_P_NEAR0_Q62_0_I -0x24f119f8df6c31e9LL
#define RVV_EXPINT1_P_NEAR0_Q62_1_I 0x3fffffffffffffdcLL
#define RVV_EXPINT1_P_NEAR0_Q62_2_I -0x0ffffffffffff993LL
#define RVV_EXPINT1_P_NEAR0_Q62_3_I 0x038e38e38e3862efLL
#define RVV_EXPINT1_P_NEAR0_Q62_4_I -0x00aaaaaaaaa516c7LL
#define RVV_EXPINT1_P_NEAR0_0_D 0x1.b4e81b4c194fap-10
#define RVV_EXPINT1_P_NEAR0_1_D -0x1.e573ac379c696p-13
#define RVV_EXPINT1_P_NEAR0_2_D 0x1.db8b66c555673p-16
#define RVV_EXPINT1_P_NEAR0_3_D -0x1.a01962ee439b6p-19
#define RVV_EXPINT1_P_NEAR0_4_D 0x1.48bd8c51ff717p-22
#define RVV_EXPINT1_P_NEAR0_5_D -0x1.d8dbdf85f5051p-26
#define RVV_EXPINT1_P_NEAR0_6_D 0x1.355966c463c2ap-29
#define RVV_EXPINT1_P_NEAR0_7_D -0x1.5f2978a4477ccp-33
#define RVV_EXPINT1_P_NEAR0_8_D 0x1.0c38e425fee47p-37
#define RVV_EXPINT1_P0_I 0x01cd7ed8aff2c99aLL
#define RVV_EXPINT1_P1_I 0x569fe822aee57cb5LL
#define RVV_EXPINT1_P2_I 0x066ef748e71155e7LL
#define RVV_EXPINT1_P3_I 0x3eef1f3e5518e60cLL
#define RVV_EXPINT1_P4_I 0x0565f4de088a3f6fLL
#define RVV_EXPINT1_P5_I 0x110eb5a49f6eb3f7LL
#define RVV_EXPINT1_P6_I 0x1eb3d58b6063612aLL
#define RVV_EXPINT1_P7_I 0x1e310833e20e2c95LL
#define RVV_EXPINT1_P8_I 0x0ef22d4e45dc890fLL
#define RVV_EXPINT1_P9_I 0x0332908f3ee32e50LL
#define RVV_EXPINT1_P10_I 0x00363991b63aebbeLL
#define RVV_EXPINT1_P11_I 0x00003fcc5b1fe05fLL
#define RVV_EXPINT1_Q0_I 0x01cd7ed8aff2c99aLL
#define RVV_EXPINT1_Q1_I 0x586d66fb5ed84240LL
#define RVV_EXPINT1_Q2_I 0x06c3c9b231105002LL
#define RVV_EXPINT1_Q3_I 0x450cdf1ba384745aLL
#define RVV_EXPINT1_Q4_I 0x0325d39f7df69cefLL
#define RVV_EXPINT1_Q5_I 0x0adb448d52de9c87LL
#define RVV_EXPINT1_Q6_I 0x162a2f5f98fba589LL
#define RVV_EXPINT1_Q7_I 0x1a29d73cbd365659LL
#define RVV_EXPINT1_Q8_I 0x10f713cf2428b2ffLL
#define RVV_EXPINT1_Q9_I 0x0582b960921c6deeLL
#define RVV_EXPINT1_Q10_I 0x00c13a848700a0a5LL
#define RVV_EXPINT1_Q11_I 0x0007802b6e574e3eLL
#define RVV_EXPINT1_P_EXP3_D 0x1.555555555555ap+59
#define RVV_EXPINT1_P_EXP4_D 0x1.5555555555533p+57
#define RVV_EXPINT1_P_EXP5_D 0x1.111111110ef1dp+55
#define RVV_EXPINT1_P_EXP6_D 0x1.6c16c16c23cabp+52
#define RVV_EXPINT1_P_EXP7_D 0x1.a01a01b2eeafdp+49
#define RVV_EXPINT1_P_EXP8_D 0x1.a01a016c97838p+46
#define RVV_EXPINT1_P_EXP9_D 0x1.71ddf0af3f3a4p+43
#define RVV_EXPINT1_P_EXP10_D 0x1.27e542d471a01p+40
#define RVV_EXPINT1_P_EXP11_D 0x1.af6bfc694314ap+36
#define RVV_EXPINT1_P_EXP12_D 0x1.1ef1a5cf633bap+33
#define RVV_EXPINT1_NEG_LOG_POLY0_D 0x1.c71c51c73bb7fp-12
#define RVV_EXPINT1_NEG_LOG_POLY1_D 0x1.74664bed42062p-14
#define RVV_EXPINT1_NEG_LOG_POLY2_D 0x1.39a071f83b771p-16
#define RVV_EXPINT1_NEG_LOG_POLY3_D 0x1.2f123764244dfp-18
#define RVV_EXPINT1_NEG_LOG_POLY4_D 0x1.5555555555594p-4
#define RVV_EXPINT1_NEG_LOG_POLY5_D 0x1.999999997f6b6p-7
#define RVV_EXPINT1_NEG_LOG_POLY6_D 0x1.2492494248a48p-9

static inline VINT
RVV_LIBMVEC_IMPL_NAME (expint1_smul_q63, LMUL) (VINT a, VINT b, size_t vlen)
{
  VINT hi = __riscv_vmulh (a, b, vlen);
  VUINT lo = I_AS_U (__riscv_vmul (a, b, vlen));
  VUINT carry = __riscv_vsrl (lo, 63, vlen);
  return __riscv_vadd (__riscv_vsll (hi, 1, vlen), U_AS_I (carry), vlen);
}

static inline VINT
RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i, LMUL)
  (int64_t coeff, VINT x, VINT poly, size_t vlen)
{
  VINT mul = RVV_LIBMVEC_IMPL_NAME (expint1_smul_q63, LMUL) (poly, x, vlen);
  return __riscv_vsadd (mul, coeff, vlen);
}

static inline VINT
RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
  (int64_t coeff, VINT x, unsigned int k, VINT poly, size_t vlen)
{
  VINT mul = RVV_LIBMVEC_IMPL_NAME (expint1_smul_q63, LMUL) (poly, x, vlen);
  mul = __riscv_vsll (mul, k, vlen);
  return __riscv_vsadd (mul, coeff, vlen);
}

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx = x;
  VFLOAT vy, vy_special;
  VBOOL special_args;
  VINT n_adjust;

  SET_ROUNDTONEAREST;

  vy_special = VFMV_VF (fp_posZero, vlen);
  /* Handle exceptional inputs and normalize positive subnormals.  */
  {
    VUINT vclass = __riscv_vfclass (vx, vlen);
    IDENTIFY (vclass, 0x3BF, special_args, vlen);
    UINT nb_special_args = __riscv_vcpop (special_args, vlen);
    n_adjust = VMVI_VX (0, vlen);
    if (nb_special_args > 0)
      {
        VBOOL id_mask;
        /* Substitute negative arguments with sNaN.  */
        IDENTIFY (vclass, class_negative, id_mask, vlen);
        vx = __riscv_vfmerge (vx, fp_sNaN, id_mask, vlen);
        /* Substitute -0 argument with +0.  */
        IDENTIFY (vclass, class_negZero, id_mask, vlen);
        vx = __riscv_vfmerge (vx, fp_posZero, id_mask, vlen);
        /* Eliminate positive denorm input from special_args.  */
        IDENTIFY (vclass, 0x39F, special_args, vlen);
        /* For narrowed special arguments, compute vx + vfrec7(vx).  */
        vy_special = __riscv_vfrec7 (special_args, vx, vlen);
        vy_special
            = __riscv_vfadd (special_args, vy_special, vx, vlen);
        vx = __riscv_vfmerge (vx, fp_posOne, special_args, vlen);
        /* Scale up input for positive denormals.  */
        IDENTIFY (vclass, class_posDenorm, id_mask, vlen);
        n_adjust = __riscv_vmerge (n_adjust, RVV_EXPINT1_DENORM_ADJUST,
          id_mask, vlen);
        VFLOAT vx_normalized
            = __riscv_vfmul (id_mask, vx, RVV_EXPINT1_DENORM_SCALE_D, vlen);
        vx = __riscv_vmerge (vx, vx_normalized, id_mask, vlen);
        vx = __riscv_vfmerge (vx, fp_posOne, special_args, vlen);
      }
  }
  VUINT vclass_orig = __riscv_vfclass (x, vlen);
  VBOOL x_pos_inf;
  IDENTIFY (vclass_orig, class_posInf, x_pos_inf, vlen);
  vy_special = __riscv_vfmerge (vy_special, fp_posZero, x_pos_inf, vlen);

  VBOOL non_special_args = __riscv_vmnot (special_args, vlen);
  VBOOL args_lt_1 = __riscv_vmflt (vx, fp_posOne, vlen);
  args_lt_1 = __riscv_vmand (args_lt_1, non_special_args, vlen);
  VBOOL args_ge_1 = __riscv_vmfge (vx, fp_posOne, vlen);
  args_ge_1 = __riscv_vmand (args_ge_1, non_special_args, vlen);
  VFLOAT vy_xlt1 = VFMV_VF (fp_posZero, vlen);
  VFLOAT vy_xge1 = VFMV_VF (fp_posZero, vlen);

  if (__riscv_vcpop (args_lt_1, vlen) > 0)
    {
      VFLOAT vx_lt_1
          = __riscv_vfmerge (vx, RVV_HALF_D, args_ge_1,
                             vlen);
      VFLOAT neg_logx_hi, neg_logx_lo;
      /* Compensated negative logarithm for x < 1.  */
      {
        VFLOAT vx = vx_lt_1;
        VINT n = U_AS_I (__riscv_vadd (
            __riscv_vsrl (F_AS_U (vx), MAN_LEN - 8, vlen),
              RVV_EXPINT1_EXPONENT_OFFSET, vlen));
        n = __riscv_vsra (n, 8, vlen);
        n = __riscv_vsub (n, EXP_BIAS, vlen);
        vx = I_AS_F (
            __riscv_vsub (F_AS_I (vx), __riscv_vsll (n, MAN_LEN, vlen),
                          vlen));
        n = __riscv_vsub (n, n_adjust, vlen);
        VFLOAT n_flt = __riscv_vfcvt_f (n, vlen);

        VFLOAT numer = __riscv_vfsub (vx, fp_posOne, vlen);
        numer = __riscv_vfadd (numer, numer, vlen);
        VFLOAT denom = __riscv_vfadd (vx, fp_posOne, vlen);
        VFLOAT delta_d = __riscv_vfrsub (denom, fp_posOne, vlen);
        delta_d = __riscv_vfadd (delta_d, vx, vlen);
        VFLOAT r, delta_r;
        DIV_N1D2 (numer, denom, delta_d, r, delta_r, vlen);

        VFLOAT rsq = __riscv_vfmul (r, r, vlen);
        VFLOAT rcube = __riscv_vfmul (rsq, r, vlen);
        VFLOAT r6 = __riscv_vfmul (rcube, rcube, vlen);

        VFLOAT poly_right = PSTEP (
            RVV_EXPINT1_NEG_LOG_POLY0_D, rsq,
            PSTEP (RVV_EXPINT1_NEG_LOG_POLY1_D, rsq,
                   PSTEP (RVV_EXPINT1_NEG_LOG_POLY2_D,
                          RVV_EXPINT1_NEG_LOG_POLY3_D, rsq,
                          vlen),
                   vlen),
            vlen);

        VFLOAT poly_left =
            PSTEP (RVV_EXPINT1_NEG_LOG_POLY4_D, rsq,
                   PSTEP (RVV_EXPINT1_NEG_LOG_POLY5_D,
                          RVV_EXPINT1_NEG_LOG_POLY6_D, rsq,
                          vlen),
                   vlen);

        VFLOAT poly = __riscv_vfmadd (poly_right, r6, poly_left, vlen);
        delta_r = __riscv_vfmsac (delta_r, RVV_LOG2_LO_NEG_D, n_flt,
          vlen);
        poly = __riscv_vfnmsub (poly, rcube, delta_r, vlen);

        VFLOAT A = __riscv_vfmul (n_flt, RVV_LOG2_HI_NEG_D, vlen);
        r = __riscv_vfsgnjx (r, fp_negOne, vlen);
        FAST2SUM (A, r, neg_logx_hi, neg_logx_lo, vlen);
        neg_logx_lo = __riscv_vfadd (neg_logx_lo, poly, vlen);
      }
      VFLOAT poly_hi, poly_lo;
      /* Polynomial correction for x < 1.  */
      {
        VINT P_FIX, X;
        X = __riscv_vfcvt_x (__riscv_vfmul (vx_lt_1, RVV_Q63_SCALE_D,
          vlen), vlen);
        P_FIX = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i, LMUL)
          (RVV_EXPINT1_P_NEAR0_Q62_0_I, X,
           RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i, LMUL)
             (RVV_EXPINT1_P_NEAR0_Q62_1_I, X,
              RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i, LMUL)
                (RVV_EXPINT1_P_NEAR0_Q62_2_I, X,
                 RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i, LMUL)
                   (RVV_EXPINT1_P_NEAR0_Q62_3_I, X,
                    VMVI_VX (RVV_EXPINT1_P_NEAR0_Q62_4_I, vlen), vlen),
                 vlen),
              vlen),
           vlen);
        VFLOAT p_left_hi = __riscv_vfcvt_f (P_FIX, vlen);
        P_FIX = __riscv_vsub (P_FIX, __riscv_vfcvt_x (p_left_hi, vlen),
                              vlen);
        VFLOAT p_left_lo = __riscv_vfcvt_f (P_FIX, vlen);
        p_left_lo = __riscv_vfmul (p_left_lo, RVV_EXPINT1_NEAR0_INV_SCALE_D,
          vlen);
        p_left_hi = __riscv_vfmul (p_left_hi, RVV_EXPINT1_NEAR0_INV_SCALE_D,
          vlen);

        VFLOAT poly_right =
            PSTEP (RVV_EXPINT1_P_NEAR0_4_D, vx_lt_1,
                   PSTEP (RVV_EXPINT1_P_NEAR0_5_D, vx_lt_1,
                          PSTEP (RVV_EXPINT1_P_NEAR0_6_D, vx_lt_1,
                                 PSTEP (RVV_EXPINT1_P_NEAR0_7_D,
                                   RVV_EXPINT1_P_NEAR0_8_D, vx_lt_1, vlen),
                                 vlen),
                          vlen),
                   vlen);

        VFLOAT poly_mid =
            PSTEP (RVV_EXPINT1_P_NEAR0_0_D, vx_lt_1,
                   PSTEP (RVV_EXPINT1_P_NEAR0_1_D, vx_lt_1,
                          PSTEP (RVV_EXPINT1_P_NEAR0_2_D,
                            RVV_EXPINT1_P_NEAR0_3_D, vx_lt_1, vlen), vlen),
                   vlen);
        VFLOAT x4 = __riscv_vfmul (vx_lt_1, vx_lt_1, vlen);
        x4 = __riscv_vfmul (x4, x4, vlen);
        VFLOAT x5 = __riscv_vfmul (vx_lt_1, x4, vlen);
        poly_mid = __riscv_vfmacc (poly_mid, x4, poly_right, vlen);
        p_left_lo = __riscv_vfmacc (p_left_lo, x5, poly_mid, vlen);
        KNUTH2SUM (p_left_hi, p_left_lo, poly_hi, poly_lo, vlen);
      }

      VFLOAT AA, aa;
      KNUTH2SUM (neg_logx_hi, poly_hi, AA, aa, vlen);
      aa = __riscv_vfadd (aa, neg_logx_lo, vlen);
      aa = __riscv_vfadd (aa, poly_lo, vlen);
      vy_xlt1 = __riscv_vfadd (AA, aa, vlen);
    }

  if (__riscv_vcpop (args_ge_1, vlen) > 0)
    {
      VFLOAT vx_ge_1
          = __riscv_vfmerge (vx, RVV_EXPINT1_X_GE_ONE_SUBSTITUTE_D, args_lt_1,
                             vlen);
      vx_ge_1 = __riscv_vfmin (vx_ge_1, RVV_EXPINT1_X_GE_ONE_MAX_D, vlen);

      VFLOAT recip_x_hi, recip_x_lo;
      recip_x_hi = __riscv_vfrdiv (vx_ge_1, fp_posOne, vlen);
      recip_x_lo = VFMV_VF (fp_posOne, vlen);
      recip_x_lo = __riscv_vfnmsac (recip_x_lo, vx_ge_1, recip_x_hi, vlen);
      recip_x_lo = __riscv_vfmul (recip_x_hi, recip_x_lo, vlen);

      VFLOAT rat_hi, rat_lo;
      /* Rational approximation in the reciprocal input for x >= 1.  */
      {
        VINT P75, P81, P89, Q74, Q81, Q89;
        VINT _X;
        FLT2FIX (recip_x_hi, recip_x_lo, RVV_EXPINT1_RAT_SCALE_D, _X, vlen);
        P75 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_P10_I, _X, 1, VMVI_VX (RVV_EXPINT1_P11_I, vlen), vlen);
        P75 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_P9_I, _X, 1, P75, vlen);
        P75 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_P8_I, _X, 1, P75, vlen);
        P75 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_P7_I, _X, 1, P75, vlen);
        P75 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_P6_I, _X, 1, P75, vlen);
        P75 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_P5_I, _X, 1, P75, vlen);
        P75 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_P4_I, _X, 1, P75, vlen);
        VFLOAT _xsq_hi, _xsq_lo;
        SQR_X2 (recip_x_hi, recip_x_lo, _xsq_hi, _xsq_lo, vlen);
        VFLOAT _p_right_hi, _p_right_lo;
        FIX2FLT (P75, RVV_EXPINT1_RAT_SCALE_P75_D, _p_right_hi, _p_right_lo,
          vlen);
        VFLOAT _p_tmp1_hi, _p_tmp1_lo;
        PROD_X2Y2 (_xsq_hi, _xsq_lo, _p_right_hi, _p_right_lo, _p_tmp1_hi,
                   _p_tmp1_lo, vlen);

        P81 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_P2_I, _X, 1, VMVI_VX (RVV_EXPINT1_P3_I, vlen), vlen);
        VFLOAT _p_mid_hi, _p_mid_lo;
        FIX2FLT (P81, RVV_EXPINT1_RAT_SCALE_81_D, _p_mid_hi, _p_mid_lo, vlen);
        VFLOAT _p_tmp2_hi, _p_tmp2_lo;
        POS2SUM (_p_tmp1_hi, _p_mid_hi, _p_tmp2_hi, _p_tmp2_lo, vlen);
        _p_tmp2_lo = __riscv_vfadd (_p_tmp2_lo, _p_tmp1_lo, vlen);
        _p_tmp2_lo = __riscv_vfadd (_p_tmp2_lo, _p_mid_lo, vlen);

        PROD_X2Y2 (_xsq_hi, _xsq_lo, _p_tmp2_hi, _p_tmp2_lo, _p_tmp1_hi,
                   _p_tmp1_lo, vlen);
        VFLOAT _p_left_hi, _p_left_lo;
        P89 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_P0_I, _X, 1, VMVI_VX (RVV_EXPINT1_P1_I, vlen), vlen);
        FIX2FLT (P89, RVV_EXPINT1_RAT_SCALE_89_D, _p_left_hi, _p_left_lo,
          vlen);
        POS2SUM (_p_left_hi, _p_tmp1_hi, _p_tmp2_hi, _p_tmp2_lo, vlen);
        _p_tmp2_lo = __riscv_vfadd (_p_tmp2_lo, _p_left_lo, vlen);
        _p_tmp2_lo = __riscv_vfadd (_p_tmp2_lo, _p_tmp1_lo, vlen);
        _p_tmp2_lo = __riscv_vfadd (_p_tmp2_lo, RVV_EXPINT1_DELTA_P0_D, vlen);
        VFLOAT _p_hi, _p_lo;
        FAST2SUM (_p_tmp2_hi, _p_tmp2_lo, _p_hi, _p_lo, vlen);

        Q74 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_Q10_I, _X, 1, VMVI_VX (RVV_EXPINT1_Q11_I, vlen), vlen);
        Q74 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_Q9_I, _X, 1, Q74, vlen);
        Q74 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_Q8_I, _X, 1, Q74, vlen);
        Q74 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_Q7_I, _X, 1, Q74, vlen);
        Q74 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_Q6_I, _X, 1, Q74, vlen);
        Q74 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_Q5_I, _X, 1, Q74, vlen);
        Q74 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_Q4_I, _X, 1, Q74, vlen);

        VFLOAT _q_right_hi, _q_right_lo;
        FIX2FLT (Q74, RVV_EXPINT1_RAT_SCALE_Q74_D, _q_right_hi, _q_right_lo,
          vlen);
        VFLOAT _q_tmp1_hi, _q_tmp1_lo;
        PROD_X2Y2 (_xsq_hi, _xsq_lo, _q_right_hi, _q_right_lo, _q_tmp1_hi,
                   _q_tmp1_lo, vlen);

        Q81 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_Q2_I, _X, 1, VMVI_VX (RVV_EXPINT1_Q3_I, vlen), vlen);
        VFLOAT _q_mid_hi, _q_mid_lo;
        FIX2FLT (Q81, RVV_EXPINT1_RAT_SCALE_81_D, _q_mid_hi, _q_mid_lo, vlen);
        VFLOAT _q_tmp2_hi, _q_tmp2_lo;
        POS2SUM (_q_tmp1_hi, _q_mid_hi, _q_tmp2_hi, _q_tmp2_lo, vlen);
        _q_tmp2_lo = __riscv_vfadd (_q_tmp2_lo, _q_tmp1_lo, vlen);
        _q_tmp2_lo = __riscv_vfadd (_q_tmp2_lo, _q_mid_lo, vlen);

        PROD_X2Y2 (_xsq_hi, _xsq_lo, _q_tmp2_hi, _q_tmp2_lo, _q_tmp1_hi,
                   _q_tmp1_lo, vlen);
        VFLOAT _q_left_hi, _q_left_lo;
        Q89 = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i_sll, LMUL)
          (RVV_EXPINT1_Q0_I, _X, 1, VMVI_VX (RVV_EXPINT1_Q1_I, vlen), vlen);
        FIX2FLT (Q89, RVV_EXPINT1_RAT_SCALE_89_D, _q_left_hi, _q_left_lo,
          vlen);
        POS2SUM (_q_left_hi, _q_tmp1_hi, _q_tmp2_hi, _q_tmp2_lo, vlen);
        _q_tmp2_lo = __riscv_vfadd (_q_tmp2_lo, _q_left_lo, vlen);
        _q_tmp2_lo = __riscv_vfadd (_q_tmp2_lo, _q_tmp1_lo, vlen);
        _q_tmp2_lo = __riscv_vfadd (_q_tmp2_lo, RVV_EXPINT1_DELTA_Q0_D, vlen);
        VFLOAT _q_hi, _q_lo;
        FAST2SUM (_q_tmp2_hi, _q_tmp2_lo, _q_hi, _q_lo, vlen);

        DIV2_N2D2 (_p_hi, _p_lo, _q_hi, _q_lo, rat_hi, rat_lo, vlen);
      }

      VFLOAT rat_by_x_hi, rat_by_x_lo;
      PROD_X2Y2 (recip_x_hi, recip_x_lo, rat_hi, rat_lo, rat_by_x_hi,
                 rat_by_x_lo, vlen);

      VFLOAT exp_negx_hi, exp_negx_lo;
      VINT n;
      /* Compensated exp(-x) reconstruction.  */
      {
        VFLOAT _n_flt = __riscv_vfmul (vx_ge_1, RVV_EXPINT1_NEG_LOG2_INV_D,
          vlen);
        n = __riscv_vfcvt_x (_n_flt, vlen);
        _n_flt = __riscv_vfcvt_f (n, vlen);
        VFLOAT _r_hi = __riscv_vfnmadd (_n_flt, RVV_LN2_HI_D, vx_ge_1,
          vlen);
        VFLOAT _r_lo = __riscv_vfmul (_n_flt, RVV_LN2_LO_D, vlen);
        VFLOAT _r = __riscv_vfsub (_r_hi, _r_lo, vlen);
        _r_lo = __riscv_vfsgnjx (_r_lo, fp_negOne, vlen);
        VFLOAT _p_right = PSTEP (
            RVV_EXPINT1_P_EXP9_D, _r,
            PSTEP (RVV_EXPINT1_P_EXP10_D, _r,
                   PSTEP (RVV_EXPINT1_P_EXP11_D, RVV_EXPINT1_P_EXP12_D, _r,
                     vlen),
                   vlen),
            vlen);
        VFLOAT _p_mid =
            PSTEP (RVV_EXPINT1_P_EXP5_D, _r,
                   PSTEP (RVV_EXPINT1_P_EXP6_D, _r,
                          PSTEP (RVV_EXPINT1_P_EXP7_D, RVV_EXPINT1_P_EXP8_D,
                            _r, vlen),
                          vlen),
                   vlen);
        VFLOAT _rsq = __riscv_vfmul (_r, _r, vlen);
        VFLOAT _r4 = __riscv_vfmul (_rsq, _rsq, vlen);
        _p_mid = __riscv_vfmacc (_p_mid, _r4, _p_right, vlen);
        VFLOAT _p_left = PSTEP (RVV_EXPINT1_P_EXP3_D, RVV_EXPINT1_P_EXP4_D, _r,
          vlen);
        _p_left = __riscv_vfmacc (_p_left, _rsq, _p_mid, vlen);
        VINT _P = __riscv_vfcvt_x (_p_left, vlen);
        VINT _R;
        FLT2FIX (_r_hi, _r_lo, RVV_Q63_SCALE_D, _R, vlen);
        _P = RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i, LMUL)
          (RVV_ONE_Q62, _R,
           RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i, LMUL)
             (RVV_ONE_Q62, _R,
              RVV_LIBMVEC_IMPL_NAME (expint1_pstep_i, LMUL)
                (RVV_EXPINT1_P_HALF_Q62, _R, _P, vlen),
              vlen),
           vlen);
        FIX2FLT (_P, RVV_EXPINT1_NEAR0_INV_SCALE_D, exp_negx_hi, exp_negx_lo,
          vlen);
      }

      VFLOAT result_hi, result_lo;
      PROD_X2Y2 (rat_by_x_hi, rat_by_x_lo, exp_negx_hi, exp_negx_lo, result_hi,
                 result_lo, vlen);
      vy_xge1 = __riscv_vfadd (result_hi, result_lo, vlen);
      FAST_LDEXP (vy_xge1, n, vlen);
    }

  vy = __riscv_vmerge (vy_xlt1, vy_xge1, args_ge_1, vlen);
  vy = __riscv_vmerge (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

/* Do not carry private coefficients into the next LMUL.  */
#undef RVV_EXPINT1_DELTA_P0_D
#undef RVV_EXPINT1_DELTA_Q0_D
#undef RVV_EXPINT1_P_HALF_Q62
#undef RVV_EXPINT1_NEG_LOG2_INV_D
#undef RVV_EXPINT1_NEAR0_INV_SCALE_D
#undef RVV_EXPINT1_RAT_SCALE_P75_D
#undef RVV_EXPINT1_RAT_SCALE_81_D
#undef RVV_EXPINT1_RAT_SCALE_Q74_D
#undef RVV_EXPINT1_RAT_SCALE_89_D
#undef RVV_EXPINT1_X_GE_ONE_SUBSTITUTE_D
#undef RVV_EXPINT1_X_GE_ONE_MAX_D
#undef RVV_EXPINT1_DENORM_SCALE_D
#undef RVV_EXPINT1_DENORM_ADJUST
#undef RVV_EXPINT1_EXPONENT_OFFSET
#undef RVV_EXPINT1_RAT_SCALE_D
#undef RVV_EXPINT1_P_NEAR0_Q62_0_I
#undef RVV_EXPINT1_P_NEAR0_Q62_1_I
#undef RVV_EXPINT1_P_NEAR0_Q62_2_I
#undef RVV_EXPINT1_P_NEAR0_Q62_3_I
#undef RVV_EXPINT1_P_NEAR0_Q62_4_I
#undef RVV_EXPINT1_P_NEAR0_0_D
#undef RVV_EXPINT1_P_NEAR0_1_D
#undef RVV_EXPINT1_P_NEAR0_2_D
#undef RVV_EXPINT1_P_NEAR0_3_D
#undef RVV_EXPINT1_P_NEAR0_4_D
#undef RVV_EXPINT1_P_NEAR0_5_D
#undef RVV_EXPINT1_P_NEAR0_6_D
#undef RVV_EXPINT1_P_NEAR0_7_D
#undef RVV_EXPINT1_P_NEAR0_8_D
#undef RVV_EXPINT1_P0_I
#undef RVV_EXPINT1_P1_I
#undef RVV_EXPINT1_P2_I
#undef RVV_EXPINT1_P3_I
#undef RVV_EXPINT1_P4_I
#undef RVV_EXPINT1_P5_I
#undef RVV_EXPINT1_P6_I
#undef RVV_EXPINT1_P7_I
#undef RVV_EXPINT1_P8_I
#undef RVV_EXPINT1_P9_I
#undef RVV_EXPINT1_P10_I
#undef RVV_EXPINT1_P11_I
#undef RVV_EXPINT1_Q0_I
#undef RVV_EXPINT1_Q1_I
#undef RVV_EXPINT1_Q2_I
#undef RVV_EXPINT1_Q3_I
#undef RVV_EXPINT1_Q4_I
#undef RVV_EXPINT1_Q5_I
#undef RVV_EXPINT1_Q6_I
#undef RVV_EXPINT1_Q7_I
#undef RVV_EXPINT1_Q8_I
#undef RVV_EXPINT1_Q9_I
#undef RVV_EXPINT1_Q10_I
#undef RVV_EXPINT1_Q11_I
#undef RVV_EXPINT1_P_EXP3_D
#undef RVV_EXPINT1_P_EXP4_D
#undef RVV_EXPINT1_P_EXP5_D
#undef RVV_EXPINT1_P_EXP6_D
#undef RVV_EXPINT1_P_EXP7_D
#undef RVV_EXPINT1_P_EXP8_D
#undef RVV_EXPINT1_P_EXP9_D
#undef RVV_EXPINT1_P_EXP10_D
#undef RVV_EXPINT1_P_EXP11_D
#undef RVV_EXPINT1_P_EXP12_D
#undef RVV_EXPINT1_NEG_LOG_POLY0_D
#undef RVV_EXPINT1_NEG_LOG_POLY1_D
#undef RVV_EXPINT1_NEG_LOG_POLY2_D
#undef RVV_EXPINT1_NEG_LOG_POLY3_D
#undef RVV_EXPINT1_NEG_LOG_POLY4_D
#undef RVV_EXPINT1_NEG_LOG_POLY5_D
#undef RVV_EXPINT1_NEG_LOG_POLY6_D

#undef LMUL
#undef SIMDLEN
