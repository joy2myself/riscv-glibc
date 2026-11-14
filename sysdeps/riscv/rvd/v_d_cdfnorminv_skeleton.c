/* Double-precision vector cdfnorminv function.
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

/* The inverse-normal numerators and their low-part corrections are private.
   The denominators are shared with erfinv: the reflected normal probability
   uses erfinv's LEFT coefficients on the RIGHT branch, and conversely.
   The negative-log and tiny-tail coefficients use the shared inverse-family
   values directly; their fixed-point scales and high/low parts are unchanged.  */
#define RVV_CDFNORMINV_P_RIGHT0_I -0x6709ca23d4199a8LL
#define RVV_CDFNORMINV_P_RIGHT1_I -0xfd998fbae8eb3c8LL
#define RVV_CDFNORMINV_P_RIGHT2_I 0x48ca86036ae6e955LL
#define RVV_CDFNORMINV_P_RIGHT3_I -0x278f4a98238f8c27LL
#define RVV_CDFNORMINV_P_RIGHT4_I -0x40132208941e6a5aLL
#define RVV_CDFNORMINV_P_RIGHT5_I 0x402e2635719a3914LL
#define RVV_CDFNORMINV_P_RIGHT6_I 0x31c67fdc7e5073fLL
#define RVV_CDFNORMINV_P_RIGHT7_I -0x12d1e1d375fb5d31LL
#define RVV_CDFNORMINV_P_RIGHT8_I 0x4232daca563749dLL
#define RVV_CDFNORMINV_P_RIGHT9_I 0xb02a8971665c0dLL
#define RVV_CDFNORMINV_P_RIGHT10_I -0x2a7ae4292a6a4fLL
#define RVV_CDFNORMINV_P_LEFT0_I 0x216a32ed581bfLL
#define RVV_CDFNORMINV_P_LEFT1_I 0x5ac486106d127fLL
#define RVV_CDFNORMINV_P_LEFT2_I 0x3a9f84d231c6131LL
#define RVV_CDFNORMINV_P_LEFT3_I 0xb54f6ab23cca5a3LL
#define RVV_CDFNORMINV_P_LEFT4_I 0xecc53db7ed5eccbLL
#define RVV_CDFNORMINV_P_LEFT5_I ((int64_t) UINT64_C (0x194382b2de726d58))
#define RVV_CDFNORMINV_P_LEFT6_I ((int64_t) UINT64_C (0x166fc6bd87b1b0b6))
#define RVV_CDFNORMINV_P_LEFT7_I ((int64_t) UINT64_C (0xfd7bc0d477f41a9))
#define RVV_CDFNORMINV_P_LEFT8_I 0x7fc186088d7ad8cLL
#define RVV_CDFNORMINV_P_LEFT9_I 0x18d6aeeb448b50aLL
#define RVV_CDFNORMINV_P_LEFT10_I -0x8fb330020a5bLL
#define RVV_CDFNORMINV_DELTA_P0_RIGHT_D 0x1.6c4b0b32778d0p-3
#define RVV_CDFNORMINV_DELTA_P0_LEFT_D 0x1.b81f6f45914f0p-2
#define RVV_CDFNORMINV_SQRT_TWO_D 0x1.6a09e667f3bcdp+0

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx = x;
  VFLOAT vy, vy_special;
  VFLOAT sign_src;
  VBOOL special_args;
  SET_ROUNDTONEAREST;

  VUINT vclass = __riscv_vfclass (vx, vlen);
  VBOOL p_is_nan, p_is_inf;
  IDENTIFY (vclass, class_NaN, p_is_nan, vlen);
  IDENTIFY (vclass, class_Inf, p_is_inf, vlen);
  VFLOAT vx_cmp = VFMERGE_VFM (vx, fp_posHalf, p_is_nan, vlen);
  VBOOL p_lt_0 = __riscv_vmflt (vx_cmp, fp_posZero, vlen);
  VBOOL p_gt_1 = __riscv_vmfgt (vx_cmp, fp_posOne, vlen);
  VBOOL invalid = __riscv_vmor (p_lt_0, p_gt_1, vlen);
  invalid = __riscv_vmor (invalid, p_is_inf, vlen);

  VBOOL p_eq_0 = __riscv_vmfeq (vx_cmp, fp_posZero, vlen);
  VBOOL p_eq_1 = __riscv_vmfeq (vx_cmp, fp_posOne, vlen);
  VBOOL p_eq_0_or_1 = __riscv_vmor (p_eq_0, p_eq_1, vlen);

  sign_src = __riscv_vfsub (vx, fp_posHalf, vlen);

  special_args = __riscv_vmor (invalid, p_eq_0_or_1, vlen);
  special_args = __riscv_vmor (special_args, p_is_nan, vlen);
  vy_special = VFMV_VF (fp_posZero, vlen);

  if (__riscv_vcpop (special_args, vlen) > 0)
    {
      VFLOAT vx_exc = VFMERGE_VFM (vx, fp_sNaN, invalid, vlen);
      vy_special = __riscv_vfsub (vx_exc, vx_exc, vlen);

      VFLOAT tmp = VFMV_VF (fp_posZero, vlen);
      tmp = __riscv_vfsgnj (tmp, sign_src, vlen);
      tmp = VFREC7_M (p_eq_0_or_1, tmp, vlen);
      vy_special = VMERGE_VVM_F (vy_special, tmp, p_eq_0_or_1, vlen);

      vx = VFMERGE_VFM (vx, fp_posHalf, special_args, vlen);
    }

  VBOOL p_gt_half = __riscv_vmfgt (vx, fp_posHalf, vlen);
  VFLOAT p_reflect = __riscv_vfrsub (vx, fp_posOne, vlen);
  VFLOAT p_sym = VMERGE_VVM_F (vx, p_reflect, p_gt_half, vlen);

  VFLOAT x2 = __riscv_vfadd (p_sym, p_sym, vlen);
  VBOOL x_in_left = __riscv_vmfle (x2, RVV_ERFCINV_LEFT_THRESHOLD_D, vlen);

  VFLOAT w_hi_left = VFMV_VF (fp_posZero, vlen);
  VFLOAT w_lo_left = VFMV_VF (fp_posZero, vlen);
  VINT t_left = VMVI_VX (0, vlen);
  VINT t_tiny = VMVI_VX (0, vlen);
  VBOOL x_is_tiny = __riscv_vmsne (VMVU_VX (0, vlen), 0, vlen);

  if (__riscv_vcpop (x_in_left, vlen) > 0)
    {
      VFLOAT x_left = VFMV_VF (RVV_ERFCINV_LEFT_SEED_D, vlen);
      x_left = VMERGE_VVM_F (x_left, x2, x_in_left, vlen);
      x_is_tiny = __riscv_vmflt
        (x_left, RVV_ERFCINV_TINY_THRESHOLD_D, vlen);

      INT n_adjust = 60;
      x_left = __riscv_vfmul (x_left, RVV_ERFCINV_SCALE_X_D, vlen);
      VFLOAT y_hi, y_lo;
      /* Compensated negative logarithm for the left tail.  */
      {
        VFLOAT vx_in = x_left;
        VINT n
          = __riscv_vadd (__riscv_vsra (F_AS_I (vx_in), MAN_LEN - 8, vlen), 0x96,
                          vlen);
        n = __riscv_vsub (__riscv_vsra (n, 8, vlen), EXP_BIAS, vlen);
        VFLOAT scale
          = I_AS_F (__riscv_vsll (__riscv_vrsub (n, EXP_BIAS, vlen), MAN_LEN, vlen));
        vx_in = __riscv_vfmul (vx_in, scale, vlen);
        n = __riscv_vsub (n, n_adjust, vlen);
        VFLOAT n_flt = __riscv_vfcvt_f (n, vlen);
        VFLOAT numer = __riscv_vfrsub (vx_in, fp_posOne, vlen);
        numer = __riscv_vfadd (numer, numer, vlen);
        VFLOAT denom = __riscv_vfadd (vx_in, fp_posOne, vlen);
        VFLOAT delta_denom
          = __riscv_vfadd (__riscv_vfrsub (denom, fp_posOne, vlen), vx_in, vlen);
        VFLOAT r_hi, r_lo, r;
        DIV_N1D2 (numer, denom, delta_denom, r_hi, r_lo, vlen);
        r = __riscv_vfadd (r_hi, r_lo, vlen);
        VFLOAT a = __riscv_vfmadd (n_flt, RVV_LOG2_HI_NEG_D,
                                   r_hi, vlen);
        VFLOAT b = __riscv_vfmsub (n_flt, RVV_LOG2_HI_NEG_D,
                                   a, vlen);
        b = __riscv_vfadd (b, r_hi, vlen);
        b = __riscv_vfadd (r_lo, b, vlen);
        VFLOAT rsq = __riscv_vfmul (r, r, vlen);
        VFLOAT rcube = __riscv_vfmul (rsq, r, vlen);
        VFLOAT r6 = __riscv_vfmul (rcube, rcube, vlen);
        VFLOAT poly_right
          = PSTEP (RVV_ERFINV_LOG_POLY_RIGHT0_D, rsq,
                   PSTEP (RVV_ERFINV_LOG_POLY_RIGHT1_D,
                          RVV_ERFINV_LOG_POLY_RIGHT2_D, rsq,
                          vlen),
                   vlen);
        VFLOAT poly_left
          = PSTEP (RVV_ERFINV_LOG_POLY_LEFT0_D, rsq,
                   PSTEP (RVV_ERFINV_LOG_POLY_LEFT1_D,
                          RVV_ERFINV_LOG_POLY_LEFT2_D, rsq,
                          vlen),
                   vlen);
        poly_left = __riscv_vfmacc (poly_left, r6, poly_right, vlen);
        poly_left = PSTEP (RVV_ERFINV_LOG_POLY_LEFT3_D, rsq, poly_left, vlen);
        b = __riscv_vfmacc (b, RVV_LOG2_LO_NEG_D, n_flt, vlen);
        b = __riscv_vfmacc (b, rcube, poly_left, vlen);
        FAST2SUM (a, b, y_hi, y_lo, vlen);
      }

      RVV_LIBMVEC_IMPL_NAME (inverse_sqrtx, LMUL)
        (y_hi, y_lo, &w_hi_left, &w_lo_left, &t_left,
         RVV_Q63_SCALE_D,
         RVV_Q63_INV_SCALE_D, vlen);

      if (__riscv_vcpop (x_is_tiny, vlen) > 0)
        {
          VFLOAT w_hi_dummy = VFMV_VF (fp_posZero, vlen);
          VFLOAT w_lo_dummy = VFMV_VF (fp_posZero, vlen);
          RVV_LIBMVEC_IMPL_NAME (inverse_sqrtx, LMUL)
            (y_hi, y_lo, &w_hi_dummy, &w_lo_dummy, &t_tiny,
             RVV_ERFCINV_TINY_T_SCALE_D,
             RVV_ERFCINV_TINY_T_SCALE_INV_D, vlen);
        }
    }

  VFLOAT w_hi = __riscv_vfrsub (x2, fp_posOne, vlen);
  VFLOAT w_lo = __riscv_vfrsub (w_hi, fp_posOne, vlen);
  w_lo = __riscv_vfsub (w_lo, x2, vlen);

  VINT t = __riscv_vfcvt_x
    (__riscv_vfmul (w_hi, RVV_Q63_SCALE_D, vlen), vlen);
  VFLOAT delta_t = __riscv_vfmul (w_lo, RVV_Q63_SCALE_D, vlen);
  t = __riscv_vadd (t, __riscv_vfcvt_x (delta_t, vlen), vlen);

  t = VMERGE_VVM_I (t, t_left, x_in_left, vlen);
  w_hi = VMERGE_VVM_F (w_hi, w_hi_left, x_in_left, vlen);
  w_lo = VMERGE_VVM_F (w_lo, w_lo_left, x_in_left, vlen);

  VINT p = VMVI_VX (RVV_CDFNORMINV_P_RIGHT10_I, vlen);
  p = VMERGE_VXM_I (p, RVV_CDFNORMINV_P_LEFT10_I, x_in_left, vlen);
  p = PSTEP_I_ab (x_in_left, RVV_CDFNORMINV_P_LEFT6_I,
                  RVV_CDFNORMINV_P_RIGHT6_I, t,
                  PSTEP_I_ab (x_in_left, RVV_CDFNORMINV_P_LEFT7_I,
                              RVV_CDFNORMINV_P_RIGHT7_I, t,
                              PSTEP_I_ab (x_in_left, RVV_CDFNORMINV_P_LEFT8_I,
                                          RVV_CDFNORMINV_P_RIGHT8_I, t,
                                          PSTEP_I_ab (x_in_left,
                                                      RVV_CDFNORMINV_P_LEFT9_I,
                                                      RVV_CDFNORMINV_P_RIGHT9_I,
                                                      t, p,
                                                      vlen),
                                          vlen),
                              vlen),
                  vlen);

  VINT q = VMVI_VX (RVV_ERFINV_Q_LEFT10_I, vlen);
  q = VMERGE_VXM_I (q, RVV_ERFINV_Q_RIGHT10_I, x_in_left, vlen);
  q = PSTEP_I_ab (x_in_left, RVV_ERFINV_Q_RIGHT6_I,
                  RVV_ERFINV_Q_LEFT6_I, t,
                  PSTEP_I_ab (x_in_left, RVV_ERFINV_Q_RIGHT7_I,
                              RVV_ERFINV_Q_LEFT7_I, t,
                              PSTEP_I_ab (x_in_left, RVV_ERFINV_Q_RIGHT8_I,
                                          RVV_ERFINV_Q_LEFT8_I, t,
                                          PSTEP_I_ab (x_in_left,
                                                      RVV_ERFINV_Q_RIGHT9_I,
                                                      RVV_ERFINV_Q_LEFT9_I,
                                                      t, q,
                                                      vlen),
                                          vlen),
                              vlen),
                  vlen);

  p = PSTEP_I_ab (x_in_left, RVV_CDFNORMINV_P_LEFT0_I,
                  RVV_CDFNORMINV_P_RIGHT0_I, t,
                  PSTEP_I_ab (x_in_left, RVV_CDFNORMINV_P_LEFT1_I,
                              RVV_CDFNORMINV_P_RIGHT1_I, t,
                              PSTEP_I_ab (x_in_left, RVV_CDFNORMINV_P_LEFT2_I,
                                          RVV_CDFNORMINV_P_RIGHT2_I, t,
                                          PSTEP_I_ab (x_in_left,
                                                      RVV_CDFNORMINV_P_LEFT3_I,
                                                      RVV_CDFNORMINV_P_RIGHT3_I,
                                                      t,
                                                      PSTEP_I_ab (
                                                          x_in_left,
                                                          RVV_CDFNORMINV_P_LEFT4_I,
                                                          RVV_CDFNORMINV_P_RIGHT4_I,
                                                          t,
                                                          PSTEP_I_ab (
                                                              x_in_left,
                                                              RVV_CDFNORMINV_P_LEFT5_I,
                                                              RVV_CDFNORMINV_P_RIGHT5_I,
                                                              t, p, vlen),
                                                          vlen),
                                                      vlen),
                                          vlen),
                              vlen),
                  vlen);

  q = PSTEP_I_ab (x_in_left, RVV_ERFINV_Q_RIGHT0_I,
                  RVV_ERFINV_Q_LEFT0_I, t,
                  PSTEP_I_ab (x_in_left, RVV_ERFINV_Q_RIGHT1_I,
                              RVV_ERFINV_Q_LEFT1_I, t,
                              PSTEP_I_ab (x_in_left, RVV_ERFINV_Q_RIGHT2_I,
                                          RVV_ERFINV_Q_LEFT2_I, t,
                                          PSTEP_I_ab (x_in_left,
                                                      RVV_ERFINV_Q_RIGHT3_I,
                                                      RVV_ERFINV_Q_LEFT3_I,
                                                      t,
                                                      PSTEP_I_ab (
                                                          x_in_left,
                                                          RVV_ERFINV_Q_RIGHT4_I,
                                                          RVV_ERFINV_Q_LEFT4_I,
                                                          t,
                                                          PSTEP_I_ab (
                                                              x_in_left,
                                                              RVV_ERFINV_Q_RIGHT5_I,
                                                              RVV_ERFINV_Q_LEFT5_I,
                                                              t, q, vlen),
                                                          vlen),
                                                      vlen),
                                          vlen),
                              vlen),
                  vlen);

  VFLOAT p_hi = __riscv_vfcvt_f (p, vlen);
  VFLOAT p_lo
    = __riscv_vfcvt_f (__riscv_vsub (p, __riscv_vfcvt_x (p_hi, vlen), vlen),
                       vlen);
  VFLOAT delta_p0 = VFMV_VF (RVV_CDFNORMINV_DELTA_P0_RIGHT_D, vlen);
  delta_p0 = VFMERGE_VFM
    (delta_p0, RVV_CDFNORMINV_DELTA_P0_LEFT_D, x_in_left, vlen);
  p_lo = __riscv_vfadd (p_lo, delta_p0, vlen);

  VFLOAT q_hi = __riscv_vfcvt_f (q, vlen);
  VFLOAT q_lo
    = __riscv_vfcvt_f (__riscv_vsub (q, __riscv_vfcvt_x (q_hi, vlen), vlen),
                       vlen);
  VFLOAT delta_q0 = VFMV_VF (RVV_ERFINV_DELTA_Q0_LEFT_D, vlen);
  delta_q0 = VFMERGE_VFM
    (delta_q0, RVV_ERFINV_DELTA_Q0_RIGHT_D, x_in_left, vlen);
  q_lo = __riscv_vfadd (q_lo, delta_q0, vlen);

  if (__riscv_vcpop (x_is_tiny, vlen) > 0)
    {
      VFLOAT p_hi_tiny, p_lo_tiny, q_hi_tiny, q_lo_tiny;
      /* Fixed-point P/Q and their low parts for tiny inputs.  */
      {
        VINT p_hi_fixed = VMVI_VX (RVV_ERFCINV_P_TINY_HI9_I, vlen);
        VINT p_lo_fixed = VMVI_VX (RVV_ERFCINV_P_TINY_LO9_I, vlen);
        p_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO8_I, t_tiny, p_hi_fixed, p_lo_fixed, vlen);
        p_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI8_I, t_tiny, p_hi_fixed, vlen);
        p_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO7_I, t_tiny, p_hi_fixed, p_lo_fixed, vlen);
        p_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI7_I, t_tiny, p_hi_fixed, vlen);
        p_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO6_I, t_tiny, p_hi_fixed, p_lo_fixed, vlen);
        p_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI6_I, t_tiny, p_hi_fixed, vlen);
        p_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO5_I, t_tiny, p_hi_fixed, p_lo_fixed, vlen);
        p_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI5_I, t_tiny, p_hi_fixed, vlen);
        p_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO4_I, t_tiny, p_hi_fixed, p_lo_fixed, vlen);
        p_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI4_I, t_tiny, p_hi_fixed, vlen);
        p_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO3_I, t_tiny, p_hi_fixed, p_lo_fixed, vlen);
        p_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI3_I, t_tiny, p_hi_fixed, vlen);
        p_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO2_I, t_tiny, p_hi_fixed, p_lo_fixed, vlen);
        p_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI2_I, t_tiny, p_hi_fixed, vlen);
        p_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO1_I, t_tiny, p_hi_fixed, p_lo_fixed, vlen);
        p_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI1_I, t_tiny, p_hi_fixed, vlen);
        p_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO0_I, t_tiny, p_hi_fixed, p_lo_fixed, vlen);
        p_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI0_I, t_tiny, p_hi_fixed, vlen);

        VINT q_hi_fixed = VMVI_VX (RVV_ERFCINV_Q_TINY_HI9_I, vlen);
        VINT q_lo_fixed = VMVI_VX (RVV_ERFCINV_Q_TINY_LO9_I, vlen);
        q_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO8_I, t_tiny, q_hi_fixed, q_lo_fixed, vlen);
        q_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI8_I, t_tiny, q_hi_fixed, vlen);
        q_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO7_I, t_tiny, q_hi_fixed, q_lo_fixed, vlen);
        q_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI7_I, t_tiny, q_hi_fixed, vlen);
        q_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO6_I, t_tiny, q_hi_fixed, q_lo_fixed, vlen);
        q_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI6_I, t_tiny, q_hi_fixed, vlen);
        q_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO5_I, t_tiny, q_hi_fixed, q_lo_fixed, vlen);
        q_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI5_I, t_tiny, q_hi_fixed, vlen);
        q_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO4_I, t_tiny, q_hi_fixed, q_lo_fixed, vlen);
        q_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI4_I, t_tiny, q_hi_fixed, vlen);
        q_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO3_I, t_tiny, q_hi_fixed, q_lo_fixed, vlen);
        q_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI3_I, t_tiny, q_hi_fixed, vlen);
        q_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO2_I, t_tiny, q_hi_fixed, q_lo_fixed, vlen);
        q_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI2_I, t_tiny, q_hi_fixed, vlen);
        q_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO1_I, t_tiny, q_hi_fixed, q_lo_fixed, vlen);
        q_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI1_I, t_tiny, q_hi_fixed, vlen);
        q_lo_fixed = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO0_I, t_tiny, q_hi_fixed, q_lo_fixed, vlen);
        q_hi_fixed = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI0_I, t_tiny, q_hi_fixed, vlen);

        VFLOAT p_hi = __riscv_vfcvt_f (p_hi_fixed, vlen);
        VFLOAT p_lo = __riscv_vfcvt_f (p_lo_fixed, vlen);
        p_hi_tiny = __riscv_vfmadd
          (p_lo, RVV_ERFCINV_TINY_DF_SCALE_D, p_hi, vlen);
        p_lo_tiny = __riscv_vfmadd
          (p_lo, RVV_ERFCINV_TINY_DF_SCALE_D,
           __riscv_vfsub (p_hi, p_hi_tiny, vlen),
           vlen);
        VFLOAT q_hi = __riscv_vfcvt_f (q_hi_fixed, vlen);
        VFLOAT q_lo = __riscv_vfcvt_f (q_lo_fixed, vlen);
        q_hi_tiny = __riscv_vfmadd
          (q_lo, RVV_ERFCINV_TINY_DF_SCALE_D, q_hi, vlen);
        q_lo_tiny = __riscv_vfmadd
          (q_lo, RVV_ERFCINV_TINY_DF_SCALE_D,
           __riscv_vfsub (q_hi, q_hi_tiny, vlen),
           vlen);
      }
      VFLOAT sqrt2 = VFMV_VF (RVV_CDFNORMINV_SQRT_TWO_D, vlen);
      VFLOAT p_scaled_hi = __riscv_vfmul (p_hi_tiny, sqrt2, vlen);
      VFLOAT p_scaled_lo
        = __riscv_vfmsub (p_hi_tiny, sqrt2, p_scaled_hi, vlen);
      p_scaled_lo = __riscv_vfmacc (p_scaled_lo, p_lo_tiny, sqrt2, vlen);
      FAST2SUM (p_scaled_hi, p_scaled_lo, p_hi_tiny, p_lo_tiny, vlen);
      p_hi = VMERGE_VVM_F (p_hi, p_hi_tiny, x_is_tiny, vlen);
      p_lo = VMERGE_VVM_F (p_lo, p_lo_tiny, x_is_tiny, vlen);
      q_hi = VMERGE_VVM_F (q_hi, q_hi_tiny, x_is_tiny, vlen);
      q_lo = VMERGE_VVM_F (q_lo, q_lo_tiny, x_is_tiny, vlen);
    }

  VFLOAT y_hi = __riscv_vfmul (w_hi, p_hi, vlen);
  VFLOAT y_lo = __riscv_vfmsub (w_hi, p_hi, y_hi, vlen);
  y_lo = __riscv_vfmacc (y_lo, w_hi, p_lo, vlen);
  y_lo = __riscv_vfmacc (y_lo, w_lo, p_hi, vlen);

  DIV_N2D2 (y_hi, y_lo, q_hi, q_lo, w_hi, vlen);

  vy = __riscv_vfsgnj (w_hi, sign_src, vlen);
  vy = VMERGE_VVM_F (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

#undef RVV_CDFNORMINV_P_RIGHT0_I
#undef RVV_CDFNORMINV_P_RIGHT1_I
#undef RVV_CDFNORMINV_P_RIGHT2_I
#undef RVV_CDFNORMINV_P_RIGHT3_I
#undef RVV_CDFNORMINV_P_RIGHT4_I
#undef RVV_CDFNORMINV_P_RIGHT5_I
#undef RVV_CDFNORMINV_P_RIGHT6_I
#undef RVV_CDFNORMINV_P_RIGHT7_I
#undef RVV_CDFNORMINV_P_RIGHT8_I
#undef RVV_CDFNORMINV_P_RIGHT9_I
#undef RVV_CDFNORMINV_P_RIGHT10_I
#undef RVV_CDFNORMINV_P_LEFT0_I
#undef RVV_CDFNORMINV_P_LEFT1_I
#undef RVV_CDFNORMINV_P_LEFT2_I
#undef RVV_CDFNORMINV_P_LEFT3_I
#undef RVV_CDFNORMINV_P_LEFT4_I
#undef RVV_CDFNORMINV_P_LEFT5_I
#undef RVV_CDFNORMINV_P_LEFT6_I
#undef RVV_CDFNORMINV_P_LEFT7_I
#undef RVV_CDFNORMINV_P_LEFT8_I
#undef RVV_CDFNORMINV_P_LEFT9_I
#undef RVV_CDFNORMINV_P_LEFT10_I
#undef RVV_CDFNORMINV_DELTA_P0_RIGHT_D
#undef RVV_CDFNORMINV_DELTA_P0_LEFT_D
#undef RVV_CDFNORMINV_SQRT_TWO_D

#undef LMUL
#undef SIMDLEN
