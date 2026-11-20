/* Double-precision vector erfcinv function.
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

/* The complementary input transform reverses erfinv's branch labels:
   erfcinv's RIGHT branch uses erfinv's LEFT coefficients, and conversely.
   Reference those shared P/Q and negative-log coefficients directly.  The
   tiny-tail coefficients and probability thresholds are also shared with
   cdfnorminv; only the adjustment and quarantine value below are private.  */
#define RVV_ERFCINV_N_ADJUST 60
#define RVV_ERFCINV_TINY_QUARANTINE_Y_D 0x1.0p4

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx = x;
  VFLOAT vx_sign, vy, vy_special = VFMV_VF (fp_posZero, vlen);
  VBOOL special_args;

  SET_ROUNDTONEAREST;

  /* Handle exceptional inputs before the finite approximation.  */
  VUINT vclass = __riscv_vfclass (vx, vlen);
  IDENTIFY (vclass, 0x39F, special_args, vlen);
  VBOOL x_nan;
  IDENTIFY (vclass, class_NaN, x_nan, vlen);
  VFLOAT vx_cmp = VFMERGE_VFM (vx, fp_posOne, x_nan, vlen);
  VBOOL x_ge_2 = __riscv_vmfge (vx_cmp, RVV_TWO_D, vlen);
  special_args = __riscv_vmor (special_args, x_ge_2, vlen);

  if (__riscv_vcpop (special_args, vlen) > 0)
    {
      VBOOL x_gt_2 = __riscv_vmfgt (vx_cmp, RVV_TWO_D, vlen);
      VBOOL x_lt_0 = __riscv_vmflt (vx_cmp, fp_posZero, vlen);
      vx = VFMERGE_VFM (vx, fp_sNaN, x_gt_2, vlen);
      vx = VFMERGE_VFM (vx, fp_sNaN, x_lt_0, vlen);

      VFLOAT tmp = VFMV_VF (fp_posZero, vlen);
      VFLOAT x_tmp = __riscv_vfrsub (vx, fp_posOne, vlen);
      tmp = __riscv_vfsgnj (tmp, x_tmp, vlen);

      VBOOL x_eq_2 = __riscv_vmfeq (vx, RVV_TWO_D, vlen);
      VBOOL x_eq_0 = __riscv_vmfeq (vx, fp_posZero, vlen);
      VBOOL pm_inf = __riscv_vmor (x_eq_2, x_eq_0, vlen);
      tmp = VFREC7_M (pm_inf, tmp, vlen);

      /* Keep the clean definedness/operation-scope adaptation: the source
         spells this exceptional base as a masked vfsub, while the clean
         importer computes it unmasked and selects the exceptional lanes at
         the final merge.  */
      vy_special = __riscv_vfsub (vx, vx, vlen);
      vy_special = VMERGE_VVM_F (vy_special, tmp, pm_inf, vlen);

      vx = VFMERGE_VFM (vx, fp_posOne, special_args, vlen);
    }

  vx_sign = __riscv_vfrsub (vx, fp_posOne, vlen);
  VFLOAT two_minus_x = __riscv_vfadd (vx_sign, fp_posOne, vlen);
  VBOOL x_gt_1 = __riscv_vmflt (vx_sign, fp_posZero, vlen);
  vx = VMERGE_VVM_F (vx, two_minus_x, x_gt_1, vlen);

  VBOOL x_in_left = __riscv_vmfle (vx, RVV_ERFCINV_LEFT_THRESHOLD_D, vlen);

  VFLOAT w_hi_left = VFMV_VF (fp_posZero, vlen);
  VFLOAT w_lo_left = VFMV_VF (fp_posZero, vlen);
  VINT t_left = VMVI_VX (0, vlen);
  VINT t_tiny = VMVI_VX (0, vlen);
  VBOOL x_is_tiny = __riscv_vmsne (VMVU_VX (0, vlen), 0, vlen);

  if (__riscv_vcpop (x_in_left, vlen) > 0)
    {
      VFLOAT x_left = VFMV_VF (RVV_ERFCINV_LEFT_SEED_D, vlen);
      x_left = VMERGE_VVM_F (x_left, vx, x_in_left, vlen);
      x_is_tiny = __riscv_vmflt (x_left, RVV_ERFCINV_TINY_THRESHOLD_D, vlen);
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
          = I_AS_F (__riscv_vsll (__riscv_vrsub (n, EXP_BIAS, vlen), MAN_LEN,
                                  vlen));
        vx_in = __riscv_vfmul (vx_in, scale, vlen);
        n = __riscv_vsub (n, RVV_ERFCINV_N_ADJUST, vlen);
        VFLOAT n_flt = __riscv_vfcvt_f (n, vlen);
        VFLOAT numer = __riscv_vfrsub (vx_in, fp_posOne, vlen);
        numer = __riscv_vfadd (numer, numer, vlen);
        VFLOAT denom = __riscv_vfadd (vx_in, fp_posOne, vlen);
        VFLOAT delta_denom
          = __riscv_vfadd (__riscv_vfrsub (denom, fp_posOne, vlen), vx_in, vlen);
        VFLOAT r_hi, r_lo, r;
        DIV_N1D2 (numer, denom, delta_denom, r_hi, r_lo, vlen);
        r = __riscv_vfadd (r_hi, r_lo, vlen);
        VFLOAT a = __riscv_vfmadd (n_flt, -RVV_LOG2_HI_D, r_hi, vlen);
        VFLOAT b = __riscv_vfmsub (n_flt, -RVV_LOG2_HI_D, a, vlen);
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
        b = __riscv_vfmacc (b, -RVV_LOG2_LO_D, n_flt, vlen);
        b = __riscv_vfmacc (b, rcube, poly_left, vlen);
        FAST2SUM (a, b, y_hi, y_lo, vlen);
      }
      RVV_LIBMVEC_IMPL_NAME (inverse_sqrtx, LMUL)
        (y_hi, y_lo, &w_hi_left, &w_lo_left, &t_left, RVV_Q63_SCALE_D,
         RVV_Q63_INV_SCALE_D, vlen);
      if (__riscv_vcpop (x_is_tiny, vlen) > 0)
        {
          /* The 2^64 scale can overflow signed integer conversion for
             discarded non-tiny lanes.  Keep the source graph unchanged on
             tiny lanes while giving those lanes a defined, in-range input.  */
          VFLOAT y_hi_tiny
            = VFMV_VF (RVV_ERFCINV_TINY_QUARANTINE_Y_D, vlen);
          VFLOAT y_lo_tiny = VFMV_VF (fp_posZero, vlen);
          y_hi_tiny = VMERGE_VVM_F (y_hi_tiny, y_hi, x_is_tiny, vlen);
          y_lo_tiny = VMERGE_VVM_F (y_lo_tiny, y_lo, x_is_tiny, vlen);
          VFLOAT w_hi_dummy = VFMV_VF (fp_posZero, vlen);
          VFLOAT w_lo_dummy = VFMV_VF (fp_posZero, vlen);
          RVV_LIBMVEC_IMPL_NAME (inverse_sqrtx, LMUL)
            (y_hi_tiny, y_lo_tiny, &w_hi_dummy, &w_lo_dummy, &t_tiny,
             RVV_ERFCINV_TINY_T_SCALE_D,
             RVV_ERFCINV_TINY_T_SCALE_INV_D, vlen);
        }
    }

  VFLOAT w_hi = __riscv_vfrsub (vx, fp_posOne, vlen);
  VFLOAT w_lo = __riscv_vfrsub (w_hi, fp_posOne, vlen);
  w_lo = __riscv_vfsub (w_lo, vx, vlen);

  /* The right fixed-point argument is unused on left-tail lanes.  */
  VBOOL x_in_right = __riscv_vmnot (x_in_left, vlen);
  VINT t = VFCVT_X_F_M
    (x_in_right, __riscv_vfmul (w_hi, RVV_Q63_SCALE_D, vlen), vlen);
  VFLOAT delta_t = __riscv_vfmul (w_lo, RVV_Q63_SCALE_D, vlen);
  t = __riscv_vadd (t, __riscv_vfcvt_x (delta_t, vlen), vlen);

  t = VMERGE_VVM_I (t, t_left, x_in_left, vlen);
  w_hi = VMERGE_VVM_F (w_hi, w_hi_left, x_in_left, vlen);
  w_lo = VMERGE_VVM_F (w_lo, w_lo_left, x_in_left, vlen);

  VINT p = VMVI_VX (RVV_ERFINV_P_LEFT10_I, vlen);
  p = VMERGE_VXM_I (p, RVV_ERFINV_P_RIGHT10_I, x_in_left, vlen);
  p = PSTEP_I_ab (
    x_in_left, RVV_ERFINV_P_RIGHT6_I, RVV_ERFINV_P_LEFT6_I, t,
    PSTEP_I_ab (
      x_in_left, RVV_ERFINV_P_RIGHT7_I, RVV_ERFINV_P_LEFT7_I, t,
      PSTEP_I_ab (
        x_in_left, RVV_ERFINV_P_RIGHT8_I, RVV_ERFINV_P_LEFT8_I, t,
        PSTEP_I_ab (x_in_left, RVV_ERFINV_P_RIGHT9_I,
                    RVV_ERFINV_P_LEFT9_I, t, p,
                    vlen),
        vlen),
      vlen),
    vlen);

  VINT q = VMVI_VX (RVV_ERFINV_Q_LEFT10_I, vlen);
  q = VMERGE_VXM_I (q, RVV_ERFINV_Q_RIGHT10_I, x_in_left, vlen);
  q = PSTEP_I_ab (
    x_in_left, RVV_ERFINV_Q_RIGHT6_I, RVV_ERFINV_Q_LEFT6_I, t,
    PSTEP_I_ab (
      x_in_left, RVV_ERFINV_Q_RIGHT7_I, RVV_ERFINV_Q_LEFT7_I, t,
      PSTEP_I_ab (
        x_in_left, RVV_ERFINV_Q_RIGHT8_I, RVV_ERFINV_Q_LEFT8_I, t,
        PSTEP_I_ab (x_in_left, RVV_ERFINV_Q_RIGHT9_I,
                    RVV_ERFINV_Q_LEFT9_I, t, q,
                    vlen),
        vlen),
      vlen),
    vlen);

  /* Retain the last Q63 Horner product remainder in the low part.
     With nonsaturating RNE, the signed low word of
     poly*t - rounded_product*2^63 has magnitude at most 2^62.  */
  p = PSTEP_I_ab (x_in_left, RVV_ERFINV_P_RIGHT5_I,
                   RVV_ERFINV_P_LEFT5_I, t, p, vlen);
  p = PSTEP_I_ab (x_in_left, RVV_ERFINV_P_RIGHT4_I,
                   RVV_ERFINV_P_LEFT4_I, t, p, vlen);
  p = PSTEP_I_ab (x_in_left, RVV_ERFINV_P_RIGHT3_I,
                   RVV_ERFINV_P_LEFT3_I, t, p, vlen);
  p = PSTEP_I_ab (x_in_left, RVV_ERFINV_P_RIGHT2_I,
                   RVV_ERFINV_P_LEFT2_I, t, p, vlen);
  p = PSTEP_I_ab (x_in_left, RVV_ERFINV_P_RIGHT1_I,
                   RVV_ERFINV_P_LEFT1_I, t, p, vlen);
  VINT p_product = __riscv_vsmul (p, t, 1, vlen);
  VINT p_remainder = __riscv_vsub
    (__riscv_vmul (p, t, vlen),
     __riscv_vsll (p_product, 63, vlen), vlen);
  VFLOAT p_error = __riscv_vfmul
    (__riscv_vfcvt_f (p_remainder, vlen), 0x1.0p-63, vlen);
  p = __riscv_vsadd
    (p_product, VMERGE_VXM_I
       (VMVI_VX (RVV_ERFINV_P_LEFT0_I, vlen), RVV_ERFINV_P_RIGHT0_I,
        x_in_left, vlen), vlen);

  q = PSTEP_I_ab (x_in_left, RVV_ERFINV_Q_RIGHT5_I,
                   RVV_ERFINV_Q_LEFT5_I, t, q, vlen);
  q = PSTEP_I_ab (x_in_left, RVV_ERFINV_Q_RIGHT4_I,
                   RVV_ERFINV_Q_LEFT4_I, t, q, vlen);
  q = PSTEP_I_ab (x_in_left, RVV_ERFINV_Q_RIGHT3_I,
                   RVV_ERFINV_Q_LEFT3_I, t, q, vlen);
  q = PSTEP_I_ab (x_in_left, RVV_ERFINV_Q_RIGHT2_I,
                   RVV_ERFINV_Q_LEFT2_I, t, q, vlen);
  q = PSTEP_I_ab (x_in_left, RVV_ERFINV_Q_RIGHT1_I,
                   RVV_ERFINV_Q_LEFT1_I, t, q, vlen);
  VINT q_product = __riscv_vsmul (q, t, 1, vlen);
  VINT q_remainder = __riscv_vsub
    (__riscv_vmul (q, t, vlen),
     __riscv_vsll (q_product, 63, vlen), vlen);
  VFLOAT q_error = __riscv_vfmul
    (__riscv_vfcvt_f (q_remainder, vlen), 0x1.0p-63, vlen);
  q = __riscv_vsadd
    (q_product, VMERGE_VXM_I
       (VMVI_VX (RVV_ERFINV_Q_LEFT0_I, vlen), RVV_ERFINV_Q_RIGHT0_I,
        x_in_left, vlen), vlen);

  VFLOAT p_hi = __riscv_vfcvt_f (p, vlen);
  VFLOAT p_lo
    = __riscv_vfcvt_f (__riscv_vsub (p, __riscv_vfcvt_x (p_hi, vlen), vlen),
                       vlen);
  VFLOAT delta_p0 = VFMV_VF (RVV_ERFINV_DELTA_P0_LEFT_D, vlen);
  delta_p0 = VFMERGE_VFM (delta_p0, RVV_ERFINV_DELTA_P0_RIGHT_D,
                          x_in_left, vlen);
  p_lo = __riscv_vfadd (p_lo, delta_p0, vlen);

  VFLOAT q_hi = __riscv_vfcvt_f (q, vlen);
  VFLOAT q_lo
    = __riscv_vfcvt_f (__riscv_vsub (q, __riscv_vfcvt_x (q_hi, vlen), vlen),
                       vlen);
  VFLOAT delta_q0 = VFMV_VF (RVV_ERFINV_DELTA_Q0_LEFT_D, vlen);
  delta_q0 = VFMERGE_VFM (delta_q0, RVV_ERFINV_DELTA_Q0_RIGHT_D,
                          x_in_left, vlen);
  q_lo = __riscv_vfadd (q_lo, delta_q0, vlen);

  /* Compensate the ordinary left tail only; tiny P/Q is replaced below.  */
  p_lo = VMERGE_VVM_F
    (p_lo, __riscv_vfadd (p_lo, p_error, vlen), x_in_left, vlen);
  q_lo = VMERGE_VVM_F
    (q_lo, __riscv_vfadd (q_lo, q_error, vlen), x_in_left, vlen);

  if (__riscv_vcpop (x_is_tiny, vlen) > 0)
    {
      VFLOAT p_hi_tiny, p_lo_tiny, q_hi_tiny, q_lo_tiny;
      /* Fixed-point P/Q and their low parts for tiny inputs.  */
      {
        VINT p_hi = VMVI_VX (RVV_ERFCINV_P_TINY_HI9_I, vlen);
        VINT p_lo = VMVI_VX (RVV_ERFCINV_P_TINY_LO9_I, vlen);
        p_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO8_I, t_tiny, p_hi, p_lo, vlen);
        p_hi = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI8_I, t_tiny, p_hi, vlen);
        p_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO7_I, t_tiny, p_hi, p_lo, vlen);
        p_hi = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI7_I, t_tiny, p_hi, vlen);
        p_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO6_I, t_tiny, p_hi, p_lo, vlen);
        p_hi = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI6_I, t_tiny, p_hi, vlen);
        p_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO5_I, t_tiny, p_hi, p_lo, vlen);
        p_hi = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI5_I, t_tiny, p_hi, vlen);
        p_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO4_I, t_tiny, p_hi, p_lo, vlen);
        p_hi = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI4_I, t_tiny, p_hi, vlen);
        p_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO3_I, t_tiny, p_hi, p_lo, vlen);
        p_hi = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI3_I, t_tiny, p_hi, vlen);
        p_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO2_I, t_tiny, p_hi, p_lo, vlen);
        p_hi = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI2_I, t_tiny, p_hi, vlen);
        p_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO1_I, t_tiny, p_hi, p_lo, vlen);
        p_hi = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI1_I, t_tiny, p_hi, vlen);
        p_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_P_TINY_LO0_I, t_tiny, p_hi, p_lo, vlen);
        p_hi = PSTEP_I_HI (RVV_ERFCINV_P_TINY_HI0_I, t_tiny, p_hi, vlen);

        VINT q_hi = VMVI_VX (RVV_ERFCINV_Q_TINY_HI9_I, vlen);
        VINT q_lo = VMVI_VX (RVV_ERFCINV_Q_TINY_LO9_I, vlen);
        q_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO8_I, t_tiny, q_hi, q_lo, vlen);
        q_hi = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI8_I, t_tiny, q_hi, vlen);
        q_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO7_I, t_tiny, q_hi, q_lo, vlen);
        q_hi = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI7_I, t_tiny, q_hi, vlen);
        q_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO6_I, t_tiny, q_hi, q_lo, vlen);
        q_hi = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI6_I, t_tiny, q_hi, vlen);
        q_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO5_I, t_tiny, q_hi, q_lo, vlen);
        q_hi = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI5_I, t_tiny, q_hi, vlen);
        q_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO4_I, t_tiny, q_hi, q_lo, vlen);
        q_hi = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI4_I, t_tiny, q_hi, vlen);
        q_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO3_I, t_tiny, q_hi, q_lo, vlen);
        q_hi = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI3_I, t_tiny, q_hi, vlen);
        q_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO2_I, t_tiny, q_hi, q_lo, vlen);
        q_hi = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI2_I, t_tiny, q_hi, vlen);
        q_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO1_I, t_tiny, q_hi, q_lo, vlen);
        q_hi = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI1_I, t_tiny, q_hi, vlen);
        q_lo = RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
          (RVV_ERFCINV_Q_TINY_LO0_I, t_tiny, q_hi, q_lo, vlen);
        q_hi = PSTEP_I_HI (RVV_ERFCINV_Q_TINY_HI0_I, t_tiny, q_hi, vlen);

        VFLOAT a = __riscv_vfcvt_f (p_hi, vlen);
        p_lo_tiny = __riscv_vfcvt_f (p_lo, vlen);
        p_hi_tiny = __riscv_vfmadd
          (p_lo_tiny, RVV_ERFCINV_TINY_DF_SCALE_D, a, vlen);
        p_lo_tiny = __riscv_vfmadd
          (p_lo_tiny, RVV_ERFCINV_TINY_DF_SCALE_D,
           __riscv_vfsub (a, p_hi_tiny, vlen), vlen);

        VFLOAT b = __riscv_vfcvt_f (q_hi, vlen);
        q_lo_tiny = __riscv_vfcvt_f (q_lo, vlen);
        q_hi_tiny = __riscv_vfmadd
          (q_lo_tiny, RVV_ERFCINV_TINY_DF_SCALE_D, b, vlen);
        q_lo_tiny = __riscv_vfmadd
          (q_lo_tiny, RVV_ERFCINV_TINY_DF_SCALE_D,
           __riscv_vfsub (b, q_hi_tiny, vlen), vlen);
      }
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

  vy = w_hi;
  vy = __riscv_vfsgnj (vy, vx_sign, vlen);
  vy = VMERGE_VVM_F (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

#undef RVV_ERFCINV_N_ADJUST
#undef RVV_ERFCINV_TINY_QUARANTINE_Y_D

#undef LMUL
#undef SIMDLEN
