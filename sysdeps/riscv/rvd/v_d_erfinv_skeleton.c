/* Double-precision vector erfinv function.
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

/* Private constants.  Coefficients also used by erfcinv or cdfnorminv
   remain in the shared inverse-family block.  */
#define RVV_ERFINV_RTPI_BY2_HI_D 0x1.c5bf891b4ef6ap-1
#define RVV_ERFINV_RTPI_BY2_LO_D 0x1.4f38760a41abbp-54
#define RVV_ERFINV_RIGHT_THRESHOLD_D 0x1.7p-1
#define RVV_ERFINV_RIGHT_SAFE_X_D 0x1.8p-1
#define RVV_ERFINV_SMALL_EXPONENT 30
#define RVV_ERFINV_N_ADJUST 0

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx = x;
  VFLOAT vx_orig = vx;
  VFLOAT vy, vy_special = VFMV_VF (fp_posZero, vlen);
  VBOOL special_args;

  SET_ROUNDTONEAREST;

  /* Handle exceptional and small inputs before the finite approximation.  */
  VUINT expo_x
    = __riscv_vand (__riscv_vsrl (F_AS_U (vx), MAN_LEN, vlen), 0x7FF, vlen);
  VBOOL x_large = __riscv_vmsgeu (expo_x, EXP_BIAS, vlen);
  VBOOL x_small
    = __riscv_vmsltu (expo_x, EXP_BIAS - RVV_ERFINV_SMALL_EXPONENT, vlen);
  special_args = __riscv_vmor (x_large, x_small, vlen);

  if (__riscv_vcpop (special_args, vlen) > 0)
    {
      VFLOAT abs_x = __riscv_vfsgnj (vx, fp_posOne, vlen);
      /* Integer classification leaves quiet NaNs quiet.  The masked
         addition below supplies invalid for domain errors and sNaNs.  */
      VUINT abs_bits = F_AS_U (abs_x);
      VBOOL x_gt_1 = __riscv_vmand
        (__riscv_vmsgtu (abs_bits, 0x3ff0000000000000ULL, vlen),
         __riscv_vmsleu (abs_bits, 0x7ff0000000000000ULL, vlen), vlen);
      VBOOL x_eq_1 = __riscv_vmseq (abs_bits, 0x3ff0000000000000ULL, vlen);
      vx = VFMERGE_VFM (vx, fp_sNaN, x_gt_1, vlen);

      VFLOAT tmp = VFMV_VF (fp_posZero, vlen);
      tmp = __riscv_vfsgnj (tmp, vx, vlen);
      tmp = __riscv_vfrec7 (x_eq_1, tmp, vlen);

      vy_special = VFADD_VV_M (special_args, vx, vx, vlen);
      vy_special = VMERGE_VVM_F (vy_special, tmp, x_eq_1, vlen);

      tmp = __riscv_vfmul (x_small, vx, RVV_ERFINV_RTPI_BY2_LO_D, vlen);
      tmp = __riscv_vfmacc (x_small, tmp, RVV_ERFINV_RTPI_BY2_HI_D, vx,
                            vlen);
      vy_special = VMERGE_VVM_F (vy_special, tmp, x_small, vlen);

      vx = VFMERGE_VFM (vx, fp_posZero, special_args, vlen);
    }

  vx = __riscv_vfsgnj (vx, fp_posOne, vlen);
  VBOOL x_in_right = __riscv_vmfge (vx, RVV_ERFINV_RIGHT_THRESHOLD_D, vlen);

  VFLOAT w_hi_right = VFMV_VF (fp_posZero, vlen);
  VFLOAT w_lo_right = VFMV_VF (fp_posZero, vlen);
  VINT t_right = VMVI_VX (0, vlen);

  if (__riscv_vcpop (x_in_right, vlen) > 0)
    {
      VFLOAT vx_right
        = VFMERGE_VFM (vx, RVV_ERFINV_RIGHT_SAFE_X_D,
                       __riscv_vmnot (x_in_right, vlen), vlen);
      VFLOAT one_minus_x = __riscv_vfrsub (vx_right, fp_posOne, vlen);
      VINT n_adjust = VMVI_VX (RVV_ERFINV_N_ADJUST, vlen);
      VFLOAT y_hi, y_lo;
      /* Compensated negative logarithm for the right tail.  */
      {
        VFLOAT vx_in = one_minus_x;
        VINT n
          = __riscv_vadd (__riscv_vsra (F_AS_I (vx_in), MAN_LEN - 8, vlen), 0x96,
                          vlen);
        n = __riscv_vsub (__riscv_vsra (n, 8, vlen), EXP_BIAS, vlen);
        VFLOAT scale
          = I_AS_F (__riscv_vsll (__riscv_vrsub (n, EXP_BIAS, vlen), MAN_LEN,
                                  vlen));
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
        (y_hi, y_lo, &w_hi_right, &w_lo_right, &t_right, RVV_Q63_SCALE_D,
         RVV_Q63_INV_SCALE_D, vlen);
    }

  VINT t = __riscv_vfcvt_x (__riscv_vfmul (vx, RVV_Q63_SCALE_D, vlen),
                            vlen);
  t = VMERGE_VVM_I (t, t_right, x_in_right, vlen);

  VFLOAT w_hi = vx;
  VFLOAT w_lo = VFMV_VF (fp_posZero, vlen);
  w_hi = VMERGE_VVM_F (w_hi, w_hi_right, x_in_right, vlen);
  w_lo = VMERGE_VVM_F (w_lo, w_lo_right, x_in_right, vlen);

  VINT p = VMVI_VX (RVV_ERFINV_P_LEFT10_I, vlen);
  p = VMERGE_VXM_I (p, RVV_ERFINV_P_RIGHT10_I, x_in_right, vlen);
  p = PSTEP_I_ab (x_in_right, RVV_ERFINV_P_RIGHT6_I,
                  RVV_ERFINV_P_LEFT6_I, t,
                  PSTEP_I_ab (x_in_right, RVV_ERFINV_P_RIGHT7_I,
                              RVV_ERFINV_P_LEFT7_I,
                              t,
                              PSTEP_I_ab (x_in_right, RVV_ERFINV_P_RIGHT8_I,
                                          RVV_ERFINV_P_LEFT8_I, t,
                                          PSTEP_I_ab (x_in_right,
                                                      RVV_ERFINV_P_RIGHT9_I,
                                                      RVV_ERFINV_P_LEFT9_I,
                                                      t, p,
                                                      vlen),
                                          vlen),
                              vlen),
                  vlen);

  VINT q = VMVI_VX (RVV_ERFINV_Q_LEFT10_I, vlen);
  q = VMERGE_VXM_I (q, RVV_ERFINV_Q_RIGHT10_I, x_in_right, vlen);
  q = PSTEP_I_ab (x_in_right, RVV_ERFINV_Q_RIGHT6_I,
                  RVV_ERFINV_Q_LEFT6_I, t,
                  PSTEP_I_ab (x_in_right, RVV_ERFINV_Q_RIGHT7_I,
                              RVV_ERFINV_Q_LEFT7_I,
                              t,
                              PSTEP_I_ab (x_in_right, RVV_ERFINV_Q_RIGHT8_I,
                                          RVV_ERFINV_Q_LEFT8_I, t,
                                          PSTEP_I_ab (x_in_right,
                                                      RVV_ERFINV_Q_RIGHT9_I,
                                                      RVV_ERFINV_Q_LEFT9_I,
                                                      t, q,
                                                      vlen),
                                          vlen),
                              vlen),
                  vlen);

  p = PSTEP_I_ab (x_in_right, RVV_ERFINV_P_RIGHT0_I,
                  RVV_ERFINV_P_LEFT0_I, t,
                  PSTEP_I_ab (x_in_right, RVV_ERFINV_P_RIGHT1_I,
                              RVV_ERFINV_P_LEFT1_I,
                              t,
                              PSTEP_I_ab (x_in_right, RVV_ERFINV_P_RIGHT2_I,
                                          RVV_ERFINV_P_LEFT2_I, t,
                                          PSTEP_I_ab (x_in_right,
                                                      RVV_ERFINV_P_RIGHT3_I,
                                                      RVV_ERFINV_P_LEFT3_I,
                                                      t,
                                                      PSTEP_I_ab (
                                                          x_in_right,
                                                          RVV_ERFINV_P_RIGHT4_I,
                                                          RVV_ERFINV_P_LEFT4_I,
                                                          t,
                                                          PSTEP_I_ab (
                                                              x_in_right,
                                                              RVV_ERFINV_P_RIGHT5_I,
                                                              RVV_ERFINV_P_LEFT5_I,
                                                              t, p, vlen),
                                                          vlen),
                                                      vlen),
                                          vlen),
                              vlen),
                  vlen);

  q = PSTEP_I_ab (x_in_right, RVV_ERFINV_Q_RIGHT0_I,
                  RVV_ERFINV_Q_LEFT0_I, t,
                  PSTEP_I_ab (x_in_right, RVV_ERFINV_Q_RIGHT1_I,
                              RVV_ERFINV_Q_LEFT1_I,
                              t,
                              PSTEP_I_ab (x_in_right, RVV_ERFINV_Q_RIGHT2_I,
                                          RVV_ERFINV_Q_LEFT2_I, t,
                                          PSTEP_I_ab (x_in_right,
                                                      RVV_ERFINV_Q_RIGHT3_I,
                                                      RVV_ERFINV_Q_LEFT3_I,
                                                      t,
                                                      PSTEP_I_ab (
                                                          x_in_right,
                                                          RVV_ERFINV_Q_RIGHT4_I,
                                                          RVV_ERFINV_Q_LEFT4_I,
                                                          t,
                                                          PSTEP_I_ab (
                                                              x_in_right,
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
  VFLOAT delta_p0 = VFMV_VF (RVV_ERFINV_DELTA_P0_LEFT_D, vlen);
  delta_p0 = VFMERGE_VFM (delta_p0, RVV_ERFINV_DELTA_P0_RIGHT_D,
                          x_in_right, vlen);
  p_lo = __riscv_vfadd (p_lo, delta_p0, vlen);

  VFLOAT q_hi = __riscv_vfcvt_f (q, vlen);
  VFLOAT q_lo
    = __riscv_vfcvt_f (__riscv_vsub (q, __riscv_vfcvt_x (q_hi, vlen), vlen),
                       vlen);
  VFLOAT delta_q0 = VFMV_VF (RVV_ERFINV_DELTA_Q0_LEFT_D, vlen);
  delta_q0 = VFMERGE_VFM (delta_q0, RVV_ERFINV_DELTA_Q0_RIGHT_D,
                          x_in_right, vlen);
  q_lo = __riscv_vfadd (q_lo, delta_q0, vlen);

  VFLOAT y_hi = __riscv_vfmul (w_hi, p_hi, vlen);
  VFLOAT y_lo = __riscv_vfmsub (w_hi, p_hi, y_hi, vlen);
  y_lo = __riscv_vfmacc (y_lo, w_hi, p_lo, vlen);
  y_lo = __riscv_vfmacc (y_lo, w_lo, p_hi, vlen);

  DIV_N2D2 (y_hi, y_lo, q_hi, q_lo, w_hi, vlen);
  vy = w_hi;

  vy = __riscv_vfsgnj (vy, vx_orig, vlen);
  vy = VMERGE_VVM_F (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

#undef RVV_ERFINV_RTPI_BY2_HI_D
#undef RVV_ERFINV_RTPI_BY2_LO_D
#undef RVV_ERFINV_RIGHT_THRESHOLD_D
#undef RVV_ERFINV_RIGHT_SAFE_X_D
#undef RVV_ERFINV_SMALL_EXPONENT
#undef RVV_ERFINV_N_ADJUST

#undef LMUL
#undef SIMDLEN
