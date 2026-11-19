/* Double-precision vector erfc function.
   Copyright (C) 2026 Free Software Foundation, Inc.
   This file is part of the GNU C Library.

   The GNU C Library is free software; you can redistribute it and/or
   modify it under the terms of the GNU Lesser General Public License as
   published by the Free Software Foundation; either version 2.1 of the
   License, or (at your option) any later version.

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

/* Private coefficients and helpers are scoped to this LMUL instance.  */
#define RVV_ERFC_NEG_A_SCALED_D -0x1.ep+64
#define RVV_ERFC_B_FOR_TRANS_D 0x1.04p+2
#define RVV_ERFC_MAX_CLIP_D 0x1.cp4
#define RVV_ERFC_P0_I 0x4f33682d757709e8LL
#define RVV_ERFC_P1_I -0x95970864bc25c71LL
#define RVV_ERFC_P2_I 0xa377a56796fd6fLL
#define RVV_ERFC_P3_I 0x5ea2d221c412d2dLL
#define RVV_ERFC_P4_I -0x8f0caa24847e2a3LL
#define RVV_ERFC_P5_I 0x8ac6781d49af506LL
#define RVV_ERFC_P6_I -0x67476ebb9bc1f58LL
#define RVV_ERFC_P7_I 0x3d0ed00f93b86cbLL
#define RVV_ERFC_P8_I -0x1c36fb9d9556ac0LL
#define RVV_ERFC_P9_I 0x96c3f45eaad23bLL
#define RVV_ERFC_P10_I -0x1a6d434ab9ada1LL
#define RVV_ERFC_P11_I -0x4dd9356c9c3f8LL
#define RVV_ERFC_P12_I 0x4bb31b11d0a1aLL
#define RVV_ERFC_P13_I -0xf2d325083d5bLL
#define RVV_ERFC_P14_I -0x52720383749fLL
#define RVV_ERFC_P15_I 0x33f7f3f6cb7dLL
#define RVV_ERFC_P16_I 0x4ed13a394fLL
#define RVV_ERFC_P17_I -0x770e9d9af50LL
#define RVV_ERFC_P18_I 0x108f3f3cf59LL
#define RVV_ERFC_P19_I 0x101b7f3c485LL
#define RVV_ERFC_P20_I -0x3ab6fb75adLL
#define RVV_ERFC_P21_I -0x237088721cLL
#define RVV_ERFC_P22_I 0x6ed93407eLL
#define RVV_ERFC_P23_I 0x3dbfb2c72LL

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx = x;
  VFLOAT vx_orig = vx;
  VFLOAT vy, vy_special = VFMV_VF (fp_posZero, vlen);
  VBOOL special_args;

  SET_ROUNDTONEAREST;

  /* Handle exceptional inputs before the finite approximation.  */
  VUINT vclass = __riscv_vfclass (vx, vlen);
  IDENTIFY (vclass, class_NaN | class_Inf, special_args, vlen);
  if (__riscv_vcpop (special_args, vlen) > 0)
    {
      VBOOL id_mask;
      IDENTIFY (vclass, class_NaN, id_mask, vlen);
      VFLOAT nan_val = __riscv_vfadd (id_mask, vx, vx, vlen);
      vy_special = __riscv_vmerge (vy_special, nan_val, id_mask, vlen);
      IDENTIFY (vclass, class_posInf, id_mask, vlen);
      vy_special = __riscv_vfmerge (vy_special, fp_posZero, id_mask, vlen);
      IDENTIFY (vclass, class_negInf, id_mask, vlen);
      vy_special = __riscv_vfmerge (vy_special, RVV_TWO_D, id_mask, vlen);
      vx = __riscv_vfmerge (vx, fp_posZero, special_args, vlen);
    }

  vx = __riscv_vfsgnj (vx, fp_posOne, vlen);
  vx = __riscv_vfmin (vx, RVV_ERFC_MAX_CLIP_D, vlen);
  vx = __riscv_vfmax (vx, RVV_ERFC_MIN_CLIP_D, vlen);

  /* Compensated input transform to Q63.  */
  VINT r;
  {
    VFLOAT denom = __riscv_vfadd (vx, RVV_ERFC_B_FOR_TRANS_D, vlen);
    VFLOAT delta_denom = __riscv_vfrsub (denom, RVV_ERFC_B_FOR_TRANS_D, vlen);
    delta_denom = __riscv_vfadd (delta_denom, vx, vlen);
    VFLOAT one = VFMV_VF (fp_posOne, vlen);
    VFLOAT recip, delta_recip;
    DIV_N1D2 (one, denom, delta_denom, recip, delta_recip, vlen);
    VFLOAT numer = __riscv_vfmul (vx, RVV_Q63_SCALE_D, vlen);
    numer = __riscv_vfadd (numer, RVV_ERFC_NEG_A_SCALED_D, vlen);
    VFLOAT delta_numer = __riscv_vfrsub (numer, RVV_ERFC_NEG_A_SCALED_D, vlen);
    delta_numer = __riscv_vfmacc (delta_numer, RVV_Q63_SCALE_D, vx, vlen);
    VFLOAT q = __riscv_vfmul (numer, recip, vlen);
    VFLOAT delta_q = __riscv_vfmsub (numer, recip, q, vlen);
    delta_q = __riscv_vfmacc (delta_q, numer, delta_recip, vlen);
    delta_q = __riscv_vfmacc (delta_q, delta_numer, recip, vlen);
    VINT r_hi = __riscv_vfcvt_x (q, vlen);
    r = __riscv_vadd (r_hi, __riscv_vfcvt_x (delta_q, vlen), vlen);
  }

  VINT n, a;
  vy = vx;
  RVV_LIBMVEC_IMPL_NAME (cdfnorm_erfc_exp_neg_ab, LMUL) (vx, vy, &n, &a, vlen);

  VINT p_right = PSTEP_I (
      RVV_ERFC_P16_I, r,
      PSTEP_I (
          RVV_ERFC_P17_I, r,
          PSTEP_I (RVV_ERFC_P18_I, r,
                   PSTEP_I (RVV_ERFC_P19_I, r,
                            PSTEP_I (RVV_ERFC_P20_I, r,
                                     PSTEP_I (RVV_ERFC_P21_I, r,
                                              PSTEP_I (RVV_ERFC_P22_I,
                                                       RVV_ERFC_P23_I,
                                                       r, vlen),
                                              vlen),
                                     vlen),
                            vlen),
                   vlen),
          vlen),
      vlen);

  VINT r_8 = __riscv_vsmul (r, r, 1, vlen);
  r_8 = __riscv_vsmul (r_8, r_8, 1, vlen);
  r_8 = __riscv_vsmul (r_8, r_8, 1, vlen);

  VINT p_mid = PSTEP_I (
      RVV_ERFC_P8_I, r,
      PSTEP_I (
          RVV_ERFC_P9_I, r,
          PSTEP_I (RVV_ERFC_P10_I, r,
                   PSTEP_I (RVV_ERFC_P11_I, r,
                            PSTEP_I (RVV_ERFC_P12_I, r,
                                     PSTEP_I (RVV_ERFC_P13_I, r,
                                              PSTEP_I (RVV_ERFC_P14_I,
                                                       RVV_ERFC_P15_I,
                                                       r, vlen),
                                              vlen),
                                     vlen),
                            vlen),
                   vlen),
          vlen),
      vlen);

  p_right = __riscv_vsmul (r_8, p_right, 1, vlen);
  p_right = __riscv_vadd (p_right, p_mid, vlen);
  p_right = __riscv_vsmul (r_8, p_right, 1, vlen);

  VINT p_left = PSTEP_I (
      RVV_ERFC_P0_I, r,
      PSTEP_I (
          RVV_ERFC_P1_I, r,
          PSTEP_I (RVV_ERFC_P2_I, r,
                   PSTEP_I (RVV_ERFC_P3_I, r,
                            PSTEP_I (RVV_ERFC_P4_I, r,
                                     PSTEP_I (RVV_ERFC_P5_I, r,
                                              PSTEP_I (RVV_ERFC_P6_I,
                                                       RVV_ERFC_P7_I,
                                                       r, vlen),
                                              vlen),
                                     vlen),
                            vlen),
                   vlen),
          vlen),
      vlen);

  VINT p = __riscv_vadd (p_left, p_right, vlen);

  VINT m, b;
  RVV_LIBMVEC_IMPL_NAME (cdfnorm_erfc_recip_scale, LMUL) (vx, &b, &m, vlen);

  p = __riscv_vsmul (p, a, 1, vlen);
  p = __riscv_vsmul (p, b, 1, vlen);
  n = __riscv_vsub (n, m, vlen);
  n = __riscv_vadd (n, 2, vlen);

  VUINT ell = I_AS_U (__riscv_vrsub (n, -60, vlen));
  ell = __riscv_vminu (ell, 63, vlen);
  VINT pp = __riscv_vsra (p, ell, vlen);
  VINT q = VMVI_VX (1, vlen);
  q = __riscv_vsll (q, 61, vlen);
  q = __riscv_vsub (q, pp, vlen);
  VFLOAT vz = __riscv_vfcvt_f (q, vlen);
  vz = __riscv_vfmul (vz, RVV_Q60_SCALE_D, vlen);

  vy = __riscv_vfcvt_f (p, vlen);
  FAST_LDEXP (vy, n, vlen);

  /* Compare only sanitized inputs; the final merge restores NaNs.  */
  VFLOAT vx_cmp = __riscv_vfmerge (vx_orig, fp_posZero, special_args, vlen);
  VBOOL x_is_neg = __riscv_vmflt (vx_cmp, fp_posZero, vlen);
  vy = __riscv_vmerge (vy, vz, x_is_neg, vlen);
  vy = __riscv_vmerge (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

#undef RVV_ERFC_NEG_A_SCALED_D
#undef RVV_ERFC_B_FOR_TRANS_D
#undef RVV_ERFC_MAX_CLIP_D
#undef RVV_ERFC_P0_I
#undef RVV_ERFC_P1_I
#undef RVV_ERFC_P2_I
#undef RVV_ERFC_P3_I
#undef RVV_ERFC_P4_I
#undef RVV_ERFC_P5_I
#undef RVV_ERFC_P6_I
#undef RVV_ERFC_P7_I
#undef RVV_ERFC_P8_I
#undef RVV_ERFC_P9_I
#undef RVV_ERFC_P10_I
#undef RVV_ERFC_P11_I
#undef RVV_ERFC_P12_I
#undef RVV_ERFC_P13_I
#undef RVV_ERFC_P14_I
#undef RVV_ERFC_P15_I
#undef RVV_ERFC_P16_I
#undef RVV_ERFC_P17_I
#undef RVV_ERFC_P18_I
#undef RVV_ERFC_P19_I
#undef RVV_ERFC_P20_I
#undef RVV_ERFC_P21_I
#undef RVV_ERFC_P22_I
#undef RVV_ERFC_P23_I

#undef LMUL
#undef SIMDLEN
