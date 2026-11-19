/* Double-precision vector cdfnorm function.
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

/* Private coefficients and helpers are scoped to this LMUL instance.  */
#define RVV_CDFNORM_P0_I 0x6c25c9f6cfd132e7LL
#define RVV_CDFNORM_P1_I -0x5abb8f458c7895fLL
#define RVV_CDFNORM_P2_I -0x5ea2dcf3956792cLL
#define RVV_CDFNORM_P3_I ((int64_t) UINT64_C (0xdd22963d83fa7d8))
#define RVV_CDFNORM_P4_I -0x107d667db8b90c84LL
#define RVV_CDFNORM_P5_I ((int64_t) UINT64_C (0xea0acc44786d840))
#define RVV_CDFNORM_P6_I -0xa5e5b52ef29e23aLL
#define RVV_CDFNORM_P7_I 0x5ef73d5784d9dc6LL
#define RVV_CDFNORM_P8_I -0x2acb1deb9208ae5LL
#define RVV_CDFNORM_P9_I 0xdf0d75186479cfLL
#define RVV_CDFNORM_P10_I -0x25493132730985LL
#define RVV_CDFNORM_P11_I -0x7daed4327549cLL
#define RVV_CDFNORM_P12_I 0x6ff2fb205b4f9LL
#define RVV_CDFNORM_P13_I -0x15242feefcc0fLL
#define RVV_CDFNORM_P14_I -0x7f14d7432d2bLL
#define RVV_CDFNORM_P15_I 0x4b2791427dabLL
#define RVV_CDFNORM_P16_I 0x17d0499cfa7LL
#define RVV_CDFNORM_P17_I -0xae9fb960b85LL
#define RVV_CDFNORM_P18_I 0x15d4aa6975cLL
#define RVV_CDFNORM_P19_I 0x17cff734612LL
#define RVV_CDFNORM_P20_I -0x505ad971f3LL
#define RVV_CDFNORM_P21_I -0x34366c3ea9LL
#define RVV_CDFNORM_P22_I 0x97dfa0691LL
#define RVV_CDFNORM_P23_I 0x591d3b55aLL
#define RVV_CDFNORM_NEG_A_SCALED_D -0x1.536p+65
#define RVV_CDFNORM_B_FOR_TRANS_D 0x1.6fap+2
#define RVV_CDFNORM_MAX_CLIP_D 0x1.4p5
#define RVV_CDFNORM_SCALE_NEG_Q61_D 0x1.0p-61

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  SET_ROUNDTONEAREST;

  VFLOAT vx = x;
  VFLOAT vx_orig, vy, vy_special;
  VBOOL special_args;
  vx_orig = vx;
  vy_special = VFMV_VF (fp_posZero, vlen);

  /* Handle exceptional inputs before the finite approximation.  */
  VUINT vclass = __riscv_vfclass (vx, vlen);
  IDENTIFY (vclass, class_NaN | class_Inf, special_args, vlen);
  UINT nb_special_args = __riscv_vcpop (special_args, vlen);
  if (nb_special_args > 0)
    {
      VBOOL id_mask;
      IDENTIFY (vclass, class_NaN, id_mask, vlen);
      VFLOAT nan_val = __riscv_vfadd (id_mask, vx, vx, vlen);
      vy_special = __riscv_vmerge (vy_special, nan_val, id_mask, vlen);
      IDENTIFY (vclass, class_posInf, id_mask, vlen);
      vy_special = __riscv_vfmerge (vy_special, fp_posOne, id_mask, vlen);
      IDENTIFY (vclass, class_negInf, id_mask, vlen);
      vy_special = __riscv_vfmerge (vy_special, fp_posZero, id_mask, vlen);
      vx = __riscv_vfmerge (vx, fp_posZero, special_args, vlen);
    }

  vx = __riscv_vfsgnj (vx, fp_posOne, vlen);
  vx = __riscv_vfmin (vx, RVV_CDFNORM_MAX_CLIP_D, vlen);
  vx = __riscv_vfmax (vx, RVV_ERFC_MIN_CLIP_D, vlen);

  /* Compensated input transform to Q63.  */
  VINT r;
  {
    VFLOAT denom = __riscv_vfadd (vx, RVV_CDFNORM_B_FOR_TRANS_D, vlen);
    VFLOAT d_denom = __riscv_vfrsub (denom, RVV_CDFNORM_B_FOR_TRANS_D, vlen);
    d_denom = __riscv_vfadd (d_denom, vx, vlen);
    VFLOAT one = VFMV_VF (fp_posOne, vlen);
    VFLOAT recip, d_recip;
    DIV_N1D2 (one, denom, d_denom, recip, d_recip, vlen);
    VFLOAT numer = __riscv_vfmul (vx, RVV_Q63_SCALE_D, vlen);
    numer = __riscv_vfadd (numer, RVV_CDFNORM_NEG_A_SCALED_D, vlen);
    VFLOAT d_numer = __riscv_vfrsub (numer, RVV_CDFNORM_NEG_A_SCALED_D, vlen);
    d_numer = __riscv_vfmacc (d_numer, RVV_Q63_SCALE_D, vx, vlen);
    VFLOAT rr = __riscv_vfmul (numer, recip, vlen);
    VFLOAT d_r = __riscv_vfmsub (numer, recip, rr, vlen);
    d_r = __riscv_vfmacc (d_r, numer, d_recip, vlen);
    d_r = __riscv_vfmacc (d_r, d_numer, recip, vlen);
    VINT r_hi = __riscv_vfcvt_x (rr, vlen);
    r = __riscv_vadd (r_hi, __riscv_vfcvt_x (d_r, vlen), vlen);
  }

  VINT n, a;
  vy = __riscv_vfmul (vx, RVV_HALF_D, vlen);
  RVV_LIBMVEC_IMPL_NAME (cdfnorm_erfc_exp_neg_ab, LMUL) (vx, vy, &n, &a, vlen);

  VINT p_right
    = PSTEP_I (RVV_CDFNORM_P16_I, r,
        PSTEP_I (RVV_CDFNORM_P17_I, r,
          PSTEP_I (RVV_CDFNORM_P18_I, r,
            PSTEP_I (RVV_CDFNORM_P19_I, r,
              PSTEP_I (RVV_CDFNORM_P20_I, r,
                PSTEP_I (RVV_CDFNORM_P21_I, r,
                  PSTEP_I (RVV_CDFNORM_P22_I, RVV_CDFNORM_P23_I,
                           r, vlen),
                  vlen),
                vlen),
              vlen),
            vlen),
          vlen),
        vlen);

  VINT r8 = __riscv_vsmul (r, r, 1, vlen);
  r8 = __riscv_vsmul (r8, r8, 1, vlen);
  r8 = __riscv_vsmul (r8, r8, 1, vlen);

  VINT p_mid
    = PSTEP_I (RVV_CDFNORM_P8_I, r,
        PSTEP_I (RVV_CDFNORM_P9_I, r,
          PSTEP_I (RVV_CDFNORM_P10_I, r,
            PSTEP_I (RVV_CDFNORM_P11_I, r,
              PSTEP_I (RVV_CDFNORM_P12_I, r,
                PSTEP_I (RVV_CDFNORM_P13_I, r,
                  PSTEP_I (RVV_CDFNORM_P14_I, RVV_CDFNORM_P15_I,
                           r, vlen),
                  vlen),
                vlen),
              vlen),
            vlen),
          vlen),
        vlen);

  p_right = __riscv_vsmul (r8, p_right, 1, vlen);
  p_right = __riscv_vadd (p_right, p_mid, vlen);
  p_right = __riscv_vsmul (r8, p_right, 1, vlen);

  VINT p_left
    = PSTEP_I (RVV_CDFNORM_P0_I, r,
        PSTEP_I (RVV_CDFNORM_P1_I, r,
          PSTEP_I (RVV_CDFNORM_P2_I, r,
            PSTEP_I (RVV_CDFNORM_P3_I, r,
              PSTEP_I (RVV_CDFNORM_P4_I, r,
                PSTEP_I (RVV_CDFNORM_P5_I, r,
                  PSTEP_I (RVV_CDFNORM_P6_I, RVV_CDFNORM_P7_I,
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
  n = __riscv_vadd (n, 1, vlen);

  VUINT ell = I_AS_U (__riscv_vrsub (n, -61, vlen));
  ell = __riscv_vminu (ell, 63, vlen);
  VINT pp = __riscv_vsra (p, ell, vlen);
  VINT q = VMVI_VX (1, vlen);
  q = __riscv_vsll (q, 61, vlen);
  q = __riscv_vsub (q, pp, vlen);
  VFLOAT vz = __riscv_vfcvt_f (q, vlen);
  vz = __riscv_vfmul (vz, RVV_CDFNORM_SCALE_NEG_Q61_D, vlen);

  vy = __riscv_vfcvt_f (p, vlen);
  FAST_LDEXP (vy, n, vlen);

  /* The original sign is needed here, but NaN comparisons must not
     introduce invalid after their exceptional result was prepared.  */
  VBOOL x_is_pos = __riscv_vmsgt (F_AS_I (vx_orig), 0, vlen);
  vy = __riscv_vmerge (vy, vz, x_is_pos, vlen);
  vy = __riscv_vmerge (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

#undef RVV_CDFNORM_P0_I
#undef RVV_CDFNORM_P1_I
#undef RVV_CDFNORM_P2_I
#undef RVV_CDFNORM_P3_I
#undef RVV_CDFNORM_P4_I
#undef RVV_CDFNORM_P5_I
#undef RVV_CDFNORM_P6_I
#undef RVV_CDFNORM_P7_I
#undef RVV_CDFNORM_P8_I
#undef RVV_CDFNORM_P9_I
#undef RVV_CDFNORM_P10_I
#undef RVV_CDFNORM_P11_I
#undef RVV_CDFNORM_P12_I
#undef RVV_CDFNORM_P13_I
#undef RVV_CDFNORM_P14_I
#undef RVV_CDFNORM_P15_I
#undef RVV_CDFNORM_P16_I
#undef RVV_CDFNORM_P17_I
#undef RVV_CDFNORM_P18_I
#undef RVV_CDFNORM_P19_I
#undef RVV_CDFNORM_P20_I
#undef RVV_CDFNORM_P21_I
#undef RVV_CDFNORM_P22_I
#undef RVV_CDFNORM_P23_I
#undef RVV_CDFNORM_NEG_A_SCALED_D
#undef RVV_CDFNORM_B_FOR_TRANS_D
#undef RVV_CDFNORM_MAX_CLIP_D
#undef RVV_CDFNORM_SCALE_NEG_Q61_D

#undef LMUL
#undef SIMDLEN
