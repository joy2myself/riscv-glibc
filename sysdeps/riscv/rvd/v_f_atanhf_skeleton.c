/* Single-precision vector atanh function.
   atanh(x) = (1/2) * log((1+x)/(1-x)) for |x| < 1.

   Based on SLEEF xatanhf implementation.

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

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx, vy, vy_special;
  VBOOL special_args;

  SET_ROUNDTONEAREST;
  vx = x;

  VFLOAT y = __riscv_vfabs (vx, vlen);
  VUINT vclass = __riscv_vfclass (vx, vlen);
  VBOOL x_nan;
  IDENTIFY_F (vclass, class_NaN, x_nan, vlen);

  VFLOAT y_cmp = __riscv_vfmerge (y, fp_posZero, x_nan, vlen);
  VBOOL y_gt_1 = __riscv_vmfgt (y_cmp, 1.0f, vlen);
  VBOOL y_eq_1 = __riscv_vmfeq (y_cmp, 1.0f, vlen);

  /* For |x| < 2^-12, |atanh(x) - x| < |x|^3 / (3 * (1 - x*x)),
     which is less than half an ULP.  Use a single FMA to round to x while
     still raising inexact and, for subnormal results, underflow.  */
  VBOOL x_tiny = __riscv_vmsltu (F_AS_U (y), 0x39800000u, vlen);
  special_args = __riscv_vmor (y_gt_1, y_eq_1, vlen);
  special_args = __riscv_vmor (special_args, x_nan, vlen);
  special_args = __riscv_vmor (special_args, x_tiny, vlen);

  vy_special = vx;
  if (__riscv_vcpop (special_args, vlen) > 0)
    {
      /* Quiet invalid-domain lanes explicitly instead of relying on core
         divide/log accidents.  */
      VFLOAT invalid_operand = VFMV_VF (fp_sNaN, vlen);
      VFLOAT invalid_result = __riscv_vfadd (y_gt_1, invalid_operand,
                                             invalid_operand, vlen);
      vy_special = __riscv_vmerge (vy_special, invalid_result, y_gt_1, vlen);

      /* Preserve the pole at |x| == 1 and raise FE_DIVBYZERO only in those
         lanes.  The signed zero carries the sign of the original input, so
         the provider also constructs the correct signed infinity.  */
      VFLOAT pole_zero
        = __riscv_vfsgnj (VFMV_VF (fp_posZero, vlen), vx, vlen);
      VFLOAT pole_den
        = VMERGE_VVM_F (VFMV_VF (fp_posOne, vlen), pole_zero,
                         y_eq_1, vlen);
      VFLOAT pole_result
        = __riscv_vfdiv (VFMV_VF (fp_posOne, vlen), pole_den, vlen);
      vy_special = __riscv_vmerge (vy_special, pole_result, y_eq_1, vlen);

      /* Propagate NaNs via x + x.  */
      VFLOAT vy_nan = __riscv_vfadd (x_nan, vx, vx, vlen);
      vy_special = __riscv_vmerge (vy_special, vy_nan, x_nan, vlen);

      VFLOAT vy_tiny = __riscv_vfmadd (x_tiny, vx, 0x1p-25f, vx, vlen);
      vy_special = __riscv_vmerge (vy_special, vy_tiny, x_tiny, vlen);

      /* Feed benign zeros to the finite core for repaired lanes.  */
      vx = __riscv_vfmerge (vx, fp_posZero, special_args, vlen);
      y = __riscv_vfabs (vx, vlen);
    }

  /* Do not run the sanitized finite core when every lane is already
     resolved.  This is important for mixed-lane fenv isolation and keeps the
     pole/NaN provider operations above as the only exceptional operations.  */
  if (__riscv_vcpop (special_args, vlen) == vlen)
    {
      RESTORE_FRM;
      return vy_special;
    }

  /* Compute (1+y)/(1-y) using double-float arithmetic */
  VFLOAT one_plus_y_hi, one_plus_y_lo;
  RVV_DFADD2_VF_VF
    (VFMV_VF (1.0f, vlen), y, one_plus_y_hi, one_plus_y_lo, vlen);

  VFLOAT one_minus_y_hi, one_minus_y_lo;
  RVV_DFADD2_VF_VF
    (VFMV_VF (1.0f, vlen), __riscv_vfneg (y, vlen),
     one_minus_y_hi, one_minus_y_lo, vlen);

  /* d = (1+y) / (1-y) as double-float */
  VFLOAT d_hi, d_lo;
  RVV_DFDIV_VF2_VF2
    (one_plus_y_hi, one_plus_y_lo, one_minus_y_hi, one_minus_y_lo,
     d_hi, d_lo, vlen);

  VFLOAT final_hi, final_lo;
  /* Evaluate the logarithm of the ratio as a float pair.  */
  {
    /* The ratio is normal and at least one, including on sanitized lanes.
       Select the exponent of d_hi * (4/3) with an integer mantissa carry,
       so the neutral d=1 path does not raise inexact.  */
    VINT e_bits = __riscv_vadd (F_AS_I (d_hi), 0x00400000, vlen);
    VINT e = __riscv_vsra (e_bits, MAN_LEN_F, vlen);
    e = __riscv_vsub (e, EXP_BIAS_F, vlen);
    VINT biased = __riscv_vrsub (e, EXP_BIAS_F, vlen);
    VFLOAT scale = I_AS_F (__riscv_vsll (biased, MAN_LEN_F, vlen));

    VFLOAT m_hi, m_lo;
    RVV_DFSCALE_VF2_VF
      (d_hi, d_lo, scale, m_hi, m_lo, vlen);

    VFLOAT n_hi, n_lo, q_hi, q_lo;
    RVV_DFADD2_VF2_VF
      (m_hi, m_lo, VFMV_VF (-1.0f, vlen), n_hi, n_lo, vlen);
    RVV_DFADD2_VF2_VF
      (m_hi, m_lo, VFMV_VF (1.0f, vlen), q_hi, q_lo, vlen);

    VFLOAT x_hi, x_lo;
    RVV_DFDIV_VF2_VF2
      (n_hi, n_lo, q_hi, q_lo, x_hi, x_lo, vlen);
    VFLOAT x2_hi, x2_lo;
    RVV_DFSQU_VF2 (x_hi, x_lo, x2_hi, x2_lo, vlen);

    VFLOAT t = VFMV_VF (RVV_LOGK2F_POLY0_F, vlen);
    t = VFMADD_VV (t, x2_hi, VFMV_VF (RVV_LOGK2F_POLY1_F, vlen), vlen);
    t = VFMADD_VV (t, x2_hi, VFMV_VF (RVV_LOGK2F_POLY2_F, vlen), vlen);
    t = VFMADD_VV (t, x2_hi, VFMV_VF (RVV_LOGK2F_POLY3_F, vlen), vlen);

    VFLOAT e_f = __riscv_vfcvt_f (e, vlen);
    VFLOAT s_hi, s_lo;
    RVV_DFMUL_VF2_VF
      (VFMV_VF (RVV_LN2_HI_F, vlen),
       VFMV_VF (RVV_LN2_LO_F, vlen), e_f,
       s_hi, s_lo, vlen);

    VFLOAT two_x_hi, two_x_lo;
    RVV_DFSCALE_VF2_VF
      (x_hi, x_lo, VFMV_VF (2.0f, vlen), two_x_hi, two_x_lo, vlen);
    RVV_DFADD_VF2_VF2
      (s_hi, s_lo, two_x_hi, two_x_lo, s_hi, s_lo, vlen);

    VFLOAT x2x_hi, x2x_lo;
    RVV_DFMUL_VF2_VF2
      (x2_hi, x2_lo, x_hi, x_lo, x2x_hi, x2x_lo, vlen);
    VFLOAT correction_hi, correction_lo;
    RVV_DFMUL_VF2_VF
      (x2x_hi, x2x_lo, t, correction_hi, correction_lo, vlen);
    RVV_DFADD_VF2_VF2
      (s_hi, s_lo, correction_hi, correction_lo, final_hi, final_lo, vlen);
  }

  /* atanh(x) = 0.5 * log((1+x)/(1-x)) */
  vy = __riscv_vfmul (__riscv_vfadd (final_hi, final_lo, vlen), 0.5f, vlen);

  /* Restore sign */
  vy = __riscv_vfsgnj (vy, x, vlen);
  vy = __riscv_vmerge (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

#undef LMUL
#undef SIMDLEN
