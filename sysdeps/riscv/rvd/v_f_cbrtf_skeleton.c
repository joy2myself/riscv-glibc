/* Single-precision vector cbrt function.
   cbrtf(x) = x^(1/3)

   Based on SLEEF xcbrtf_u1 implementation.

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
#define RVV_CBRTF_Q2_1_HI 1.2599210739135742188f
#define RVV_CBRTF_Q2_1_LO -2.4018701694217270415e-08f
#define RVV_CBRTF_Q2_2_HI 1.5874010324478149414f
#define RVV_CBRTF_Q2_2_LO 1.9520385308169352356e-08f
#define RVV_CBRTF_NEG_ONE_THIRD (-1.0f / 3.0f)
#define RVV_CBRTF_NEG_TWO_THIRDS (-2.0f / 3.0f)
#define RVV_CBRTF_EXPONENT_OFFSET 1
#define RVV_CBRTF_REMAINDER_ONE 1
#define RVV_CBRTF_REMAINDER_TWO 2
#define RVV_CBRTF_EXP_ADJUST 2048
#define RVV_CBRTF_POLY0_F -0.601564466953277587890625f
#define RVV_CBRTF_POLY1_F 2.8208892345428466796875f
#define RVV_CBRTF_POLY2_F -5.532182216644287109375f
#define RVV_CBRTF_POLY3_F 5.898262500762939453125f
#define RVV_CBRTF_POLY4_F -3.8095417022705078125f
#define RVV_CBRTF_POLY5_F 2.2241256237030029296875f

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

/* Shared float-float helpers live in v_math.h.  */

/* Private integer-quotient parameters for the clean path.  */
#define RVV_CBRTF_QUOTIENT_OFFSET 6144
#define RVV_CBRTF_QUOTIENT_MUL 2731
#define RVV_CBRTF_QUOTIENT_SHIFT 13
#define RVV_CBRTF_QUOTIENT_DIVISOR 3

static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (cbrtf_power_of_two, LMUL) (VINT q, size_t vlen)
{
  VINT q_bias = __riscv_vadd (q, VMVI_VX (EXP_BIAS_F, vlen), vlen);
  q_bias = __riscv_vsll (q_bias, MAN_LEN_F, vlen);
  return I_AS_F (q_bias);
}

static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (cbrtf_scale_split, LMUL)
  (VFLOAT d, VINT e, size_t vlen)
{
  VINT e1 = __riscv_vsra (e, 1, vlen);
  VINT e2 = __riscv_vsub (e, e1, vlen);
  VFLOAT s1 = RVV_LIBMVEC_IMPL_NAME (cbrtf_power_of_two, LMUL) (e1, vlen);
  VFLOAT s2 = RVV_LIBMVEC_IMPL_NAME (cbrtf_power_of_two, LMUL) (e2, vlen);
  return __riscv_vfmul (__riscv_vfmul (d, s1, vlen), s2, vlen);
}

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT d, abs_d, z, z_special;
  VBOOL special_args;
  VINT e, qu, re;
  VFLOAT q2_hi, q2_lo;
  SET_ROUNDTONEAREST;

  d = x;
  z_special = x;
  VUINT vclass = __riscv_vfclass (d, vlen);
  IDENTIFY (vclass, class_NaN | class_Inf | class_Zero, special_args, vlen);
  if (__riscv_vcpop (special_args, vlen) > 0)
    {
      z_special = __riscv_vfadd (special_args, d, d, vlen);
      d = __riscv_vfmerge (d, fp_posOne, special_args, vlen);
    }
  if (__riscv_vcpop (special_args, vlen) == vlen)
    {
      RESTORE_FRM;
      return z_special;
    }
  abs_d = __riscv_vfabs (d, vlen);

  /* Extract the exponent of the sanitized magnitude.  */
  VINT extract_exponent_result;
  {
    VFLOAT input_d = abs_d;

    VBOOL o = __riscv_vmflt
      (input_d, VFMV_VF (RVV_F32_NORMALIZE_THRESHOLD_F, vlen), vlen);
    /* Only subnormal lanes need this scaling.  Evaluating it for large
       finite inputs would overflow even though that result is discarded.  */
    VFLOAT d_scaled = __riscv_vfmul
      (o, VFMV_VF (RVV_F32_NORMALIZE_SCALE_F, vlen), input_d, vlen);
    input_d = __riscv_vmerge (input_d, d_scaled, o, vlen);

    VUINT q = __riscv_vsrl (F_AS_U (input_d), MAN_LEN_F, vlen);
    q = __riscv_vand (q, RVV_F32_EXPONENT_MASK, vlen);

    VINT bias = __riscv_vmerge
      (VMVI_VX (RVV_F32_EXPONENT_BIAS, vlen),
       VMVI_VX (RVV_F32_EXPONENT_SCALED_BIAS, vlen), o, vlen);
    extract_exponent_result = __riscv_vsub (U_AS_I (q), bias, vlen);
  }
  e = __riscv_vadd (
    extract_exponent_result, RVV_CBRTF_EXPONENT_OFFSET, vlen);
  d = RVV_LIBMVEC_IMPL_NAME (cbrtf_scale_split, LMUL)
    (d, __riscv_vneg (e, vlen), vlen);

  /* Compute qu = trunc ((e + 6144) / 3) and re = (e + 6144) mod 3 with an
     exact bounded integer division.  */
  VINT t_i = __riscv_vadd (e, RVV_CBRTF_QUOTIENT_OFFSET, vlen);
  qu = __riscv_vsra
    (__riscv_vmul (t_i, RVV_CBRTF_QUOTIENT_MUL, vlen),
     RVV_CBRTF_QUOTIENT_SHIFT, vlen);
  re = __riscv_vsub
    (t_i, __riscv_vmul (qu, RVV_CBRTF_QUOTIENT_DIVISOR, vlen), vlen);

  q2_hi = VFMV_VF (fp_posOne_f, vlen);
  q2_lo = VFMV_VF (fp_posZero_f, vlen);
  VBOOL re_eq1 = __riscv_vmseq (re, RVV_CBRTF_REMAINDER_ONE, vlen);
  VBOOL re_eq2 = __riscv_vmseq (re, RVV_CBRTF_REMAINDER_TWO, vlen);
  q2_hi = __riscv_vmerge
    (q2_hi, VFMV_VF (RVV_CBRTF_Q2_1_HI, vlen), re_eq1, vlen);
  q2_lo = __riscv_vmerge
    (q2_lo, VFMV_VF (RVV_CBRTF_Q2_1_LO, vlen), re_eq1, vlen);
  q2_hi = __riscv_vmerge
    (q2_hi, VFMV_VF (RVV_CBRTF_Q2_2_HI, vlen), re_eq2, vlen);
  q2_lo = __riscv_vmerge
    (q2_lo, VFMV_VF (RVV_CBRTF_Q2_2_LO, vlen), re_eq2, vlen);

  q2_hi = __riscv_vfsgnjx (q2_hi, d, vlen);
  q2_lo = __riscv_vfsgnjx (q2_lo, d, vlen);
  d = __riscv_vfabs (d, vlen);

  VFLOAT xpoly = VFMV_VF (RVV_CBRTF_POLY0_F, vlen);
  xpoly = __riscv_vfmadd (xpoly, d,
                          VFMV_VF (RVV_CBRTF_POLY1_F, vlen), vlen);
  xpoly = __riscv_vfmadd (xpoly, d,
                          VFMV_VF (RVV_CBRTF_POLY2_F, vlen), vlen);
  xpoly = __riscv_vfmadd (xpoly, d,
                          VFMV_VF (RVV_CBRTF_POLY3_F, vlen), vlen);
  xpoly = __riscv_vfmadd (xpoly, d,
                          VFMV_VF (RVV_CBRTF_POLY4_F, vlen), vlen);
  xpoly = __riscv_vfmadd (xpoly, d,
                          VFMV_VF (RVV_CBRTF_POLY5_F, vlen), vlen);

  VFLOAT y = __riscv_vfmul (xpoly, xpoly, vlen);
  y = __riscv_vfmul (y, y, vlen);
  /* Keep the source's rounded residual multiply and subtract separate.  The
     fused x + residual/3 form changes the finite Newton rounding and is not
     an EH adaptation.  */
  VFLOAT residual = __riscv_vfnmsub (d, y, xpoly, vlen);
  VFLOAT correction = __riscv_vfmul
    (residual, RVV_CBRTF_NEG_ONE_THIRD, vlen);
  xpoly = __riscv_vfsub (xpoly, correction, vlen);

  z = xpoly;

  VFLOAT u_hi, u_lo;
  RVV_DFMUL_VF_VF
    (xpoly, xpoly, u_hi, u_lo, vlen);
  RVV_DFMUL_VF2_VF2
    (u_hi, u_lo, u_hi, u_lo, u_hi, u_lo, vlen);
  RVV_DFMUL_VF2_VF
    (u_hi, u_lo, d, u_hi, u_lo, vlen);
  RVV_DFADD2_VF2_VF
    (u_hi, u_lo, __riscv_vfneg (xpoly, vlen), u_hi, u_lo, vlen);
  y = __riscv_vfadd (u_hi, u_lo, vlen);

  y = __riscv_vfmul
    (VFMV_VF (RVV_CBRTF_NEG_TWO_THIRDS, vlen), y, vlen);
  y = __riscv_vfmul (y, z, vlen);

  VFLOAT v_hi, v_lo;
  RVV_DFMUL_VF_VF
    (z, z, v_hi, v_lo, vlen);
  RVV_DFADD2_VF2_VF
    (v_hi, v_lo, y, v_hi, v_lo, vlen);
  RVV_DFMUL_VF2_VF
    (v_hi, v_lo, d, v_hi, v_lo, vlen);
  RVV_DFMUL_VF2_VF2
    (v_hi, v_lo, q2_hi, q2_lo, v_hi, v_lo, vlen);

  VFLOAT z_val = __riscv_vfadd (v_hi, v_lo, vlen);
  VINT exp_adj = __riscv_vsub
    (qu, VMVI_VX (RVV_CBRTF_EXP_ADJUST, vlen), vlen);
  z = RVV_LIBMVEC_IMPL_NAME (cbrtf_scale_split, LMUL) (z_val, exp_adj, vlen);

  z = __riscv_vmerge (z, z_special, special_args, vlen);

  RESTORE_FRM;
  return z;
}
#undef RVV_CBRTF_QUOTIENT_OFFSET
#undef RVV_CBRTF_QUOTIENT_MUL
#undef RVV_CBRTF_QUOTIENT_SHIFT
#undef RVV_CBRTF_QUOTIENT_DIVISOR

#undef RVV_CBRTF_Q2_1_HI
#undef RVV_CBRTF_Q2_1_LO
#undef RVV_CBRTF_Q2_2_HI
#undef RVV_CBRTF_Q2_2_LO
#undef RVV_CBRTF_NEG_ONE_THIRD
#undef RVV_CBRTF_NEG_TWO_THIRDS
#undef RVV_CBRTF_EXPONENT_OFFSET
#undef RVV_CBRTF_REMAINDER_ONE
#undef RVV_CBRTF_REMAINDER_TWO
#undef RVV_CBRTF_EXP_ADJUST
#undef RVV_CBRTF_POLY0_F
#undef RVV_CBRTF_POLY1_F
#undef RVV_CBRTF_POLY2_F
#undef RVV_CBRTF_POLY3_F
#undef RVV_CBRTF_POLY4_F
#undef RVV_CBRTF_POLY5_F

#undef LMUL
#undef SIMDLEN
