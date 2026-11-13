/* Single-precision source-original SLEEF cbrtf skeleton.

   The finite path follows SLEEF xcbrtf_u1, including its explicit RTZ
   quotient/remainder conversion and double-float refinement order.  No
   clean-side EH quarantine, integer quotient repair, or FRM envelope is
   included here.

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
#define RVV_CBRTF_ONE_THIRD (1.0f / 3.0f)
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

/* Private floating quotient parameters for the source RTZ path.  */
#define RVV_CBRTF_QUOTIENT_OFFSET_F 6144.0f
#define RVV_CBRTF_QUOTIENT_DIVISOR_F 3.0f

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT d, size_t vlen)
{
  VFLOAT input = d;
  VINT e = __riscv_vadd (
    RVV_LIBMVEC_IMPL_NAME (sleef_f32_exponent, LMUL)
      (__riscv_vfabs (d, vlen), vlen),
    RVV_CBRTF_EXPONENT_OFFSET, vlen);
  d = RVV_LIBMVEC_IMPL_NAME (sleef_f32_scale_two_steps, LMUL)
    (d, __riscv_vneg (e, vlen), vlen);

  VFLOAT t = VFADD_VV (__riscv_vfcvt_f (e, vlen),
                       VFMV_VF (RVV_CBRTF_QUOTIENT_OFFSET_F, vlen),
                       vlen);
  VINT qu = __riscv_vfcvt_rtz_x
    (VFMUL_VF (t, RVV_CBRTF_ONE_THIRD, vlen), vlen);
  VFLOAT qu_f = __riscv_vfcvt_f (qu, vlen);
  VFLOAT rem = VFSUB_VV
    (t, VFMUL_VF (qu_f, RVV_CBRTF_QUOTIENT_DIVISOR_F, vlen), vlen);
  VINT re = __riscv_vfcvt_rtz_x (rem, vlen);

  VFLOAT q2_hi = VFMV_VF (fp_posOne_f, vlen);
  VFLOAT q2_lo = VFMV_VF (fp_posZero_f, vlen);
  VBOOL re_one = __riscv_vmseq (re, RVV_CBRTF_REMAINDER_ONE, vlen);
  VBOOL re_two = __riscv_vmseq (re, RVV_CBRTF_REMAINDER_TWO, vlen);
  q2_hi = __riscv_vmerge (q2_hi,
                          VFMV_VF (RVV_CBRTF_Q2_1_HI, vlen),
                          re_one, vlen);
  q2_lo = __riscv_vmerge (q2_lo,
                          VFMV_VF (RVV_CBRTF_Q2_1_LO, vlen),
                          re_one, vlen);
  q2_hi = __riscv_vmerge (q2_hi,
                          VFMV_VF (RVV_CBRTF_Q2_2_HI, vlen),
                          re_two, vlen);
  q2_lo = __riscv_vmerge (q2_lo,
                          VFMV_VF (RVV_CBRTF_Q2_2_LO, vlen),
                          re_two, vlen);

  q2_hi = __riscv_vfsgnjx (q2_hi, d, vlen);
  q2_lo = __riscv_vfsgnjx (q2_lo, d, vlen);
  d = __riscv_vfabs (d, vlen);

  VFLOAT x = VFMV_VF (RVV_CBRTF_POLY0_F, vlen);
  x = VFMADD_VV (x, d, VFMV_VF (RVV_CBRTF_POLY1_F, vlen), vlen);
  x = VFMADD_VV (x, d, VFMV_VF (RVV_CBRTF_POLY2_F, vlen), vlen);
  x = VFMADD_VV (x, d, VFMV_VF (RVV_CBRTF_POLY3_F, vlen), vlen);
  x = VFMADD_VV (x, d, VFMV_VF (RVV_CBRTF_POLY4_F, vlen), vlen);
  x = VFMADD_VV (x, d, VFMV_VF (RVV_CBRTF_POLY5_F, vlen), vlen);

  VFLOAT y = VFMUL_VV (x, x, vlen);
  y = VFMUL_VV (y, y, vlen);
  VFLOAT residual = VFNMSUB_VV (d, y, x, vlen);
  VFLOAT correction = VFMUL_VF
    (residual, RVV_CBRTF_NEG_ONE_THIRD, vlen);
  x = VFSUB_VV (x, correction, vlen);
  VFLOAT z = x;

  VFLOAT u_hi, u_lo;
  RVV_DFMUL_VF_VF (x, x, u_hi, u_lo, vlen);
  RVV_DFMUL_VF2_VF2 (u_hi, u_lo, u_hi, u_lo,
                     u_hi, u_lo, vlen);
  RVV_DFMUL_VF2_VF (u_hi, u_lo, d, u_hi, u_lo, vlen);
  RVV_DFADD2_VF2_VF (u_hi, u_lo, VFNEG_V (x, vlen),
                     u_hi, u_lo, vlen);
  y = VFADD_VV (u_hi, u_lo, vlen);

  y = VFMUL_VF (y, RVV_CBRTF_NEG_TWO_THIRDS, vlen);
  y = VFMUL_VV (y, z, vlen);

  VFLOAT v_hi, v_lo;
  RVV_DFMUL_VF_VF (z, z, v_hi, v_lo, vlen);
  RVV_DFADD2_VF2_VF (v_hi, v_lo, y, v_hi, v_lo, vlen);
  RVV_DFMUL_VF2_VF (v_hi, v_lo, d, v_hi, v_lo, vlen);
  RVV_DFMUL_VF2_VF2 (v_hi, v_lo, q2_hi, q2_lo,
                     v_hi, v_lo, vlen);

  VINT exp_adj = __riscv_vsub (qu, RVV_CBRTF_EXP_ADJUST, vlen);
  z = RVV_LIBMVEC_IMPL_NAME (sleef_f32_scale_two_steps, LMUL)
    (VFADD_VV (v_hi, v_lo, vlen), exp_adj, vlen);

  VUINT abs_input = __riscv_vand (F_AS_U (input), 0x7fffffff, vlen);
  VBOOL input_inf = __riscv_vmseq (abs_input, 0x7f800000, vlen);
  VBOOL input_zero = __riscv_vmseq (abs_input, 0, vlen);
  /* SLEEF vmulsign(+Inf, q2_hi): preserve the source sign-XOR primitive.  */
  VFLOAT inf_signed = __riscv_vfsgnjx
    (VFMV_VF (fp_posInf_f, vlen), q2_hi, vlen);
  VFLOAT zero_signed = __riscv_vfsgnj
    (VFMV_VF (fp_posZero_f, vlen), q2_hi, vlen);
  z = __riscv_vmerge (z, inf_signed, input_inf, vlen);
  z = __riscv_vmerge (z, zero_signed, input_zero, vlen);
  return z;
}

#undef RVV_CBRTF_QUOTIENT_OFFSET_F
#undef RVV_CBRTF_QUOTIENT_DIVISOR_F

#undef RVV_CBRTF_Q2_1_HI
#undef RVV_CBRTF_Q2_1_LO
#undef RVV_CBRTF_Q2_2_HI
#undef RVV_CBRTF_Q2_2_LO
#undef RVV_CBRTF_ONE_THIRD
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
