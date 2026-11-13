/* Single-precision source-original SLEEF fastpowf skeleton.

   Target-owned translation of SLEEF xfastpowf_u3500.  The source finite
   contract is kept in order: logk3f(abs(x)), multiply by y, expk3f, then the
   source integer/sign and zero identities.  Clean-only EH quarantine and
   special-result preparation are intentionally not imported into this
   comparison implementation.

   SLEEF is compiled with -ffp-contract=off; the source-original object uses
   the same build policy.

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
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL)
  (VFLOAT x, VFLOAT y, size_t vlen)
{
  /* xfastpowf_u3500 source order: compute the finite result first.  The
     source's vrint_vi2_vf is an explicit RNE conversion inside expk3f;
     surrounding floating-point arithmetic retains the caller's FRM.  */
  /* Evaluate the source logarithm before the exponent.  */
  VFLOAT log_abs_x;
  {
    VFLOAT input_d = __riscv_vfabs (x, vlen);

    VFLOAT x, x2, t, m;

    VBOOL small = __riscv_vmflt
      (input_d, RVV_FLT_MIN_F, vlen);
    VFLOAT scaled_small = VFMUL_VF
      (input_d, RVV_F32_NORMALIZE_SCALE_F, vlen);
    input_d = VMERGE_VVM_F (input_d, scaled_small, small, vlen);

    VFLOAT scaled = VFMUL_VF
      (input_d, RVV_LOG_INV_075_F, vlen);
    /* Extract the source normalized exponent.  */
    VINT e;
    {
      VUINT bits = F_AS_U (scaled);
      VUINT exponent = __riscv_vsrl (bits, MAN_LEN_F, vlen);
      exponent = __riscv_vand (exponent, 0xff, vlen);
      e = __riscv_vsub (U_AS_I (exponent), EXP_BIAS_F, vlen);
    }
    /* Apply the source bit scaling.  */
    {
      VINT input_q = __riscv_vneg (e, vlen);

      m = I_AS_F (__riscv_vadd
                     (F_AS_I (input_d), __riscv_vsll (input_q, MAN_LEN_F, vlen), vlen));
    }
    e = VMERGE_VVM_I
      (e, __riscv_vsub (e, 64, vlen), small, vlen);

    x = VFDIV_VV
      (VFSUB_VV (m, VFMV_VF (1.0f, vlen), vlen),
       VFADD_VV (VFMV_VF (1.0f, vlen), m, vlen), vlen);
    x2 = VFMUL_VV (x, x, vlen);

    t = VFMV_VF (RVV_LOGK2F_POLY0_F, vlen);
    t = VFMADD_VV
      (t, x2, VFMV_VF (RVV_LOGK2F_POLY1_F, vlen), vlen);
    t = VFMADD_VV
      (t, x2, VFMV_VF (RVV_LOGK2F_POLY2_F, vlen), vlen);
    t = VFMADD_VV
      (t, x2, VFMV_VF (RVV_LOGK2F_POLY3_F, vlen), vlen);
    t = VFMADD_VV (t, x2, VFMV_VF (2.0f, vlen), vlen);

    VFLOAT e_f = __riscv_vfcvt_f (e, vlen);
    VFLOAT ln2e = VFMUL_VF
      (e_f, RVV_LN2_HI_F, vlen);
    log_abs_x = VFMADD_VV (x, t, ln2e, vlen);
  }
  /* Reconstruct the source finite result before its late identities.  */
  VFLOAT result;
  {
    VFLOAT input_d = VFMUL_VV (log_abs_x, y, vlen);

    VINT q = RVV_VFCVT_X_F_RNE
      (VFMUL_VF (input_d, RVV_LN2_INV_F, vlen), vlen);
    VFLOAT q_f = __riscv_vfcvt_f (q, vlen);
    VFLOAT s = VFMADD_VV
      (q_f, VFMV_VF (-RVV_LN2_SPLIT_HI_F, vlen), input_d, vlen);
    s = VFMADD_VV
      (q_f, VFMV_VF (-RVV_LN2_SPLIT_LO_F, vlen), s, vlen);

    VFLOAT u = VFMV_VF (RVV_EXP_POLY0_F, vlen);
    u = VFMADD_VV
      (u, s, VFMV_VF (RVV_EXP_POLY1_F, vlen), vlen);
    u = VFMADD_VV
      (u, s, VFMV_VF (RVV_EXP_POLY2_F, vlen), vlen);
    u = VFMADD_VV
      (u, s, VFMV_VF (RVV_EXP_POLY3_F, vlen), vlen);
    u = VFMADD_VV
      (u, s, VFMV_VF (RVV_EXP_POLY4_F, vlen), vlen);
    u = VFMADD_VV (u, s, VFMV_VF (RVV_EXP_POLY5_F, vlen), vlen);

    VFLOAT s2 = VFMUL_VV (s, s, vlen);
    u = VFMADD_VV
      (s2, u, VFADD_VV (s, VFMV_VF (1.0f, vlen), vlen), vlen);
    u = RVV_LIBMVEC_IMPL_NAME (sleef_f32_scale_two_steps, LMUL) (u, q, vlen);

    VBOOL too_small = __riscv_vmflt
      (input_d, RVV_EXPF_MIN_INPUT_F, vlen);
    VUINT keep = __riscv_vmerge
      (VMVU_VX (~0u, vlen), VMVU_VX (0, vlen), too_small, vlen);
    result = U_AS_F (__riscv_vand (F_AS_U (u), keep, vlen));
  }

  VFLOAT abs_y = __riscv_vfabs (y, vlen);
  /* Preserve the original RTZ conversion followed by float conversion.  */
  VFLOAT y_trunc;
  {
    /* helperrvv.h's vtruncate_vf_vf is RTZ conversion followed by float cast.  */
    VINT truncated = __riscv_vfcvt_rtz_x (y, vlen);
    y_trunc = __riscv_vfcvt_f (truncated, vlen);
  }
  VBOOL y_is_int = __riscv_vmor
    (__riscv_vmfeq (y_trunc, y, vlen),
     __riscv_vmfgt (abs_y, RVV_FLT_EXACT_INT_LIMIT_F, vlen), vlen);
  VINT y_trunc_i = __riscv_vfcvt_rtz_x (y, vlen);
  VBOOL y_is_odd = __riscv_vmand
    (__riscv_vmseq (__riscv_vand (y_trunc_i, 1, vlen), 1, vlen),
     y_is_int, vlen);
  y_is_odd = __riscv_vmand
    (y_is_odd, __riscv_vmflt
     (abs_y, RVV_FLT_EXACT_INT_LIMIT_F, vlen), vlen);

  VUINT x_sign = __riscv_vand (F_AS_U (x), 0x80000000u, vlen);
  VBOOL x_negative = __riscv_vmseq (U_AS_I (x_sign), 0x80000000, vlen);
  VBOOL sign_flip = __riscv_vmand (x_negative, y_is_odd, vlen);
  VUINT sign_mask = __riscv_vmerge
    (VMVU_VX (0, vlen), VMVU_VX (0x80000000u, vlen), sign_flip, vlen);
  result = U_AS_F (__riscv_vxor (F_AS_U (result), sign_mask, vlen));

  result = VFMERGE_VFM
    (result, fp_posZero_f, __riscv_vmfeq (x, 0.0f, vlen), vlen);
  result = VFMERGE_VFM
    (result, fp_posOne_f, __riscv_vmfeq (y, 0.0f, vlen), vlen);

  return result;
}

#undef LMUL
#undef SIMDLEN
