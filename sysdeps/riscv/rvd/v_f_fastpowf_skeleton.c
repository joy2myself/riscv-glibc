/* Single-precision vector fastpowf function.
   fastpowf(x, y) computes x^y with reduced precision for speed

   Migrated from SLEEF (src/libm/sleefsimdsp.c:xfastpowf_u3500)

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

static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (fastpowf_power_of_two, LMUL) (VINT q, size_t vlen)
{
  VINT q_bias = __riscv_vadd (q, VMVI_VX (EXP_BIAS_F, vlen), vlen);
  q_bias = __riscv_vsll (q_bias, MAN_LEN_F, vlen);
  return I_AS_F (q_bias);
}

/* SLEEF xfastpowf_u3500 finite core with the clean EH envelope.  */

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, VFLOAT y, size_t vlen)
{
  VFLOAT x_work, y_work;
  VFLOAT result;
  VFLOAT vy_special;
  VFLOAT abs_y;
  VBOOL y_is_int;
  VBOOL y_is_odd;
  VBOOL x_eq_zero;
  VBOOL x_eq_one;
  VBOOL x_abs_eq_one;
  VBOOL y_eq_zero;
  VBOOL y_eq_one;
  VBOOL core_skip;
  VBOOL special_args;

  SET_ROUNDTONEAREST;

  VUINT vclass_x = __riscv_vfclass (x, vlen);
  VUINT vclass_y = __riscv_vfclass (y, vlen);
  VBOOL x_nan, y_nan, x_inf, y_inf;
  IDENTIFY_F (vclass_x, class_NaN, x_nan, vlen);
  IDENTIFY_F (vclass_y, class_NaN, y_nan, vlen);
  IDENTIFY_F (vclass_x, class_Inf, x_inf, vlen);
  IDENTIFY_F (vclass_y, class_Inf, y_inf, vlen);
  VBOOL x_nan_inf = __riscv_vmor (x_nan, x_inf, vlen);
  VBOOL y_nan_inf = __riscv_vmor (y_nan, y_inf, vlen);
  VBOOL x_finite = __riscv_vmnot (x_nan_inf, vlen);
  VBOOL y_finite = __riscv_vmnot (y_nan_inf, vlen);

  /* Use class/bitwise identities instead of signaling FP compares.  */
  IDENTIFY_F (vclass_x, class_Zero, x_eq_zero, vlen);
  IDENTIFY_F (vclass_y, class_Zero, y_eq_zero, vlen);
  VUINT x_bits = F_AS_U (x);
  VUINT abs_x_bits = __riscv_vand (x_bits, 0x7fffffffu, vlen);
  x_eq_one = __riscv_vmseq (x_bits, 0x3f800000u, vlen);
  x_abs_eq_one = __riscv_vmseq (U_AS_I (abs_x_bits),
                                VMVI_VX (0x3f800000, vlen), vlen);
  y_eq_one = __riscv_vmseq (F_AS_U (y), 0x3f800000u, vlen);

  VFLOAT y_cmp = VFMERGE_VFM (y, 0.0f, y_nan_inf, vlen);
  abs_y = __riscv_vfabs (y_cmp, vlen);
  VBOOL y_large = __riscv_vmand (y_finite,
                                   __riscv_vmfge (abs_y,
                                                  RVV_FLT_EXACT_INT_LIMIT_F,
                                                  vlen),
                                   vlen);
  VBOOL y_conv_special
      = __riscv_vmor (__riscv_vmnot (y_finite, vlen), y_large, vlen);
  VFLOAT y_int_input = VFMERGE_VFM (y, 0.0f, y_conv_special, vlen);
  /* Keep the RTZ conversion and FRM restoration together.  */
  VFLOAT y_trunc;
  {
    unsigned long frm = read_frm ();
    if (frm != FE_TOWARDZERO)
      write_frm (FE_TOWARDZERO);
    VINT xi = __riscv_vfcvt_x (y_int_input, vlen);
    VFLOAT xf = __riscv_vfcvt_f (xi, vlen);
    if (frm != FE_TOWARDZERO)
      write_frm (frm);
    y_trunc = xf;
  }
  y_is_int = __riscv_vmor (__riscv_vmfeq (y_trunc, y_int_input, vlen),
                           y_large, vlen);
  y_is_int = __riscv_vmand (y_is_int, y_finite, vlen);

  VINT y_int = __riscv_vfcvt_x (y_trunc, vlen);
  VBOOL y_lt_bound
      = __riscv_vmflt (abs_y, RVV_FLT_EXACT_INT_LIMIT_F, vlen);
  VINT y_int_odd = VAND_VV_I (y_int, VMVI_VX (1, vlen), vlen);
  VBOOL y_int_is_odd = __riscv_vmseq (y_int_odd, VMVI_VX (1, vlen), vlen);
  y_is_odd = __riscv_vmand (y_is_int, y_int_is_odd, vlen);
  y_is_odd = __riscv_vmand (y_is_odd, y_lt_bound, vlen);

  VUINT sign_bits = __riscv_vand (x_bits, 0x80000000u, vlen);
  VBOOL x_neg
      = __riscv_vmseq (U_AS_I (sign_bits), VMVI_VX (0x80000000, vlen), vlen);
  VBOOL x_neg_nonzero = __riscv_vmandn (x_neg, x_eq_zero, vlen);
  VBOOL x_neg_nonint = __riscv_vmand (x_neg_nonzero,
                                        __riscv_vmnot (y_is_int, vlen), vlen);
  x_neg_nonint = __riscv_vmand (x_neg_nonint, x_finite, vlen);
  x_neg_nonint = __riscv_vmand (x_neg_nonint, y_finite, vlen);

  special_args = __riscv_vmor (x_nan_inf, y_nan_inf, vlen);
  special_args = __riscv_vmor (special_args, x_neg_nonint, vlen);

  core_skip = __riscv_vmor (x_eq_zero, x_eq_one, vlen);
  core_skip = __riscv_vmor (core_skip, y_eq_zero, vlen);
  core_skip = __riscv_vmor (core_skip, y_eq_one, vlen);
  core_skip = __riscv_vmor (core_skip, special_args, vlen);

  /* Prepare special and identity results before entering the finite core.  */
  vy_special = VFMV_VF (0.0f, vlen);
  if (__riscv_vcpop (special_args, vlen) > 0)
    {
      VBOOL nan_args = __riscv_vmor (x_nan, y_nan, vlen);
      if (__riscv_vcpop (nan_args, vlen) > 0)
        {
          VFLOAT nan_result = VFADD_VV_M (nan_args, x, y, vlen);
          vy_special = VMERGE_VVM_F (vy_special, nan_result, nan_args, vlen);
        }

      if (__riscv_vcpop (x_neg_nonint, vlen) > 0)
        {
          VFLOAT invalid_input
              = VFMERGE_VFM (x, fp_sNaN_f, x_neg_nonint, vlen);
          VFLOAT invalid
              = VFADD_VV_M (x_neg_nonint, invalid_input, invalid_input, vlen);
          vy_special = VMERGE_VVM_F (vy_special, invalid, x_neg_nonint, vlen);
        }

      VBOOL y_pos_inf, y_neg_inf;
      IDENTIFY_F (vclass_y, class_posInf, y_pos_inf, vlen);
      IDENTIFY_F (vclass_y, class_negInf, y_neg_inf, vlen);
      VFLOAT ax = __riscv_vfabs (VFMERGE_VFM (x, 0.0f, x_nan, vlen), vlen);
      VBOOL ax_gt_1 = __riscv_vmfgt (ax, 1.0f, vlen);
      VBOOL ax_lt_1 = __riscv_vmflt (ax, 1.0f, vlen);
      VBOOL no_x_nan = __riscv_vmnot (x_nan, vlen);
      VBOOL y_inf_to_inf
          = __riscv_vmor (__riscv_vmand (y_pos_inf, ax_gt_1, vlen),
                          __riscv_vmand (y_neg_inf, ax_lt_1, vlen), vlen);
      VBOOL y_inf_to_zero
          = __riscv_vmor (__riscv_vmand (y_pos_inf, ax_lt_1, vlen),
                          __riscv_vmand (y_neg_inf, ax_gt_1, vlen), vlen);
      y_inf_to_inf = __riscv_vmand (y_inf_to_inf, no_x_nan, vlen);
      y_inf_to_zero = __riscv_vmand (y_inf_to_zero, no_x_nan, vlen);
      vy_special = VMERGE_VVM_F (vy_special, VFMV_VF (fp_posInf_f, vlen),
                                 y_inf_to_inf, vlen);
      vy_special = VMERGE_VVM_F (vy_special, VFMV_VF (fp_posZero_f, vlen),
                                 y_inf_to_zero, vlen);

      VBOOL y_gt_0 = __riscv_vmfgt (y_cmp, 0.0f, vlen);
      VBOOL y_lt_0 = __riscv_vmflt (y_cmp, 0.0f, vlen);
      VFLOAT xinf_pos = VFMV_VF (fp_posInf_f, vlen);
      VFLOAT xinf_zero = VFMV_VF (fp_posZero_f, vlen);
      VFLOAT signed_inf = __riscv_vfsgnj (xinf_pos, x, vlen);
      VFLOAT signed_zero = __riscv_vfsgnj (xinf_zero, x, vlen);
      signed_inf = VMERGE_VVM_F (xinf_pos, signed_inf, y_is_odd, vlen);
      signed_zero = VMERGE_VVM_F (xinf_zero, signed_zero, y_is_odd, vlen);
      VBOOL x_inf_to_inf = __riscv_vmand (x_inf, y_gt_0, vlen);
      VBOOL x_inf_to_zero = __riscv_vmand (x_inf, y_lt_0, vlen);
      x_inf_to_inf = __riscv_vmand (x_inf_to_inf, no_x_nan, vlen);
      x_inf_to_inf = __riscv_vmand (x_inf_to_inf,
                                    __riscv_vmnot (y_nan, vlen), vlen);
      x_inf_to_zero = __riscv_vmand (x_inf_to_zero, no_x_nan, vlen);
      x_inf_to_zero = __riscv_vmand (x_inf_to_zero,
                                     __riscv_vmnot (y_nan, vlen), vlen);
      vy_special = VMERGE_VVM_F (vy_special, signed_inf, x_inf_to_inf, vlen);
      vy_special = VMERGE_VVM_F (vy_special, signed_zero, x_inf_to_zero, vlen);
      vy_special = VMERGE_VVM_F (vy_special, VFMV_VF (1.0f, vlen),
                                 __riscv_vmand (y_inf, x_abs_eq_one, vlen), vlen);
    }

  /* Preserve the existing identity precedence in one prepared result.  */
  if (__riscv_vcpop (x_eq_zero, vlen) > 0)
    {
      /* Zero bases need the scalar powf pole/sign rules.  Keep NaN and
         infinite exponents on their already-prepared paths, and trigger
         divide-by-zero only for finite negative exponents.  */
      VBOOL zero_finite_y = __riscv_vmand (x_eq_zero, y_finite, vlen);
      VBOOL zero_to_inf
          = __riscv_vmand (zero_finite_y, __riscv_vmflt (y_cmp, 0.0f, vlen),
                           vlen);
      VBOOL zero_to_zero
          = __riscv_vmand (zero_finite_y, __riscv_vmfgt (y_cmp, 0.0f, vlen),
                           vlen);

      VFLOAT signed_zero = __riscv_vfsgnj (VFMV_VF (fp_posZero_f, vlen), x,
                                             vlen);
      signed_zero = VMERGE_VVM_F (VFMV_VF (fp_posZero_f, vlen), signed_zero,
                                  y_is_odd, vlen);
      VFLOAT signed_inf = __riscv_vfsgnj (VFMV_VF (fp_posInf_f, vlen), x,
                                            vlen);
      signed_inf = VMERGE_VVM_F (VFMV_VF (fp_posInf_f, vlen), signed_inf,
                                 y_is_odd, vlen);

      if (__riscv_vcpop (zero_to_inf, vlen) > 0)
        {
          VFLOAT zero_for_div
              = VFMERGE_VFM (signed_zero, fp_posOne_f,
                             __riscv_vmnot (zero_to_inf, vlen), vlen);
          VFLOAT divzero
              = __riscv_vfdiv (VFMV_VF (fp_posOne_f, vlen), zero_for_div,
                               vlen);
          vy_special = VMERGE_VVM_F (vy_special, divzero, zero_to_inf, vlen);
        }
      vy_special = VMERGE_VVM_F (vy_special, signed_zero, zero_to_zero, vlen);
    }

  vy_special = VMERGE_VVM_F (vy_special, VFMV_VF (1.0f, vlen), x_eq_one,
                             vlen);
  /* Do not re-expose a signaling NaN after the special path has quieted it.  */
  VBOOL y_eq_one_non_nan
      = __riscv_vmand (y_eq_one, __riscv_vmnot (x_nan, vlen), vlen);
  vy_special = VMERGE_VVM_F (vy_special, x, y_eq_one_non_nan, vlen);
  vy_special = VMERGE_VVM_F (vy_special, VFMV_VF (1.0f, vlen), y_eq_zero,
                             vlen);

  x_work = VFMERGE_VFM (x, 1.0f, core_skip, vlen);
  y_work = VFMERGE_VFM (y, 0.0f, core_skip, vlen);

  /* Evaluate the source logarithm approximation.  */
  VFLOAT log_abs_x;
  {
    VFLOAT input_d = __riscv_vfabs (x_work, vlen);

    VFLOAT x, x2, t, m;
    VBOOL o = __riscv_vmflt
      (input_d, VFMV_VF (RVV_FLT_MIN_F, vlen), vlen);
    VFLOAT d_scaled
        = __riscv_vfmul
          (input_d, VFMV_VF (RVV_F32_NORMALIZE_SCALE_F, vlen), vlen);
    input_d = VMERGE_VVM_F (input_d, d_scaled, o, vlen);

    VFLOAT scaled
        = __riscv_vfmul (input_d, VFMV_VF (RVV_LOG_INV_075_F, vlen), vlen);
    /* Extract the normalized exponent.  */
    VINT exponent_result;
    {
      VUINT u = F_AS_U (scaled);
      VUINT e = __riscv_vsrl (u, MAN_LEN_F, vlen);
      e = __riscv_vand (e, 0xff, vlen);
      exponent_result = __riscv_vsub (U_AS_I (e), VMVI_VX (EXP_BIAS_F, vlen), vlen);
    }
    VINT e = exponent_result;
    /* Adjust the mantissa exponent bits.  */
    {
      VINT input_q = __riscv_vneg (e, vlen);

      VINT q_shift = __riscv_vsll (input_q, MAN_LEN_F, vlen);
      m = I_AS_F (__riscv_vadd (F_AS_I (input_d), q_shift, vlen));
    }
    e = VMERGE_VVM_I (e, __riscv_vsub (e, VMVI_VX (64, vlen), vlen), o, vlen);

    x = __riscv_vfdiv (__riscv_vfsub (m, VFMV_VF (1.0f, vlen), vlen),
                       __riscv_vfadd (m, VFMV_VF (1.0f, vlen), vlen), vlen);
    x2 = __riscv_vfmul (x, x, vlen);

    t = VFMV_VF (RVV_LOGK2F_POLY0_F, vlen);
    t = VFMADD_VV
      (t, x2, VFMV_VF (RVV_LOGK2F_POLY1_F, vlen), vlen);
    t = VFMADD_VV
      (t, x2, VFMV_VF (RVV_LOGK2F_POLY2_F, vlen), vlen);
    t = VFMADD_VV
      (t, x2, VFMV_VF (RVV_LOGK2F_POLY3_F, vlen), vlen);
    t = VFMADD_VV (t, x2, VFMV_VF (2.0f, vlen), vlen);

    VFLOAT e_f = __riscv_vfcvt_f (e, vlen);
    VFLOAT ln2e
        = __riscv_vfmul (e_f, VFMV_VF (RVV_LN2_HI_F, vlen), vlen);
    x = VFMADD_VV (x, t, ln2e, vlen);

    log_abs_x = x;
  }
  VFLOAT exp_input = __riscv_vfmul (log_abs_x, y_work, vlen);
  /* Evaluate the source exponential approximation.  */
  {
    VINT q
        = __riscv_vfcvt_x
          (__riscv_vfmul (exp_input, VFMV_VF (RVV_LN2_INV_F, vlen), vlen),
           vlen);
    VFLOAT q_f = __riscv_vfcvt_f (q, vlen);
    VFLOAT s
        = VFMADD_VV (q_f, VFMV_VF (-RVV_LN2_SPLIT_HI_F, vlen), exp_input, vlen);
    s = VFMADD_VV (q_f, VFMV_VF (-RVV_LN2_SPLIT_LO_F, vlen), s, vlen);

    VFLOAT u = VFMV_VF (RVV_EXP_POLY0_F, vlen);
    u = VFMADD_VV
      (u, s, VFMV_VF (RVV_EXP_POLY1_F, vlen), vlen);
    u = VFMADD_VV
      (u, s, VFMV_VF (RVV_EXP_POLY2_F, vlen), vlen);
    u = VFMADD_VV
      (u, s, VFMV_VF (RVV_EXP_POLY3_F, vlen), vlen);
    u = VFMADD_VV
      (u, s, VFMV_VF (RVV_EXP_POLY4_F, vlen), vlen);
    u = VFMADD_VV
      (u, s, VFMV_VF (RVV_EXP_POLY5_F, vlen), vlen);

    VFLOAT s2 = __riscv_vfmul (s, s, vlen);
    u = VFMADD_VV (s2, u, __riscv_vfadd (s, VFMV_VF (1.0f, vlen), vlen), vlen);
    /* Scale with two source multiplies.  */
    {
      VINT e1 = __riscv_vsra (q, 1, vlen);
      VINT e2 = __riscv_vsub (q, e1, vlen);
      VFLOAT s1 = RVV_LIBMVEC_IMPL_NAME (fastpowf_power_of_two, LMUL) (e1, vlen);
      VFLOAT s2 = RVV_LIBMVEC_IMPL_NAME (fastpowf_power_of_two, LMUL) (e2, vlen);
      u = __riscv_vfmul (__riscv_vfmul (u, s1, vlen), s2, vlen);
    }

    VBOOL too_small
        = __riscv_vmflt (exp_input, VFMV_VF (RVV_EXPF_MIN_INPUT_F, vlen),
                         vlen);
    u = VMERGE_VVM_F (u, VFMV_VF (0.0f, vlen), too_small, vlen);

    result = u;
  }

  VBOOL sign_flip = __riscv_vmand (x_neg, y_is_odd, vlen);
  VUINT sign_mask
      = __riscv_vmerge (VMVU_VX (0, vlen), 0x80000000, sign_flip, vlen);
  result = U_AS_F (VXOR_VV (F_AS_U (result), sign_mask, vlen));

  result = VMERGE_VVM_F (result, vy_special, core_skip, vlen);

  RESTORE_FRM;
  return result;
}

#undef LMUL
#undef SIMDLEN
