/* Single-precision vector log2p1f function.
   log2p1f(x) evaluates log2f after rounding 1 + x to binary32.

   The pinned SLEEF revision has no native log2p1f entry.  The finite
   comparator contract is therefore the explicitly rounded transform
   dp1 = round_RN(x + 1), followed by the target-owned xlog2f kernel.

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

/* Private floating compensation for the clean large-input adapter.  */
#define RVV_LOG2P1F_LARGE_EXP_ADJUST_F 4.0f

/* Evaluate the rounded-input log2f composition.  */
static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx, vy, vy_special;
  VBOOL special_args;

  SET_ROUNDTONEAREST;

  /* The composite source contract deliberately rounds the transformed
     argument before classification and finite evaluation.  */
  vx = x;
  vx = __riscv_vfadd (vx, 1.0f, vlen);

  VUINT vclass = __riscv_vfclass (vx, vlen);
  IDENTIFY (vclass, 0x3BF, special_args, vlen);
  UINT nb_special_args = __riscv_vcpop (special_args, vlen);
  vy_special = VFMV_VF_F (0.0f, vlen);

  if (nb_special_args > 0)
    {
      VBOOL id_mask;
      IDENTIFY (vclass, class_negative, id_mask, vlen);
      vx = VFMERGE_VFM (vx, fp_sNaN_f, id_mask, vlen);
      IDENTIFY (vclass, class_posZero, id_mask, vlen);
      vx = VFMERGE_VFM (vx, fp_negZero_f, id_mask, vlen);
      IDENTIFY (vclass, 0x39F, special_args, vlen);
      vy_special = VFREC7_M (special_args, vx, vlen);
      vy_special = VFADD_VV_M (special_args, vy_special, vx, vlen);
      vx = VFMERGE_VFM (vx, fp_posOne_f, special_args, vlen);
    }

  /* Keep the source xlog2f finite graph, but quarantine a large finite
     transformed input before its d*(4/3) reduction.  Scaling by 2^-4
     lowers the extracted exponent by four; adding four after the source
     kernel is exact for this result range and avoids a spurious overflow.  */
  VBOOL adjust_large = __riscv_vmfge (vx, RVV_LOG_LARGE_INPUT_F, vlen);
  VFLOAT vx_scaled = VFMUL_VF_M
    (adjust_large, vx, RVV_LOG_LARGE_SCALE_F, vlen);
  VFLOAT vx_core = VMERGE_VVM_F (vx, vx_scaled, adjust_large, vlen);
  /* Source-shaped log2 finite graph with masked subnormal scaling.  */
  {
    VFLOAT input_d = vx_core;

    /* Keep the mutated input: SLEEF's late fixups inspect this value.  */
    VBOOL scaled_input = __riscv_vmflt
      (input_d, RVV_FLT_MIN_F, vlen);
    /* Clean callers quarantine the scale operation itself so a large finite
       lane cannot overflow in the inactive source subnormal path.  The
       source-original translation leaves this operation unmasked.  */
    VFLOAT d_scaled = VFMUL_VF_M
      (scaled_input, input_d, RVV_F32_NORMALIZE_SCALE_F, vlen);
    input_d = VMERGE_VVM_F (input_d, d_scaled, scaled_input, vlen);

    VFLOAT d_adj = VFMUL_VF (input_d, RVV_LOG_INV_075_F, vlen);
    VINT e = RVV_LIBMVEC_IMPL_NAME (log2f_normalized_exponent, LMUL)
      (d_adj, vlen);
    VFLOAT m = RVV_LIBMVEC_IMPL_NAME (log2f_scale_bits, LMUL)
      (input_d, __riscv_vneg (e, vlen), vlen);
    e = VMERGE_VVM_I
      (e, __riscv_vsub (e, RVV_LOG2F_SUBNORMAL_EXP_ADJUST, vlen), scaled_input,
       vlen);

    /* x = (m - 1) / (m + 1), preserving SLEEF's scalar-first dfadd2 order.  */
    VFLOAT num_hi, num_lo;
    VFLOAT den_hi, den_lo;
    RVV_DFADD2_VF_VF (VFMV_VF (-1.0f, vlen), m,
                      num_hi, num_lo, vlen);
    RVV_DFADD2_VF_VF (VFMV_VF (1.0f, vlen), m,
                      den_hi, den_lo, vlen);

    VFLOAT x_hi, x_lo;
    RVV_DFDIV_VF2_VF2 (num_hi, num_lo, den_hi, den_lo,
                       x_hi, x_lo, vlen);
    VFLOAT x2 = VFMUL_VV (x_hi, x_hi, vlen);

    /* SLEEF source order: t=C0; t=vmla(t,x2,C1); t=vmla(t,x2,C2).
       With vmla(x,y,z) = z + x*y this is C2 + x2*(C1 + x2*C0).  */
    VFLOAT t = VFMV_VF (RVV_LOG2_U1_POLY0_F, vlen);
    t = VFMADD_VV (t, x2,
                   VFMV_VF (RVV_LOG2_U1_POLY1_F, vlen), vlen);
    t = VFMADD_VV (t, x2,
                   VFMV_VF (RVV_LOG2_U1_POLY2_F, vlen), vlen);

    VFLOAT ef = __riscv_vfcvt_f (e, vlen);
    VFLOAT scale_hi, scale_lo;
    RVV_DFMUL_VF2_VF2
       (x_hi, x_lo,
       VFMV_VF (RVV_LOG2F_X_HI_F, vlen),
       VFMV_VF (RVV_LOG2F_X_LO_F, vlen),
       scale_hi, scale_lo, vlen);

    /* SLEEF's non-AVX512 branch does dfadd2(float(e), pair).  */
    VFLOAT s_hi, s_lo;
    RVV_DFADD2_VF_VF2 (ef, scale_hi, scale_lo,
                       s_hi, s_lo, vlen);

    VFLOAT poly_tail = VFMUL_VV
      (VFMUL_VV (x2, x_hi, vlen), t, vlen);
    RVV_DFADD2_VF2_VF (s_hi, s_lo, poly_tail,
                       s_hi, s_lo, vlen);
    VFLOAT result = VFADD_VV (s_hi, s_lo, vlen);

    /* SLEEF xlog2f fixup order: +Inf, negative/NaN, then zero.  */
    VUINT vclass = __riscv_vfclass (input_d, vlen);
    VBOOL is_inf, is_nan, is_zero;
    IDENTIFY_F (vclass, class_posInf, is_inf, vlen);
    IDENTIFY_F (vclass, class_NaN, is_nan, vlen);
    VBOOL is_negative = __riscv_vmflt (input_d, fp_posZero_f, vlen);
    VBOOL invalid = __riscv_vmor (is_negative, is_nan, vlen);
    is_zero = __riscv_vmfeq (input_d, fp_posZero_f, vlen);

    result = VFMERGE_VFM (result, fp_posInf_f, is_inf, vlen);
    result = VFMERGE_VFM (result, fp_qNaN_f, invalid, vlen);
    result = VFMERGE_VFM (result, fp_negInf_f, is_zero, vlen);

    vy = result;
  }
  VFLOAT vy_large = VFADD_VF_M
    (adjust_large, vy, RVV_LOG2P1F_LARGE_EXP_ADJUST_F, vlen);
  vy = VMERGE_VVM_F (vy, vy_large, adjust_large, vlen);

  vy = VMERGE_VVM_F (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

#undef RVV_LOG2P1F_LARGE_EXP_ADJUST_F

#undef LMUL
#undef SIMDLEN
