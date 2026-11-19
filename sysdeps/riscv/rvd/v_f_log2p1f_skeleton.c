/* Single-precision vector log2p1f function.
   log2p1f(x) computes log2(1 + x) from the original input.

   The pinned SLEEF revision has no native log2p1f entry.  The finite kernel
   adapts its xlog2f reduction to retain the rounding residual from 1 + x.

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

/* Evaluate log2(1+x) with a compensated xlog2f reduction.  */
static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx, x_core, h, vy, vy_special;
  VBOOL special_args;

  SET_ROUNDTONEAREST;

  /* Keep the rounded sum for range reduction and save it to recover the
     addition residual after the special lanes have been sanitized.  */
  vx = x;
  vx = __riscv_vfadd (vx, 1.0f, vlen);
  h = vx;
  x_core = x;

  VUINT vclass = __riscv_vfclass (vx, vlen);
  IDENTIFY (vclass, 0x3BF, special_args, vlen);
  UINT nb_special_args = __riscv_vcpop (special_args, vlen);
  vy_special = VFMV_VF_F (0.0f, vlen);

  if (nb_special_args > 0)
    {
      VBOOL id_mask;
      VBOOL core_special_args;
      IDENTIFY (vclass, 0x39F, core_special_args, vlen);
      x_core = VFMERGE_VFM (x_core, 0.0f, core_special_args, vlen);
      h = VFMERGE_VFM (h, 1.0f, core_special_args, vlen);
      IDENTIFY (vclass, class_negative, id_mask, vlen);
      vx = VFMERGE_VFM (vx, fp_sNaN_f, id_mask, vlen);
      IDENTIFY (vclass, class_posZero, id_mask, vlen);
      vx = VFMERGE_VFM (vx, fp_negZero_f, id_mask, vlen);
      IDENTIFY (vclass, 0x39F, special_args, vlen);
      vy_special = VFREC7_M (special_args, vx, vlen);
      vy_special = VFADD_VV_M (special_args, vy_special, vx, vlen);
      vx = VFMERGE_VFM (vx, fp_posOne_f, special_args, vlen);
    }

  /* Error-free transform of x+1, with |max(x,1)| >= |min(x,1)| on the
     valid domain.  */
  VFLOAT first = __riscv_vfmax (x_core, 1.0f, vlen);
  VFLOAT second = __riscv_vfmin (x_core, 1.0f, vlen);
  VFLOAT u = __riscv_vfsub (first, h, vlen);
  u = __riscv_vfadd (u, second, vlen);

  /* Keep the source xlog2f finite graph, but quarantine a large finite
     transformed input before its d*(4/3) reduction.  Scaling by 2^-4
     lowers the extracted exponent by four; adding four after the source
     kernel is exact for this result range and avoids a spurious overflow.  */
  VBOOL adjust_large = __riscv_vmfge (vx, RVV_LOG_LARGE_INPUT_F, vlen);
  VFLOAT vx_scaled = VFMUL_VF_M
    (adjust_large, vx, RVV_LOG_LARGE_SCALE_F, vlen);
  VFLOAT vx_core = VMERGE_VVM_F (vx, vx_scaled, adjust_large, vlen);
  VFLOAT u_scaled = VFMUL_VF_M
    (adjust_large, u, RVV_LOG_LARGE_SCALE_F, vlen);
  u = VMERGE_VVM_F (u, u_scaled, adjust_large, vlen);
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
    VFLOAT u_normalized = VFMUL_VF_M
      (scaled_input, u, RVV_F32_NORMALIZE_SCALE_F, vlen);
    u = VMERGE_VVM_F (u, u_normalized, scaled_input, vlen);

    VFLOAT d_adj = VFMUL_VF (input_d, RVV_LOG_INV_075_F, vlen);
    VINT e = RVV_LIBMVEC_IMPL_NAME (log2f_normalized_exponent, LMUL)
      (d_adj, vlen);
    VINT neg_e = __riscv_vneg (e, vlen);
    VFLOAT m = RVV_LIBMVEC_IMPL_NAME (log2f_scale_bits, LMUL)
      (input_d, neg_e, vlen);
    VFLOAT scale = RVV_LIBMVEC_IMPL_NAME (log2f_scale_bits, LMUL)
      (VFMV_VF_F (1.0f, vlen), neg_e, vlen);
    VFLOAT m_lo = VFMUL_VV (u, scale, vlen);
    e = VMERGE_VVM_I
      (e, __riscv_vsub (e, RVV_LOG2F_SUBNORMAL_EXP_ADJUST, vlen), scaled_input,
       vlen);

    /* x = ((m + m_lo) - 1) / ((m + m_lo) + 1), retaining the low part of
       the original 1+x sum.  */
    VFLOAT num_hi, num_lo;
    VFLOAT den_hi, den_lo;
    RVV_DFADD2_VF2_VF_S (m, m_lo, -1.0f,
                         num_hi, num_lo, vlen);
    RVV_DFADD2_VF2_VF_S (m, m_lo, 1.0f,
                         den_hi, den_lo, vlen);

    /* Near x=0 the high part of m-1 can nearly cancel, leaving a low
       part comparable with it.  Renormalize before the pair division,
       whose correction assumes nonoverlapping input pairs.  */
    RVV_DFNORMALIZE_VF2 (num_hi, num_lo, num_hi, num_lo, vlen);
    RVV_DFNORMALIZE_VF2 (den_hi, den_lo, den_hi, den_lo, vlen);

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

  /* Below 2^-25 the omitted quadratic term is less than one fifth of a
     binary32 ULP.  Evaluate the linear term with the split 1/ln(2) constant;
     this also avoids underflow in the x/2 argument of the atanh reduction.  */
  VFLOAT abs_x = __riscv_vfabs (x_core, vlen);
  VBOOL tiny_x = __riscv_vmflt (abs_x, 0x1.0p-25f, vlen);
  VFLOAT tiny_input = VFMV_VF_F (0.0f, vlen);
  tiny_input = VMERGE_VVM_F (tiny_input, x_core, tiny_x, vlen);
  const float log2e_hi = 0.5f * RVV_LOG2F_X_HI_F;
  const float log2e_lo = 0.5f * RVV_LOG2F_X_LO_F;
  VFLOAT tiny_hi = VFMUL_VF (tiny_input, log2e_hi, vlen);
  VFLOAT tiny_lo = __riscv_vfsub (VFMV_VF_F (0.0f, vlen), tiny_hi, vlen);
  tiny_lo = VFMACC_VF (tiny_lo, log2e_hi, tiny_input, vlen);
  tiny_lo = VFMACC_VF (tiny_lo, log2e_lo, tiny_input, vlen);
  VFLOAT tiny_result = VFADD_VV (tiny_hi, tiny_lo, vlen);
  VBOOL is_zero = __riscv_vmfeq (abs_x, 0.0f, vlen);
  tiny_result = VMERGE_VVM_F (tiny_result, x_core, is_zero, vlen);
  vy = VMERGE_VVM_F (vy, tiny_result, tiny_x, vlen);

  vy = VMERGE_VVM_F (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

#undef RVV_LOG2P1F_LARGE_EXP_ADJUST_F

#undef LMUL
#undef SIMDLEN
