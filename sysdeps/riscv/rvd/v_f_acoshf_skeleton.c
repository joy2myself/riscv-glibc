/* Single-precision vector acosh function with ~1 ULP accuracy (u10).
   acosh(x) = log(x + sqrt(x*x - 1)) for x >= 1

   Based on SLEEF xacoshf u10 implementation:
   d = logk2f(dfadd2(dfmul(dfsqrt(x+1), dfsqrt(x-1)), x))
   y = d.x + d.y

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

/* The two square-root stages share this masked float-pair refinement.  */

static inline void
RVV_LIBMVEC_IMPL_NAME (acoshf_sqrt_pair_masked, LMUL)
  (VFLOAT d_hi, VFLOAT d_lo, VBOOL active,
   VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  VFLOAT sum = RVV_VFADD_M (active, d_hi, d_lo, vlen);
  VFLOAT t = __riscv_vfsqrt (active, sum, vlen);

  VFLOAT tsq_hi, tsq_lo;
  RVV_DFMUL_VF_VF_M (active, t, t, tsq_hi, tsq_lo, vlen);

  VFLOAT add_hi, add_lo;
  RVV_DFADD2_VF2_VF2_M
    (active, d_hi, d_lo, tsq_hi, tsq_lo, add_hi, add_lo, vlen);

  VFLOAT rec_hi, rec_lo;
  RVV_DFREC_VF_M (active, t, rec_hi, rec_lo, vlen);

  VFLOAT q_hi, q_lo;
  RVV_DFMUL_VF2_VF2_M
    (active, add_hi, add_lo, rec_hi, rec_lo, q_hi, q_lo, vlen);
  *r_hi = RVV_VFMUL_M (active, q_hi, 0.5f, vlen);
  *r_lo = RVV_VFMUL_M (active, q_lo, 0.5f, vlen);
}

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx, vy, vy_large, vy_special;
  VUINT vclass;
  VBOOL x_eq_1, x_inf, x_lt_1, x_nan, special_args;

  SET_ROUNDTONEAREST;
  vx = x;
  vclass = __riscv_vfclass (vx, vlen);
  IDENTIFY_F (vclass, class_NaN, x_nan, vlen);
  VFLOAT vx_ordered = VFMERGE_VFM (vx, fp_posOne_f, x_nan, vlen);
  x_lt_1 = __riscv_vmflt (vx_ordered, fp_posOne_f, vlen);
  x_eq_1 = __riscv_vmfeq (vx_ordered, fp_posOne_f, vlen);
  x_eq_1 = __riscv_vmandn (x_eq_1, x_nan, vlen);
  IDENTIFY_F (vclass, class_posInf, x_inf, vlen);

  special_args = __riscv_vmor (x_nan, x_lt_1, vlen);
  special_args = __riscv_vmor (special_args, x_eq_1, vlen);
  special_args = __riscv_vmor (special_args, x_inf, vlen);
  UINT nb_special_args = __riscv_vcpop (special_args, vlen);

  vy_special = VFMV_VF (0.0f, vlen);
  if (nb_special_args > 0)
    {
      /* Domain-invalid lanes use a masked sNaN provider.  NaN lanes use the
         original operand so qNaN payloads and sNaN invalid behavior follow
         the scalar/veclibm path.  */
      VFLOAT invalid_input
        = VFMERGE_VFM (VFMV_VF (0.0f, vlen), fp_sNaN_f, x_lt_1, vlen);
      VFLOAT invalid_result = VFADD_VV (invalid_input, invalid_input, vlen);
      vy_special = VMERGE_VVM_F (vy_special, invalid_result, x_lt_1, vlen);

      VFLOAT nan_input = VFMERGE_VFM
        (vx, fp_posZero_f, __riscv_vmnot (x_nan, vlen), vlen);
      VFLOAT vy_nan = VFADD_VV (nan_input, nan_input, vlen);
      vy_special = VMERGE_VVM_F (vy_special, vy_nan, x_nan, vlen);
      vy_special = VFMERGE_VFM (vy_special, fp_posZero_f, x_eq_1, vlen);
      vy_special = VFMERGE_VFM (vy_special, fp_posInf_f, x_inf, vlen);
    }

  /* Keep exceptional and large lanes out of the ordinary source graph.  The
     safe value only feeds lanes whose result is overwritten or replaced by
     the corresponding clean EH/overflow path.  */
  VBOOL main_args = __riscv_vmnot (special_args, vlen);

  /* Do not run discarded arithmetic when every lane is exceptional: sticky
     flags from that arithmetic cannot be removed by the final merge.  */
  if (__riscv_vcpop (main_args, vlen) == 0)
    {
      RESTORE_FRM;
      return vy_special;
    }

  /* Public clean retains the glibc-correct large-finite fallback.  The
     source-original comparator intentionally does not have this repair.  */
  VFLOAT vx_cmp = VFMERGE_VFM (vx, fp_posZero_f, x_nan, vlen);
  VBOOL is_large = __riscv_vmfgt (vx_cmp, RVV_SQRT_FLT_MAX_F, vlen);
  is_large = __riscv_vmand (is_large, main_args, vlen);
  VBOOL core_args = __riscv_vmand
    (main_args, __riscv_vmnot (is_large, vlen), vlen);

  /* Use acosh(1) as the discarded-lane operand.  The source-shaped graph is
     exact for this value, so exceptional lanes do not manufacture discarded
     inexact/invalid/overflow flags before the final merge.  */
  VFLOAT vx_core = VFMERGE_VFM (vx, 1.0f, special_args, vlen);
  VFLOAT vx_safe = VFMERGE_VFM (vx_core, 1.0f, is_large, vlen);

  /* Evaluate the ordinary finite acosh graph on sanitized lanes.  */
  {
    VFLOAT xp1_hi, xp1_lo;
    RVV_DFADD2_VF_VF_M
      (core_args, vx_safe, VFMV_VF (1.0f, vlen), xp1_hi, xp1_lo, vlen);
    VFLOAT sqrt_xp1_hi, sqrt_xp1_lo;
    RVV_LIBMVEC_IMPL_NAME (acoshf_sqrt_pair_masked, LMUL)
      (xp1_hi, xp1_lo, core_args, &sqrt_xp1_hi, &sqrt_xp1_lo, vlen);

    VFLOAT xm1_hi, xm1_lo;
    RVV_DFADD2_VF_VF_M
      (core_args, vx_safe, VFMV_VF (-1.0f, vlen), xm1_hi, xm1_lo, vlen);
    VFLOAT sqrt_xm1_hi, sqrt_xm1_lo;
    RVV_LIBMVEC_IMPL_NAME (acoshf_sqrt_pair_masked, LMUL)
      (xm1_hi, xm1_lo, core_args, &sqrt_xm1_hi, &sqrt_xm1_lo, vlen);

    VFLOAT product_hi, product_lo;
    RVV_DFMUL_VF2_VF2_M
      (core_args, sqrt_xp1_hi, sqrt_xp1_lo,
       sqrt_xm1_hi, sqrt_xm1_lo, product_hi, product_lo, vlen);

    VFLOAT arg_hi, arg_lo;
    RVV_DFADD2_VF2_VF_M
      (core_args, product_hi, product_lo, vx_safe, arg_hi, arg_lo, vlen);

    VFLOAT result_hi, result_lo;
    /* Evaluate the source masked float-pair logarithm.  */
    {
      VFLOAT d_adj = RVV_VFMUL_M (core_args, arg_hi, 1.0f / 0.75f, vlen);
      /* The masked multiply has agnostic inactive elements.  Restore a finite
         value before the helper's unmasked classification and integer extract.  */
      d_adj = VFMERGE_VFM (d_adj, fp_posOne_f,
                           __riscv_vmnot (core_args, vlen), vlen);
      /* Extract the exponent with the source subnormal normalization.  */
      VINT e;
      {
        VFLOAT input_d = d_adj;

        VBOOL small = __riscv_vmflt (input_d, RVV_F32_NORMALIZE_THRESHOLD_F, vlen);
        small = __riscv_vmand (small, core_args, vlen);
        VFLOAT scaled = __riscv_vfmul
          (small, input_d, RVV_F32_NORMALIZE_SCALE_F, vlen);
        input_d = VMERGE_VVM_F (input_d, scaled, small, vlen);

        VUINT q = __riscv_vsrl (F_AS_U (input_d), MAN_LEN_F, vlen);
        q = __riscv_vand (q, 0xff, vlen);
        VINT bias = VMERGE_VVM_I (VMVI_VX (EXP_BIAS_F, vlen),
                                  VMVI_VX (EXP_BIAS_F + 64, vlen), small, vlen);
        e = __riscv_vsub (U_AS_I (q), bias, vlen);
      }
      e = VMERGE_VVM_I (VMVI_VX (0, vlen), e, core_args, vlen);

      /* Construct the exact normal power-of-two scale.  */
      VFLOAT scale;
      {
        VINT input_q = __riscv_vneg (e, vlen);

        VINT biased = __riscv_vadd (input_q, EXP_BIAS_F, vlen);
        scale = I_AS_F (__riscv_vsll (biased, MAN_LEN_F, vlen));
      }
      VFLOAT m_hi, m_lo;
      RVV_DFSCALE_VF2_VF_M
        (core_args, arg_hi, arg_lo, scale, m_hi, m_lo, vlen);

      VFLOAT num_hi, num_lo;
      RVV_DFADD2_VF2_VF_M
        (core_args, m_hi, m_lo, VFMV_VF (-1.0f, vlen), num_hi, num_lo, vlen);
      VFLOAT den_hi, den_lo;
      RVV_DFADD2_VF2_VF_M
        (core_args, m_hi, m_lo, VFMV_VF (1.0f, vlen), den_hi, den_lo, vlen);

      VFLOAT x_hi, x_lo;
      RVV_DFDIV_VF2_VF2_M
        (core_args, num_hi, num_lo, den_hi, den_lo, x_hi, x_lo, vlen);

      VFLOAT x2_hi, x2_lo;
      RVV_DFSQU_VF2_M (core_args, x_hi, x_lo, x2_hi, x2_lo, vlen);

      VFLOAT poly = VFMV_VF (RVV_LOGK2F_POLY0_F, vlen);
      poly = RVV_VFMADD_M
        (core_args, poly, x2_hi,
         VFMV_VF (RVV_LOGK2F_POLY1_F, vlen), vlen);
      poly = RVV_VFMADD_M
        (core_args, poly, x2_hi,
         VFMV_VF (RVV_LOGK2F_POLY2_F, vlen), vlen);
      poly = RVV_VFMADD_M
        (core_args, poly, x2_hi,
         VFMV_VF (RVV_LOGK2F_POLY3_F, vlen), vlen);

      VFLOAT e_f = __riscv_vfcvt_f (e, vlen);
      VFLOAT log2_hi, log2_lo;
      RVV_DFMUL_VF2_VF_M
        (core_args, VFMV_VF (RVV_LN2_HI_F, vlen),
         VFMV_VF (RVV_LN2_LO_F, vlen), e_f,
         log2_hi, log2_lo, vlen);

      VFLOAT two_x_hi, two_x_lo;
      RVV_DFSCALE_VF2_VF_M
        (core_args, x_hi, x_lo, VFMV_VF (2.0f, vlen), two_x_hi, two_x_lo, vlen);
      RVV_DFADD_VF2_VF2_M
        (core_args, log2_hi, log2_lo, two_x_hi, two_x_lo,
         log2_hi, log2_lo, vlen);

      VFLOAT x2x_hi, x2x_lo;
      RVV_DFMUL_VF2_VF2_M
        (core_args, x2_hi, x2_lo, x_hi, x_lo, x2x_hi, x2x_lo, vlen);
      VFLOAT tail_hi, tail_lo;
      RVV_DFMUL_VF2_VF_M
        (core_args, x2x_hi, x2x_lo, poly, tail_hi, tail_lo, vlen);
      RVV_DFADD_VF2_VF2_M
        (core_args, log2_hi, log2_lo, tail_hi, tail_lo, result_hi, result_lo, vlen);
    }
    vy = RVV_VFADD_M (core_args, result_hi, result_lo, vlen);
  }

  /* ========================================================================
     Handle large values: |x| > RVV_SQRT_FLT_MAX_F
     For large x, acosh(x) ≈ log(2x) = log(2) + log(x)
     We compute log(x) using double-float logk2f algorithm for u10 accuracy
     ======================================================================== */

  if (__riscv_vcpop (is_large, vlen) > 0)
    {
      /* For very large values, we need to be careful about overflow.
         Extract exponent directly from the float representation.
         log(x) = e*log(2) + log(m) where x = 2^e * m, m in [1, 2) */

      /* The large path is selected only for main_args, but RVV arithmetic is
         still performed for every active lane.  Feed it sanitized values for
         exceptional lanes so NaN/Inf/domain inputs cannot leak flags from
         this discarded computation.  */
      VFLOAT vx_large = VFMERGE_VFM (vx, 1.0f, special_args, vlen);
      VINT x_bits = F_AS_I (vx_large);
      VINT large_e = __riscv_vsra (x_bits, MAN_LEN, vlen);
      large_e = __riscv_vsub (large_e, EXP_BIAS, vlen);

      /* Extract mantissa and set exponent to 0 (so m is in [1, 2)) */
      VINT mant_mask = VMVI_VX ((1 << MAN_LEN) - 1, vlen);
      VINT mant_bits = __riscv_vand (x_bits, mant_mask, vlen);
      VINT exp_one = VMVI_VX (EXP_BIAS << MAN_LEN, vlen);
      VFLOAT large_m_hi = I_AS_F (__riscv_vor (mant_bits, exp_one, vlen));
      VFLOAT large_m_lo = VFMV_VF (0.0f, vlen);

      /* Adjust so m is in [0.75, 1.5) for better polynomial accuracy
         by multiplying by 1/0.75 and checking exponent */
      VFLOAT scaled_m = __riscv_vfmul
        (is_large, large_m_hi, 1.0f / 0.75f, vlen);
      VINT scaled_e = __riscv_vsra (F_AS_I (scaled_m), MAN_LEN, vlen);
      scaled_e = __riscv_vsub (scaled_e, EXP_BIAS, vlen);

      /* If scaled_e > 0, we need to adjust m and e */
      VBOOL need_adjust = __riscv_vmsgt (scaled_e, 0, vlen);
      VFLOAT adjusted_m_hi = __riscv_vfmul (large_m_hi, 0.5f, vlen);
      large_m_hi = VMERGE_VVM_F (large_m_hi, adjusted_m_hi, need_adjust, vlen);
      VINT adjusted_e = __riscv_vadd (large_e, 1, vlen);
      large_e = VMERGE_VVM_I (large_e, adjusted_e, need_adjust, vlen);

      /* Compute x = (m - 1) / (m + 1) using double-float division */
      VFLOAT lnum_hi, lnum_lo;
      RVV_DFADD2_VF2_VF_M
        (is_large, large_m_hi, large_m_lo, VFMV_VF (-1.0f, vlen),
         lnum_hi, lnum_lo, vlen);

      VFLOAT lden_hi, lden_lo;
      RVV_DFADD2_VF2_VF_M
        (is_large, large_m_hi, large_m_lo, VFMV_VF (1.0f, vlen),
         lden_hi, lden_lo, vlen);

      VFLOAT lx_hi, lx_lo;
      RVV_DFDIV_VF2_VF2_M
        (is_large, lnum_hi, lnum_lo, lden_hi, lden_lo, lx_hi, lx_lo, vlen);

      /* x2 = x * x (double-float square) */
      VFLOAT lx2_hi, lx2_lo;
      RVV_DFSQU_VF2_M
        (is_large, lx_hi, lx_lo, lx2_hi, lx2_lo, vlen);

      /* Polynomial: t = P0 + x2*(P1 + x2*(P2 + x2*P3)) */
      VFLOAT lpoly = VFMV_VF (RVV_LOGK2F_POLY0_F, vlen);
      lpoly = RVV_VFMADD_M
        (is_large, lpoly, lx2_hi,
         VFMV_VF (RVV_LOGK2F_POLY1_F, vlen), vlen);
      lpoly = RVV_VFMADD_M
        (is_large, lpoly, lx2_hi,
         VFMV_VF (RVV_LOGK2F_POLY2_F, vlen), vlen);
      lpoly = RVV_VFMADD_M
        (is_large, lpoly, lx2_hi,
         VFMV_VF (RVV_LOGK2F_POLY3_F, vlen), vlen);

      /* s = (e+1) * log(2) as double-float (e+1 because acosh(x) = log(2x)) */
      VINT large_e_safe = VMERGE_VVM_I
        (VMVI_VX (0, vlen), large_e, is_large, vlen);
      VINT large_e_plus_1 = __riscv_vadd (large_e_safe, 1, vlen);
      VFLOAT le_plus_1 = __riscv_vfcvt_f (large_e_plus_1, vlen);
      VFLOAT ls_hi, ls_lo;
      RVV_DFMUL_VF2_VF_M
        (is_large, VFMV_VF (RVV_LN2_HI_F, vlen),
         VFMV_VF (RVV_LN2_LO_F, vlen), le_plus_1,
         ls_hi, ls_lo, vlen);

      /* s = s + 2*x (double-float addition) */
      VFLOAT ltwo_x_hi, ltwo_x_lo;
      RVV_DFSCALE_VF2_VF_M
        (is_large, lx_hi, lx_lo, VFMV_VF (2.0f, vlen),
         ltwo_x_hi, ltwo_x_lo, vlen);

      VFLOAT lsum_hi, lsum_lo;
      RVV_DFADD_VF2_VF2_M
        (is_large, ls_hi, ls_lo, ltwo_x_hi, ltwo_x_lo,
         lsum_hi, lsum_lo, vlen);

      /* s = s + x2 * x * poly */
      VFLOAT lx2x_hi, lx2x_lo;
      RVV_DFMUL_VF2_VF2_M
        (is_large, lx2_hi, lx2_lo, lx_hi, lx_lo, lx2x_hi, lx2x_lo, vlen);

      VFLOAT lterm_hi, lterm_lo;
      RVV_DFMUL_VF2_VF_M
        (is_large, lx2x_hi, lx2x_lo, lpoly, lterm_hi, lterm_lo, vlen);

      VFLOAT lfinal_hi, lfinal_lo;
      RVV_DFADD_VF2_VF2_M
        (is_large, lsum_hi, lsum_lo, lterm_hi, lterm_lo,
         lfinal_hi, lfinal_lo, vlen);

      /* Final result for large path */
      vy_large = RVV_VFADD_M (is_large, lfinal_hi, lfinal_lo, vlen);

      /* Merge large value results */
      vy = __riscv_vmerge (vy, vy_large, is_large, vlen);
    }

  vy = VMERGE_VVM_F (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

#undef LMUL
#undef SIMDLEN
