/* Single-precision vector log10p1f function.
   log10p1f(x) computes log10(1 + x) from the original input.

   The finite kernel adapts the SLEEF xlog10f reduction to retain the
   rounding residual from 1 + x.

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
#define RVV_LOG10P1F_POLY0_F 0.1314289868e+0f
#define RVV_LOG10P1F_POLY1_F 0.1735493541e+0f
#define RVV_LOG10P1F_POLY2_F 0.2895309627e+0f

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

/* Evaluate log10(1+x) with a compensated xlog10f reduction.  */
static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vxp1, x_core, h, vy, vy_special;
  VBOOL special_args;

  SET_ROUNDTONEAREST;

  /* Keep the source split constants and their RNE conversions.  */
  const float log10_2_hi
    = rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_LOG10_2_HI);
  const float log10_2_lo
    = rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_LOG10_2_LO);
  const float two_log10e_hi
    = rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_TWO_LOG10_E_HI);
  const float two_log10e_lo
    = rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_TWO_LOG10_E_LO);

  /* Compute 1+x for range selection and retain the original input.  */
  vxp1 = __riscv_vfadd (x, 1.0f, vlen);
  h = vxp1;
  x_core = x;

  VUINT vclass = __riscv_vfclass (vxp1, vlen);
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
      vxp1 = VFMERGE_VFM (vxp1, fp_sNaN_f, id_mask, vlen);
      IDENTIFY (vclass, class_posZero, id_mask, vlen);
      vxp1 = VFMERGE_VFM (vxp1, fp_negZero_f, id_mask, vlen);
      IDENTIFY (vclass, 0x39F, special_args, vlen);
      vy_special = VFREC7_M (special_args, vxp1, vlen);
      vy_special = VFADD_VV_M (special_args, vy_special, vxp1, vlen);
      vxp1 = VFMERGE_VFM (vxp1, fp_posOne_f, special_args, vlen);
    }

  /* Error-free transform of x+1, with |max(x,1)| >= |min(x,1)| on the
     valid domain.  */
  VFLOAT first = __riscv_vfmax (x_core, 1.0f, vlen);
  VFLOAT second = __riscv_vfmin (x_core, 1.0f, vlen);
  VFLOAT u = __riscv_vfsub (first, h, vlen);
  u = __riscv_vfadd (u, second, vlen);

  /* Scale large inputs before d*(4/3) to avoid spurious overflow.  */
  VBOOL adjust_large = __riscv_vmfge (vxp1, RVV_LOG_LARGE_INPUT_F, vlen);
  VFLOAT vxp1_scaled = VFMUL_VF_M
    (adjust_large, vxp1, RVV_LOG_LARGE_SCALE_F, vlen);
  vxp1 = VMERGE_VVM_F (vxp1, vxp1_scaled, adjust_large, vlen);
  VFLOAT u_scaled = VFMUL_VF_M
    (adjust_large, u, RVV_LOG_LARGE_SCALE_F, vlen);
  u = VMERGE_VVM_F (u, u_scaled, adjust_large, vlen);

  /* Normalize subnormal inputs while keeping the residual in the same scale.  */
  VBOOL subnormal = __riscv_vmflt (vxp1, RVV_FLT_MIN_F, vlen);
  VFLOAT vxp1_normalized = VFMUL_VF_M
    (subnormal, vxp1, RVV_F32_NORMALIZE_SCALE_F, vlen);
  vxp1 = VMERGE_VVM_F (vxp1, vxp1_normalized, subnormal, vlen);
  VFLOAT u_normalized = VFMUL_VF_M
    (subnormal, u, RVV_F32_NORMALIZE_SCALE_F, vlen);
  u = VMERGE_VVM_F (u, u_normalized, subnormal, vlen);

  /* e = ilogb((4/3)*vxp1), m = vxp1*2^-e.  */
  VFLOAT vxp1_adj = VFMUL_VF (vxp1, RVV_LOG10F_SOURCE_INV_075, vlen);
  VUINT q = __riscv_vsrl (F_AS_U (vxp1_adj), MAN_LEN_F, vlen);
  q = __riscv_vand (q, 0xff, vlen);
  VINT e_core = __riscv_vsub (U_AS_I (q), EXP_BIAS_F, vlen);
  VINT neg_e = __riscv_vneg (e_core, vlen);

  /* Exponent-bit scaling is safe here: large inputs were scaled above, and
     subnormal inputs were normalized before extracting their exponent.  */
  VFLOAT m = I_AS_F (__riscv_vadd
    (F_AS_I (vxp1), __riscv_vsll (neg_e, MAN_LEN_F, vlen), vlen));
  VFLOAT scale = I_AS_F (__riscv_vadd
    (F_AS_I (VFMV_VF_F (1.0f, vlen)),
     __riscv_vsll (neg_e, MAN_LEN_F, vlen), vlen));
  VFLOAT m_lo = VFMUL_VV (u, scale, vlen);

  VINT e = VMERGE_VVM_I
    (e_core, __riscv_vadd (e_core, 4, vlen), adjust_large, vlen);
  e = VMERGE_VVM_I
    (e, __riscv_vsub (e_core, RVV_LOG10F_SOURCE_SUBNORMAL_EXP_ADJUST, vlen),
     subnormal, vlen);

  /* z = ((m + m_lo) - 1) / ((m + m_lo) + 1), as a float-float pair.  */
  VFLOAT num_hi, num_lo;
  VFLOAT den_hi, den_lo;
  RVV_DFADD2_VF2_VF_S (m, m_lo, -1.0f, num_hi, num_lo, vlen);
  RVV_DFADD2_VF2_VF_S (m, m_lo, 1.0f, den_hi, den_lo, vlen);

  /* The numerator parts can nearly cancel just above a rounded 1+x
     midpoint.  Renormalize both sums before the double-float division.  */
  VFLOAT num_sum = VFADD_VV (num_hi, num_lo, vlen);
  VFLOAT num_v = VFSUB_VV (num_sum, num_hi, vlen);
  VFLOAT num_err = VFADD_VV
    (VFSUB_VV (num_hi, VFSUB_VV (num_sum, num_v, vlen), vlen),
     VFSUB_VV (num_lo, num_v, vlen), vlen);
  num_hi = num_sum;
  num_lo = num_err;

  VFLOAT den_sum = VFADD_VV (den_hi, den_lo, vlen);
  VFLOAT den_v = VFSUB_VV (den_sum, den_hi, vlen);
  VFLOAT den_err = VFADD_VV
    (VFSUB_VV (den_hi, VFSUB_VV (den_sum, den_v, vlen), vlen),
     VFSUB_VV (den_lo, den_v, vlen), vlen);
  den_hi = den_sum;
  den_lo = den_err;

  VFLOAT z_hi, z_lo;
  RVV_DFDIV_VF2_VF2 (num_hi, num_lo, den_hi, den_lo,
                     z_hi, z_lo, vlen);
  VFLOAT z2 = VFMUL_VV (z_hi, z_hi, vlen);

  VFLOAT t = VFMV_VF (RVV_LOG10P1F_POLY0_F, vlen);
  t = VFMADD_VV (t, z2, VFMV_VF (RVV_LOG10P1F_POLY1_F, vlen), vlen);
  t = VFMADD_VV (t, z2, VFMV_VF (RVV_LOG10P1F_POLY2_F, vlen), vlen);

  /* log10(1+x) = e*log10(2) + z*(2*log10(e)) + z^3*t.  */
  VFLOAT ef = __riscv_vfcvt_f (e, vlen);
  VFLOAT s_hi, s_lo;
  RVV_DFMUL_VF2_VF
    (VFMV_VF (log10_2_hi, vlen), VFMV_VF (log10_2_lo, vlen), ef,
     s_hi, s_lo, vlen);

  VFLOAT z_scale_hi, z_scale_lo;
  RVV_DFMUL_VF2_VF2
    (z_hi, z_lo, VFMV_VF (two_log10e_hi, vlen),
     VFMV_VF (two_log10e_lo, vlen), z_scale_hi, z_scale_lo, vlen);
  RVV_DFADD_VF2_VF2
    (s_hi, s_lo, z_scale_hi, z_scale_lo, s_hi, s_lo, vlen);

  VFLOAT poly_tail = VFMUL_VV (VFMUL_VV (z2, z_hi, vlen), t, vlen);
  RVV_DFADD_VF2_VF2_VF (s_hi, s_lo, poly_tail, s_hi, s_lo, vlen);
  vy = VFADD_VV (s_hi, s_lo, vlen);

  /* Below 2^-25 the omitted quadratic term is less than one fifth of a
     binary32 ULP.  Use split log10(e) and preserve either signed zero.  */
  VFLOAT abs_x = __riscv_vfabs (x_core, vlen);
  VBOOL tiny_x = __riscv_vmflt (abs_x, 0x1.0p-25f, vlen);
  VFLOAT tiny_input = VFMV_VF_F (0.0f, vlen);
  tiny_input = VMERGE_VVM_F (tiny_input, x_core, tiny_x, vlen);
  /* Keep the multiplication residual normal even for the smallest input.
     Rounding the compensated product before scaling back costs at most
     three quarters of a subnormal ULP; normal results scale exactly.  */
  VBOOL scale_tiny = __riscv_vmflt (abs_x, 0x1.0p-100f, vlen);
  VFLOAT scaled_tiny = VFMUL_VF_M
    (scale_tiny, tiny_input, RVV_F32_NORMALIZE_SCALE_F, vlen);
  tiny_input = VMERGE_VVM_F (tiny_input, scaled_tiny, scale_tiny, vlen);
  const float log10e_hi = 0.5f * two_log10e_hi;
  const float log10e_lo = 0.5f * two_log10e_lo;
  VFLOAT tiny_hi = VFMUL_VF (tiny_input, log10e_hi, vlen);
  VFLOAT tiny_lo = VFNEG_V (tiny_hi, vlen);
  tiny_lo = VFMACC_VF (tiny_lo, log10e_hi, tiny_input, vlen);
  tiny_lo = VFMACC_VF (tiny_lo, log10e_lo, tiny_input, vlen);
  VFLOAT tiny_result = VFADD_VV (tiny_hi, tiny_lo, vlen);
  scaled_tiny = VFMUL_VF_M
    (scale_tiny, tiny_result, 0x1.0p-64f, vlen);
  tiny_result = VMERGE_VVM_F (tiny_result, scaled_tiny, scale_tiny, vlen);
  VBOOL tiny_result_zero = __riscv_vmfeq (tiny_result, 0.0f, vlen);
  VFLOAT tiny_signed_zero = VFSGNJ_VV
    (VFMV_VF_F (0.0f, vlen), x_core, vlen);
  tiny_result = VMERGE_VVM_F (tiny_result, tiny_signed_zero,
                               tiny_result_zero, vlen);
  vy = VMERGE_VVM_F (vy, tiny_result, tiny_x, vlen);

  vy = VMERGE_VVM_F (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

#undef RVV_LOG10P1F_POLY0_F
#undef RVV_LOG10P1F_POLY1_F
#undef RVV_LOG10P1F_POLY2_F

#undef LMUL
#undef SIMDLEN
