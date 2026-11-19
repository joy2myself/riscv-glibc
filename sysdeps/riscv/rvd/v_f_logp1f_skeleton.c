/* Single-precision vector logp1f function.
   logp1f(x) computes log(1 + x) from the original input.

   Its logarithm kernel uses the SLEEF xlogf_u1 polynomial with target-side
   float-pair arithmetic and entry exception handling.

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

/* Evaluate the log1p reduction.  */
static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx = x;
  VFLOAT x_core = x;
  VFLOAT vy, vy_special;
  VBOOL special_args;
  VINT n_adjust, e_adjust;

  SET_ROUNDTONEAREST;

  vx = __riscv_vfadd (vx, 1.0f, vlen);

  VUINT vclass = __riscv_vfclass (vx, vlen);
  IDENTIFY (vclass, 0x3BF, special_args, vlen);
  UINT nb_special_args = __riscv_vcpop (special_args, vlen);
  n_adjust = VMVI_VX_F (0, vlen);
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
      x_core = VFMERGE_VFM (x_core, 0.0f, special_args, vlen);
      vx = VFMERGE_VFM (vx, fp_posOne_f, special_args, vlen);
      IDENTIFY (vclass, class_posDenorm, id_mask, vlen);
      n_adjust = VMERGE_VXM_I (n_adjust, 64, id_mask, vlen);
      VFLOAT vx_normalized = VFMUL_VF_M
        (id_mask, vx, RVV_F32_NORMALIZE_SCALE_F, vlen);
      vx = VMERGE_VVM_F (vx, vx_normalized, id_mask, vlen);
    }

  /* Compute 1+x as vx + u so the logarithm kernel can retain the rounding
     residual from the addition.  */
  VFLOAT first = __riscv_vfmax (x_core, 1.0f, vlen);
  VFLOAT second = __riscv_vfmin (x_core, 1.0f, vlen);
  VFLOAT u = __riscv_vfsub (first, vx, vlen);
  u = __riscv_vfadd (u, second, vlen);

  /* Scale large finite rounded inputs to avoid spurious overflow in
     vx * (4/3). */
  VBOOL adjust_large = __riscv_vmfge (vx, RVV_LOG_LARGE_INPUT_F, vlen);
  /* The residual is below float result precision on this scaled path.  */
  u = VFMERGE_VFM (u, 0.0f, adjust_large, vlen);
  e_adjust = VMVI_VX_F (0, vlen);
  e_adjust = __riscv_vmerge (e_adjust, 4, adjust_large, vlen);
  vx = __riscv_vfmul (
      vx,
      __riscv_vfmerge (VFMV_VF_F (1.0f, vlen), RVV_LOG_LARGE_SCALE_F,
                       adjust_large, vlen),
      vlen);

  VFLOAT vx_adj = __riscv_vfmul (vx, RVV_LOG_INV_075_F, vlen);
  VUINT ix_adj = F_AS_U_F (vx_adj);

  VINT e = U_AS_I_F (__riscv_vsrl (ix_adj, MAN_LEN_F, vlen));
  e = __riscv_vand (e, 0xff, vlen);
  e = __riscv_vsub (e, EXP_BIAS_F, vlen);
  e = __riscv_vadd (e, e_adjust, vlen);

  VINT e_core = __riscv_vsub (e, e_adjust, vlen);
  VINT neg_e = __riscv_vneg (e_core, vlen);
  VFLOAT m_scaled = I_AS_F_F (
      __riscv_vadd (F_AS_I_F (vx), __riscv_vsll (neg_e, MAN_LEN_F, vlen), vlen));
  VFLOAT t = I_AS_F_F (__riscv_vadd (
      F_AS_I_F (VFMV_VF_F (1.0f, vlen)),
      __riscv_vsll (neg_e, MAN_LEN_F, vlen), vlen));
  VFLOAT m_lo = __riscv_vfmul (u, t, vlen);
  e = __riscv_vsub (e, n_adjust, vlen);

  VFLOAT num_hi, num_lo;
  VFLOAT den_hi, den_lo;
  DFADD2_VF2_VF_S (m_scaled, m_lo, -1.0f, num_hi, num_lo, vlen);
  DFADD2_VF2_VF_S (m_scaled, m_lo, 1.0f, den_hi, den_lo, vlen);

  VFLOAT x_hi, x_lo;
  DFDIV_VF2_VF2_VF2 (num_hi, num_lo, den_hi, den_lo, x_hi, x_lo, vlen);

  VFLOAT x2 = __riscv_vfmul (x_hi, x_hi, vlen);

  VFLOAT poly = VFMV_VF_F (RVV_LOG_U1_POLY0_F, vlen);
  poly = __riscv_vfmacc
    (VFMV_VF_F (RVV_LOG_U1_POLY1_F, vlen), poly, x2, vlen);
  poly = __riscv_vfmacc
    (VFMV_VF_F (RVV_LOG_U1_POLY2_F, vlen), poly, x2, vlen);

  VFLOAT poly_tail = __riscv_vfmul (__riscv_vfmul (x2, x_hi, vlen), poly, vlen);

  VFLOAT ef = __riscv_vfcvt_f (e, vlen);

  VFLOAT s_hi, s_lo;
  DFMUL_VF2_VF2_VF (VFMV_VF_F (RVV_LN2_HI_F, vlen),
                    VFMV_VF_F (RVV_LN2_LO_F, vlen), ef,
                    s_hi, s_lo, vlen);

  VFLOAT two_x_hi, two_x_lo;
  DFSCALE_VF2_VF2_S (x_hi, x_lo, 2.0f, two_x_hi, two_x_lo, vlen);
  DFADD_VF2_VF2_VF2 (s_hi, s_lo, two_x_hi, two_x_lo, s_hi, s_lo, vlen);
  RVV_DFADD_VF2_VF2_VF (s_hi, s_lo, poly_tail, s_hi, s_lo, vlen);
  vy = __riscv_vfadd (s_hi, s_lo, vlen);

  /* Special inputs have already been replaced in x_core.  Comparing the
     caller's qNaN here would raise invalid after preparing a quiet result.  */
  VFLOAT abs_x = __riscv_vfabs (x_core, vlen);
  VBOOL tiny_x = __riscv_vmflt (abs_x, 0x1.0p-24f, vlen);
  vy = VMERGE_VVM_F (vy, x, tiny_x, vlen);
  vy = VMERGE_VVM_F (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}
#undef LMUL
#undef SIMDLEN
