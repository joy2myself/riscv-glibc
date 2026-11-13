/* Single-precision source-original SLEEF exp2f skeleton.

   The finite kernel is a target-owned translation of SLEEF xexp2f.  It keeps
   the source reduction, polynomial, and vldexp2 operation order.  It is a
   comparison implementation: it intentionally does not import clean's
   special-lane quarantine or endpoint repair.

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
#define RVV_EXP2F_MIN_INPUT_F -150.0f

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

/* Private source literals; keep caller-FRM conversion points.  */
#define RVV_EXP2F_SOURCE_POLY0_D +0.1535920892e-3
#define RVV_EXP2F_SOURCE_POLY1_D +0.1339262701e-2
#define RVV_EXP2F_SOURCE_POLY2_D +0.9618384764e-2
#define RVV_EXP2F_SOURCE_POLY3_D +0.5550347269e-1
#define RVV_EXP2F_SOURCE_POLY4_D +0.2402264476e+0
#define RVV_EXP2F_SOURCE_POLY5_D +0.6931471825e+0

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT d, size_t vlen)
{
  VFLOAT u = __riscv_vfcvt_f (RVV_VFCVT_X_F_RNE (d, vlen), vlen);
  VINT q = RVV_VFCVT_X_F_RNE (u, vlen);

  VFLOAT s = VFSUB_VV (d, u, vlen);

  /* Keep the source's unsuffixed decimal literals as double data and convert
     each one at the source operation point under the caller's FRM.  */
  u = VFMV_VF (rvv_f64_to_f32_dynamic (RVV_EXP2F_SOURCE_POLY0_D), vlen);
  u = VFMADD_VV (u, s, VFMV_VF
    (rvv_f64_to_f32_dynamic (RVV_EXP2F_SOURCE_POLY1_D), vlen), vlen);
  u = VFMADD_VV (u, s, VFMV_VF
    (rvv_f64_to_f32_dynamic (RVV_EXP2F_SOURCE_POLY2_D), vlen), vlen);
  u = VFMADD_VV (u, s, VFMV_VF
    (rvv_f64_to_f32_dynamic (RVV_EXP2F_SOURCE_POLY3_D), vlen), vlen);
  u = VFMADD_VV (u, s, VFMV_VF
    (rvv_f64_to_f32_dynamic (RVV_EXP2F_SOURCE_POLY4_D), vlen), vlen);
  u = VFMADD_VV (u, s, VFMV_VF
    (rvv_f64_to_f32_dynamic (RVV_EXP2F_SOURCE_POLY5_D), vlen), vlen);
  u = VFMADD_VV (u, s, VFMV_VF (1, vlen), vlen);

  u = RVV_LIBMVEC_IMPL_NAME (sleef_f32_scale_two_steps, LMUL) (u, q, vlen);

  VBOOL overflow = __riscv_vmfge (d, RVV_EXP2_MAX_INPUT_F, vlen);
  VBOOL underflow = __riscv_vmflt (d, RVV_EXP2F_MIN_INPUT_F, vlen);
  u = VFMERGE_VFM (u, fp_posInf_f, overflow, vlen);
  u = VFMERGE_VFM (u, fp_posZero_f, underflow, vlen);

  return u;
}
#undef RVV_EXP2F_SOURCE_POLY0_D
#undef RVV_EXP2F_SOURCE_POLY1_D
#undef RVV_EXP2F_SOURCE_POLY2_D
#undef RVV_EXP2F_SOURCE_POLY3_D
#undef RVV_EXP2F_SOURCE_POLY4_D
#undef RVV_EXP2F_SOURCE_POLY5_D

#undef RVV_EXP2F_MIN_INPUT_F

#undef LMUL
#undef SIMDLEN
