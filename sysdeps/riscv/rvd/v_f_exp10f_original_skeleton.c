/* Single-precision source-original SLEEF exp10f skeleton.

   This is a target-owned translation of SLEEF xexp10f (u10).  The source
   reduction, six-term polynomial, double-float reconstruction, and split
   exponent scaling are kept in source order.  Clean-only EH quarantine and
   endpoint repair are intentionally not imported here.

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
#define RVV_LOG10_2_SPLIT_HI_F 0x1.344000p-2f
#define RVV_LOG10_2_SPLIT_LO_F 0x1.3509f8p-18f

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

/* Private source coefficients.  The shared ln(10) split stays public.  */
#define RVV_EXP10F_SOURCE_LOG10_2 3.3219280948873623478703194294893901759
#define RVV_EXP10F_SOURCE_POLY0_D +0.6802555919e-1
#define RVV_EXP10F_SOURCE_POLY1_D +0.2078080326e+0
#define RVV_EXP10F_SOURCE_POLY2_D +0.5393903852e+0
#define RVV_EXP10F_SOURCE_POLY3_D +0.1171245337e+1
#define RVV_EXP10F_SOURCE_POLY4_D +0.2034678698e+1
#define RVV_EXP10F_SOURCE_POLY5_D +0.2650949001e+1

/* Translate the source xexp10f kernel directly into this entry.  */
static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL)
  (VFLOAT d, size_t vlen)
{
  /* Pinned SLEEF spells this as vmul(d, vcast(LOG10_2)), not as the
     scalar-vector form.  Keep the broadcast explicit so the target-owned
     source port retains the source operation shape under dynamic FRM.  */
  VFLOAT scaled = VFMUL_VV
    (d, VFMV_VF (rvv_f64_to_f32_dynamic (RVV_EXP10F_SOURCE_LOG10_2),
                 vlen),
     vlen);
  VFLOAT u = __riscv_vfcvt_f
    (RVV_VFCVT_X_F_RNE (scaled, vlen), vlen);
  VINT q = RVV_VFCVT_X_F_RNE (u, vlen);

  VFLOAT s = VFMADD_VV (
    u, VFMV_VF (-RVV_LOG10_2_SPLIT_HI_F, vlen), d, vlen);
  s = VFMADD_VV (
    u, VFMV_VF (-RVV_LOG10_2_SPLIT_LO_F, vlen), s, vlen);

  u = VFMV_VF
    (rvv_f64_to_f32_dynamic (RVV_EXP10F_SOURCE_POLY0_D), vlen);
  u = VFMADD_VV
    (u, s, VFMV_VF
      (rvv_f64_to_f32_dynamic (RVV_EXP10F_SOURCE_POLY1_D), vlen), vlen);
  u = VFMADD_VV
    (u, s, VFMV_VF
      (rvv_f64_to_f32_dynamic (RVV_EXP10F_SOURCE_POLY2_D), vlen), vlen);
  u = VFMADD_VV
    (u, s, VFMV_VF
      (rvv_f64_to_f32_dynamic (RVV_EXP10F_SOURCE_POLY3_D), vlen), vlen);
  u = VFMADD_VV
    (u, s, VFMV_VF
      (rvv_f64_to_f32_dynamic (RVV_EXP10F_SOURCE_POLY4_D), vlen), vlen);
  u = VFMADD_VV
    (u, s, VFMV_VF
      (rvv_f64_to_f32_dynamic (RVV_EXP10F_SOURCE_POLY5_D), vlen), vlen);

  VFLOAT x_hi, x_lo;
  RVV_DFADD_VF2_VF2_VF (
                        VFMV_VF (rvv_f64_to_f32_dynamic (RVV_EXP10F_SOURCE_LN10_HI), vlen),
                        VFMV_VF (rvv_f64_to_f32_dynamic (RVV_EXP10F_SOURCE_LN10_LO), vlen),
                        VFMUL_VV (u, s, vlen), x_hi, x_lo, vlen);

  VFLOAT t_hi, t_lo;
  RVV_DFMUL_VF2_VF (x_hi, x_lo, s, t_hi, t_lo, vlen);

  VFLOAT sum_hi, sum_lo;
  RVV_DFADD_VF_VF2 (VFMV_VF (1.0f, vlen), t_hi, t_lo,
                    sum_hi, sum_lo, vlen);
  RVV_DFNORMALIZE_VF2 (sum_hi, sum_lo, sum_hi, sum_lo, vlen);
  u = sum_hi;
  u = RVV_LIBMVEC_IMPL_NAME (sleef_f32_scale_two_steps, LMUL) (u, q, vlen);

  VBOOL overflow = __riscv_vmfgt (d, RVV_EXP10F_MAX_INPUT_F, vlen);
  VBOOL underflow = __riscv_vmflt (d, RVV_EXP10F_MIN_INPUT_F, vlen);
  u = VFMERGE_VFM (u, fp_posInf_f, overflow, vlen);
  u = VFMERGE_VFM (u, fp_posZero_f, underflow, vlen);

  return u;
}

#undef RVV_EXP10F_SOURCE_LOG10_2
#undef RVV_EXP10F_SOURCE_POLY0_D
#undef RVV_EXP10F_SOURCE_POLY1_D
#undef RVV_EXP10F_SOURCE_POLY2_D
#undef RVV_EXP10F_SOURCE_POLY3_D
#undef RVV_EXP10F_SOURCE_POLY4_D
#undef RVV_EXP10F_SOURCE_POLY5_D

#undef RVV_LOG10_2_SPLIT_HI_F
#undef RVV_LOG10_2_SPLIT_LO_F

#undef LMUL
#undef SIMDLEN
