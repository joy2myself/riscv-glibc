/* Single-precision source-original SLEEF expf skeleton.

   The finite kernel is a target-owned translation of SLEEF xexpf.  It keeps
   the source split-ln(2) reduction, ordinary-float polynomial, and vldexp2
   reconstruction.  Clean-only EH quarantine and endpoint repairs are not
   silently imported into this comparison implementation.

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
#define RVV_EXPF_MAX_INPUT_F 100.0f

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

/* Private source literals; preserve conversion points.  */
#define RVV_EXPF_SOURCE_POLY0_D +0.000198527617612853646278381
#define RVV_EXPF_SOURCE_POLY1_D +0.00139304355252534151077271
#define RVV_EXPF_SOURCE_POLY2_D +0.00833336077630519866943359
#define RVV_EXPF_SOURCE_POLY3_D +0.0416664853692054748535156
#define RVV_EXPF_SOURCE_POLY4_D +0.166666671633720397949219
#define RVV_EXPF_SOURCE_POLY5_D +0.5

static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (expf_original_power_of_two, LMUL) (VINT e, size_t vlen)
{
  VINT biased = __riscv_vadd (e, EXP_BIAS_F, vlen);
  return I_AS_F (__riscv_vsll (biased, MAN_LEN_F, vlen));
}

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT d, size_t vlen)
{
  VFLOAT scaled = VFMUL_VF (d, RVV_LN2_INV_F, vlen);
  VINT q = RVV_VFCVT_X_F_RNE (scaled, vlen);
  VFLOAT q_f = __riscv_vfcvt_f (q, vlen);

  VFLOAT s = VFMADD_VV (q_f,
                        VFMV_VF (-RVV_LN2_SPLIT_HI_F, vlen), d,
                        vlen);
  s = VFMADD_VV (q_f,
                 VFMV_VF (-RVV_LN2_SPLIT_LO_F, vlen), s, vlen);

  VFLOAT u = VFMV_VF
    (rvv_f64_to_f32_dynamic (RVV_EXPF_SOURCE_POLY0_D), vlen);
  u = VFMADD_VV (u, s, VFMV_VF
    (rvv_f64_to_f32_dynamic (RVV_EXPF_SOURCE_POLY1_D), vlen),
                 vlen);
  u = VFMADD_VV (u, s, VFMV_VF
    (rvv_f64_to_f32_dynamic (RVV_EXPF_SOURCE_POLY2_D), vlen),
                 vlen);
  u = VFMADD_VV (u, s, VFMV_VF
    (rvv_f64_to_f32_dynamic (RVV_EXPF_SOURCE_POLY3_D), vlen),
                 vlen);
  u = VFMADD_VV (u, s, VFMV_VF
    (rvv_f64_to_f32_dynamic (RVV_EXPF_SOURCE_POLY4_D), vlen),
                 vlen);
  u = VFMADD_VV (u, s, VFMV_VF
    (rvv_f64_to_f32_dynamic (RVV_EXPF_SOURCE_POLY5_D), vlen), vlen);

  VFLOAT s2 = VFMUL_VV (s, s, vlen);
  u = VFMADD_VV (s2, u, s, vlen);
  u = VFADD_VV (VFMV_VF (1.0f, vlen), u, vlen);
  /* Scale by the source two-multiply reconstruction.  */
  {
    /* Source vldexp2: split q into two powers and multiply twice.  */
    VINT e_half = __riscv_vsra (q, 1, vlen);
    VINT e_rest = __riscv_vsub (q, e_half, vlen);
    VFLOAT p_half = RVV_LIBMVEC_IMPL_NAME (expf_original_power_of_two, LMUL) (e_half, vlen);
    VFLOAT p_rest = RVV_LIBMVEC_IMPL_NAME (expf_original_power_of_two, LMUL) (e_rest, vlen);
    u = VFMUL_VV (VFMUL_VV (u, p_half, vlen), p_rest, vlen);
  }

  VBOOL underflow = __riscv_vmflt (d, RVV_EXPF_MIN_INPUT_F,
                                   vlen);
  VBOOL overflow = __riscv_vmfgt (d, RVV_EXPF_MAX_INPUT_F,
                                  vlen);
  u = VFMERGE_VFM (u, fp_posZero_f, underflow, vlen);
  u = VFMERGE_VFM (u, fp_posInf_f, overflow, vlen);

  return u;
}

#undef RVV_EXPF_SOURCE_POLY0_D
#undef RVV_EXPF_SOURCE_POLY1_D
#undef RVV_EXPF_SOURCE_POLY2_D
#undef RVV_EXPF_SOURCE_POLY3_D
#undef RVV_EXPF_SOURCE_POLY4_D
#undef RVV_EXPF_SOURCE_POLY5_D

#undef RVV_EXPF_MAX_INPUT_F

#undef LMUL
#undef SIMDLEN
