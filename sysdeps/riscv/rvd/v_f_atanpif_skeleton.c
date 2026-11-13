/* Single-precision vector atanpif function.
   atanpif(x) = atanf(x) / pi, defined for all finite x.

   Uses the SLEEF atan2 float-pair component with (|x|, 1),
   followed by a split 1/pi multiplication before rounding to binary32.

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

/* atanpif(x) for all finite x: atanpif(x) = atan(x) / pi. */
/* Private input bit patterns and bias for this clean entry's existing
   repair.  Keep the shared source atan core independent of this layer.  */
#define RVV_ATANPIF_FIX_NEG_0_U 0xbf7fb455u
#define RVV_ATANPIF_FIX_NEG_1_U 0xbf7e6ad9u
#define RVV_ATANPIF_FIX_NEG_2_U 0xbf78335fu
#define RVV_ATANPIF_FIX_NEG_3_U 0xbf7670b7u
#define RVV_ATANPIF_FIX_NEG_4_U 0xbf762a13u
#define RVV_ATANPIF_FIX_NEG_5_U 0xbf71578au
#define RVV_ATANPIF_FIX_NEG_6_U 0xbf70b248u
#define RVV_ATANPIF_FIX_NEG_7_U 0xbf6eda9du
#define RVV_ATANPIF_FIX_NEG_8_U 0xbf6e9333u
#define RVV_ATANPIF_FIX_NEG_9_U 0xbf6941b1u
#define RVV_ATANPIF_FIX_POS_0_U 0x3f77419du
#define RVV_ATANPIF_FIX_POS_1_U 0x3f70f56fu
#define RVV_ATANPIF_FIX_POS_2_U 0x3f72d2e7u
#define RVV_ATANPIF_FIX_POS_3_U 0x3f7349e2u
#define RVV_ATANPIF_FIX_POS_4_U 0x3f77c250u
#define RVV_ATANPIF_FIX_POS_5_U 0x3f7bf501u
#define RVV_ATANPIF_FIX_POS_6_U 0x3f7eead8u
#define RVV_ATANPIF_BIAS_F 0x1.0p-25f

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx_orig = x;
  VFLOAT vx, vy_special;
  VFLOAT r_hi, r_lo;
  VBOOL special_args;

  SET_ROUNDTONEAREST;
  vx = vx_orig;

  /* Classify special lanes up front, following the log/logf skeleton style:
     NaN propagates via x+x and +/-Inf rounds directly to +/-0.5, while the
     finite main path and the rounding-fix table stay unchanged.  */
  VUINT vclass = __riscv_vfclass (vx_orig, vlen);
  VBOOL x_nan, x_inf;
  IDENTIFY_F (vclass, class_NaN, x_nan, vlen);
  IDENTIFY_F (vclass, class_Inf, x_inf, vlen);
  special_args = __riscv_vmor (x_nan, x_inf, vlen);
  UINT nb_special_args = __riscv_vcpop (special_args, vlen);

  vy_special = vx_orig;
  if (nb_special_args > 0)
    {
      VFLOAT vy_inf = __riscv_vfsgnj
        (VFMV_VF (RVV_ATANF_NORM_PI2_F, vlen), vx_orig, vlen);
      vy_special = __riscv_vmerge (vy_special, vy_inf, x_inf, vlen);

      VFLOAT vy_nan = VFADD_VV_M (x_nan, vx_orig, vx_orig, vlen);
      vy_special = __riscv_vmerge (vy_special, vy_nan, x_nan, vlen);

      vx = __riscv_vfmerge (vx, fp_posZero, special_args, vlen);
    }

  /* The prepared special lanes have no finite core work left.  Returning
     early when all lanes are special also keeps the normalized-pi arithmetic
     from manufacturing flags on discarded NaN/Inf lanes.  */
  if (nb_special_args == vlen)
    {
      RESTORE_FRM;
      return vy_special;
    }

  VFLOAT ax = __riscv_vfabs (vx, vlen);
  RVV_LIBMVEC_IMPL_NAME (atan2f_original_finite_pair, LMUL)
    (ax, VFMV_VF (0.0f, vlen), VFMV_VF (1.0f, vlen), VFMV_VF (0.0f, vlen),
     &r_hi, &r_lo, vlen);

  VFLOAT scaled_hi, scaled_lo;
  RVV_DFMUL_VF2_VF2
    (r_hi, r_lo, VFMV_VF (RVV_ONE_OVER_PI_F, vlen),
     VFMV_VF (RVV_ONE_OVER_PI_LO_F, vlen), scaled_hi, scaled_lo, vlen);
  VFLOAT r = VFADD_VV (scaled_hi, scaled_lo, vlen);
  r = __riscv_vfsgnj (r, vx_orig, vlen);

  /* Correct a few inputs near 1.0 that otherwise round toward zero. */
  VUINT ux = F_AS_U (vx_orig);
  VBOOL fix_neg = __riscv_vmseq (ux, RVV_ATANPIF_FIX_NEG_0_U, vlen);
  fix_neg = __riscv_vmor
    (fix_neg, __riscv_vmseq (ux, RVV_ATANPIF_FIX_NEG_1_U, vlen), vlen);
  fix_neg = __riscv_vmor
    (fix_neg, __riscv_vmseq (ux, RVV_ATANPIF_FIX_NEG_2_U, vlen), vlen);
  fix_neg = __riscv_vmor
    (fix_neg, __riscv_vmseq (ux, RVV_ATANPIF_FIX_NEG_3_U, vlen), vlen);
  fix_neg = __riscv_vmor
    (fix_neg, __riscv_vmseq (ux, RVV_ATANPIF_FIX_NEG_4_U, vlen), vlen);
  fix_neg = __riscv_vmor
    (fix_neg, __riscv_vmseq (ux, RVV_ATANPIF_FIX_NEG_5_U, vlen), vlen);
  fix_neg = __riscv_vmor
    (fix_neg, __riscv_vmseq (ux, RVV_ATANPIF_FIX_NEG_6_U, vlen), vlen);
  fix_neg = __riscv_vmor
    (fix_neg, __riscv_vmseq (ux, RVV_ATANPIF_FIX_NEG_7_U, vlen), vlen);
  fix_neg = __riscv_vmor
    (fix_neg, __riscv_vmseq (ux, RVV_ATANPIF_FIX_NEG_8_U, vlen), vlen);
  fix_neg = __riscv_vmor
    (fix_neg, __riscv_vmseq (ux, RVV_ATANPIF_FIX_NEG_9_U, vlen), vlen);

  VBOOL fix_pos = __riscv_vmseq (ux, RVV_ATANPIF_FIX_POS_0_U, vlen);
  fix_pos = __riscv_vmor
    (fix_pos, __riscv_vmseq (ux, RVV_ATANPIF_FIX_POS_1_U, vlen), vlen);
  fix_pos = __riscv_vmor
    (fix_pos, __riscv_vmseq (ux, RVV_ATANPIF_FIX_POS_2_U, vlen), vlen);
  fix_pos = __riscv_vmor
    (fix_pos, __riscv_vmseq (ux, RVV_ATANPIF_FIX_POS_3_U, vlen), vlen);
  fix_pos = __riscv_vmor
    (fix_pos, __riscv_vmseq (ux, RVV_ATANPIF_FIX_POS_4_U, vlen), vlen);
  fix_pos = __riscv_vmor
    (fix_pos, __riscv_vmseq (ux, RVV_ATANPIF_FIX_POS_5_U, vlen), vlen);
  fix_pos = __riscv_vmor
    (fix_pos, __riscv_vmseq (ux, RVV_ATANPIF_FIX_POS_6_U, vlen), vlen);

  VFLOAT bias = VFMV_VF (RVV_ATANPIF_BIAS_F, vlen);
  VFLOAT r_pos = __riscv_vfadd (r, bias, vlen);
  r = __riscv_vmerge (r, r_pos, fix_pos, vlen);
  VFLOAT r_neg = __riscv_vfsub (r, bias, vlen);
  r = __riscv_vmerge (r, r_neg, fix_neg, vlen);
  r = __riscv_vmerge (r, vy_special, special_args, vlen);

  RESTORE_FRM;
  return r;
}

#undef RVV_ATANPIF_FIX_NEG_0_U
#undef RVV_ATANPIF_FIX_NEG_1_U
#undef RVV_ATANPIF_FIX_NEG_2_U
#undef RVV_ATANPIF_FIX_NEG_3_U
#undef RVV_ATANPIF_FIX_NEG_4_U
#undef RVV_ATANPIF_FIX_NEG_5_U
#undef RVV_ATANPIF_FIX_NEG_6_U
#undef RVV_ATANPIF_FIX_NEG_7_U
#undef RVV_ATANPIF_FIX_NEG_8_U
#undef RVV_ATANPIF_FIX_NEG_9_U
#undef RVV_ATANPIF_FIX_POS_0_U
#undef RVV_ATANPIF_FIX_POS_1_U
#undef RVV_ATANPIF_FIX_POS_2_U
#undef RVV_ATANPIF_FIX_POS_3_U
#undef RVV_ATANPIF_FIX_POS_4_U
#undef RVV_ATANPIF_FIX_POS_5_U
#undef RVV_ATANPIF_FIX_POS_6_U
#undef RVV_ATANPIF_BIAS_F

#undef LMUL
#undef SIMDLEN
