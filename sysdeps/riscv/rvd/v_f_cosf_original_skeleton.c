/* Single-precision source-original SLEEF cosf skeleton.

   This is a target-owned translation of SLEEF xcosf_u1, which is exported as
   Sleef_cosf_u10 by the pinned source rename table.  The direct source
   reduction (1/pi), rempif large-argument path, double-float reconstruction,
   dedicated sine polynomial, sign reconstruction, and late special-value
   behavior are kept in source order.  Only the RVV representation, LMUL/VL
   plumbing, target-owned double-float helpers, and glibc importer ABI are
   adapted.  No SLEEF source file is included, compiled, or linked.

   SLEEF is compiled with -ffp-contract=off.  The wrapper's build rule keeps
   that policy for this comparison implementation.

   Copyright (C) 2026 Free Software Foundation, Inc.
   This file is part of the GNU C Library.

   The GNU C Library is free software; you can redistribute it and/or
   modify it under the terms of the GNU Lesser General Public License as
   published by the Free Software Foundation; either version 2.1 of the
   License, or (at your option) any later version.

   The GNU C Library is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
   Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with the GNU C Library; if not, see
   <https://www.gnu.org/licenses/>.  */

#include <vecmath_config.h>
#include <v_math.h>

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT d, size_t vlen)
{
  /* xcosf_u1: round (d/pi - 1/2), then form dq = 2*n + 1.  */
  VFLOAT reduced = VFMADD_VV
    (d, VFMV_VF (RVV_ONE_OVER_PI_F, vlen),
     VFMV_VF ((-RVV_HALF_F), vlen), vlen);
  VFLOAT u = RVV_LIBMVEC_IMPL_NAME (rvv_vrint_f32, LMUL)
    (reduced, vlen);
  VFLOAT dq = VFMADD_VV
    (u, VFMV_VF (RVV_TWO_F, vlen),
     VFMV_VF (fp_posOne_f, vlen), vlen);
  VINT q = RVV_VFCVT_X_F_RNE (dq, vlen);

  VFLOAT s_hi, s_lo;
  RVV_DFADD2_VF_VF
    (d, VFMUL_VF (dq, RVV_TRIG_NEG_PIBY2_A2_F, vlen),
     s_hi, s_lo, vlen);
  RVV_DFADD2_VF2_VF
    (s_hi, s_lo,
     VFMUL_VF (dq, RVV_TRIG_NEG_PIBY2_B2_F, vlen),
     s_hi, s_lo, vlen);
  RVV_DFADD2_VF2_VF
    (s_hi, s_lo,
     VFMUL_VF (dq, RVV_TRIG_NEG_PIBY2_C2_F, vlen),
     s_hi, s_lo, vlen);

  VBOOL g = __riscv_vmflt
    (__riscv_vfabs (d, vlen), RVV_TRIG_RANGE_MAX2, vlen);

  if (__riscv_vcpop (g, vlen) != vlen)
    {
      VFLOAT rem_hi, rem_lo;
      VINT rem_q;
      RVV_LIBMVEC_IMPL_NAME (sinf_original_reduce_large, LMUL)
        (d, &rem_hi, &rem_lo, &rem_q, vlen);

      VINT q2 = __riscv_vand (rem_q, 3, vlen);
      VBOOL rem_positive = __riscv_vmfgt (rem_hi, fp_posZero_f, vlen);
      VINT q2_add = VMERGE_VXM_I
        (VMVI_VX (7, vlen), 8, rem_positive, vlen);
      q2 = __riscv_vadd
        (__riscv_vadd (q2, q2, vlen), q2_add, vlen);
      q2 = __riscv_vsra (q2, 1, vlen);

      VBOOL even = __riscv_vmseq
        (__riscv_vand (rem_q, 1, vlen), 0, vlen);
      VFLOAT y = VFMERGE_VFM
        (VFMV_VF (fp_negOne_f, vlen), fp_posZero_f, rem_positive, vlen);
      VFLOAT corr_hi = __riscv_vfsgnjx
        (VFMV_VF ((-RVV_PIBY2_F), vlen), y, vlen);
      VFLOAT corr_lo = __riscv_vfsgnjx
        (VFMV_VF ((-RVV_PIBY2_LO_F), vlen), y, vlen);

      VFLOAT alt_hi, alt_lo;
      RVV_DFADD2_VF2_VF2
        (rem_hi, rem_lo, corr_hi, corr_lo, alt_hi, alt_lo, vlen);
      VFLOAT t_hi = VMERGE_VVM_F (rem_hi, alt_hi, even, vlen);
      VFLOAT t_lo = VMERGE_VVM_F (rem_lo, alt_lo, even, vlen);
      RVV_DFNORMALIZE_VF2
        (t_hi, t_lo, t_hi, t_lo, vlen);

      /* This is SLEEF's late non-finite bit propagation, not clean EH
         quarantine.  It deliberately stays after rempif.  */
      VBOOL input_inf = __riscv_vmfeq
        (__riscv_vfabs (d, vlen), fp_posInf_f, vlen);
      VBOOL input_nan = __riscv_vmfne (d, d, vlen);
      VBOOL input_nonfinite = __riscv_vmor
        (input_inf, input_nan, vlen);
      VUINT poison = __riscv_vmerge
        (VMVU_VX (0, vlen), VMVU_VX (~0u, vlen),
         input_nonfinite, vlen);
      t_hi = U_AS_F
        (__riscv_vor (F_AS_U (t_hi), poison, vlen));

      /* RVV vmerge selects its second operand when the mask bit is one.
         `g` denotes the small direct-reduction path, whereas rempif is
         required for the complementary large-input lanes.  Keep the
         source's late selection, but select the rempif result with the
         inverted mask.  */
      VBOOL large = __riscv_vmnot (g, vlen);
      q = __riscv_vmerge (q, q2, large, vlen);
      s_hi = __riscv_vmerge (s_hi, t_hi, large, vlen);
      s_lo = __riscv_vmerge (s_lo, t_lo, large, vlen);
    }

  /* xcosf_u1 polynomial and final quadrant sign reconstruction.  */
  VFLOAT t_hi = s_hi;
  VFLOAT t_lo = s_lo;
  RVV_DFSQU_VF2
    (s_hi, s_lo, s_hi, s_lo, vlen);

  VFLOAT poly = VFMV_VF (RVV_TRIG_SIN_POLY0_F, vlen);
  poly = VFMADD_VV
    (poly, s_hi,
     VFMV_VF (RVV_TRIG_SIN_POLY1_F, vlen), vlen);
  poly = VFMADD_VV
    (poly, s_hi,
     VFMV_VF (RVV_TRIG_SIN_POLY2_F, vlen), vlen);

  VFLOAT inner_hi, inner_lo;
  RVV_DFADD_VF_VF
    (VFMV_VF (RVV_TRIG_SIN_POLY3_F, vlen),
     VFMUL_VV (poly, s_hi, vlen), inner_hi, inner_lo, vlen);

  VFLOAT product_hi, product_lo;
  RVV_DFMUL_VF2_VF2
    (inner_hi, inner_lo, s_hi, s_lo,
     product_hi, product_lo, vlen);

  VFLOAT x_hi, x_lo;
  RVV_DFADD_VF_VF2
    (VFMV_VF (fp_posOne_f, vlen), product_hi, product_lo,
     x_hi, x_lo, vlen);

  VFLOAT result;
  RVV_DFMUL_VF2_VF2_SCALAR
    (t_hi, t_lo, x_hi, x_lo, result, vlen);

  VBOOL flip = __riscv_vmseq
    (__riscv_vand (q, 2, vlen), 0, vlen);
  VUINT sign_mask = __riscv_vmerge
    (VMVU_VX (0, vlen), VMVU_VX (0x80000000u, vlen),
     flip, vlen);
  result = U_AS_F
    (__riscv_vxor (F_AS_U (result), sign_mask, vlen));

  return result;
}

#undef LMUL
#undef SIMDLEN
