/* Single-precision source-original SLEEF fastsinf skeleton.

   Target-owned translation of SLEEF xfastsinf_u3500.  It keeps the source
   1/pi reduction, reduced-precision polynomial, quadrant sign operation and
   late xsinf fallback.  The fallback is instantiated from the target-owned
   source-original sinf skeleton in this translation unit, not from clean
   sinf and not from a SLEEF object or source file.

   Clean-only quarantine, tiny-domain replacement and fallback reordering are
   intentionally not imported into this comparison implementation.  The
   object is built with SLEEF's -ffp-contract=off policy.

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

/* Target-owned translation of SLEEF xsinf (Sleef_sinf_u35), exactly the
   fallback selected by xfastsinf_u3500.  It deliberately remains separate
   from the xsinf_u1 translation used by sinf_original.  Keep this stage
   separate: merging it into the caller changes GCC's scalar conversion
   scheduling across explicit-RNE intrinsic windows, including fast lanes in
   a mixed vector under non-RNE rounding.  */
static VFLOAT
RVV_LIBMVEC_IMPL_NAME (fastsinf_original_sin_fallback, LMUL)
  (VFLOAT d, size_t vlen)
{
  VFLOAT r = d;
  VFLOAT u, s;
  VINT q;

  u = VFMUL_VF (d, RVV_ONE_OVER_PI_HI_D, vlen);
  q = RVV_VFCVT_X_F_RNE (u, vlen);
  u = __riscv_vfcvt_f (q, vlen);

  d = VFMADD_VV
    (u, VFMV_VF (RVV_TRIG_NEG_PI_A2_F, vlen), d, vlen);
  d = VFMADD_VV
    (u, VFMV_VF (RVV_TRIG_NEG_PI_B2_F, vlen), d, vlen);
  d = VFMADD_VV
    (u, VFMV_VF (RVV_TRIG_NEG_PI_C2_F, vlen), d, vlen);

  VBOOL small2 = __riscv_vmflt
    (__riscv_vfabs (r, vlen), RVV_TRIG_RANGE_MAX2,
                    vlen);
  if (__riscv_vcpop (small2, vlen) != vlen)
    {
      s = u;
      u = VFMADD_VV
        (s, VFMV_VF (RVV_TRIG_NEG_PI_A_F, vlen), r, vlen);
      u = VFMADD_VV
        (s, VFMV_VF (RVV_TRIG_NEG_PI_B_F, vlen), u, vlen);
      u = VFMADD_VV
        (s, VFMV_VF (RVV_TRIG_NEG_PI_C_F, vlen), u, vlen);
      u = VFMADD_VV
        (s, VFMV_VF (RVV_TRIG_NEG_PI_D_F, vlen), u, vlen);
      d = VMERGE_VVM_F (u, d, small2, vlen);

      VBOOL small = __riscv_vmflt
        (__riscv_vfabs (r, vlen), RVV_TRIG_U35_RANGE_MAX_F,
                        vlen);
      if (__riscv_vcpop (small, vlen) != vlen)
        {
          VFLOAT rem_hi, rem_lo;
          VINT rem_q;
          RVV_LIBMVEC_IMPL_NAME (sinf_original_reduce_large, LMUL)
            (r, &rem_hi, &rem_lo, &rem_q, vlen);

          VINT q2 = __riscv_vand (rem_q, 3, vlen);
          VBOOL rem_positive = __riscv_vmfgt
            (rem_hi, fp_posZero_f, vlen);
          VINT q2_add = VMERGE_VXM_I
            (VMVI_VX (1, vlen), 2, rem_positive, vlen);
          q2 = __riscv_vadd (__riscv_vadd (q2, q2, vlen), q2_add, vlen);
          q2 = __riscv_vsra (q2, 2, vlen);

          VBOOL rem_q_odd = __riscv_vmseq
            (__riscv_vand (rem_q, 1, vlen), 1, vlen);
          VFLOAT corr_hi = __riscv_vfsgnjx
            (VFMV_VF ((-RVV_PIBY2_F), vlen), rem_hi,
             vlen);
          VFLOAT corr_lo = __riscv_vfsgnjx
            (VFMV_VF ((-RVV_PIBY2_LO_F), vlen), rem_hi,
             vlen);
          VFLOAT alt_hi, alt_lo;
          RVV_DFADD2_VF2_VF2
            (rem_hi, rem_lo, corr_hi, corr_lo, alt_hi, alt_lo, vlen);
          VFLOAT selected_hi = VMERGE_VVM_F
            (rem_hi, alt_hi, rem_q_odd, vlen);
          VFLOAT selected_lo = VMERGE_VVM_F
            (rem_lo, alt_lo, rem_q_odd, vlen);

          /* This is SLEEF's source-native late Inf/NaN bit operation.  */
          VBOOL input_inf = __riscv_vmfeq
            (__riscv_vfabs (r, vlen), fp_posInf_f, vlen);
          VBOOL input_nan = __riscv_vmfne (r, r, vlen);
          VBOOL input_nonfinite = __riscv_vmor
            (input_inf, input_nan, vlen);
          VUINT poison = __riscv_vmerge
            (VMVU_VX (0, vlen), VMVU_VX (~0u, vlen), input_nonfinite,
             vlen);
          VFLOAT selected = VFADD_VV (selected_hi, selected_lo, vlen);
          selected = U_AS_F
            (__riscv_vor (F_AS_U (selected), poison, vlen));

          VBOOL very_large = __riscv_vmnot (small, vlen);
          q = __riscv_vmerge (q, q2, very_large, vlen);
          d = __riscv_vmerge (d, selected, very_large, vlen);
        }
    }

  s = VFMUL_VV (d, d, vlen);
  VBOOL q_odd = __riscv_vmseq
    (__riscv_vand (q, 1, vlen), 1, vlen);
  VFLOAT sign_flip = VFMERGE_VFM
    (VFMV_VF (0.0f, vlen), -0.0f, q_odd, vlen);
  d = __riscv_vfsgnjx (d, sign_flip, vlen);

  u = VFMV_VF (RVV_TRIG_SIN_POLY0_F, vlen);
  u = VFMADD_VV
    (u, s, VFMV_VF (RVV_TRIG_SIN_POLY1_F, vlen), vlen);
  u = VFMADD_VV
    (u, s, VFMV_VF (RVV_TRIG_SIN_POLY2_F, vlen), vlen);
  u = VFMADD_VV
    (u, s, VFMV_VF (RVV_TRIG_SIN_POLY3_F, vlen), vlen);
  u = VFADD_VV (VFMUL_VV (s, VFMUL_VV (u, d, vlen), vlen), d, vlen);

  /* Preserve xsinf's source-native negative-zero endpoint.  */
  VBOOL r_negzero = __riscv_vmseq
    (U_AS_I (F_AS_U (r)), 0x80000000, vlen);
  return VMERGE_VVM_F (u, r, r_negzero, vlen);
}

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT d, size_t vlen)
{
  VFLOAT t = d;
  VFLOAT u, s;
  VINT q;

  /* Source xfastsinf_u3500: u = rint(d/pi), q = rint(d/pi).  These are
     explicit RNE conversions; surrounding floating-point arithmetic keeps
     the caller's FRM.  */
  s = VFMUL_VF (d, RVV_ONE_OVER_PI_HI_D, vlen);
  u = __riscv_vfcvt_f
    (RVV_VFCVT_X_F_RNE (s, vlen), vlen);
  q = RVV_VFCVT_X_F_RNE (s, vlen);

  /* Source spells this as -(float)M_PI: round the positive double to float
     under the caller's FRM, then apply the sign bit.  */
  VFLOAT pi = VFMV_VF (RVV_PI_HI_D, vlen);
  pi = VFNEG_V (pi, vlen);
  d = VFMADD_VV (u, pi, d, vlen);
  s = VFMUL_VV (d, d, vlen);

  /* SLEEF reduced-precision fast polynomial.  */
  u = VFMV_VF (RVV_FASTTRIG_POLY0_D, vlen);
  u = VFMADD_VV (u, s, VFMV_VF (RVV_FASTTRIG_POLY1_D, vlen),
                 vlen);
  u = VFMADD_VV (u, s, VFMV_VF (RVV_FASTTRIG_POLY2_D, vlen),
                 vlen);
  u = VFMADD_VV (VFMUL_VV (s, d, vlen), u, d, vlen);

  /* Source flips the sign when q is odd.  */
  VBOOL odd = __riscv_vmseq (__riscv_vand (q, 1, vlen), 1, vlen);
  VUINT sign_mask = __riscv_vmerge
    (VMVU_VX (0, vlen), VMVU_VX (0x80000000u, vlen), odd, vlen);
  u = U_AS_F (__riscv_vxor (F_AS_U (u), sign_mask, vlen));

  /* Source calls xsinf only after the fast kernel and selects late.  */
  VBOOL fast_range = __riscv_vmflt
    (__riscv_vfabs (t, vlen), 30.0f, vlen);
  if (__riscv_vcpop (fast_range, vlen) != vlen)
    {
      VFLOAT fallback = RVV_LIBMVEC_IMPL_NAME (fastsinf_original_sin_fallback, LMUL) (t, vlen);
      u = VMERGE_VVM_F (fallback, u, fast_range, vlen);
    }

  return u;
}

#undef LMUL
#undef SIMDLEN
