/* Single-precision source-original SLEEF log1pf skeleton.

   This is a target-owned translation of SLEEF xlog1pf and its xlogf_u1
   large-input fallback.  The source reduction, polynomial, double-float
   operation order, and final fixup order are kept in this comparison entry.
   Clean-only quarantine, large-input repair, and tiny-input repair are not
   imported here.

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

static inline VINT
RVV_LIBMVEC_IMPL_NAME (log1pf_normalized_exponent, LMUL)
  (VFLOAT d, size_t vlen)
{
  VUINT q = __riscv_vsrl (F_AS_U (d), MAN_LEN_F, vlen);
  q = __riscv_vand (q, 0xff, vlen);
  return __riscv_vsub (U_AS_I (q), EXP_BIAS_F, vlen);
}

static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (log1pf_scale_bits, LMUL)
  (VFLOAT d, VINT q, size_t vlen)
{
  /* SLEEF vldexp3 is an exponent-field add for a normalized float.  */
  return I_AS_F (__riscv_vadd (
      F_AS_I (d), __riscv_vsll (q, MAN_LEN_F, vlen), vlen));
}

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL)
  (VFLOAT d, size_t vlen)
{
  /* SLEEF xlog1pf starts with the rounded dp1 operation.  */
  VFLOAT dp1 = VFADD_VF (d, 1.0f, vlen);
  VBOOL subnormal = __riscv_vmflt (dp1, RVV_FLT_MIN_F, vlen);
  dp1 = VMERGE_VVM_F (
    dp1, VFMUL_VF (dp1, RVV_F32_NORMALIZE_SCALE_F, vlen),
    subnormal, vlen);

  VFLOAT dp1_adj = VFMUL_VF (dp1, RVV_LOG_INV_075_F, vlen);
  VINT e = RVV_LIBMVEC_IMPL_NAME (log1pf_normalized_exponent, LMUL)
    (dp1_adj, vlen);
  VFLOAT t = RVV_LIBMVEC_IMPL_NAME (log1pf_scale_bits, LMUL)
    (VFMV_VF (1.0f, vlen), __riscv_vneg (e, vlen), vlen);
  VFLOAT m = VFMADD_VV (d, t, VFSUB_VF (t, 1.0f, vlen), vlen);
  e = VMERGE_VVM_I (e, __riscv_vsub (e, 64, vlen), subnormal, vlen);

  VFLOAT s_hi, s_lo;
  RVV_DFMUL_VF2_VF (
                    VFMV_VF (RVV_LN2_HI_F, vlen),
                    VFMV_VF (RVV_LN2_LO_F, vlen),
                    __riscv_vfcvt_f (e, vlen), s_hi, s_lo, vlen);

  VFLOAT den_hi, den_lo;
  RVV_DFADD_VF_VF (VFMV_VF (2.0f, vlen), m,
                   den_hi, den_lo, vlen);
  VFLOAT x_hi, x_lo;
  RVV_DFDIV_VF2_VF2 (
                     m, VFMV_VF (0.0f, vlen), den_hi, den_lo, x_hi, x_lo, vlen);
  VFLOAT x2 = VFMUL_VV (x_hi, x_hi, vlen);

  VFLOAT poly = VFMV_VF (RVV_LOG_U1_POLY0_F, vlen);
  poly = VFMADD_VV (poly, x2,
                    VFMV_VF (RVV_LOG_U1_POLY1_F, vlen), vlen);
  poly = VFMADD_VV (poly, x2,
                    VFMV_VF (RVV_LOG_U1_POLY2_F, vlen), vlen);
  VFLOAT poly_tail = VFMUL_VV (
    VFMUL_VV (x2, x_hi, vlen), poly, vlen);

  VFLOAT two_x_hi, two_x_lo;
  RVV_DFSCALE_VF2_VF (x_hi, x_lo,
                      VFMV_VF (2.0f, vlen),
                      two_x_hi, two_x_lo, vlen);
  RVV_DFADD_VF2_VF2 (s_hi, s_lo, two_x_hi, two_x_lo,
                     s_hi, s_lo, vlen);
  RVV_DFADD_VF2_VF2_VF (s_hi, s_lo, poly_tail,
                        s_hi, s_lo, vlen);
  VFLOAT r = VFADD_VV (s_hi, s_lo, vlen);

  /* Keep SLEEF's guarded vector xlogf_u1 fallback below.  */
  VBOOL core = __riscv_vmfle (d, RVV_LOG_LARGE_INPUT_F, vlen);
  /* Match SLEEF's vtestallones guard: do not evaluate xlogf_u1 when every
     lane is in the main xlog1pf core.  This also preserves the source
     operation/fenv boundary for the all-core case.  */
  if (__riscv_vcpop (core, vlen) != vlen)
    {
      /* Keep the source late logarithm fallback and its operation guard.  */
      VFLOAT fallback;
      {
        VFLOAT input_d = d;

        VBOOL subnormal = __riscv_vmflt (input_d, RVV_FLT_MIN_F, vlen);
        VFLOAT d_scaled = VFMUL_VF (input_d, RVV_F32_NORMALIZE_SCALE_F, vlen);
        input_d = VMERGE_VVM_F (input_d, d_scaled, subnormal, vlen);

        VFLOAT d_adj = VFMUL_VF (input_d, RVV_LOG_INV_075_F, vlen);
        VINT e = RVV_LIBMVEC_IMPL_NAME (log1pf_normalized_exponent, LMUL)
          (d_adj, vlen);
        VFLOAT m = RVV_LIBMVEC_IMPL_NAME (log1pf_scale_bits, LMUL)
          (input_d, __riscv_vneg (e, vlen), vlen);
        e = VMERGE_VVM_I (e, __riscv_vsub (e, 64, vlen), subnormal, vlen);

        VFLOAT s_hi, s_lo;
        RVV_DFMUL_VF2_VF (
                          VFMV_VF (RVV_LN2_HI_F, vlen),
                          VFMV_VF (RVV_LN2_LO_F, vlen),
                          __riscv_vfcvt_f (e, vlen), s_hi, s_lo, vlen);

        VFLOAT num_hi, num_lo;
        VFLOAT den_hi, den_lo;
        RVV_DFADD2_VF_VF (VFMV_VF (-1.0f, vlen), m,
                          num_hi, num_lo, vlen);
        RVV_DFADD2_VF_VF (VFMV_VF (1.0f, vlen), m,
                          den_hi, den_lo, vlen);

        VFLOAT x_hi, x_lo;
        RVV_DFDIV_VF2_VF2 (num_hi, num_lo, den_hi, den_lo,
                           x_hi, x_lo, vlen);
        VFLOAT x2 = VFMUL_VV (x_hi, x_hi, vlen);

        VFLOAT poly = VFMV_VF (RVV_LOG_U1_POLY0_F, vlen);
        poly = VFMADD_VV (poly, x2,
                          VFMV_VF (RVV_LOG_U1_POLY1_F, vlen), vlen);
        poly = VFMADD_VV (poly, x2,
                          VFMV_VF (RVV_LOG_U1_POLY2_F, vlen), vlen);

        VFLOAT poly_tail = VFMUL_VV (
          VFMUL_VV (x2, x_hi, vlen), poly, vlen);
        VFLOAT two_x_hi, two_x_lo;
        RVV_DFSCALE_VF2_VF (x_hi, x_lo,
                            VFMV_VF (2.0f, vlen),
                            two_x_hi, two_x_lo, vlen);
        RVV_DFADD_VF2_VF2 (s_hi, s_lo, two_x_hi, two_x_lo,
                           s_hi, s_lo, vlen);
        RVV_DFADD_VF2_VF2_VF (s_hi, s_lo, poly_tail,
                              s_hi, s_lo, vlen);
        VFLOAT r = VFADD_VV (s_hi, s_lo, vlen);

        /* SLEEF xlogf_u1 fixup order: +Inf, negative/NaN, then zero.  */
        /* SLEEF applies these fixups to its source-mutated input_d, after the
           subnormal scaling above.  Keep that observation point intact.  */
        VUINT bits = F_AS_U (input_d);
        VUINT abs_bits = __riscv_vand (bits, 0x7fffffff, vlen);
        VBOOL pos_inf = __riscv_vmseq (bits, 0x7f800000, vlen);
        VBOOL zero = __riscv_vmseq (abs_bits, 0, vlen);
        VBOOL negative = __riscv_vmflt (input_d, fp_posZero_f, vlen);
        VUINT vclass = __riscv_vfclass (input_d, vlen);
        VBOOL nan;
        IDENTIFY_F (vclass, class_NaN, nan, vlen);
        VBOOL invalid = __riscv_vmor (negative, nan, vlen);
        r = VFMERGE_VFM (r, fp_posInf_f, pos_inf, vlen);
        r = VFMERGE_VFM (r, fp_qNaN_f, invalid, vlen);
        r = VFMERGE_VFM (r, fp_negInf_f, zero, vlen);
        fallback = r;
      }
      r = VMERGE_VVM_F (r, fallback, __riscv_vmnot (core, vlen), vlen);
    }

  VBOOL less_than_neg_one = __riscv_vmflt (d, fp_negOne_f, vlen);
  /* Source xlog1pf uses vor_vm_vo32_vm here, which sets every result bit in
     the domain-error lanes instead of selecting the framework qNaN value.  */
  VUINT all_ones = VMVU_VX (~(uint32_t) 0, vlen);
  VUINT domain_bits = __riscv_vmerge
    (VMVU_VX (0, vlen), all_ones, less_than_neg_one, vlen);
  r = U_AS_F (__riscv_vor (F_AS_U (r), domain_bits, vlen));
  VBOOL equal_neg_one = __riscv_vmfeq (d, fp_negOne_f, vlen);
  r = VFMERGE_VFM (r, fp_negInf_f, equal_neg_one, vlen);
  VUINT bits = F_AS_U (d);
  VBOOL neg_zero = __riscv_vmseq (bits, 0x80000000u, vlen);
  r = VFMERGE_VFM (r, fp_negZero_f, neg_zero, vlen);

  return r;
}
#undef LMUL
#undef SIMDLEN
