/* Single-precision vector log1pf function.
   log1pf(x) computes log(1 + x) accurately for small x

   Based on the pinned SLEEF xlog1pf implementation.

   Copyright (C) 2026 Free Software Foundation, Inc.
   This file is part of the GNU C Library.

   The GNU C Library is free software; you can redistribute it and/or
   modify it under the terms of the GNU Lesser General Public
   License as published by the Free Software Foundation; either
   version 2.1 of the License, or (at your option) any later version.

   The GNU C Library is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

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

/* Select the source reduction exponent without multiplying by 4/3.
   For a normalized positive float, adding half the mantissa range advances
   the exponent exactly when its significand reaches 1.5.  Unlike the
   floating product, this also works at FLT_MAX without overflow.  */
static inline VINT
RVV_LIBMVEC_IMPL_NAME (log1pf_normalized_exponent, LMUL)
  (VFLOAT d, size_t vlen)
{
  VUINT q = __riscv_vadd (F_AS_U (d), 0x00400000, vlen);
  q = __riscv_vsrl (q, MAN_LEN_F, vlen);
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
RVV_LIBMVEC_IMPL_NAME (log1pf_source_kernel, LMUL)
  (VFLOAT d, size_t vlen)
{
  /* Keep fallback lanes out of the discarded log1p reduction: their
     negative exponent adjustment can otherwise produce an infinite t.  */
  VBOOL core = __riscv_vmfle (d, RVV_LOG_LARGE_INPUT_F, vlen);
  VFLOAT core_d = VFMERGE_VFM
    (d, 0.0f, __riscv_vmnot (core, vlen), vlen);
  VFLOAT dp1 = VFADD_VF (core_d, 1.0f, vlen);
  VBOOL subnormal = __riscv_vmflt (dp1, RVV_FLT_MIN_F, vlen);
  VFLOAT dp1_scaled = VFMUL_VF_M
    (subnormal, dp1, RVV_F32_NORMALIZE_SCALE_F, vlen);
  dp1 = VMERGE_VVM_F (dp1, dp1_scaled, subnormal, vlen);

  VINT e = RVV_LIBMVEC_IMPL_NAME (log1pf_normalized_exponent, LMUL)
    (dp1, vlen);
  VFLOAT t = RVV_LIBMVEC_IMPL_NAME (log1pf_scale_bits, LMUL)
    (VFMV_VF (1.0f, vlen), __riscv_vneg (e, vlen), vlen);
  VFLOAT m = VFMADD_VV (core_d, t, VFSUB_VF (t, 1.0f, vlen), vlen);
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
  /* Match SLEEF's vtestallones guard: do not evaluate xlogf_u1 when every
     lane is in the main xlog1pf core.  This also preserves the source
     operation/fenv boundary for the all-core case.  */
  if (__riscv_vcpop (core, vlen) != vlen)
    {
      /* Keep the source late logarithm fallback and its operation guard.  */
      VFLOAT fallback;
      {
        /* The late log fallback is needed only for huge positive inputs.
           Other lanes must not evaluate a discarded logarithm of d<=0.  */
        VFLOAT input_d = VFMERGE_VFM (d, 1.0f, core, vlen);

        VBOOL subnormal = __riscv_vmflt (input_d, RVV_FLT_MIN_F, vlen);
        VFLOAT d_scaled = VFMUL_VF_M
          (subnormal, input_d, RVV_F32_NORMALIZE_SCALE_F, vlen);
        input_d = VMERGE_VVM_F (input_d, d_scaled, subnormal, vlen);

        VINT e = RVV_LIBMVEC_IMPL_NAME (log1pf_normalized_exponent, LMUL)
          (input_d, vlen);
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
/* Masked source-shaped operations belong to the clean mixed-lane path.
   Keep the active-lane DF graph and inactive-lane sanitization unchanged.  */

static inline void
RVV_LIBMVEC_IMPL_NAME (log1pf_mul_pair_float_masked, LMUL)
  (VBOOL mask, VFLOAT x_hi, VFLOAT x_lo, VFLOAT y,
   VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  VFLOAT product = RVV_VFMUL_M (mask, x_hi, y, vlen);
  *r_hi = product;
  *r_lo = RVV_VFMADD_M
    (mask, x_lo, y, RVV_VFMSUB_M (mask, x_hi, y, product, vlen), vlen);
}

static inline void
RVV_LIBMVEC_IMPL_NAME (log1pf_add_floats_masked, LMUL)
  (VBOOL mask, VFLOAT x, VFLOAT y, VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  VFLOAT sum = RVV_VFADD_M (mask, x, y, vlen);
  VFLOAT tail = RVV_VFSUB_M (mask, sum, x, vlen);
  *r_hi = sum;
  *r_lo = RVV_VFADD_M
    (mask, RVV_VFSUB_M (mask, x, RVV_VFSUB_M (mask, sum, tail, vlen), vlen),
     RVV_VFSUB_M (mask, y, tail, vlen), vlen);
}

static inline void
RVV_LIBMVEC_IMPL_NAME (log1pf_add_pairs_masked, LMUL)
  (VBOOL mask, VFLOAT x_hi, VFLOAT x_lo, VFLOAT y_hi, VFLOAT y_lo,
   VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  VFLOAT sum = RVV_VFADD_M (mask, x_hi, y_hi, vlen);
  VFLOAT correction = RVV_VFADD_M
    (mask, RVV_VFSUB_M (mask, x_hi, sum, vlen), y_hi, vlen);
  correction = RVV_VFADD_M (mask, correction, x_lo, vlen);
  correction = RVV_VFADD_M (mask, correction, y_lo, vlen);
  *r_hi = sum;
  *r_lo = correction;
}

static inline void
RVV_LIBMVEC_IMPL_NAME (log1pf_add_pair_float_masked, LMUL)
  (VBOOL mask, VFLOAT x_hi, VFLOAT x_lo, VFLOAT y,
   VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  VFLOAT sum = RVV_VFADD_M (mask, x_hi, y, vlen);
  VFLOAT correction = RVV_VFADD_M
    (mask, RVV_VFSUB_M (mask, x_hi, sum, vlen), y, vlen);
  *r_hi = sum;
  *r_lo = RVV_VFADD_M (mask, correction, x_lo, vlen);
}

static inline void
RVV_LIBMVEC_IMPL_NAME (log1pf_scale_pair_masked, LMUL)
  (VBOOL mask, VFLOAT x_hi, VFLOAT x_lo, VFLOAT scale,
   VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  *r_hi = RVV_VFMUL_M (mask, x_hi, scale, vlen);
  *r_lo = RVV_VFMUL_M (mask, x_lo, scale, vlen);
}

static inline void
RVV_LIBMVEC_IMPL_NAME (log1pf_divide_pairs_masked, LMUL)
  (VBOOL mask, VFLOAT n_hi, VFLOAT n_lo, VFLOAT d_hi, VFLOAT d_lo,
   VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  VFLOAT one = VFMV_VF (1.0f, vlen);
  VFLOAT reciprocal = RVV_VFDIV_M (mask, one, d_hi, vlen);
  VFLOAT quotient = RVV_VFMUL_M (mask, n_hi, reciprocal, vlen);
  VFLOAT error = RVV_VFMSUB_M (mask, reciprocal, n_hi, quotient, vlen);
  VFLOAT correction = RVV_VFNMSUB_M (mask, d_hi, reciprocal, one, vlen);
  correction = RVV_VFNMSUB_M (mask, d_lo, reciprocal, correction, vlen);
  VFLOAT low = RVV_VFMADD_M (mask, n_lo, reciprocal, error, vlen);
  *r_hi = quotient;
  *r_lo = RVV_VFMADD_M (mask, quotient, correction, low, vlen);
}

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT d = x;
  VFLOAT r_special;
  VBOOL special_args;

  SET_ROUNDTONEAREST;

  /* Classify before doing arithmetic on caller NaNs, infinities, domain
     endpoints, or signed zero.  This is the clean VECLIBM EH envelope; the
     source-shaped finite kernel is called only after sanitization.  */
  VUINT vclass = __riscv_vfclass (d, vlen);
  VBOOL x_nan, x_snan, x_pos_inf, x_zero;
  IDENTIFY_F (vclass, class_NaN, x_nan, vlen);
  IDENTIFY_F (vclass, class_sNaN, x_snan, vlen);
  IDENTIFY_F (vclass, class_posInf, x_pos_inf, vlen);
  IDENTIFY_F (vclass, class_Zero, x_zero, vlen);

  VBOOL cmp_mask = __riscv_vmor (x_nan, x_pos_inf, vlen);
  VFLOAT d_cmp = __riscv_vfmerge (d, fp_posZero_f, cmp_mask, vlen);
  VBOOL x_lt_neg1 = __riscv_vmflt (d_cmp, fp_negOne_f, vlen);
  VBOOL x_eq_neg1 = __riscv_vmfeq (d_cmp, fp_negOne_f, vlen);

  special_args = __riscv_vmor (x_nan, x_pos_inf, vlen);
  special_args = __riscv_vmor (special_args, x_lt_neg1, vlen);
  special_args = __riscv_vmor (special_args, x_eq_neg1, vlen);
  special_args = __riscv_vmor (special_args, x_zero, vlen);

  r_special = VFMV_VF_F (0.0f, vlen);
  r_special = __riscv_vfmerge
    (r_special, fp_qNaN_f, __riscv_vmor (x_nan, x_lt_neg1, vlen), vlen);
  r_special = __riscv_vfmerge (r_special, fp_negInf_f, x_eq_neg1, vlen);
  r_special = __riscv_vfmerge (r_special, fp_posInf_f, x_pos_inf, vlen);
  r_special = __riscv_vmerge (r_special, d, x_zero, vlen);

  /* Match the VECLIBM exception side effects while keeping the raw lanes out
     of the finite kernel.  log1p(-1) is a pole (divide by zero), and x < -1
     plus signaling NaN inputs require invalid.  The masked reciprocal and
     masked sNaN addition are used only as EH triggers; their prepared values
     are merged back into r_special before the input quarantine.  */
  VFLOAT pole_zero = __riscv_vfsgnj
    (VFMV_VF_F (fp_posZero_f, vlen), d, vlen);
  VFLOAT pole_effect = __riscv_vfrec7 (x_eq_neg1, pole_zero, vlen);
  r_special = __riscv_vmerge (r_special, pole_effect, x_eq_neg1, vlen);

  VBOOL invalid_args = __riscv_vmor (x_lt_neg1, x_snan, vlen);
  VFLOAT invalid_seed = __riscv_vfmerge
    (VFMV_VF_F (fp_posZero_f, vlen), fp_sNaN_f, invalid_args, vlen);
  VFLOAT invalid_effect = __riscv_vfadd
    (invalid_args, invalid_seed, invalid_seed, vlen);
  r_special = __riscv_vmerge (r_special, invalid_effect, invalid_args, vlen);

  VBOOL finite_args = __riscv_vmnot (special_args, vlen);
  UINT nb_finite_args = __riscv_vcpop (finite_args, vlen);
  if (nb_finite_args == 0)
    {
      RESTORE_FRM;
      return r_special;
    }

  /* Prevent raw special values from reaching the source finite path.  The
     final merge below restores the scalar-compatible special result and
     preserves the source input bits for both signed-zero lanes.  */
  d = __riscv_vfmerge (d, fp_posZero_f, special_args, vlen);

  VFLOAT r;
  if (nb_finite_args == vlen)
    r = RVV_LIBMVEC_IMPL_NAME (log1pf_source_kernel, LMUL) (d, vlen);
  else
    {
      /* Evaluate the mixed-lane finite graph with active masks intact.  */
      VFLOAT finite_masked_result;
      {
        VBOOL core = __riscv_vmfle (d, RVV_LOG_LARGE_INPUT_F, vlen);
        core = __riscv_vmand (core, finite_args, vlen);
        VFLOAT core_d = VFMERGE_VFM
          (d, 0.0f, __riscv_vmnot (core, vlen), vlen);
        VFLOAT dp1 = RVV_VFADD_M (finite_args, core_d, 1.0f, vlen);
        dp1 = VFMERGE_VFM (dp1, 1.0f, __riscv_vmnot (finite_args, vlen), vlen);

        VBOOL subnormal = __riscv_vmflt (dp1, RVV_FLT_MIN_F, vlen);
        subnormal = __riscv_vmand (subnormal, finite_args, vlen);
        VFLOAT dp1_scaled = RVV_VFMUL_M
          (subnormal, dp1, RVV_F32_NORMALIZE_SCALE_F, vlen);
        dp1 = __riscv_vmerge (dp1, dp1_scaled, subnormal, vlen);

        VINT e = RVV_LIBMVEC_IMPL_NAME (log1pf_normalized_exponent, LMUL)
          (dp1, vlen);
        VFLOAT t = RVV_LIBMVEC_IMPL_NAME (log1pf_scale_bits, LMUL)
          (VFMV_VF (1.0f, vlen), __riscv_vneg (e, vlen), vlen);
        VFLOAT t_minus_one = RVV_VFSUB_M
          (finite_args, t, 1.0f, vlen);
        VFLOAT m = RVV_VFMADD_M
          (finite_args, core_d, t, t_minus_one, vlen);
        e = VMERGE_VVM_I (e, __riscv_vsub (e, 64, vlen), subnormal, vlen);
        e = VMERGE_VVM_I (VMVI_VX (0, vlen), e, finite_args, vlen);

        VFLOAT s_hi, s_lo;
        RVV_LIBMVEC_IMPL_NAME (log1pf_mul_pair_float_masked, LMUL)
          (finite_args, VFMV_VF (RVV_LN2_HI_F, vlen),
           VFMV_VF (RVV_LN2_LO_F, vlen), __riscv_vfcvt_f (e, vlen),
           &s_hi, &s_lo, vlen);

        VFLOAT den_hi, den_lo;
        /* Form the masked denominator pair.  */
        {
          VFLOAT input_x = VFMV_VF (2.0f, vlen);

          VFLOAT _x = (input_x);
          VFLOAT _y = (m);
          VFLOAT _s = RVV_VFADD_M ((finite_args), _x, _y, (vlen));
          den_hi = _s;
          den_lo = RVV_VFADD_M
            ((finite_args), RVV_VFSUB_M ((finite_args), _x, _s, (vlen)), _y,
             (vlen));
        }
        VFLOAT x_hi, x_lo;
        RVV_LIBMVEC_IMPL_NAME (log1pf_divide_pairs_masked, LMUL)
          (finite_args, m, VFMV_VF (0.0f, vlen), den_hi, den_lo, &x_hi,
           &x_lo, vlen);
        VFLOAT x2 = RVV_VFMUL_M (finite_args, x_hi, x_hi, vlen);

        VFLOAT poly = VFMV_VF (RVV_LOG_U1_POLY0_F, vlen);
        poly = RVV_VFMADD_M
          (finite_args, poly, x2,
           VFMV_VF (RVV_LOG_U1_POLY1_F, vlen), vlen);
        poly = RVV_VFMADD_M
          (finite_args, poly, x2,
           VFMV_VF (RVV_LOG_U1_POLY2_F, vlen), vlen);
        VFLOAT poly_tail = RVV_VFMUL_M
          (finite_args,
           RVV_VFMUL_M (finite_args, x2, x_hi, vlen), poly, vlen);

        VFLOAT two_x_hi, two_x_lo;
        RVV_LIBMVEC_IMPL_NAME (log1pf_scale_pair_masked, LMUL)
          (finite_args, x_hi, x_lo, VFMV_VF (2.0f, vlen), &two_x_hi,
           &two_x_lo, vlen);
        RVV_LIBMVEC_IMPL_NAME (log1pf_add_pairs_masked, LMUL)
          (finite_args, s_hi, s_lo, two_x_hi, two_x_lo, &s_hi, &s_lo, vlen);
        RVV_LIBMVEC_IMPL_NAME (log1pf_add_pair_float_masked, LMUL)
          (finite_args, s_hi, s_lo, poly_tail, &s_hi, &s_lo, vlen);
        VFLOAT r = RVV_VFADD_M (finite_args, s_hi, s_lo, vlen);

        VBOOL fallback_mask
          = __riscv_vmand (finite_args, __riscv_vmnot (core, vlen), vlen);
        if (__riscv_vcpop (fallback_mask, vlen) != 0)
          {
            /* Evaluate the masked logarithm only on fallback lanes.  */
            VFLOAT fallback;
            {
              VFLOAT input_d = VFMERGE_VFM
                (d, 1.0f, __riscv_vmnot (fallback_mask, vlen), vlen);

              VBOOL subnormal = __riscv_vmflt (input_d, RVV_FLT_MIN_F, vlen);
              subnormal = __riscv_vmand (subnormal, fallback_mask, vlen);
              VFLOAT d_scaled = __riscv_vfmul (subnormal, input_d,
                                                RVV_F32_NORMALIZE_SCALE_F, vlen);
              input_d = __riscv_vmerge (input_d, d_scaled, subnormal, vlen);

              VINT e = RVV_LIBMVEC_IMPL_NAME (log1pf_normalized_exponent, LMUL)
                (input_d, vlen);
              VFLOAT m = RVV_LIBMVEC_IMPL_NAME (log1pf_scale_bits, LMUL)
                (input_d, __riscv_vneg (e, vlen), vlen);
              VINT e_sub = __riscv_vsub (e, 64, vlen);
              e = VMERGE_VVM_I (e, e_sub, subnormal, vlen);
              e = VMERGE_VVM_I (VMVI_VX (0, vlen), e, fallback_mask, vlen);

              VFLOAT s_hi, s_lo;
              RVV_LIBMVEC_IMPL_NAME (log1pf_mul_pair_float_masked, LMUL)
                (fallback_mask, VFMV_VF (RVV_LN2_HI_F, vlen),
                 VFMV_VF (RVV_LN2_LO_F, vlen),
                 __riscv_vfcvt_f (e, vlen), &s_hi, &s_lo, vlen);

              VFLOAT num_hi, num_lo;
              VFLOAT den_hi, den_lo;
              RVV_LIBMVEC_IMPL_NAME (log1pf_add_floats_masked, LMUL)
                (fallback_mask, VFMV_VF (-1.0f, vlen), m, &num_hi, &num_lo,
                 vlen);
              RVV_LIBMVEC_IMPL_NAME (log1pf_add_floats_masked, LMUL)
                (fallback_mask, VFMV_VF (1.0f, vlen), m, &den_hi, &den_lo,
                 vlen);

              VFLOAT x_hi, x_lo;
              RVV_LIBMVEC_IMPL_NAME (log1pf_divide_pairs_masked, LMUL)
                (fallback_mask, num_hi, num_lo, den_hi, den_lo, &x_hi, &x_lo,
                 vlen);
              VFLOAT x2 = RVV_VFMUL_M (fallback_mask, x_hi, x_hi, vlen);

              VFLOAT poly = VFMV_VF (RVV_LOG_U1_POLY0_F, vlen);
              poly = RVV_VFMADD_M
                (fallback_mask, poly, x2,
                 VFMV_VF (RVV_LOG_U1_POLY1_F, vlen), vlen);
              poly = RVV_VFMADD_M
                (fallback_mask, poly, x2,
                 VFMV_VF (RVV_LOG_U1_POLY2_F, vlen), vlen);

              VFLOAT poly_tail = RVV_VFMUL_M
                (fallback_mask,
                 RVV_VFMUL_M (fallback_mask, x2, x_hi, vlen), poly, vlen);
              VFLOAT two_x_hi, two_x_lo;
              RVV_LIBMVEC_IMPL_NAME (log1pf_scale_pair_masked, LMUL)
                (fallback_mask, x_hi, x_lo, VFMV_VF (2.0f, vlen), &two_x_hi,
                 &two_x_lo, vlen);
              RVV_LIBMVEC_IMPL_NAME (log1pf_add_pairs_masked, LMUL)
                (fallback_mask, s_hi, s_lo, two_x_hi, two_x_lo, &s_hi, &s_lo,
                 vlen);
              RVV_LIBMVEC_IMPL_NAME (log1pf_add_pair_float_masked, LMUL)
                (fallback_mask, s_hi, s_lo, poly_tail, &s_hi, &s_lo, vlen);
              VFLOAT r = RVV_VFADD_M (fallback_mask, s_hi, s_lo, vlen);

              VUINT bits = F_AS_U (input_d);
              VUINT abs_bits = __riscv_vand (bits, 0x7fffffff, vlen);
              VBOOL pos_inf = __riscv_vmseq (bits, 0x7f800000, vlen);
              pos_inf = __riscv_vmand (pos_inf, fallback_mask, vlen);
              VBOOL zero = __riscv_vmseq (abs_bits, 0, vlen);
              zero = __riscv_vmand (zero, fallback_mask, vlen);
              VBOOL negative = __riscv_vmflt (input_d, fp_posZero_f, vlen);
              negative = __riscv_vmand (negative, fallback_mask, vlen);
              VUINT vclass = __riscv_vfclass (input_d, vlen);
              VBOOL nan;
              IDENTIFY_F (vclass, class_NaN, nan, vlen);
              nan = __riscv_vmand (nan, fallback_mask, vlen);
              VBOOL invalid = __riscv_vmor (negative, nan, vlen);
              r = VFMERGE_VFM (r, fp_posInf_f, pos_inf, vlen);
              r = VFMERGE_VFM (r, fp_qNaN_f, invalid, vlen);
              r = VFMERGE_VFM (r, fp_negInf_f, zero, vlen);
              fallback = r;
            }
            r = VMERGE_VVM_F (r, fallback, fallback_mask, vlen);
          }

        VBOOL less_than_neg_one = __riscv_vmflt (d, fp_negOne_f, vlen);
        less_than_neg_one = __riscv_vmand (less_than_neg_one, finite_args, vlen);
        VUINT all_ones = VMVU_VX (~(uint32_t) 0, vlen);
        VUINT domain_bits = __riscv_vmerge
          (VMVU_VX (0, vlen), all_ones, less_than_neg_one, vlen);
        r = U_AS_F (__riscv_vor (F_AS_U (r), domain_bits, vlen));
        VBOOL equal_neg_one = __riscv_vmfeq (d, fp_negOne_f, vlen);
        equal_neg_one = __riscv_vmand (equal_neg_one, finite_args, vlen);
        r = VFMERGE_VFM (r, fp_negInf_f, equal_neg_one, vlen);
        VUINT bits = F_AS_U (d);
        VBOOL neg_zero = __riscv_vmseq (bits, 0x80000000u, vlen);
        neg_zero = __riscv_vmand (neg_zero, finite_args, vlen);
        r = VFMERGE_VFM (r, fp_negZero_f, neg_zero, vlen);

        finite_masked_result = r;
      }
      r = finite_masked_result;
    }
  r = __riscv_vmerge (r, r_special, special_args, vlen);

  /* The source-shaped DF reduction can collapse -FLT_TRUE_MIN to +0 on RVV.
     The public clean routine must retain the correctly rounded finite endpoint
     value.  Keep this narrow target adapter outside the source-original entry;
     it does not change the source reduction, polynomial, DF order, or
     fallback identity.  */
  VFLOAT x_abs = __riscv_vfabs (x, vlen);
  x_abs = __riscv_vfmerge (x_abs, fp_posInf_f, special_args, vlen);
  VBOOL tiny_finite = __riscv_vmflt (x_abs, 0x1.0p-24f, vlen);
  r = VMERGE_VVM_F (r, x, __riscv_vmandn (tiny_finite, special_args, vlen),
                    vlen);

  RESTORE_FRM;
  return r;
}
#undef LMUL
#undef SIMDLEN
