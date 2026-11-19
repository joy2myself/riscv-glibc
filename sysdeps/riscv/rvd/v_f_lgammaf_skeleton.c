/* Single-precision vector lgamma function.
   lgammaf(x) computes the natural logarithm of the absolute value of the
   gamma function.

   The finite kernel is the pinned SLEEF gammafk/xlgammaf_u1 graph.  The
   surrounding classification and exception handling follows the clean
   VECLIBM-style path used by the other RVV routines.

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

/* LMUL8 has no f64m16 widening type.  Build its repair helper with
   f32m4/f64m8, then restore the public f32m8 kernel macros. */
#if LMUL == 8
# undef LMUL
# define LMUL 4
# include <v_math.h>
# define LGAMMAF_RESTORE_LMUL8 1
#endif

/* Widened logarithm shared by the three reflection-repair terms.
   The existing subnormal, large-input and reflection repairs are evaluated
   in their masked stages below; original does not use these repairs.  */
#if LMUL == 1 || LMUL == 2 || LMUL == 4
#if LMUL == 1
# ifndef LGAMMAF_REFLECTION_HELPER_M1
#  define LGAMMAF_REFLECTION_HELPER_M1 1
#  define LGAMMAF_REFLECTION_HELPER_THIS_LMUL 1
# endif
#elif LMUL == 2
# ifndef LGAMMAF_REFLECTION_HELPER_M2
#  define LGAMMAF_REFLECTION_HELPER_M2 1
#  define LGAMMAF_REFLECTION_HELPER_THIS_LMUL 1
# endif
#elif LMUL == 4
# ifndef LGAMMAF_REFLECTION_HELPER_M4
#  define LGAMMAF_REFLECTION_HELPER_M4 1
#  define LGAMMAF_REFLECTION_HELPER_THIS_LMUL 1
# endif
#endif
#ifdef LGAMMAF_REFLECTION_HELPER_THIS_LMUL
static inline RVV_F32_WIDE_D
RVV_LIBMVEC_IMPL_NAME (lgammaf_logd, LMUL)
  (RVV_F32_WIDE_D x, size_t vlen)
{
  RVV_F32_WIDE_U ix = RVV_F32_WIDE_F2U (x);
  RVV_F32_WIDE_U exponent = __riscv_vsrl (ix, 52, vlen);
  exponent = __riscv_vand (exponent, 0x7ff, vlen);
  RVV_F32_WIDE_I e = __riscv_vsub
    (RVV_F32_WIDE_U2I (exponent), 1023, vlen);
  RVV_F32_WIDE_U mantissa
    = __riscv_vand (ix, 0x000fffffffffffffull, vlen);
  RVV_F32_WIDE_U m_bits
    = __riscv_vor (mantissa, 0x3ff0000000000000ull, vlen);
  RVV_F32_WIDE_D m = RVV_F32_WIDE_U2F (m_bits);

  VBOOL gt_sqrt2 = __riscv_vmfgt
    (m, 0x1.6a09e667f3bcdp+0, vlen);
  m = __riscv_vmerge
    (m, __riscv_vfmul (m, 0.5, vlen), gt_sqrt2, vlen);
  RVV_F32_WIDE_I e_inc = RVV_F32_WIDE_IMV (0, vlen);
  e_inc = __riscv_vmerge (e_inc, 1, gt_sqrt2, vlen);
  e = __riscv_vadd (e, e_inc, vlen);

  RVV_F32_WIDE_D num = __riscv_vfsub (m, 1.0, vlen);
  RVV_F32_WIDE_D den = __riscv_vfadd (m, 1.0, vlen);
  RVV_F32_WIDE_D y = __riscv_vfdiv (num, den, vlen);
  RVV_F32_WIDE_D y2 = __riscv_vfmul (y, y, vlen);
  RVV_F32_WIDE_D p = RVV_F32_WIDE_MV (1.0 / 17.0, vlen);
  p = __riscv_vfmadd (p, y2,
                      RVV_F32_WIDE_MV (1.0 / 15.0, vlen), vlen);
  p = __riscv_vfmadd (p, y2,
                      RVV_F32_WIDE_MV (1.0 / 13.0, vlen), vlen);
  p = __riscv_vfmadd (p, y2,
                      RVV_F32_WIDE_MV (1.0 / 11.0, vlen), vlen);
  p = __riscv_vfmadd (p, y2,
                      RVV_F32_WIDE_MV (1.0 / 9.0, vlen), vlen);
  p = __riscv_vfmadd (p, y2,
                      RVV_F32_WIDE_MV (1.0 / 7.0, vlen), vlen);
  p = __riscv_vfmadd (p, y2,
                      RVV_F32_WIDE_MV (1.0 / 5.0, vlen), vlen);
  p = __riscv_vfmadd (p, y2,
                      RVV_F32_WIDE_MV (1.0 / 3.0, vlen), vlen);
  RVV_F32_WIDE_D y3 = __riscv_vfmul (y, y2, vlen);
  RVV_F32_WIDE_D logm = __riscv_vfmadd (y3, p, y, vlen);
  logm = __riscv_vfmul (logm, 2.0, vlen);
  RVV_F32_WIDE_D e_f = __riscv_vfcvt_f (e, vlen);
  return __riscv_vfmadd
    (e_f, 0x1.62e42fefa39efp-1, logm, vlen);
}

static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (lgammaf_reflection, LMUL)
  (VFLOAT reflection_x, size_t vlen)
{
      VFLOAT reflection_y;
      {
        RVV_F32_WIDE_D xd
          = RVV_F32_WIDE_VL (reflection_x, vlen);
        RVV_F32_WIDE_D one
          = RVV_F32_WIDE_MV (1.0, vlen);
        RVV_F32_WIDE_D u = __riscv_vfsub (one, xd, vlen);
        /* Evaluate the existing widened sine repair.  */
        RVV_F32_WIDE_D sin_pi;
        {
          RVV_F32_WIDE_D ax = __riscv_vfabs (xd, vlen);
          VBOOL x_is_int = __riscv_vmfge (ax, 0x1.0p23, vlen);
          RVV_F32_WIDE_D zero = RVV_F32_WIDE_MV (0.0, vlen);
          RVV_F32_WIDE_D x_small
            = __riscv_vmerge (xd, zero, x_is_int, vlen);
          RVV_F32_WIDE_I n = __riscv_vfcvt_x (x_small, vlen);
          RVV_F32_WIDE_D n_f = __riscv_vfcvt_f (n, vlen);
          RVV_F32_WIDE_D r = __riscv_vfsub (x_small, n_f, vlen);

          RVV_F32_WIDE_D y
            = __riscv_vfmul (r, 0x1.921fb54442d18p+1, vlen);
          RVV_F32_WIDE_D s = __riscv_vfmul (y, y, vlen);
          RVV_F32_WIDE_D p
            = RVV_F32_WIDE_MV (1.0 / 355687428096000.0, vlen);
          p = __riscv_vfmadd (p, s,
                              RVV_F32_WIDE_MV (-1.0 / 1307674368000.0,
                                                       vlen), vlen);
          p = __riscv_vfmadd (p, s,
                              RVV_F32_WIDE_MV (1.0 / 6227020800.0, vlen),
                              vlen);
          p = __riscv_vfmadd (p, s,
                              RVV_F32_WIDE_MV (-1.0 / 39916800.0, vlen),
                              vlen);
          p = __riscv_vfmadd (p, s,
                              RVV_F32_WIDE_MV (1.0 / 362880.0, vlen), vlen);
          p = __riscv_vfmadd (p, s,
                              RVV_F32_WIDE_MV (-1.0 / 5040.0, vlen), vlen);
          p = __riscv_vfmadd (p, s,
                              RVV_F32_WIDE_MV (1.0 / 120.0, vlen), vlen);
          p = __riscv_vfmadd (p, s,
                              RVV_F32_WIDE_MV (-1.0 / 6.0, vlen), vlen);
          RVV_F32_WIDE_D sin_y = __riscv_vfmadd
            (__riscv_vfmul (y, s, vlen), p, y, vlen);

          RVV_F32_WIDE_I n_odd = __riscv_vand (n, 1, vlen);
          VBOOL odd = __riscv_vmsne (n_odd, 0, vlen);
          sin_y = __riscv_vmerge
            (sin_y, __riscv_vfneg (sin_y, vlen), odd, vlen);
          sin_pi = __riscv_vmerge (sin_y, zero, x_is_int, vlen);
        }
        RVV_F32_WIDE_D sin_abs = __riscv_vfabs (sin_pi, vlen);
        RVV_F32_WIDE_D log_sin = RVV_LIBMVEC_IMPL_NAME (lgammaf_logd, LMUL)
          (sin_abs, vlen);
        /* Evaluate the widened Lanczos correction.  */
        RVV_F32_WIDE_D lanczos_result;
        {
          RVV_F32_WIDE_D z = __riscv_vfsub (u, 1.0, vlen);
          RVV_F32_WIDE_D a
            = RVV_F32_WIDE_MV (0.99999999999980993, vlen);
          a = __riscv_vfadd
            (a, __riscv_vfdiv (RVV_F32_WIDE_MV (676.5203681218851, vlen),
                               __riscv_vfadd (z, 1.0, vlen), vlen), vlen);
          a = __riscv_vfadd
            (a, __riscv_vfdiv (RVV_F32_WIDE_MV (-1259.1392167224028, vlen),
                               __riscv_vfadd (z, 2.0, vlen), vlen), vlen);
          a = __riscv_vfadd
            (a, __riscv_vfdiv (RVV_F32_WIDE_MV (771.32342877765313, vlen),
                               __riscv_vfadd (z, 3.0, vlen), vlen), vlen);
          a = __riscv_vfadd
            (a, __riscv_vfdiv (RVV_F32_WIDE_MV (-176.61502916214059, vlen),
                               __riscv_vfadd (z, 4.0, vlen), vlen), vlen);
          a = __riscv_vfadd
            (a, __riscv_vfdiv (RVV_F32_WIDE_MV (12.507343278686905, vlen),
                               __riscv_vfadd (z, 5.0, vlen), vlen), vlen);
          a = __riscv_vfadd
            (a, __riscv_vfdiv (RVV_F32_WIDE_MV (-0.13857109526572012, vlen),
                               __riscv_vfadd (z, 6.0, vlen), vlen), vlen);
          a = __riscv_vfadd
            (a, __riscv_vfdiv (RVV_F32_WIDE_MV (9.9843695780195716e-6, vlen),
                               __riscv_vfadd (z, 7.0, vlen), vlen), vlen);
          a = __riscv_vfadd
            (a, __riscv_vfdiv (RVV_F32_WIDE_MV (1.5056327351493116e-7, vlen),
                               __riscv_vfadd (z, 8.0, vlen), vlen), vlen);
          RVV_F32_WIDE_D t = __riscv_vfadd (z, 7.5, vlen);
          RVV_F32_WIDE_D log_t
            = RVV_LIBMVEC_IMPL_NAME (lgammaf_logd, LMUL) (t, vlen);
          RVV_F32_WIDE_D log_a
            = RVV_LIBMVEC_IMPL_NAME (lgammaf_logd, LMUL) (a, vlen);
          RVV_F32_WIDE_D result
            = RVV_F32_WIDE_MV (0.9189385332046727417803297364, vlen);
          result = __riscv_vfmacc
            (result, __riscv_vfadd (z, 0.5, vlen), log_t, vlen);
          result = __riscv_vfsub (result, t, vlen);
          lanczos_result = __riscv_vfadd (result, log_a, vlen);
        }
        RVV_F32_WIDE_D gamma_reflected
          = lanczos_result;
        RVV_F32_WIDE_D result = __riscv_vfsub
          (__riscv_vfsub (RVV_F32_WIDE_MV (RVV_TGAMMAF_LOG_PI_D, vlen),
                          log_sin, vlen), gamma_reflected, vlen);
        reflection_y = RVV_F32_WIDE_NC (result, vlen);
      }
  return reflection_y;
}
#undef LGAMMAF_REFLECTION_HELPER_THIS_LMUL
#endif
#endif

#ifdef LGAMMAF_RESTORE_LMUL8
# undef LMUL
# define LMUL 8
# include <v_math.h>
# undef LGAMMAF_RESTORE_LMUL8
#endif

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT x_orig = x;
  VFLOAT y, y_special;

  SET_ROUNDTONEAREST;

  /* Classify first.  All comparisons and the integer conversion below use
     sanitized operands for unordered lanes, so sNaN/Inf lanes do not leak
     signaling operations into the finite preparation path.  */
  VUINT xclass = __riscv_vfclass (x_orig, vlen);
  VBOOL x_is_nan, x_is_inf, x_is_subnormal;
  IDENTIFY_F (xclass, class_NaN, x_is_nan, vlen);
  IDENTIFY_F (xclass, class_Inf, x_is_inf, vlen);
  IDENTIFY_F (xclass, class_Subnormal, x_is_subnormal, vlen);
  VBOOL x_is_nan_inf = __riscv_vmor (x_is_nan, x_is_inf, vlen);
  VBOOL x_is_number = __riscv_vmnot (x_is_nan_inf, vlen);

  VFLOAT ax = __riscv_vfabs (x_orig, vlen);
  VFLOAT ax_cmp = VFMERGE_VFM (ax, fp_posOne_f, x_is_nan_inf, vlen);
  VFLOAT x_cmp = VFMERGE_VFM (x_orig, fp_posOne_f, x_is_nan_inf, vlen);

  VBOOL x_is_zero = __riscv_vmfeq (ax_cmp, fp_posZero_f, vlen);
  VBOOL ax_ge_2p24 = __riscv_vmfge (ax_cmp, 0x1.0p24f, vlen);
  VBOOL ax_lt_2p24 = __riscv_vmflt (ax_cmp, 0x1.0p24f, vlen);
  VBOOL safe_int = __riscv_vmand (ax_lt_2p24, x_is_number, vlen);
  VFLOAT x_for_int
    = VFMERGE_VFM (x_orig, fp_posZero_f, __riscv_vmnot (safe_int, vlen),
                   vlen);
  VINT x_trunc_i = __riscv_vfcvt_rtz_x (x_for_int, vlen);
  VFLOAT x_trunc = __riscv_vfcvt_f (x_trunc_i, vlen);
  VBOOL x_is_int_small = __riscv_vmfeq (x_trunc, x_for_int, vlen);
  x_is_int_small = __riscv_vmand (x_is_int_small, safe_int, vlen);
  VBOOL x_is_int_large = __riscv_vmand (ax_ge_2p24, x_is_number, vlen);
  VBOOL x_is_int = __riscv_vmor (x_is_int_small, x_is_int_large, vlen);

  VUINT x_sign = __riscv_vand (F_AS_U_F (x_orig), 0x80000000u, vlen);
  VBOOL x_is_neg
    = __riscv_vmseq (U_AS_I_F (x_sign), VMVI_VX_F (0x80000000, vlen), vlen);
  x_is_neg = __riscv_vmand (x_is_neg, x_is_number, vlen);
  VBOOL x_is_pole = __riscv_vmor
    (x_is_zero, __riscv_vmand (x_is_neg, x_is_int, vlen), vlen);

  VBOOL x_eq_1 = __riscv_vmfeq (x_cmp, 1.0f, vlen);
  x_eq_1 = __riscv_vmand (x_eq_1, x_is_number, vlen);
  VBOOL x_eq_2 = __riscv_vmfeq (x_cmp, 2.0f, vlen);
  x_eq_2 = __riscv_vmand (x_eq_2, x_is_number, vlen);
  VBOOL x_is_1_or_2 = __riscv_vmor (x_eq_1, x_eq_2, vlen);

  VBOOL special_args = __riscv_vmor (x_is_nan_inf, x_is_pole, vlen);
  special_args = __riscv_vmor (special_args, x_is_1_or_2, vlen);
  VBOOL quarantine_args = __riscv_vmor (special_args, x_is_subnormal, vlen);

  UINT n_special = __riscv_vcpop (quarantine_args, vlen);
  y_special = VFMV_VF_F (0.0f, vlen);
  if (n_special > 0)
    {
      /* NaN provider: operate only on NaN lanes so a discarded finite lane
         cannot contribute an unrelated overflow or inexact flag.  */
      VFLOAT nan_input = VFMERGE_VFM
        (x_orig, fp_posZero_f, __riscv_vmnot (x_is_nan, vlen), vlen);
      VFLOAT nan_value = __riscv_vfadd (nan_input, nan_input, vlen);
      y_special = VMERGE_VVM_F (y_special, nan_value, x_is_nan, vlen);

      /* Poles are +Inf and must raise FE_DIVBYZERO.  The inactive lanes use
         one/one, which is exact and keeps the provider lane-local.  */
      VFLOAT pole_denom = VFMERGE_VFM
        (VFMV_VF_F (1.0f, vlen), fp_posZero_f, x_is_pole, vlen);
      VFLOAT pole_value = __riscv_vfdiv
        (VFMV_VF_F (1.0f, vlen), pole_denom, vlen);
      y_special = VMERGE_VVM_F (y_special, pole_value, x_is_pole, vlen);

      /* x == 1 and x == 2 are exact zeroes.  */
      y_special = VMERGE_VVM_F
        (y_special, VFMV_VF_F (0.0f, vlen), x_is_1_or_2, vlen);

      /* lgammaf(+/-Inf) = +Inf and does not require an invalid provider.  */
      y_special = VFMERGE_VFM
        (y_special, fp_posInf_f, x_is_inf, vlen);

      /* Subnormal finite inputs have lgammaf(x) = -log(|x|) to binary32
         precision.  The provider normalizes before logk2f, keeping the
         clean path free of source reciprocal/scale exceptions.  */
      if (__riscv_vcpop (x_is_subnormal, vlen) > 0)
        {
          VFLOAT subnormal_input = VFMERGE_VFM
            (__riscv_vfabs (x_orig, vlen), 0x1.0p-64f,
             __riscv_vmnot (x_is_subnormal, vlen), vlen);
          /* Normalize subnormal lanes before evaluating their logarithm.  */
          VFLOAT subnormal_value;
          {
            VFLOAT ax = __riscv_vfabs (subnormal_input, vlen);
            VFLOAT normalized = VFMUL_VF (ax, 0x1.0p+64f, vlen);
            VFLOAT zero = VFMV_VF (0.0f, vlen);
            VFLOAT log_hi, log_lo;
            RVV_LIBMVEC_IMPL_NAME (sleef_f32_log_pair, LMUL)
              (normalized, zero, &log_hi, &log_lo, vlen);

            VFLOAT ln2_hi = VFMV_VF (RVV_LN2_HI_F, vlen);
            VFLOAT ln2_lo = VFMV_VF (RVV_LN2_LO_F, vlen);
            VFLOAT sixty_four = VFMV_VF (64.0f, vlen);
            VFLOAT scale_hi, scale_lo;
            RVV_DFMUL_VF2_VF
              (ln2_hi, ln2_lo, sixty_four, scale_hi, scale_lo, vlen);
            RVV_DFNEG_VF2
              (scale_hi, scale_lo, scale_hi, scale_lo, vlen);

            VFLOAT neg_log_hi, neg_log_lo;
            RVV_DFADD2_VF2_VF2
              (log_hi, log_lo, scale_hi, scale_lo, neg_log_hi, neg_log_lo, vlen);
            RVV_DFNEG_VF2
              (neg_log_hi, neg_log_lo, neg_log_hi, neg_log_lo, vlen);
            subnormal_value = VFADD_VV (neg_log_hi, neg_log_lo, vlen);
          }
          y_special = VMERGE_VVM_F
            (y_special, subnormal_value, x_is_subnormal, vlen);
        }

      /* The finite kernel is source-shaped, but special lanes are never
         allowed to enter it with their original exceptional values.  */
      x = VFMERGE_VFM (x_orig, fp_posOne_f, quarantine_args, vlen);
    }

  VBOOL main_args = __riscv_vmnot (quarantine_args, vlen);
  if (__riscv_vcpop (main_args, vlen) == 0)
    {
      RESTORE_FRM;
      return y_special;
    }

  /* This is the pinned SLEEF xlgammaf_u1 finite graph:

       gammafk(x)
       -> dfdiv(clln, clld)
       -> dfabs
       -> logk2f
       -> dfadd(clc, log(abs(clln/clld)))
       -> collapse

     The existing clean-only subnormal, large-input and widened reflection
     repairs surround this source graph; they keep their prior masks and
     operation association.  */
  /* Keep the source graph away from the large-x intermediate overflow in
     (x - 1/2) * log(x).  The clean-only stable rearrangement below is used
     for finite values beginning before that source intermediate overflows;
     expected-overflow lanes are quarantined and provided separately.  */
  VBOOL large_positive = __riscv_vmand
    (main_args, __riscv_vmfge (x_cmp, 0x1.8p+121f, vlen), vlen);
  VBOOL large_overflow = __riscv_vmand
    (main_args, __riscv_vmfge (x_cmp, 0x1.8964cp+121f, vlen), vlen);
  VBOOL large_finite = __riscv_vmand
    (large_positive, __riscv_vmnot (large_overflow, vlen), vlen);
  VFLOAT kernel_x = VFMERGE_VFM
    (x, 4.0f, large_positive, vlen);

  VFLOAT clc_hi, clc_lo, clln_hi, clln_lo, clld_hi, clld_lo;
  RVV_LIBMVEC_IMPL_NAME (tgammaf_original_reduction, LMUL)
    (kernel_x, &clc_hi, &clc_lo, &clln_hi, &clln_lo, &clld_hi,
     &clld_lo, vlen);

  VFLOAT quotient_hi, quotient_lo;
  RVV_DFDIV_VF2_VF2
    (clln_hi, clln_lo, clld_hi, clld_lo, quotient_hi, quotient_lo, vlen);

  VFLOAT quotient_abs_hi = __riscv_vfabs (quotient_hi, vlen);
  VUINT quotient_sign = __riscv_vand
    (F_AS_U_F (quotient_hi), 0x80000000u, vlen);
  VFLOAT quotient_abs_lo = U_AS_F_F
    (__riscv_vxor (F_AS_U_F (quotient_lo), quotient_sign, vlen));

  VFLOAT log_abs_hi, log_abs_lo;
  RVV_LIBMVEC_IMPL_NAME (sleef_f32_log_pair, LMUL)
    (quotient_abs_hi, quotient_abs_lo, &log_abs_hi, &log_abs_lo, vlen);

  VFLOAT sum_hi, sum_lo;
  RVV_DFADD2_VF2_VF2
    (clc_hi, clc_lo, log_abs_hi, log_abs_lo, sum_hi, sum_lo, vlen);
  y = VFADD_VV (sum_hi, sum_lo, vlen);

  /* Preserve xlgammaf_u1's late policy: +/-Inf input, non-positive integer
     input, or a finite input whose reduction produced NaN maps to +Inf.  */
  VBOOL negative_integer = __riscv_vmand
    (__riscv_vmfle (x_cmp, fp_posZero_f, vlen), x_is_int, vlen);
  negative_integer = __riscv_vmand
    (negative_integer, x_is_number, vlen);
  VBOOL reduction_nan = __riscv_vmfne (y, y, vlen);
  VBOOL finite_nan = __riscv_vmand (x_is_number, reduction_nan, vlen);
  VBOOL inf_result = __riscv_vmor
    (x_is_inf, __riscv_vmor (negative_integer, finite_nan, vlen), vlen);
  y = VFMERGE_VFM (y, fp_posInf_f, inf_result, vlen);

  if (__riscv_vcpop (large_positive, vlen) > 0)
    {
      VFLOAT large_x = VFMERGE_VFM (x, 4.0f,
                                    __riscv_vmnot (large_finite, vlen),
                                    vlen);
      /* Evaluate the existing stable large-input repair.  */
      VFLOAT stable_y;
      {
        VFLOAT log_arg_scale = VFMV_VF (0.0625f, vlen);
        VBOOL scale_log = __riscv_vmfge (large_x, 0x1.2ced32p+126f, vlen);
        VFLOAT scaled_x = VFMUL_VV (large_x, log_arg_scale, vlen);
        VFLOAT log_arg = VMERGE_VVM_F (large_x, scaled_x, scale_log, vlen);

        VFLOAT zero = VFMV_VF (0.0f, vlen);
        VFLOAT log_hi, log_lo;
        RVV_LIBMVEC_IMPL_NAME (sleef_f32_log_pair, LMUL)
          (log_arg, zero, &log_hi, &log_lo, vlen);

        VFLOAT ln2_hi = VFMV_VF (RVV_LN2_HI_F, vlen);
        VFLOAT ln2_lo = VFMV_VF (RVV_LN2_LO_F, vlen);
        VFLOAT four = VFMV_VF (4.0f, vlen);
        VFLOAT four_ln2_hi, four_ln2_lo;
        RVV_DFMUL_VF2_VF
          (ln2_hi, ln2_lo, four, four_ln2_hi, four_ln2_lo, vlen);
        VFLOAT scaled_log_hi, scaled_log_lo;
        RVV_DFADD2_VF2_VF2
          (log_hi, log_lo, four_ln2_hi, four_ln2_lo,
           scaled_log_hi, scaled_log_lo, vlen);
        log_hi = VMERGE_VVM_F (log_hi, scaled_log_hi, scale_log, vlen);
        log_lo = VMERGE_VVM_F (log_lo, scaled_log_lo, scale_log, vlen);

        VFLOAT log_minus_one_hi, log_minus_one_lo;
        RVV_DFADD2_VF2_VF_S
          (log_hi, log_lo, -1.0f, log_minus_one_hi, log_minus_one_lo, vlen);
        VFLOAT xterm_hi, xterm_lo;
        RVV_DFMUL_VF2_VF
          (log_minus_one_hi, log_minus_one_lo, large_x, xterm_hi, xterm_lo, vlen);

        VFLOAT half_log_hi, half_log_lo;
        RVV_DFSCALE_VF2_VF
          (log_hi, log_lo, VFMV_VF (0.5f, vlen),
           half_log_hi, half_log_lo, vlen);
        RVV_DFNEG_VF2
          (half_log_hi, half_log_lo, half_log_hi, half_log_lo, vlen);

        VFLOAT sum_hi, sum_lo;
        RVV_DFADD2_VF2_VF2
          (xterm_hi, xterm_lo, half_log_hi, half_log_lo,
           sum_hi, sum_lo, vlen);

        VFLOAT c_hi = VFMV_VF
          ((float) RVV_TGAMMAF_LOG_SQRT_2PI_D, vlen);
        VFLOAT c_lo = VFMV_VF
          ((float) (RVV_TGAMMAF_LOG_SQRT_2PI_D
                    - (double) (float) RVV_TGAMMAF_LOG_SQRT_2PI_D), vlen);
        RVV_DFADD2_VF2_VF2
          (sum_hi, sum_lo, c_hi, c_lo, sum_hi, sum_lo, vlen);

        /* Retain gammafk's o2 correction: clln/clld = 1 + u*t.  */
        VFLOAT t = VFDIV_VV (VFMV_VF (1.0f, vlen), large_x, vlen);
        VFLOAT u = VFMV_VF (+0.000839498720672087279971000786f, vlen);
        u = VFMADD_VV
          (u, t, VFMV_VF (-5.17179090826059219329394422e-05f, vlen), vlen);
        u = VFMADD_VV
          (u, t, VFMV_VF (-0.000592166437353693882857342347f, vlen), vlen);
        u = VFMADD_VV
          (u, t, VFMV_VF (+6.97281375836585777403743539e-05f, vlen), vlen);
        u = VFMADD_VV
          (u, t, VFMV_VF (+0.000784039221720066627493314301f, vlen), vlen);
        u = VFMADD_VV
          (u, t, VFMV_VF (-0.000229472093621399176949318732f, vlen), vlen);
        u = VFMADD_VV
          (u, t, VFMV_VF (-0.002681327160493827160473958490f, vlen), vlen);
        u = VFMADD_VV
          (u, t, VFMV_VF (+0.003472222222222222222175164840f, vlen), vlen);
        u = VFMADD_VV
          (u, t, VFMV_VF (+0.083333333333333333335592087900f, vlen), vlen);

        VFLOAT ut_hi, ut_lo, denominator_hi, denominator_lo;
        RVV_DFMUL_VF_VF
          (u, t, ut_hi, ut_lo, vlen);
        RVV_DFADD2_VF2_VF_S
          (ut_hi, ut_lo, 1.0f, denominator_hi, denominator_lo, vlen);
        VFLOAT log_correction_hi, log_correction_lo;
        RVV_LIBMVEC_IMPL_NAME (sleef_f32_log_pair, LMUL)
          (denominator_hi, denominator_lo,
           &log_correction_hi, &log_correction_lo, vlen);
        RVV_DFADD2_VF2_VF2
          (sum_hi, sum_lo, log_correction_hi, log_correction_lo,
           sum_hi, sum_lo, vlen);
        stable_y = VFADD_VV (sum_hi, sum_lo, vlen);
      }
      y = VMERGE_VVM_F (y, stable_y, large_finite, vlen);

      /* Generate +Inf only on lanes whose correctly rounded result is
         outside the finite range.  This also preserves the required
         overflow/inexact provider without evaluating the stable core on
         those lanes.  */
      VFLOAT overflow_x = VFMERGE_VFM (x, 4.0f,
                                       __riscv_vmnot (large_overflow, vlen),
                                       vlen);
      VFLOAT overflow_value = VFMUL_VF_M
        (large_overflow, overflow_x, 0x1.fffffep+127f, vlen);
      y = VMERGE_VVM_F (y, overflow_value, large_overflow, vlen);
    }

  /* The source reflection expression is accurate in its individual terms,
     but loses more than one ulp when the final value is close to a zero.
     Re-evaluate only those negative lanes with the widened-double clean
     fallback; all other lanes are sanitized before the helper.  The widened
     fallback uses bounded f32m4 chunks at LMUL 8.  */
  VBOOL negative_repair = __riscv_vmand
    (x_is_neg, __riscv_vmand
       (main_args, __riscv_vmflt (__riscv_vfabs (y, vlen), 0x1.0p-5f, vlen),
        vlen), vlen);
  if (__riscv_vcpop (negative_repair, vlen) > 0)
    {
      VFLOAT reflection_x = VFMERGE_VFM
        (x, -2.5f, __riscv_vmnot (negative_repair, vlen), vlen);
      /* Evaluate the existing reflection repair on sanitized negative lanes.  */
      VFLOAT reflection_y;
#if LMUL != 8
      reflection_y = RVV_LIBMVEC_IMPL_NAME (lgammaf_reflection, LMUL)
        (reflection_x, vlen);
#else
      const size_t half_cap = __riscv_vsetvlmax_e32m4 ();
      const size_t low_vl = vlen < half_cap ? vlen : half_cap;
      vfloat32m4_t lo = __riscv_vget_v_f32m8_f32m4 (reflection_x, 0);
      lo = RVV_LIBMVEC_IMPL_NAME (lgammaf_reflection, 4) (lo, low_vl);
      reflection_y = __riscv_vset_v_f32m4_f32m8 (reflection_x, 0, lo);
      if (vlen > half_cap)
        {
          vfloat32m4_t hi = __riscv_vget_v_f32m8_f32m4 (reflection_x, 1);
          hi = RVV_LIBMVEC_IMPL_NAME (lgammaf_reflection, 4)
            (hi, vlen - half_cap);
          reflection_y = __riscv_vset_v_f32m4_f32m8 (reflection_y, 1, hi);
        }
#endif
      y = VMERGE_VVM_F (y, reflection_y, negative_repair, vlen);
    }

  y = VMERGE_VVM_F (y, y_special, quarantine_args, vlen);

  RESTORE_FRM;
  return y;
}

#undef LMUL
#undef SIMDLEN
