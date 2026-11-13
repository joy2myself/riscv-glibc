/* Single-precision source-original SLEEF erff skeleton.

   This is a target-owned translation of SLEEF xerff_u1 from the pinned
   source tree.  The source Estrin POLY6, double-float polynomial helpers,
   expkf path, late special handling, and source operation order are kept
   separate from the clean erff implementation.  Only the RVV
   representation, LMUL/VL plumbing, target-owned helpers, and glibc
   importer ABI are adapted.  No SLEEF source file is included, compiled, or
   linked.

   SLEEF's source build requires -ffp-contract=off; the Makefile comparison
   rule preserves that contract for this translation unit.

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
#define RVV_ERFF_POLY25_0_F -0.4360447008e-6f
#define RVV_ERFF_POLY25_1_F +0.6867515367e-5f
#define RVV_ERFF_POLY25_2_F -0.3045156700e-4f
#define RVV_ERFF_POLY25_3_F +0.9808536561e-4f
#define RVV_ERFF_POLY25_4_F +0.2395523916e-3f
#define RVV_ERFF_POLY25_5_F +0.1459901541e-3f
#define RVV_ERFF_POLY_GT_0_F -0.1130012848e-6f
#define RVV_ERFF_POLY_GT_1_F +0.4115272986e-5f
#define RVV_ERFF_POLY_GT_2_F -0.6928304356e-4f
#define RVV_ERFF_POLY_GT_3_F +0.7172692567e-3f
#define RVV_ERFF_POLY_GT_4_F -0.5131045356e-2f
#define RVV_ERFF_POLY_GT_5_F +0.2708637156e-1f
#define RVV_ERFF_DF25_0_0_F 0.0092883445322513580322f
#define RVV_ERFF_DF25_0_1_F -2.7863745897025330755e-11f
#define RVV_ERFF_DF25_1_0_F 0.042275499552488327026f
#define RVV_ERFF_DF25_1_1_F 1.3461399289988106057e-09f
#define RVV_ERFF_DF25_2_0_F 0.070523701608180999756f
#define RVV_ERFF_DF25_2_1_F -3.6616309318707365163e-09f
#define RVV_ERFF_DF_GT_0_0_F -0.11064319312572479248f
#define RVV_ERFF_DF_GT_0_1_F 3.7050452777225283007e-09f
#define RVV_ERFF_DF_GT_1_0_F -0.63192230463027954102f
#define RVV_ERFF_DF_GT_1_1_F -2.0200432585073177859e-08f
#define RVV_ERFF_DF_GT_2_0_F -1.1296638250350952148f
#define RVV_ERFF_DF_GT_2_1_F 2.5515120196453259252e-08f
#define RVV_ERFF_EXP_POLY_0_F 0.00136324646882712841033936f
#define RVV_ERFF_EXP_POLY_1_F 0.00836596917361021041870117f
#define RVV_ERFF_EXP_POLY_2_F 0.0416710823774337768554688f
#define RVV_ERFF_EXP_POLY_3_F 0.166665524244308471679688f
#define RVV_ERFF_EXP_POLY_4_F 0.499999850988388061523438f
#define RVV_ERFF_TWO_OVER_SQRT_PI_F -1.1283792257308959961f
#define RVV_ERFF_TWO_OVER_SQRT_PI_LO_F 5.8635383422197591097e-08f
#define RVV_ERFF_RANGE_SPLIT_F 2.5f
#define RVV_ERFF_SATURATION_THRESHOLD_F 6.0f

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

static inline void
RVV_LIBMVEC_IMPL_NAME (erff_original_polynomial_pair, LMUL)
  (VFLOAT x, VFLOAT c3, VFLOAT c2_hi, VFLOAT c2_lo,
   VFLOAT c1_hi, VFLOAT c1_lo, VFLOAT c0_hi, VFLOAT c0_lo,
   VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  VFLOAT x2 = VFMUL_VV (x, x, vlen);
  VFLOAT p1_hi, p1_lo, p0_hi, p0_lo;
  /* Evaluate the high-order linear term as a float pair.  */
  {
    VFLOAT t_hi, t_lo;
    RVV_DFMUL_VF2_VF
      (c3, VFMV_VF (0.0f, vlen), x, t_hi, t_lo, vlen);
    RVV_DFADD_VF2_VF2
      (c2_hi, c2_lo, t_hi, t_lo, p1_hi, p1_lo, vlen);
  }
  /* Evaluate the low-order linear term as a float pair.  */
  {
    VFLOAT t_hi, t_lo;
    RVV_DFMUL_VF2_VF
      (c1_hi, c1_lo, x, t_hi, t_lo, vlen);
    RVV_DFADD_VF2_VF2
      (c0_hi, c0_lo, t_hi, t_lo, p0_hi, p0_lo, vlen);
  }

  VFLOAT t_hi, t_lo;
  RVV_DFMUL_VF2_VF
    (p1_hi, p1_lo, x2, t_hi, t_lo, vlen);
  RVV_DFADD_VF2_VF2
    (p0_hi, p0_lo, t_hi, t_lo, *r_hi, *r_lo, vlen);
}

/* Target-owned translation of POLY6/POLY4 from common/estrin.h.  The first
   operand of VFMADD_VV is the accumulated polynomial, matching SLEEF's MLA
   association.  */
static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (erff_original_polynomial, LMUL)
  (VFLOAT x, VFLOAT x2, VFLOAT x4, VFLOAT c5, VFLOAT c4,
   VFLOAT c3, VFLOAT c2, VFLOAT c1, VFLOAT c0, size_t vlen)
{
  VFLOAT poly2 = VFMADD_VV (x, c5, c4, vlen);
  VFLOAT poly4_left = VFMADD_VV (x, c3, c2, vlen);
  VFLOAT poly4_right = VFMADD_VV (x, c1, c0, vlen);
  VFLOAT poly4 = VFMADD_VV (x2, poly4_left, poly4_right, vlen);
  return VFMADD_VV (x4, poly2, poly4, vlen);
}

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT a, size_t vlen)
{
  VFLOAT x = __riscv_vfabs (a, vlen);
  VFLOAT x2 = VFMUL_VV (x, x, vlen);
  VFLOAT x4 = VFMUL_VV (x2, x2, vlen);
  VBOOL o25 = __riscv_vmfle (x, RVV_ERFF_RANGE_SPLIT_F, vlen);

  VFLOAT t2_hi, t2_lo;
  if (__riscv_vcpop (o25, vlen) == vlen)
    {
      VFLOAT t = RVV_LIBMVEC_IMPL_NAME (erff_original_polynomial, LMUL)
        (x, x2, x4,
         VFMV_VF (RVV_ERFF_POLY25_0_F, vlen),
         VFMV_VF (RVV_ERFF_POLY25_1_F, vlen),
         VFMV_VF (RVV_ERFF_POLY25_2_F, vlen),
         VFMV_VF (RVV_ERFF_POLY25_3_F, vlen),
         VFMV_VF (RVV_ERFF_POLY25_4_F, vlen),
         VFMV_VF (RVV_ERFF_POLY25_5_F, vlen), vlen);

      RVV_LIBMVEC_IMPL_NAME (erff_original_polynomial_pair, LMUL)
        (x, t,
         VFMV_VF (RVV_ERFF_DF25_0_0_F, vlen),
         VFMV_VF (RVV_ERFF_DF25_0_1_F, vlen),
         VFMV_VF (RVV_ERFF_DF25_1_0_F, vlen),
         VFMV_VF (RVV_ERFF_DF25_1_1_F, vlen),
         VFMV_VF (RVV_ERFF_DF25_2_0_F, vlen),
         VFMV_VF (RVV_ERFF_DF25_2_1_F, vlen),
         &t2_hi, &t2_lo, vlen);
      RVV_DFMUL_VF2_VF
        (t2_hi, t2_lo, x, t2_hi, t2_lo, vlen);
      RVV_DFADD_VF_VF2
        (VFMV_VF (1.0f, vlen), t2_hi, t2_lo, t2_hi, t2_lo, vlen);
      RVV_DFSQU_VF2 (t2_hi, t2_lo, t2_hi, t2_lo, vlen);
      RVV_DFSQU_VF2 (t2_hi, t2_lo, t2_hi, t2_lo, vlen);
      RVV_DFSQU_VF2 (t2_hi, t2_lo, t2_hi, t2_lo, vlen);
      RVV_DFSQU_VF2 (t2_hi, t2_lo, t2_hi, t2_lo, vlen);
      RVV_DFREC_VF2_VF2
        (t2_hi, t2_lo, t2_hi, t2_lo, vlen);
    }
  else
    {
      VFLOAT p5 = VFMERGE_VFM (VFMV_VF (RVV_ERFF_POLY_GT_0_F, vlen),
                               RVV_ERFF_POLY25_0_F, o25, vlen);
      VFLOAT p4 = VFMERGE_VFM (VFMV_VF (RVV_ERFF_POLY_GT_1_F, vlen),
                               RVV_ERFF_POLY25_1_F, o25, vlen);
      VFLOAT p3 = VFMERGE_VFM (VFMV_VF (RVV_ERFF_POLY_GT_2_F, vlen),
                               RVV_ERFF_POLY25_2_F, o25, vlen);
      VFLOAT p2 = VFMERGE_VFM (VFMV_VF (RVV_ERFF_POLY_GT_3_F, vlen),
                               RVV_ERFF_POLY25_3_F, o25, vlen);
      VFLOAT p1 = VFMERGE_VFM (VFMV_VF (RVV_ERFF_POLY_GT_4_F, vlen),
                               RVV_ERFF_POLY25_4_F, o25, vlen);
      VFLOAT p0 = VFMERGE_VFM (VFMV_VF (RVV_ERFF_POLY_GT_5_F, vlen),
                               RVV_ERFF_POLY25_5_F, o25, vlen);
      VFLOAT t = RVV_LIBMVEC_IMPL_NAME (erff_original_polynomial, LMUL)
        (x, x2, x4, p5, p4, p3, p2, p1, p0, vlen);

      VFLOAT c2_hi = VFMERGE_VFM (VFMV_VF (RVV_ERFF_DF_GT_0_0_F, vlen),
                                  RVV_ERFF_DF25_0_0_F, o25, vlen);
      VFLOAT c2_lo = VFMERGE_VFM (VFMV_VF (RVV_ERFF_DF_GT_0_1_F, vlen),
                                  RVV_ERFF_DF25_0_1_F, o25, vlen);
      VFLOAT c1_hi = VFMERGE_VFM (VFMV_VF (RVV_ERFF_DF_GT_1_0_F, vlen),
                                  RVV_ERFF_DF25_1_0_F, o25, vlen);
      VFLOAT c1_lo = VFMERGE_VFM (VFMV_VF (RVV_ERFF_DF_GT_1_1_F, vlen),
                                  RVV_ERFF_DF25_1_1_F, o25, vlen);
      VFLOAT c0_hi = VFMERGE_VFM (VFMV_VF (RVV_ERFF_DF_GT_2_0_F, vlen),
                                  RVV_ERFF_DF25_2_0_F, o25, vlen);
      VFLOAT c0_lo = VFMERGE_VFM (VFMV_VF (RVV_ERFF_DF_GT_2_1_F, vlen),
                                  RVV_ERFF_DF25_2_1_F, o25, vlen);
      RVV_LIBMVEC_IMPL_NAME (erff_original_polynomial_pair, LMUL)
        (x, t, c2_hi, c2_lo, c1_hi, c1_lo, c0_hi, c0_lo,
         &t2_hi, &t2_lo, vlen);
      RVV_DFMUL_VF2_VF
        (t2_hi, t2_lo, x, t2_hi, t2_lo, vlen);

      VFLOAT s2_hi, s2_lo;
      RVV_DFADD_VF_VF2
        (VFMV_VF (1.0f, vlen), t2_hi, t2_lo, s2_hi, s2_lo, vlen);
      RVV_DFSQU_VF2 (s2_hi, s2_lo, s2_hi, s2_lo, vlen);
      RVV_DFSQU_VF2 (s2_hi, s2_lo, s2_hi, s2_lo, vlen);
      RVV_DFSQU_VF2 (s2_hi, s2_lo, s2_hi, s2_lo, vlen);
      RVV_DFSQU_VF2 (s2_hi, s2_lo, s2_hi, s2_lo, vlen);
      RVV_DFREC_VF2_VF2
        (s2_hi, s2_lo, s2_hi, s2_lo, vlen);

      /* Evaluate the source exponential in this range.  */
      VFLOAT exp_hi;
      {
        VFLOAT u = VFMUL_VF (VFADD_VV (t2_hi, t2_lo, vlen),
                             RVV_LN2_INV_F, vlen);
        VINT q = RVV_VFCVT_X_F_RNE (u, vlen);
        VFLOAT q_f = __riscv_vfcvt_f (q, vlen);

        VFLOAT s_hi, s_lo;
        VFLOAT q_l2u = VFMUL_VF (q_f, -RVV_LN2_SPLIT_HI_F, vlen);
        RVV_DFADD2_VF2_VF
          (t2_hi, t2_lo, q_l2u, s_hi, s_lo, vlen);
        VFLOAT q_l2l = VFMUL_VF (q_f, -RVV_LN2_SPLIT_LO_F, vlen);
        RVV_DFADD2_VF2_VF
          (s_hi, s_lo, q_l2l, s_hi, s_lo, vlen);
        RVV_DFNORMALIZE_VF2 (s_hi, s_lo, s_hi, s_lo, vlen);

        u = VFMV_VF (RVV_ERFF_EXP_POLY_0_F, vlen);
        u = VFMADD_VV (u, s_hi,
                       VFMV_VF (RVV_ERFF_EXP_POLY_1_F, vlen), vlen);
        u = VFMADD_VV (u, s_hi,
                       VFMV_VF (RVV_ERFF_EXP_POLY_2_F, vlen), vlen);
        u = VFMADD_VV (u, s_hi,
                       VFMV_VF (RVV_ERFF_EXP_POLY_3_F, vlen), vlen);
        u = VFMADD_VV (u, s_hi,
                       VFMV_VF (RVV_ERFF_EXP_POLY_4_F, vlen), vlen);

        VFLOAT s2_hi, s2_lo;
        RVV_DFSQU_VF2 (s_hi, s_lo, s2_hi, s2_lo, vlen);
        VFLOAT t_hi, t_lo;
        RVV_DFMUL_VF2_VF
          (s2_hi, s2_lo, u, t_hi, t_lo, vlen);
        RVV_DFADD_VF2_VF2
          (s_hi, s_lo, t_hi, t_lo, t_hi, t_lo, vlen);
        RVV_DFADD_VF_VF2
          (VFMV_VF (1.0f, vlen), t_hi, t_lo, t_hi, t_lo, vlen);

        u = VFADD_VV (t_hi, t_lo, vlen);
        /* Apply the source split-exponent scaling in order.  */
        {
          VFLOAT input_x = u;
          VINT input_q = q;

          VINT m = __riscv_vsra (input_q, 31, vlen);
          VINT tmp = __riscv_vadd (m, input_q, vlen);
          tmp = __riscv_vsra (tmp, 6, vlen);
          tmp = __riscv_vsub (tmp, m, vlen);
          m = __riscv_vsll (tmp, 4, vlen);
          input_q = __riscv_vsub (input_q, __riscv_vsll (m, 2, vlen), vlen);

          m = __riscv_vadd (m, EXP_BIAS_F, vlen);
          VBOOL m_positive = __riscv_vmsgt (m, 0, vlen);
          m = __riscv_vmerge (VMVI_VX (0, vlen), m, m_positive, vlen);
          VBOOL m_too_large = __riscv_vmsgt (m, 0xff, vlen);
          m = __riscv_vmerge (m, 0xff, m_too_large, vlen);

          VFLOAT scale = I_AS_F (__riscv_vsll (m, MAN_LEN_F, vlen));
          input_x = VFMUL_VV (input_x, scale, vlen);
          input_x = VFMUL_VV (input_x, scale, vlen);
          input_x = VFMUL_VV (input_x, scale, vlen);
          input_x = VFMUL_VV (input_x, scale, vlen);

          scale = I_AS_F (__riscv_vsll
                          (__riscv_vadd (input_q, EXP_BIAS_F, vlen), MAN_LEN_F, vlen));
          u = VFMUL_VV (input_x, scale, vlen);
        }

        VBOOL underflow = __riscv_vmflt (t2_hi, RVV_EXPF_MIN_INPUT_F, vlen);
        exp_hi = VFMERGE_VFM (u, fp_posZero_f, underflow, vlen);
      }
      t2_hi = VMERGE_VVM_F (exp_hi, s2_hi, o25, vlen);
      t2_lo = VMERGE_VVM_F (VFMV_VF (0.0f, vlen), s2_lo, o25, vlen);
    }

  RVV_DFADD2_VF2_VF_S
    (t2_hi, t2_lo, -1.0f, t2_hi, t2_lo, vlen);

  VBOOL very_small = __riscv_vmflt (x, RVV_ERFF_TINY_THRESHOLD_F, vlen);
  VFLOAT small_hi, small_lo;
  RVV_DFMUL_VF2_VF
    (VFMV_VF (RVV_ERFF_TWO_OVER_SQRT_PI_F, vlen),
     VFMV_VF (RVV_ERFF_TWO_OVER_SQRT_PI_LO_F, vlen),
     x, small_hi, small_lo, vlen);
  t2_hi = VMERGE_VVM_F (t2_hi, small_hi, very_small, vlen);
  t2_lo = VMERGE_VVM_F (t2_lo, small_lo, very_small, vlen);

  VFLOAT z = VFNEG_V (VFADD_VV (t2_hi, t2_lo, vlen), vlen);
  VBOOL ge6 = __riscv_vmfge (x, RVV_ERFF_SATURATION_THRESHOLD_F, vlen);
  z = VFMERGE_VFM (z, fp_posOne_f, ge6, vlen);

  VUINT vclass = __riscv_vfclass (a, vlen);
  VBOOL is_inf;
  IDENTIFY (vclass, class_Inf, is_inf, vlen);
  z = VFMERGE_VFM (z, fp_posOne_f, is_inf, vlen);

  VBOOL eq0 = __riscv_vmfeq (a, 0.0f, vlen);
  z = VFMERGE_VFM (z, fp_posZero_f, eq0, vlen);
  z = __riscv_vfsgnjx (z, a, vlen);

  return z;
}

#undef RVV_ERFF_POLY25_0_F
#undef RVV_ERFF_POLY25_1_F
#undef RVV_ERFF_POLY25_2_F
#undef RVV_ERFF_POLY25_3_F
#undef RVV_ERFF_POLY25_4_F
#undef RVV_ERFF_POLY25_5_F
#undef RVV_ERFF_POLY_GT_0_F
#undef RVV_ERFF_POLY_GT_1_F
#undef RVV_ERFF_POLY_GT_2_F
#undef RVV_ERFF_POLY_GT_3_F
#undef RVV_ERFF_POLY_GT_4_F
#undef RVV_ERFF_POLY_GT_5_F
#undef RVV_ERFF_DF25_0_0_F
#undef RVV_ERFF_DF25_0_1_F
#undef RVV_ERFF_DF25_1_0_F
#undef RVV_ERFF_DF25_1_1_F
#undef RVV_ERFF_DF25_2_0_F
#undef RVV_ERFF_DF25_2_1_F
#undef RVV_ERFF_DF_GT_0_0_F
#undef RVV_ERFF_DF_GT_0_1_F
#undef RVV_ERFF_DF_GT_1_0_F
#undef RVV_ERFF_DF_GT_1_1_F
#undef RVV_ERFF_DF_GT_2_0_F
#undef RVV_ERFF_DF_GT_2_1_F
#undef RVV_ERFF_EXP_POLY_0_F
#undef RVV_ERFF_EXP_POLY_1_F
#undef RVV_ERFF_EXP_POLY_2_F
#undef RVV_ERFF_EXP_POLY_3_F
#undef RVV_ERFF_EXP_POLY_4_F
#undef RVV_ERFF_TWO_OVER_SQRT_PI_F
#undef RVV_ERFF_TWO_OVER_SQRT_PI_LO_F
#undef RVV_ERFF_RANGE_SPLIT_F
#undef RVV_ERFF_SATURATION_THRESHOLD_F

#undef LMUL
#undef SIMDLEN
