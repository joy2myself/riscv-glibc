/* Double-precision vector lgamma function.
   lgamma(x) computes the natural logarithm of the absolute value of the gamma function

   Based on RISC-V Vector Library for Math (rvvlm) implementation.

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

/* Private masked operations and coefficients for this LMUL instance.  */
/* lgamma(x) overflows for |x| >= ~2.56e305 (loggamma > DBL_MAX).  */
#define RVV_LGAMMA_OVERFLOW_X_D 0x1.754d9278b51a7p+1014
#define RVV_LGAMMA_NEG_BND_TO_2_SC_D 0x1p+3
#define RVV_LGAMMA_NEG_3_TO_BND_SC_D 0x1p+4
/* Gamma(x) ~ (x-1)(x-2) * P(t)/Q(t), t = x - (3/2 - 1/8),
   for x in [0.75, 2.25].  Coefficients are in ascending order.  */
#define RVV_LGAMMA_P_LEFT0_I ((int64_t) 0x717ad571ef5dc61)
#define RVV_LGAMMA_P_LEFT1_I ((int64_t) 0x13b685202b6fd6a4)
#define RVV_LGAMMA_P_LEFT2_I ((int64_t) 0x16296a1296488970)
#define RVV_LGAMMA_P_LEFT3_I ((int64_t) 0x19ca4fa8bc759bde)
#define RVV_LGAMMA_P_LEFT4_I ((int64_t) 0x1079dccb79c3089c)
#define RVV_LGAMMA_P_LEFT5_I ((int64_t) 0x16847f57936dc8fb)
#define RVV_LGAMMA_P_LEFT6_I ((int64_t) 0x1d546ec89ba5d14e)
#define RVV_LGAMMA_P_LEFT7_I ((int64_t) 0x1ad0cdf5663cfacf)
#define RVV_LGAMMA_P_LEFT8_I ((int64_t) 0x1f1f571e9999b6c7)
#define RVV_LGAMMA_Q_LEFT0_I ((int64_t) 0x3877618277fdb07)
#define RVV_LGAMMA_Q_LEFT1_I ((int64_t) 0x15e97ae7797617d9)
#define RVV_LGAMMA_Q_LEFT2_I ((int64_t) 0x1c1a630c4311e499)
#define RVV_LGAMMA_Q_LEFT3_I ((int64_t) 0x133731ff844280b6)
#define RVV_LGAMMA_Q_LEFT4_I ((int64_t) 0x1e248b8ebb59488b)
#define RVV_LGAMMA_Q_LEFT5_I ((int64_t) 0x1b1f236d04a448b5)
#define RVV_LGAMMA_Q_LEFT6_I ((int64_t) 0x1a6052955f6252ac)
#define RVV_LGAMMA_Q_LEFT7_I ((int64_t) 0x17e477b664d95b52)
#define RVV_LGAMMA_Q_LEFT8_I ((int64_t) 0x1b97bd09b9b48410)
/* logGamma(x) - log_stirling(x) ~ P(t)/Q(t), t = 1/x,
   for x in [2.25, x_max].  */
#define RVV_LGAMMA_P_LS_CORR0_I ((int64_t) 0x13eb19ce38760e4)
#define RVV_LGAMMA_P_LS_CORR1_I ((int64_t) 0x54ebdd91a33a236)
#define RVV_LGAMMA_P_LS_CORR2_I ((int64_t) 0xf5302c2f3171924)
#define RVV_LGAMMA_P_LS_CORR3_I ((int64_t) 0x17e6ca6c67d42c45)
#define RVV_LGAMMA_P_LS_CORR4_I ((int64_t) 0x18e683b7eb793968)
#define RVV_LGAMMA_P_LS_CORR5_I ((int64_t) 0xe6a7d68df697b37)
#define RVV_LGAMMA_P_LS_CORR6_I ((int64_t) 0x48f07444527e095)
#define RVV_LGAMMA_P_LS_CORR7_I ((int64_t) 0x5ac3ca10d36d7d)
#define RVV_LGAMMA_P_LS_CORR8_I ((int64_t) -0x115718edb07d53)
#define RVV_LGAMMA_Q_LS_CORR0_I ((int64_t) 0x2f8b7a297052f62)
#define RVV_LGAMMA_Q_LS_CORR1_I ((int64_t) 0xc13fa37f8190cf5)
#define RVV_LGAMMA_Q_LS_CORR2_I ((int64_t) 0x222d203fd991122d)
#define RVV_LGAMMA_Q_LS_CORR3_I ((int64_t) 0x32462b6d38e0bfd3)
#define RVV_LGAMMA_Q_LS_CORR4_I ((int64_t) 0x31844bff55d6561a)
#define RVV_LGAMMA_Q_LS_CORR5_I ((int64_t) 0x18c83406788ab40e)
#define RVV_LGAMMA_Q_LS_CORR6_I ((int64_t) 0x643329f595fac69)
#define RVV_LGAMMA_Q_LS_CORR7_I ((int64_t) -0x21b0b1bff373cd)
#define RVV_LGAMMA_Q_LS_CORR8_I ((int64_t) -0xc9c05b696db07)
/* log(sin(pi x)/(pi x)) ~ x^2 poly(x^2).  */
#define RVV_LGAMMA_P_LOGSIN0_I ((int64_t) -0x34a34cc4a60fa863)
#define RVV_LGAMMA_P_LOGSIN1_I ((int64_t) -0x1151322ac7d51d2e)
#define RVV_LGAMMA_P_LOGSIN2_I ((int64_t) -0xada0658820c4e34)
#define RVV_LGAMMA_P_LOGSIN3_I ((int64_t) -0x80859b50a7b1918)
#define RVV_LGAMMA_P_LOGSIN4_I ((int64_t) -0x66807a019daf246)
#define RVV_LGAMMA_P_LOGSIN5_I ((int64_t) -0x555a97e7d8482c8)
#define RVV_LGAMMA_P_LOGSIN6_I ((int64_t) -0x4927ceefdc18f62)
#define RVV_LGAMMA_P_LOGSIN7_I ((int64_t) -0x3fe5862d4e702a2)
#define RVV_LGAMMA_P_LOGSIN8_I ((int64_t) -0x39da522c5099734)
#define RVV_LGAMMA_P_LOGSIN9_I ((int64_t) -0x2cbb6825e3efaad)
#define RVV_LGAMMA_P_LOGSIN10_I ((int64_t) -0x4df815d2f21e674)
#define RVV_LGAMMA_P_LOGSIN11_I ((int64_t) 0x41cf7e791cb446c)
#define RVV_LGAMMA_P_LOGSIN12_I ((int64_t) -0x126ea0159b1a7052)
#define RVV_LGAMMA_P_LOGSIN13_I ((int64_t) 0x155103f2634da2c6)
#define RVV_LGAMMA_P_LOGSIN14_I ((int64_t) -0x13e497482ec6dff4)

#define RVV_LGAMMA_NEG_BND_TO_2_X0_0_D 0x1.3a7fc9600f86cp+1
#define RVV_LGAMMA_NEG_BND_TO_2_X0_1_D 0x1.55f64f98af8dp-55
#define RVV_LGAMMA_NEG_BND_TO_2_X0_2_D 0x1.c4b0cd201366ap-110
#define RVV_LGAMMA_NEG_3_TO_BND_X0_0_D 0x1.5fb410a1bd901p+1
#define RVV_LGAMMA_NEG_3_TO_BND_X0_1_D -0x1.a19a96d2e6f85p-54
#define RVV_LGAMMA_NEG_3_TO_BND_X0_2_D -0x1.140b4ff4b7d6p-108

/* The finite lgamma kernel is evaluated only for lanes selected by the
   importer-owned `lgamma_mask`.  Masked RVV arithmetic has agnostic inactive
   destinations on this toolchain, so every masked result is immediately
   sanitized to +0 before it can feed an unmasked integer conversion or the
   next reduction step.  Active-lane order and operation selection remain the
   source order.  */
#define LGAMMA_MASKED_RESULT(mask, value, vlen)                               \
  VMERGE_VVM_F (VFMV_VF (fp_posZero, (vlen)), (value), (mask), (vlen))
#define LGAMMA_VFADD_VV_M(mask, x, y, vlen)                                   \
  LGAMMA_MASKED_RESULT ((mask), VFADD_VV_M ((mask), (x), (y), (vlen)),        \
                        (vlen))
#define LGAMMA_VFADD_VF_M(mask, x, y, vlen)                                   \
  LGAMMA_MASKED_RESULT ((mask), VFADD_VF_M ((mask), (x), (y), (vlen)),        \
                        (vlen))
#define LGAMMA_VFSUB_VV_M(mask, x, y, vlen)                                   \
  LGAMMA_MASKED_RESULT ((mask), VFSUB_VV_M ((mask), (x), (y), (vlen)),        \
                        (vlen))
#define LGAMMA_VFSUB_VF_M(mask, x, y, vlen)                                   \
  LGAMMA_MASKED_RESULT ((mask), VFSUB_VF_M ((mask), (x), (y), (vlen)),        \
                        (vlen))
#define LGAMMA_VFMUL_VV_M(mask, x, y, vlen)                                   \
  LGAMMA_MASKED_RESULT ((mask), VFMUL_VV_M ((mask), (x), (y), (vlen)),        \
                        (vlen))
#define LGAMMA_VFMUL_VF_M(mask, x, y, vlen)                                   \
  LGAMMA_MASKED_RESULT ((mask), VFMUL_VF_M ((mask), (x), (y), (vlen)),        \
                        (vlen))
#define LGAMMA_VFMSUB_VV_M(mask, x, y, z, vlen)                               \
  LGAMMA_MASKED_RESULT ((mask), VFMSUB_VV_M ((mask), (x), (y), (z), (vlen)),  \
                        (vlen))
#define LGAMMA_VFMSUB_VF_M(mask, x, y, z, vlen)                               \
  LGAMMA_MASKED_RESULT ((mask), VFMSUB_VF_M ((mask), (x), (y), (z), (vlen)),  \
                        (vlen))
#define LGAMMA_VFMACC_VV_M(mask, x, y, z, vlen)                               \
  LGAMMA_MASKED_RESULT ((mask), VFMACC_VV_M ((mask), (x), (y), (z), (vlen)),  \
                        (vlen))
#define LGAMMA_VFMACC_VF_M(mask, x, y, z, vlen)                               \
  LGAMMA_MASKED_RESULT ((mask), VFMACC_VF_M ((mask), (x), (y), (z), (vlen)),  \
                        (vlen))
#define LGAMMA_VFNMSUB_VV_M(mask, x, y, z, vlen)                              \
  LGAMMA_MASKED_RESULT ((mask), VFNMSUB_VV_M ((mask), (x), (y), (z), (vlen)), \
                        (vlen))
#define LGAMMA_VFNMSAC_VV_M(mask, x, y, z, vlen)                              \
  LGAMMA_MASKED_RESULT ((mask), VFNMSAC_VV_M ((mask), (x), (y), (z), (vlen)), \
                        (vlen))
#define LGAMMA_VFRDIV_VF_M(mask, x, y, vlen)                                  \
  LGAMMA_MASKED_RESULT ((mask), VFRDIV_VF_M ((mask), (x), (y), (vlen)),       \
                        (vlen))

#define LGAMMA_VFADD(x, y, vlen)                                              \
  LGAMMA_VFADD_VV_M (lgamma_mask, (x), (y), (vlen))
#define LGAMMA_VFSUB(x, y, vlen)                                              \
  LGAMMA_VFSUB_VV_M (lgamma_mask, (x), (y), (vlen))
#define LGAMMA_VFMUL(x, y, vlen)                                              \
  LGAMMA_VFMUL_VV_M (lgamma_mask, (x), (y), (vlen))
#define LGAMMA_VFMUL_VF(x, y, vlen)                                           \
  LGAMMA_VFMUL_VF_M (lgamma_mask, (x), (y), (vlen))

#define LGAMMA_PROD_X2Y2_M(mask, x_hi, x_lo, y_hi, y_lo, prod_hi, prod_lo,    \
                           vlen)                                              \
  do                                                                          \
    {                                                                         \
      (prod_hi) = LGAMMA_VFMUL_VV_M ((mask), (x_hi), (y_hi), (vlen));         \
      (prod_lo) = LGAMMA_VFMSUB_VV_M ((mask), (x_hi), (y_hi), (prod_hi),      \
                                      (vlen));                                \
      (prod_lo) = LGAMMA_VFMACC_VV_M ((mask), (prod_lo), (x_hi), (y_lo),      \
                                      (vlen));                                \
      (prod_lo) = LGAMMA_VFMACC_VV_M ((mask), (prod_lo), (x_lo), (y_hi),      \
                                      (vlen));                                \
    }                                                                         \
  while (0)

#define LGAMMA_KNUTH2SUM_M(mask, x, y, sum_hi, sum_lo, vlen)                  \
  do                                                                          \
    {                                                                         \
      (sum_hi) = LGAMMA_VFADD_VV_M ((mask), (x), (y), (vlen));                \
      VFLOAT _x_hat = LGAMMA_VFSUB_VV_M ((mask), (sum_hi), (y), (vlen));      \
      VFLOAT _y_hat = LGAMMA_VFSUB_VV_M ((mask), (sum_hi), _x_hat, (vlen));   \
      (sum_lo) = LGAMMA_VFADD_VV_M                                            \
        ((mask), LGAMMA_VFSUB_VV_M ((mask), (x), _x_hat, (vlen)),             \
         LGAMMA_VFSUB_VV_M ((mask), (y), _y_hat, (vlen)), (vlen));            \
    }                                                                         \
  while (0)

#define LGAMMA_FAST2SUM_M(mask, x, y, sum_hi, sum_lo, vlen)                   \
  do                                                                          \
    {                                                                         \
      (sum_hi) = LGAMMA_VFADD_VV_M ((mask), (x), (y), (vlen));                \
      (sum_lo) = LGAMMA_VFADD_VV_M                                            \
        ((mask), LGAMMA_VFSUB_VV_M ((mask), (x), (sum_hi), (vlen)), (y),      \
         (vlen));                                                             \
    }                                                                         \
  while (0)

/* The logarithm and rational kernels use normal finite denominators.  A
   seven-bit seed and three FMA refinements leave the reciprocal accurate
   enough for the split quotient's residual correction.  Inactive lanes stay
   zero and do not take part in floating-point arithmetic.  */
#define LGAMMA_RECIP_M(mask, denom, recip, vlen)                             \
  do                                                                        \
    {                                                                       \
      (recip) = LGAMMA_MASKED_RESULT                                         \
        ((mask), VFREC7_M ((mask), (denom), (vlen)), (vlen));                 \
      for (int _step = 0; _step < 3; _step++)                                \
        {                                                                   \
          VFLOAT _error = LGAMMA_VFNMSAC_VV_M                               \
            ((mask), VFMV_VF (fp_posOne, (vlen)), (recip), (denom), (vlen)); \
          (recip) = LGAMMA_VFMACC_VV_M                                       \
            ((mask), (recip), (recip), _error, (vlen));                       \
        }                                                                   \
    }                                                                       \
  while (0)

#define LGAMMA_ACC_DIV2_N2D2_M(mask, numer, delta_n, denom, delta_d, q_hi,    \
                               q_lo, vlen)                                    \
  do                                                                          \
    {                                                                         \
      VFLOAT _recip;                                                          \
      VFLOAT _q;                                                              \
      LGAMMA_RECIP_M ((mask), (denom), _recip, (vlen));                      \
      (q_hi) = LGAMMA_VFMUL_VV_M ((mask), (numer), _recip, (vlen));           \
      _q = LGAMMA_VFNMSUB_VV_M ((mask), (q_hi), (denom), (numer), (vlen));    \
      _q = LGAMMA_VFNMSAC_VV_M ((mask), _q, (q_hi), (delta_d), (vlen));       \
      _q = LGAMMA_VFADD_VV_M ((mask), _q, (delta_n), (vlen));                 \
      (q_lo) = LGAMMA_VFMUL_VV_M ((mask), _q, _recip, (vlen));                \
    }                                                                         \
  while (0)

/* Compute log(x/e) or log(x) to 2^(-65) absolute accuracy.
   log(x) - c, c is 1 or 0; x > 0.  The fixed-point log coefficients are
   shared with tgamma in v_math.h.  */
#define LGAMMA_LOG(x_hi, x_lo, c, y_hi, y_lo, vlen)                             \
  do                                                                            \
    {                                                                           \
      /* need x_hi, x_lo as input */                                            \
      VFLOAT x_in_hi = (x_hi);                                                  \
      VFLOAT x_in_lo = (x_lo);                                                  \
      VINT n_adjust = VMVI_VX (0, (vlen));                                      \
      VBOOL x_tiny = __riscv_vmflt (x_in_hi, 0x1.0p-1020, (vlen));              \
      if (__riscv_vcpop (x_tiny, (vlen)) > 0)                                   \
        {                                                                       \
          VBOOL x_tiny_active = __riscv_vmand                                   \
            (lgamma_mask, x_tiny, (vlen));                                      \
          VFLOAT x_adjust = LGAMMA_VFMUL_VF_M                                   \
            (x_tiny_active, x_in_hi, 0x1.0p60, (vlen));                         \
          x_in_hi = __riscv_vmerge (x_in_hi, x_adjust, x_tiny, (vlen));         \
          x_adjust = LGAMMA_VFMUL_VF_M                                          \
            (x_tiny_active, x_in_lo, 0x1.0p60, (vlen));                         \
          x_in_lo = __riscv_vmerge (x_in_lo, x_adjust, x_tiny, (vlen));         \
          n_adjust = __riscv_vmerge (n_adjust, 60, x_tiny, (vlen));             \
        }                                                                       \
      VINT n = __riscv_vadd (                                                   \
          __riscv_vsra (F_AS_I (x_in_hi), MAN_LEN - 8, (vlen)), 0x96, vlen);    \
      n = __riscv_vsub (__riscv_vsra (n, 8, vlen), EXP_BIAS, vlen);             \
      VFLOAT scale = I_AS_F (                                                   \
          __riscv_vsll (__riscv_vrsub (n, EXP_BIAS, (vlen)), MAN_LEN, (vlen))); \
      x_in_hi = LGAMMA_VFMUL (x_in_hi, scale, (vlen));                          \
      x_in_lo = LGAMMA_VFMUL (x_in_lo, scale, (vlen));                          \
      n = __riscv_vsub (n, n_adjust, (vlen));                                   \
      /* x is scaled, and log(x) is 2 atanh(w/2); w = 2(x-1)/(x+1) */           \
                                                                                \
      VFLOAT numer, denom, denom_delta;                                         \
      numer = LGAMMA_VFSUB_VF_M (lgamma_mask, x_in_hi, fp_posOne, (vlen));      \
      denom = LGAMMA_VFADD_VF_M (lgamma_mask, x_in_hi, fp_posOne, (vlen));      \
      denom_delta                                                               \
          = LGAMMA_VFADD_VV_M (lgamma_mask,                                     \
              __riscv_vfrsub (denom, fp_posOne, (vlen)), x_in_hi, (vlen));      \
      denom_delta = LGAMMA_VFADD (denom_delta, x_in_lo, (vlen));                \
      VFLOAT w_hi, w_lo;                                                        \
      LGAMMA_ACC_DIV2_N2D2_M (lgamma_mask, numer, x_in_lo, denom,               \
                              denom_delta, w_hi, w_lo, vlen);                   \
      /* w_hi + w_lo is at this point (x-1)/(x+1) */                            \
      /* Next get 2(x-1)/(x+1) in Q64 fixed point */                            \
      VINT W = __riscv_vfcvt_x                                                  \
        (LGAMMA_VFMUL_VF (w_hi, 0x1.0p65, (vlen)), (vlen));                     \
      W = __riscv_vadd (                                                        \
          W, __riscv_vfcvt_x (LGAMMA_VFMUL_VF (w_lo, 0x1.0p65, (vlen)),         \
                              (vlen)),                                          \
          (vlen));                                                              \
      /* W is in Q64 because W is 2(x-1)/(x+1) */                               \
                                                                                \
      n = VMERGE_VVM_I (VMVI_VX (0, (vlen)), n, lgamma_mask, (vlen));           \
      VFLOAT n_flt = __riscv_vfcvt_f (n, (vlen));                               \
      VINT W2 = __riscv_vsmul (W, W, 1, (vlen)); /* Q65 */                      \
                                                                                \
      VINT P_right, P_left, W8;                                                 \
      P_right = PSTEP_I_SRA (RVV_GAMMA_LOG_P6_I, RVV_GAMMA_LOG_P7_I, 4, W2,     \
        (vlen));                                                                \
      P_right = PSTEP_I_SRA (RVV_GAMMA_LOG_P5_I, W2, 4, P_right, (vlen));       \
      P_right = PSTEP_I_SRA (RVV_GAMMA_LOG_P4_I, W2, 4, P_right, (vlen));       \
      /* P_right in Q76 */                                                      \
      P_left = PSTEP_I_SRA (RVV_GAMMA_LOG_P2_I, RVV_GAMMA_LOG_P3_I, 5, W2,      \
        (vlen));                                                                \
      P_left = PSTEP_I_SRA (RVV_GAMMA_LOG_P1_I, W2, 4, P_left, (vlen));         \
      P_left = PSTEP_I_SRA (RVV_GAMMA_LOG_P0_I, W2, 5, P_left, (vlen));         \
      /* P_left in Q66 */                                                       \
      W8 = __riscv_vsmul (W2, W2, 1, (vlen));           /* Q67 */               \
      W8 = __riscv_vsmul (W8, W8, 1, (vlen));           /* Q71 */               \
      P_right = __riscv_vsmul (P_right, W8, 1, (vlen)); /* Q84 */               \
      P_right = __riscv_vsra (P_right, 18, (vlen));     /* Q66 */               \
      P_left = __riscv_vadd (P_left, P_right, (vlen));  /* Q66 */               \
                                                                                \
      VINT W3 = __riscv_vsmul (W2, W, 1, (vlen));     /* Q66 */                 \
      P_left = __riscv_vsmul (P_left, W3, 1, (vlen)); /* Q69 */                 \
      P_left = VMERGE_VVM_I (VMVI_VX (0, (vlen)), P_left, lgamma_mask,          \
                             (vlen));                                           \
      VFLOAT poly_hi = __riscv_vfcvt_f (P_left, (vlen));                        \
      P_left = __riscv_vsub (P_left, __riscv_vfcvt_x (poly_hi, (vlen)),         \
        (vlen));                                                                \
      VFLOAT poly_lo = __riscv_vfcvt_f (P_left, (vlen));                        \
      poly_hi = LGAMMA_VFMUL_VF (poly_hi, 0x1.0p-69, (vlen));                   \
      poly_lo = LGAMMA_VFMUL_VF (poly_lo, 0x1.0p-69, (vlen));                   \
                                                                                \
      /* n*log(2) - c + w + poly is the desired result */                       \
      VFLOAT A, B;                                                              \
      A = LGAMMA_VFMUL_VF (n_flt, RVV_LOG2_HI_D, (vlen)); /* exact */           \
      A = LGAMMA_VFSUB (A, (c), (vlen)); /* exact due to A's range */           \
      w_hi = LGAMMA_VFADD (w_hi, w_hi, (vlen));                                 \
      w_lo = LGAMMA_VFADD (w_lo, w_lo, (vlen));                                 \
      LGAMMA_FAST2SUM_M (lgamma_mask, A, w_hi, B, (y_lo), (vlen));              \
      w_lo = LGAMMA_VFADD ((y_lo), w_lo, (vlen));                               \
      w_lo = LGAMMA_VFMACC_VF_M (lgamma_mask, w_lo, RVV_LOG2_LO_D, n_flt,       \
                                 (vlen));                                       \
      poly_lo = LGAMMA_VFADD (poly_lo, w_lo, (vlen));                           \
      LGAMMA_FAST2SUM_M (lgamma_mask, B, poly_hi, (y_hi), (y_lo), (vlen));      \
      (y_lo) = LGAMMA_VFADD ((y_lo), poly_lo, (vlen));                          \
    }                                                                           \
  while (0)

/* This helper is instantiated once per importer LMUL.  Keeping the vector
   types in the generated name avoids reusing the m1 signature for m2/m4/m8.  */
static inline void
RVV_LIBMVEC_IMPL_NAME (lgamma_zero_apply, LMUL)
  (VFLOAT sx, VBOOL mask, double root_hi, double root_lo1, double root_lo2,
   const double c[][2], int c_len, double sc,
   VFLOAT *out_hi, VFLOAT *out_lo, size_t vlen)
{
  if (__riscv_vcpop (mask, vlen) == 0)
    return;
  VFLOAT z_hi = VFMV_VF (fp_posZero, vlen);
  VFLOAT z_lo = VFMV_VF (fp_posZero, vlen);
  VFLOAT x0_hi = VFMV_VF (root_hi, vlen);
  VFLOAT x0_lo1 = VFMV_VF (root_lo1, vlen);
  VFLOAT x0_lo2 = VFMV_VF (root_lo2, vlen);
  z_hi = VFADD_VV_M (mask, sx, x0_hi, vlen);
  VFLOAT x_hat = VFSUB_VV_M (mask, z_hi, x0_hi, vlen);
  VFLOAT y_hat = VFSUB_VV_M (mask, z_hi, x_hat, vlen);
  VFLOAT x_delta = VFSUB_VV_M (mask, sx, x_hat, vlen);
  VFLOAT y_delta = VFSUB_VV_M (mask, x0_hi, y_hat, vlen);
  z_lo = VFADD_VV_M (mask, x_delta, y_delta, vlen);
  z_lo = VFADD_VV_M (mask, z_lo, x0_lo1, vlen);
  z_lo = VFADD_VV_M (mask, z_lo, x0_lo2, vlen);

  VFLOAT scv = VFMV_VF (sc, vlen);
  VFLOAT sh = VFMUL_VV_M (mask, z_hi, scv, vlen);
  VFLOAT sl = VFMUL_VV_M (mask, z_lo, scv, vlen);

  VFLOAT ph = VFMV_VF (c[c_len - 1][0], vlen);
  VFLOAT pl = VFMV_VF (c[c_len - 1][1], vlen);
  for (int i = c_len - 2; i >= 0; --i)
    {
      VFLOAT prod_hi, prod_lo;
      prod_hi = VFMUL_VV_M (mask, sh, ph, vlen);
      prod_lo = VFMSUB_VV_M (mask, sh, ph, prod_hi, vlen);
      prod_lo = VFMACC_VV_M (mask, prod_lo, sh, pl, vlen);
      prod_lo = VFMACC_VV_M (mask, prod_lo, sl, ph, vlen);
      VFLOAT ch = VFMV_VF (c[i][0], vlen);
      VFLOAT cl = VFMV_VF (c[i][1], vlen);
      VFLOAT sum_hi = VFADD_VV_M (mask, prod_hi, ch, vlen);
      x_hat = VFSUB_VV_M (mask, sum_hi, ch, vlen);
      y_hat = VFSUB_VV_M (mask, sum_hi, x_hat, vlen);
      x_delta = VFSUB_VV_M (mask, prod_hi, x_hat, vlen);
      y_delta = VFSUB_VV_M (mask, ch, y_hat, vlen);
      VFLOAT sum_lo = VFADD_VV_M (mask, x_delta, y_delta, vlen);
      sum_lo = VFADD_VV_M (mask, sum_lo, prod_lo, vlen);
      sum_lo = VFADD_VV_M (mask, sum_lo, cl, vlen);
      ph = sum_hi;
      pl = sum_lo;
    }

  VFLOAT lgamma_zero_hi = VFMUL_VV_M (mask, z_hi, ph, vlen);
  VFLOAT lgamma_zero_lo = VFMSUB_VV_M (mask, z_hi, ph,
                                       lgamma_zero_hi, vlen);
  lgamma_zero_lo = VFMACC_VV_M (mask, lgamma_zero_lo, z_hi, pl, vlen);
  lgamma_zero_lo = VFMACC_VV_M (mask, lgamma_zero_lo, z_lo, ph, vlen);
  *out_hi = __riscv_vmerge (*out_hi, lgamma_zero_hi, mask, vlen);
  *out_lo = __riscv_vmerge (*out_lo, lgamma_zero_lo, mask, vlen);
}

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx, vx_orig, vy, vy_special;
  VBOOL special_args;
  VFLOAT zero;
  VINT expo_adj;
  const struct v_lgamma_data *data = ptr_barrier (&__v_lgamma_data);
  VBOOL lgamma_mask;

  SET_ROUNDTONEAREST;

  vx = x;
  vx_orig = x;
  zero = VFMV_VF (fp_posZero, vlen);
  vy_special = VFMV_VF (fp_posZero, vlen);

  /* Classify special lanes up front, following the log/logf skeleton style:
     NaN propagates, +/-Inf and poles map to +Inf with the expected flags,
     tiny nonzero inputs take the -log(|x|) path, and very large finite inputs
     overflow directly to +Inf.  */
  VUINT vclass = __riscv_vfclass (vx_orig, vlen);
  VUINT expo_x
    = __riscv_vand (__riscv_vsrl (F_AS_U (vx_orig), MAN_LEN, vlen), 0x7FF,
                    vlen);
  VFLOAT ax = __riscv_vfabs (vx_orig, vlen);
  VBOOL x_small = __riscv_vmsltu (expo_x, EXP_BIAS - 60, vlen);
  VBOOL x_inf_nan = __riscv_vmseq (expo_x, 0x7FF, vlen);
  VFLOAT ax_cmp = __riscv_vfmerge (ax, fp_posZero, x_inf_nan, vlen);
  VFLOAT x_sign_cmp = __riscv_vfmerge (vx_orig, fp_posZero, x_inf_nan,
                                       vlen);
  VBOOL x_large = __riscv_vmfge (ax_cmp, RVV_LGAMMA_OVERFLOW_X_D, vlen);
  VBOOL x_neg = __riscv_vmflt (x_sign_cmp, fp_posZero, vlen);
  VBOOL x_neg_finite = __riscv_vmandn (x_neg, x_inf_nan, vlen);
  VBOOL x_neg_huge_int = __riscv_vmand (x_neg_finite,
                                        __riscv_vmfge (ax_cmp, 0x1.0p+52,
                                                       vlen),
                                        vlen);
  VBOOL x_neg_small = __riscv_vmandn (x_neg_finite, x_neg_huge_int, vlen);
  VFLOAT ax_int_input
      = VMERGE_VVM_F (VFMV_VF (fp_posZero, vlen), ax, x_neg_small, vlen);
  VINT ax_int = __riscv_vfcvt_x (ax_int_input, vlen);
  VFLOAT ax_roundtrip = __riscv_vfcvt_f (ax_int, vlen);
  VBOOL x_neg_small_int = __riscv_vmand (x_neg_small,
                                         __riscv_vmfeq (ax_int_input,
                                                        ax_roundtrip, vlen),
                                         vlen);
  VBOOL x_neg_int = __riscv_vmor (x_neg_huge_int, x_neg_small_int, vlen);
  VBOOL x_front_special = __riscv_vmor (x_small, x_inf_nan, vlen);
  special_args = __riscv_vmor (x_front_special, x_large, vlen);
  special_args = __riscv_vmor (special_args, x_neg_int, vlen);
  UINT nb_special_args = __riscv_vcpop (special_args, vlen);

  if (nb_special_args > 0)
    {
      VBOOL x_inf;
      IDENTIFY (vclass, class_Inf, x_inf, vlen);
      vx = __riscv_vfmerge (vx, fp_posInf, x_inf, vlen);

      VBOOL x_zero;
      IDENTIFY (vclass, class_Zero, x_zero, vlen);
      vx = __riscv_vfmerge (vx, fp_posZero, x_zero, vlen);

      VFLOAT y_tmp = vx;
      VFLOAT y_0 = __riscv_vfrec7 (x_zero, vx, vlen);
      y_tmp = __riscv_vmerge (y_tmp, y_0, x_zero, vlen);
      VFLOAT vy_front = VFADD_VV_M (x_front_special, vx, y_tmp, vlen);
      vy_special = __riscv_vmerge (vy_special, vy_front, x_front_special,
                                   vlen);

      VBOOL x_small_nonzero
        = __riscv_vmandn (x_small, __riscv_vmfeq (vx, fp_posZero, vlen), vlen);
      if (__riscv_vcpop (x_small_nonzero, vlen) > 0)
        {
          VFLOAT x_tmp = VFMV_VF (fp_posOne, vlen);
          x_tmp = __riscv_vmerge (x_tmp, vx, x_small_nonzero, vlen);
          x_tmp = __riscv_vfsgnj (x_tmp, fp_posOne, vlen);
          VFLOAT y_hi, y_lo;
          lgamma_mask = x_small_nonzero;
          LGAMMA_LOG (x_tmp, zero, zero, y_hi, y_lo, vlen);
          y_hi = LGAMMA_VFADD_VV_M (x_small_nonzero, y_hi, y_lo, vlen);
          y_hi = __riscv_vfsgnj (y_hi, fp_posOne, vlen);
          vy_special = __riscv_vmerge (vy_special, y_hi, x_small_nonzero,
                                       vlen);
        }

      /* Positive finite overflow must raise overflow.  Negative
         inputs this large are integer poles, handled separately below.  */
      VBOOL positive_overflow = __riscv_vmandn (x_large, x_neg, vlen);
      VFLOAT overflow_result = __riscv_vfmul
        (positive_overflow, VFMV_VF (0x1.0p1023, vlen), 2.0, vlen);
      vy_special = __riscv_vmerge
        (vy_special, overflow_result, positive_overflow, vlen);
      VFLOAT y_neg_int = __riscv_vfrec7 (x_neg_int, zero, vlen);
      vy_special = __riscv_vmerge (vy_special, y_neg_int, x_neg_int, vlen);
      vx = __riscv_vfmerge (vx, fp_posOne, special_args, vlen);
    }

  lgamma_mask = __riscv_vmnot (special_args, vlen);

  /* Work with the absolute value, sign handled later for negative inputs. */
  vx = __riscv_vfabs (vx, vlen);
  VFLOAT vx_cmp = __riscv_vfmerge (vx_orig, fp_posZero, special_args, vlen);
  VBOOL x_lt_0 = __riscv_vmflt (vx_cmp, fp_posZero, vlen);
  x_lt_0 = __riscv_vmandn (x_lt_0, special_args, vlen);

  VBOOL x_lt_225 = __riscv_vmflt (vx, 0x1.2p+1, vlen);
  VFLOAT c = VFMV_VF (fp_posOne, vlen);
  c = __riscv_vfmerge (c, fp_posZero, x_lt_225, vlen);

  VFLOAT logx_hi, logx_lo;
  LGAMMA_LOG (vx, zero, c, logx_hi, logx_lo, vlen);

  VFLOAT y_left_hi = VFMV_VF (fp_posZero, vlen);
  VFLOAT y_left_lo = VFMV_VF (fp_posZero, vlen);
  if (__riscv_vcpop (x_lt_225, vlen) > 0)
    {
      /* For x in [0.75, 2.25], use the rational approximation.
         For x < 0.75, use gamma(x) = gamma(x+1)/x.  */
      VFLOAT vx_tmp = VFMV_VF (0x1.0p0, vlen);
      vx_tmp = __riscv_vmerge (vx_tmp, vx, x_lt_225, vlen);
      {
        VBOOL x_lt_75 = __riscv_vmflt (vx_tmp, 0x1.8p-1, vlen);
        VFLOAT c = VFMV_VF (0x1.6p63, vlen);
        c = __riscv_vfmerge (c, 0x1.8p61, x_lt_75, vlen);
        VFLOAT rt1 = VFMV_VF (0x1.0p0, vlen);
        VFLOAT rt2 = VFMV_VF (0x1.0p1, vlen);
        rt1 = __riscv_vfmerge (rt1, fp_posZero, x_lt_75, vlen);
        rt2 = __riscv_vfmerge (rt2, fp_posOne, x_lt_75, vlen);
        VFLOAT t_hi = LGAMMA_VFMSUB_VF_M
          (lgamma_mask, vx_tmp, 0x1.0p63, c, vlen);
        VFLOAT t_lo = LGAMMA_VFADD (t_hi, c, vlen);
        t_lo = LGAMMA_VFMSUB_VF_M (lgamma_mask, vx_tmp, 0x1.0p63, t_lo,
                                   vlen);
        VFLOAT fact1 = LGAMMA_VFSUB (vx_tmp, rt1, vlen);
        VINT T = __riscv_vfcvt_x (t_hi, vlen);
        T = __riscv_vadd (T, __riscv_vfcvt_x (t_lo, vlen), vlen);
        VFLOAT fact2_hi = LGAMMA_VFSUB (vx_tmp, rt2, vlen);
        VFLOAT fact2_lo = LGAMMA_VFADD (fact2_hi, rt2, vlen);
        fact2_lo = LGAMMA_VFSUB (vx_tmp, fact2_lo, vlen);
        VFLOAT fact_hi, fact_lo;
        /* Keep the residual while multiplying fact1 by the split fact2.  */
        fact_hi = LGAMMA_VFMUL_VV_M (lgamma_mask, fact1, fact2_hi, vlen);
        fact_lo = LGAMMA_VFMSUB_VV_M (lgamma_mask, fact1, fact2_hi, fact_hi,
                                      vlen);
        fact_lo = LGAMMA_VFMACC_VV_M (lgamma_mask, fact_lo, fact1, fact2_lo,
                                      vlen);
        VINT P = PSTEP_I_SRA (RVV_LGAMMA_P_LEFT7_I, RVV_LGAMMA_P_LEFT8_I, 9,
          T, vlen);
        P = PSTEP_I_SRA (RVV_LGAMMA_P_LEFT6_I, T, 5, P, vlen);
        P = PSTEP_I_SRA (RVV_LGAMMA_P_LEFT5_I, T, 4, P, vlen);
        P = PSTEP_I_SRA (RVV_LGAMMA_P_LEFT4_I, T, 3, P, vlen);
        P = PSTEP_I_SRA (RVV_LGAMMA_P_LEFT3_I, T, 1, P, vlen);
        P = PSTEP_I_SRA (RVV_LGAMMA_P_LEFT2_I, T, 1, P, vlen);
        P = PSTEP_I (RVV_LGAMMA_P_LEFT1_I, T, P, vlen);
        P = PSTEP_I (RVV_LGAMMA_P_LEFT0_I, T, P, vlen);
        VINT Q = PSTEP_I_SRA (RVV_LGAMMA_Q_LEFT7_I, RVV_LGAMMA_Q_LEFT8_I, 6,
          T, vlen);
        Q = PSTEP_I_SRA (RVV_LGAMMA_Q_LEFT6_I, T, 4, Q, vlen);
        Q = PSTEP_I_SRA (RVV_LGAMMA_Q_LEFT5_I, T, 3, Q, vlen);
        Q = PSTEP_I_SRA (RVV_LGAMMA_Q_LEFT4_I, T, 2, Q, vlen);
        Q = PSTEP_I_SRA (RVV_LGAMMA_Q_LEFT3_I, T, 2, Q, vlen);
        Q = PSTEP_I (RVV_LGAMMA_Q_LEFT1_I, T, PSTEP_I (RVV_LGAMMA_Q_LEFT2_I,
          T, Q, vlen), vlen);
        Q = PSTEP_I_SRA (RVV_LGAMMA_Q_LEFT0_I, T, 1, Q, vlen);
        /* P is in Q69 and Q is in Q67 */
        P = VMERGE_VVM_I (VMVI_VX (0, vlen), P, lgamma_mask, vlen);
        Q = VMERGE_VVM_I (VMVI_VX (0, vlen), Q, lgamma_mask, vlen);
        VFLOAT p_hi = __riscv_vfcvt_f (P, vlen);
        VFLOAT p_lo = __riscv_vfcvt_f (
            __riscv_vsub (P, __riscv_vfcvt_x (p_hi, vlen), vlen), vlen);
        VFLOAT q_hi = __riscv_vfcvt_f (Q, vlen);
        VFLOAT q_lo = __riscv_vfcvt_f (
            __riscv_vsub (Q, __riscv_vfcvt_x (q_hi, vlen), vlen), vlen);
        VFLOAT z_hi, z_lo;
        /* Divide the split numerator by the split denominator.  */
        VFLOAT q_residual;
        VFLOAT reciprocal;
        LGAMMA_RECIP_M (lgamma_mask, q_hi, reciprocal, vlen);
        z_hi = LGAMMA_VFMUL (p_hi, reciprocal, vlen);
        q_residual = LGAMMA_VFNMSUB_VV_M (lgamma_mask, z_hi, q_hi, p_hi,
                                          vlen);
        q_residual = LGAMMA_VFNMSAC_VV_M (lgamma_mask, q_residual, z_hi, q_lo,
                                          vlen);
        q_residual = LGAMMA_VFADD_VV_M (lgamma_mask, q_residual, p_lo, vlen);
        z_lo = LGAMMA_VFMUL (q_residual, reciprocal, vlen);
        z_hi = LGAMMA_VFMUL_VF (z_hi, 0x1.0p-2, vlen);
        z_lo = LGAMMA_VFMUL_VF (z_lo, 0x1.0p-2, vlen);
        LGAMMA_PROD_X2Y2_M (lgamma_mask, z_hi, z_lo, fact_hi, fact_lo,
                            y_left_hi, y_left_lo, vlen);
        /* if original input is in (0, 3/4), need to add -log(x) */
        VFLOAT A = VFMV_VF (fp_posZero, vlen);
        VFLOAT a = VFMV_VF (fp_posZero, vlen);
        A = __riscv_vmerge (A, logx_hi, x_lt_75, vlen);
        a = __riscv_vmerge (a, logx_lo, x_lt_75, vlen);
        /* y_hi + y_lo - (A + a), A is either 0 or dominates */
        z_hi = LGAMMA_VFSUB (y_left_hi, A, vlen);
        z_lo = LGAMMA_VFADD (z_hi, A, vlen);
        z_lo = LGAMMA_VFSUB (y_left_hi, z_lo, vlen);
        y_left_lo = LGAMMA_VFADD (y_left_lo, z_lo, vlen);
        y_left_lo = LGAMMA_VFSUB (y_left_lo, a, vlen);
        y_left_hi = z_hi;
      }
    }

  VFLOAT stir_hi, stir_lo;
  VFLOAT stir_corr_hi, stir_corr_lo;
  expo_adj = VMVI_VX (0, vlen);
  /* Stirling main term: (x - 1/2) * (log(x) - 1).  */
  {
    VFLOAT x_in = vx;
    VBOOL adjust_x = __riscv_vmfge (x_in, 0x1.0p+200, vlen);
    expo_adj = __riscv_vmerge (expo_adj, 100, adjust_x, vlen);
    VINT m = __riscv_vrsub (expo_adj, EXP_BIAS, vlen);
    VFLOAT scale = I_AS_F (__riscv_vsll (m, MAN_LEN, vlen));
    x_in = LGAMMA_VFMUL (x_in, scale, vlen);
    VFLOAT w_hi, w_lo;
    w_hi = LGAMMA_VFSUB_VF_M (lgamma_mask, x_in, 0x1.0p-1, vlen);
    w_lo = LGAMMA_VFSUB (x_in, w_hi, vlen);
    w_lo = LGAMMA_VFSUB_VF_M (lgamma_mask, w_lo, 0x1.0p-1, vlen);
    LGAMMA_PROD_X2Y2_M (lgamma_mask, w_hi, w_lo, logx_hi, logx_lo,
                        stir_hi, stir_lo, vlen);
  }
  /* Rational correction to the Stirling main term.  */
  {
    /* The rational correction is selected only for x >= 2.25.
       Smaller lanes use y_left; 1/x in Q63 is out of range at x <= 1.  */
    VFLOAT x_in = __riscv_vfmax (vx, 0x1.2p1, vlen);
    x_in = __riscv_vfmin (x_in, 0x1.0p80, vlen);
    VFLOAT z_hi;
    LGAMMA_RECIP_M (lgamma_mask, x_in, z_hi, vlen);
    VFLOAT z_lo = VFMV_VF (fp_posOne, vlen);
    z_lo = LGAMMA_VFNMSUB_VV_M (lgamma_mask, x_in, z_hi, z_lo, vlen);
    z_lo = LGAMMA_VFMUL (z_hi, z_lo, vlen);
    z_hi = LGAMMA_VFMUL_VF (z_hi, 0x1.0p63, vlen);
    z_lo = LGAMMA_VFMUL_VF (z_lo, 0x1.0p63, vlen);
    VINT R = __riscv_vfcvt_x (z_hi, vlen);
    R = __riscv_vadd (R, __riscv_vfcvt_x (z_lo, vlen), vlen);
    VINT P_SC, Q_SC;
    /* R is 1/x in Q63 */
    P_SC = PSTEP_I (
        RVV_LGAMMA_P_LS_CORR4_I, R,
        PSTEP_I (RVV_LGAMMA_P_LS_CORR5_I, R,
                 PSTEP_I (RVV_LGAMMA_P_LS_CORR6_I, R,
                          PSTEP_I (RVV_LGAMMA_P_LS_CORR7_I,
                            RVV_LGAMMA_P_LS_CORR8_I, R, vlen),
                          vlen),
                 vlen),
        vlen);
    P_SC = PSTEP_I (
        RVV_LGAMMA_P_LS_CORR0_I, R,
        PSTEP_I (RVV_LGAMMA_P_LS_CORR1_I, R,
                 PSTEP_I (RVV_LGAMMA_P_LS_CORR2_I, R,
                          PSTEP_I (RVV_LGAMMA_P_LS_CORR3_I, R, P_SC, vlen),
                            vlen),
                 vlen),
        vlen);
    Q_SC = PSTEP_I (
        RVV_LGAMMA_Q_LS_CORR4_I, R,
        PSTEP_I (RVV_LGAMMA_Q_LS_CORR5_I, R,
                 PSTEP_I (RVV_LGAMMA_Q_LS_CORR6_I, R,
                          PSTEP_I (RVV_LGAMMA_Q_LS_CORR7_I,
                            RVV_LGAMMA_Q_LS_CORR8_I, R, vlen),
                          vlen),
                 vlen),
        vlen);
    Q_SC = PSTEP_I (
        RVV_LGAMMA_Q_LS_CORR0_I, R,
        PSTEP_I (RVV_LGAMMA_Q_LS_CORR1_I, R,
                 PSTEP_I (RVV_LGAMMA_Q_LS_CORR2_I, R,
                          PSTEP_I (RVV_LGAMMA_Q_LS_CORR3_I, R, Q_SC, vlen),
                            vlen),
                 vlen),
        vlen);
    VFLOAT p_hi, p_lo, q_hi, q_lo;
    VINT P_tmp, Q_tmp;
    P_SC = VMERGE_VVM_I (VMVI_VX (0, vlen), P_SC, lgamma_mask, vlen);
    Q_SC = VMERGE_VVM_I (VMVI_VX (0, vlen), Q_SC, lgamma_mask, vlen);
    p_hi = __riscv_vfcvt_f (P_SC, vlen);
    P_tmp = __riscv_vfcvt_x (p_hi, vlen);
    p_lo = __riscv_vfcvt_f (
        __riscv_vsub (P_SC, P_tmp, vlen), vlen);
    q_hi = __riscv_vfcvt_f (Q_SC, vlen);
    Q_tmp = __riscv_vfcvt_x (q_hi, vlen);
    q_lo = __riscv_vfcvt_f (
        __riscv_vsub (Q_SC, Q_tmp, vlen), vlen);
    LGAMMA_ACC_DIV2_N2D2_M (lgamma_mask, p_hi, p_lo, q_hi, q_lo,
                            stir_corr_hi, stir_corr_lo, vlen);
  }

  VFLOAT loggamma_hi, loggamma_lo;
  KNUTH2SUM (stir_hi, stir_corr_hi, loggamma_hi, loggamma_lo, vlen);
  loggamma_lo = LGAMMA_VFADD (loggamma_lo, stir_corr_lo, vlen);
  loggamma_lo = LGAMMA_VFADD (loggamma_lo, stir_lo, vlen);

  loggamma_hi = __riscv_vmerge (loggamma_hi, y_left_hi, x_lt_225, vlen);
  loggamma_lo = __riscv_vmerge (loggamma_lo, y_left_lo, x_lt_225, vlen);

  if (__riscv_vcpop (x_lt_0, vlen) > 0)
    {
      VFLOAT vx_for_neg = VFMV_VF (0x1.0p-1, vlen);
      vx_for_neg = __riscv_vmerge (vx_for_neg, vx, x_lt_0, vlen);
      VFLOAT logsin_hi, logsin_lo;
      lgamma_mask = x_lt_0;
      /* Reflection term: log(x*r) + log(|sin(pi r)/(pi r)|).  */
      {
        VFLOAT x_in = __riscv_vfmin (vx_for_neg, 0x1.0p+52, vlen);
        VFLOAT n_flt;
        VINT n = __riscv_vfcvt_x (x_in, vlen);
        n_flt = __riscv_vfcvt_f (n, vlen);
        VFLOAT r = LGAMMA_VFSUB (x_in, n_flt, vlen);
        VBOOL pole = __riscv_vmand (lgamma_mask,
                                    __riscv_vmfeq (r, fp_posZero, vlen),
                                    vlen);
        if (__riscv_vcpop (pole, vlen) > 0)
          {
            r = __riscv_vfmerge (r, 0x1.0p-1, pole, vlen);
            special_args = __riscv_vmor (special_args, pole, vlen);
            vy_special = __riscv_vfmerge (vy_special, fp_posInf, pole,
                                            vlen);
          }
        VFLOAT rsq = LGAMMA_VFMUL (r, r, vlen);
        VFLOAT rsq_lo = LGAMMA_VFMSUB_VV_M (lgamma_mask, r, r, rsq, vlen);
        VINT Rsq = __riscv_vfcvt_x (LGAMMA_VFMUL_VF (rsq, 0x1.0p63, vlen),
                                    vlen);
        Rsq = __riscv_vadd (
            Rsq, __riscv_vfcvt_x (LGAMMA_VFMUL_VF (rsq_lo, 0x1.0p63, vlen),
                                  vlen),
            vlen);
        VINT P_right
            = PSTEP_I (RVV_LGAMMA_P_LOGSIN8_I, Rsq,
                       PSTEP_I (RVV_LGAMMA_P_LOGSIN9_I, Rsq,
                                PSTEP_I (RVV_LGAMMA_P_LOGSIN10_I, Rsq,
                                         PSTEP_I (RVV_LGAMMA_P_LOGSIN11_I, Rsq,
                                                  PSTEP_I (RVV_LGAMMA_P_LOGSIN12_I, Rsq,
                                                           PSTEP_I (RVV_LGAMMA_P_LOGSIN13_I,
                                                                    RVV_LGAMMA_P_LOGSIN14_I,
                                                                    Rsq, vlen),
                                                           vlen),
                                                  vlen),
                                         vlen),
                                vlen),
                       vlen);

        VINT P_left = PSTEP_I (
            RVV_LGAMMA_P_LOGSIN0_I, Rsq,
            PSTEP_I (
                RVV_LGAMMA_P_LOGSIN1_I, Rsq,
                PSTEP_I (RVV_LGAMMA_P_LOGSIN2_I, Rsq,
                         PSTEP_I (RVV_LGAMMA_P_LOGSIN3_I, Rsq,
                                  PSTEP_I (RVV_LGAMMA_P_LOGSIN4_I, Rsq,
                                           PSTEP_I (RVV_LGAMMA_P_LOGSIN5_I,
                                             Rsq,
                                                    PSTEP_I (RVV_LGAMMA_P_LOGSIN6_I,
                                                             RVV_LGAMMA_P_LOGSIN7_I, Rsq,
                                                             vlen),
                                                    vlen),
                                           vlen),
                                  vlen),
                         vlen),
                vlen),
            vlen);
        VINT R16 = __riscv_vsmul (Rsq, Rsq, 1, vlen);
        R16 = __riscv_vsmul (R16, R16, 1, vlen);
        R16 = __riscv_vsmul (R16, R16, 1, vlen);
        P_right = __riscv_vsmul (R16, P_right, 1, vlen);
        P_left = __riscv_vadd (P_left, P_right, vlen);
        P_left = VMERGE_VVM_I (VMVI_VX (0, vlen), P_left, lgamma_mask,
                               vlen);
        VFLOAT z_hi = __riscv_vfcvt_f (P_left, vlen);
        P_right = __riscv_vfcvt_x (z_hi, vlen);
        VFLOAT z_lo = __riscv_vfcvt_f (
            __riscv_vsub (P_left, P_right, vlen), vlen);
        z_hi = LGAMMA_VFMUL_VF (z_hi, 0x1.0p-61, vlen);
        z_lo = LGAMMA_VFMUL_VF (z_lo, 0x1.0p-61, vlen);
        VFLOAT ls_hi, ls_lo;
        LGAMMA_PROD_X2Y2_M (lgamma_mask, z_hi, z_lo, rsq, rsq_lo, ls_hi,
                            ls_lo, vlen);
        /* At this point we have log|sin(pi r)/(pi r)| */

        /* we now compute log(|x r|); 2^(-60) <= x <= 2^52 by design */
        VFLOAT xr_hi, xr_lo;
        r = __riscv_vfsgnj (r, fp_posOne, vlen);
        /* Preserve the low part of x*r for the logarithm.  */
        xr_hi = LGAMMA_VFMUL_VV_M (lgamma_mask, r, x_in, vlen);
        xr_lo = LGAMMA_VFMSUB_VV_M (lgamma_mask, r, x_in, xr_hi, vlen);
        VFLOAT logx_hi, logx_lo;
        VFLOAT c = VFMV_VF (fp_posZero, vlen);
        LGAMMA_LOG (xr_hi, xr_lo, c, logx_hi, logx_lo, vlen);
        VFLOAT S_hi, S_lo;
        LGAMMA_KNUTH2SUM_M (lgamma_mask, ls_hi, logx_hi, S_hi, S_lo, vlen);
        logx_lo = LGAMMA_VFADD (logx_lo, ls_lo, vlen);
        logsin_lo = LGAMMA_VFADD (S_lo, logx_lo, vlen);
        logsin_hi = S_hi;
      }
      lgamma_mask = __riscv_vmnot (special_args, vlen);

      VFLOAT A, a;
      LGAMMA_KNUTH2SUM_M (x_lt_0, loggamma_hi, logsin_hi, A, a, vlen);
      a = LGAMMA_VFADD_VV_M (x_lt_0, a, logsin_lo, vlen);
      a = LGAMMA_VFADD_VV_M (x_lt_0, a, loggamma_lo, vlen);
      VFLOAT sum_hi, sum_lo;
      LGAMMA_KNUTH2SUM_M (x_lt_0, A, a, sum_hi, sum_lo, vlen);
      A = sum_hi;
      a = sum_lo;
      A = __riscv_vfsgnjx (A, fp_negOne, vlen);
      a = __riscv_vfsgnjx (a, fp_negOne, vlen);
      loggamma_hi = __riscv_vmerge (loggamma_hi, A, x_lt_0, vlen);
      loggamma_lo = __riscv_vmerge (loggamma_lo, a, x_lt_0, vlen);
    }

  VFLOAT abs_loggamma = __riscv_vfabs (loggamma_hi, vlen);
  VBOOL lgamma_small_bnd = __riscv_vmflt (abs_loggamma, 0x1.74p-4, vlen);
  VBOOL lgamma_small_3 = __riscv_vmflt (abs_loggamma, 0x1.168p-4, vlen);
  VBOOL x_gt_neg3 = __riscv_vmfgt (vx_cmp, -0x1.8p+1, vlen);
  VBOOL x_lt_bnd
      = __riscv_vmflt (vx_cmp, -0x1.4e147ae147ae1p+1, vlen);
  VBOOL x_gt_bnd
      = __riscv_vmfgt (vx_cmp, -0x1.4e147ae147ae1p+1, vlen);
  VBOOL x_lt_neg2 = __riscv_vmflt (vx_cmp, -0x1.0p1, vlen);
  VBOOL range_bnd_to_2 = __riscv_vmand (x_gt_bnd, x_lt_neg2, vlen);
  range_bnd_to_2 = __riscv_vmand (range_bnd_to_2, x_lt_0, vlen);
  range_bnd_to_2 = __riscv_vmand (range_bnd_to_2, lgamma_small_bnd, vlen);
  VBOOL range_3_to_bnd = __riscv_vmand (x_gt_neg3, x_lt_bnd, vlen);
  range_3_to_bnd = __riscv_vmand (range_3_to_bnd, x_lt_0, vlen);
  range_3_to_bnd = __riscv_vmand (range_3_to_bnd, lgamma_small_3, vlen);

  const int len_bnd_to_2 = (int) (sizeof (data->neg_bnd_to_2_c)
                                  / sizeof (data->neg_bnd_to_2_c[0]));
  const int len_3_to_bnd = (int) (sizeof (data->neg_3_to_bnd_c)
                                  / sizeof (data->neg_3_to_bnd_c[0]));
  RVV_LIBMVEC_IMPL_NAME (lgamma_zero_apply, LMUL)
    (vx_orig, range_bnd_to_2, RVV_LGAMMA_NEG_BND_TO_2_X0_0_D,
     RVV_LGAMMA_NEG_BND_TO_2_X0_1_D,
     RVV_LGAMMA_NEG_BND_TO_2_X0_2_D,
     data->neg_bnd_to_2_c, len_bnd_to_2, RVV_LGAMMA_NEG_BND_TO_2_SC_D,
     &loggamma_hi, &loggamma_lo, vlen);
  RVV_LIBMVEC_IMPL_NAME (lgamma_zero_apply, LMUL)
    (vx_orig, range_3_to_bnd, RVV_LGAMMA_NEG_3_TO_BND_X0_0_D,
     RVV_LGAMMA_NEG_3_TO_BND_X0_1_D,
     RVV_LGAMMA_NEG_3_TO_BND_X0_2_D,
     data->neg_3_to_bnd_c, len_3_to_bnd, RVV_LGAMMA_NEG_3_TO_BND_SC_D,
     &loggamma_hi, &loggamma_lo, vlen);

  loggamma_hi = LGAMMA_VFADD (loggamma_hi, loggamma_lo, vlen);
  expo_adj = __riscv_vadd (expo_adj, EXP_BIAS, vlen);
  vy = LGAMMA_VFMUL
    (loggamma_hi, I_AS_F (__riscv_vsll (expo_adj, MAN_LEN, vlen)), vlen);

  vy = __riscv_vmerge (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

/* End the lifetime of this routine's private macro definitions.  */
#undef RVV_LGAMMA_OVERFLOW_X_D
#undef RVV_LGAMMA_NEG_BND_TO_2_SC_D
#undef RVV_LGAMMA_NEG_3_TO_BND_SC_D
#undef RVV_LGAMMA_P_LEFT0_I
#undef RVV_LGAMMA_P_LEFT1_I
#undef RVV_LGAMMA_P_LEFT2_I
#undef RVV_LGAMMA_P_LEFT3_I
#undef RVV_LGAMMA_P_LEFT4_I
#undef RVV_LGAMMA_P_LEFT5_I
#undef RVV_LGAMMA_P_LEFT6_I
#undef RVV_LGAMMA_P_LEFT7_I
#undef RVV_LGAMMA_P_LEFT8_I
#undef RVV_LGAMMA_Q_LEFT0_I
#undef RVV_LGAMMA_Q_LEFT1_I
#undef RVV_LGAMMA_Q_LEFT2_I
#undef RVV_LGAMMA_Q_LEFT3_I
#undef RVV_LGAMMA_Q_LEFT4_I
#undef RVV_LGAMMA_Q_LEFT5_I
#undef RVV_LGAMMA_Q_LEFT6_I
#undef RVV_LGAMMA_Q_LEFT7_I
#undef RVV_LGAMMA_Q_LEFT8_I
#undef RVV_LGAMMA_P_LS_CORR0_I
#undef RVV_LGAMMA_P_LS_CORR1_I
#undef RVV_LGAMMA_P_LS_CORR2_I
#undef RVV_LGAMMA_P_LS_CORR3_I
#undef RVV_LGAMMA_P_LS_CORR4_I
#undef RVV_LGAMMA_P_LS_CORR5_I
#undef RVV_LGAMMA_P_LS_CORR6_I
#undef RVV_LGAMMA_P_LS_CORR7_I
#undef RVV_LGAMMA_P_LS_CORR8_I
#undef RVV_LGAMMA_Q_LS_CORR0_I
#undef RVV_LGAMMA_Q_LS_CORR1_I
#undef RVV_LGAMMA_Q_LS_CORR2_I
#undef RVV_LGAMMA_Q_LS_CORR3_I
#undef RVV_LGAMMA_Q_LS_CORR4_I
#undef RVV_LGAMMA_Q_LS_CORR5_I
#undef RVV_LGAMMA_Q_LS_CORR6_I
#undef RVV_LGAMMA_Q_LS_CORR7_I
#undef RVV_LGAMMA_Q_LS_CORR8_I
#undef RVV_LGAMMA_P_LOGSIN0_I
#undef RVV_LGAMMA_P_LOGSIN1_I
#undef RVV_LGAMMA_P_LOGSIN2_I
#undef RVV_LGAMMA_P_LOGSIN3_I
#undef RVV_LGAMMA_P_LOGSIN4_I
#undef RVV_LGAMMA_P_LOGSIN5_I
#undef RVV_LGAMMA_P_LOGSIN6_I
#undef RVV_LGAMMA_P_LOGSIN7_I
#undef RVV_LGAMMA_P_LOGSIN8_I
#undef RVV_LGAMMA_P_LOGSIN9_I
#undef RVV_LGAMMA_P_LOGSIN10_I
#undef RVV_LGAMMA_P_LOGSIN11_I
#undef RVV_LGAMMA_P_LOGSIN12_I
#undef RVV_LGAMMA_P_LOGSIN13_I
#undef RVV_LGAMMA_P_LOGSIN14_I
#undef RVV_LGAMMA_NEG_BND_TO_2_X0_0_D
#undef RVV_LGAMMA_NEG_BND_TO_2_X0_1_D
#undef RVV_LGAMMA_NEG_BND_TO_2_X0_2_D
#undef RVV_LGAMMA_NEG_3_TO_BND_X0_0_D
#undef RVV_LGAMMA_NEG_3_TO_BND_X0_1_D
#undef RVV_LGAMMA_NEG_3_TO_BND_X0_2_D
#undef LGAMMA_MASKED_RESULT
#undef LGAMMA_VFADD_VV_M
#undef LGAMMA_VFADD_VF_M
#undef LGAMMA_VFSUB_VV_M
#undef LGAMMA_VFSUB_VF_M
#undef LGAMMA_VFMUL_VV_M
#undef LGAMMA_VFMUL_VF_M
#undef LGAMMA_VFMSUB_VV_M
#undef LGAMMA_VFMSUB_VF_M
#undef LGAMMA_VFMACC_VV_M
#undef LGAMMA_VFMACC_VF_M
#undef LGAMMA_VFNMSUB_VV_M
#undef LGAMMA_VFNMSAC_VV_M
#undef LGAMMA_VFRDIV_VF_M
#undef LGAMMA_VFADD
#undef LGAMMA_VFSUB
#undef LGAMMA_VFMUL
#undef LGAMMA_VFMUL_VF
#undef LGAMMA_PROD_X2Y2_M
#undef LGAMMA_KNUTH2SUM_M
#undef LGAMMA_FAST2SUM_M
#undef LGAMMA_RECIP_M
#undef LGAMMA_ACC_DIV2_N2D2_M
#undef LGAMMA_LOG

#undef LMUL
#undef SIMDLEN
