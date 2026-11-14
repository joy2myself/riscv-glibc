/* Single-precision source-original SLEEF acoshf skeleton.

   This is a target-owned translation of SLEEF xacoshf and logk2f.  The
   source double-float operation order and late special-value selections are
   kept separate from the clean implementation.  Only the RVV types,
   importer ABI, and target-owned intrinsic spellings are adapted; no SLEEF
   source file is included, compiled, or linked.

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

#include <stdint.h>
#include <vecmath_config.h>
#include <v_math.h>

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

/* Keep the source threshold as a double expression at its original
   conversion point, distinct from the clean binary32 boundary.  */
#define RVV_ACOSHF_SQRT_FLT_MAX_D 18446743523953729536.0

/* SLEEF dfsqrt_vf2_vf2, with the non-reciprocal-sqrt source branch selected
   by the pinned RVV helper configuration.  */
static inline void
RVV_LIBMVEC_IMPL_NAME (acoshf_original_sqrt_pair, LMUL)
  (VFLOAT d_hi, VFLOAT d_lo, VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  VFLOAT sum = VFADD_VV (d_hi, d_lo, vlen);
  VFLOAT t = __riscv_vfsqrt (sum, vlen);

  VFLOAT tsq_hi, tsq_lo;
  RVV_DFMUL_VF_VF (t, t, tsq_hi, tsq_lo, vlen);

  VFLOAT add_hi, add_lo;
  RVV_DFADD2_VF2_VF2 (d_hi, d_lo, tsq_hi, tsq_lo,
                      add_hi, add_lo, vlen);

  VFLOAT rec_hi, rec_lo;
  RVV_DFREC_VF2_VF (t, rec_hi, rec_lo, vlen);

  VFLOAT q_hi, q_lo;
  RVV_DFMUL_VF2_VF2 (add_hi, add_lo, rec_hi, rec_lo,
                     q_hi, q_lo, vlen);
  *r_hi = VFMUL_VF (q_hi, 0.5f, vlen);
  *r_lo = VFMUL_VF (q_lo, 0.5f, vlen);
}

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  /* xacoshf's source body evaluates the finite expression before its late
     selections.  Do not import clean's early quarantine or FRM envelope.  */
  VFLOAT xp1_hi, xp1_lo;
  RVV_DFADD2_VF_VF (x, VFMV_VF (1.0f, vlen),
                    xp1_hi, xp1_lo, vlen);
  VFLOAT sqrt_xp1_hi, sqrt_xp1_lo;
  RVV_LIBMVEC_IMPL_NAME (acoshf_original_sqrt_pair, LMUL)
    (xp1_hi, xp1_lo, &sqrt_xp1_hi, &sqrt_xp1_lo, vlen);

  VFLOAT xm1_hi, xm1_lo;
  RVV_DFADD2_VF_VF (x, VFMV_VF (-1.0f, vlen),
                    xm1_hi, xm1_lo, vlen);
  VFLOAT sqrt_xm1_hi, sqrt_xm1_lo;
  RVV_LIBMVEC_IMPL_NAME (acoshf_original_sqrt_pair, LMUL)
    (xm1_hi, xm1_lo, &sqrt_xm1_hi, &sqrt_xm1_lo, vlen);

  VFLOAT product_hi, product_lo;
  RVV_DFMUL_VF2_VF2 (sqrt_xp1_hi, sqrt_xp1_lo,
                     sqrt_xm1_hi, sqrt_xm1_lo,
                     product_hi, product_lo, vlen);

  VFLOAT arg_hi, arg_lo;
  RVV_DFADD2_VF2_VF (product_hi, product_lo, x,
                     arg_hi, arg_lo, vlen);

  VFLOAT result_hi, result_lo;
  RVV_LIBMVEC_IMPL_NAME (sleef_f32_log_pair, LMUL)
    (arg_hi, arg_lo, &result_hi, &result_lo, vlen);
  VFLOAT result = VFADD_VV (result_hi, result_lo, vlen);

  /* Match xacoshf's late source selection order.  A source vopmask is an
     all-ones bit pattern for selected lanes; build that pattern explicitly
     for the two bitwise NaN selections.  */
  VBOOL large = __riscv_vmfgt (__riscv_vfabs (x, vlen),
                               RVV_ACOSHF_SQRT_FLT_MAX_D, vlen);
  VBOOL result_nan = __riscv_vmfne (result, result, vlen);
  VBOOL inf_result = __riscv_vmor (large, result_nan, vlen);
  result = VFMERGE_VFM (result, fp_posInf_f, inf_result, vlen);

  VBOOL x_eq_one = __riscv_vmfeq (x, 1.0f, vlen);
  result = VFMERGE_VFM (result, fp_posZero_f, x_eq_one, vlen);

  VBOOL x_lt_one = __riscv_vmflt (x, 1.0f, vlen);
  VBOOL x_nan = __riscv_vmfne (x, x, vlen);
  VBOOL source_nan = __riscv_vmor (x_lt_one, x_nan, vlen);
  VUINT nan_bits = __riscv_vmerge (VMVU_VX (0, vlen),
                                   VMVU_VX (~(uint32_t) 0, vlen),
                                   source_nan, vlen);
  result = U_AS_F (__riscv_vor (nan_bits, F_AS_U (result), vlen));
  return result;
}

#undef RVV_ACOSHF_SQRT_FLT_MAX_D

#undef LMUL
#undef SIMDLEN
