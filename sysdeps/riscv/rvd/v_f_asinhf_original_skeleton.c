/* Single-precision source-original SLEEF asinhf skeleton.

   This is a target-owned translation of SLEEF xasinhf/logk2f from the pinned
   source checkout.  The finite double-float operations, source constants,
   reduction, and late special-value selections are kept separate from the
   clean implementation's early EH quarantine and large-input repair.  Only
   RVV types, LMUL/VL plumbing, and the glibc importer ABI are adapted; SLEEF
   source files are evidence only and are not included, compiled, or linked.

   The source build uses -ffp-contract=off.  The corresponding flag is
   attached to this translation unit in the RVV mathvec Makefile.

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

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  /* xasinhf source body: form d from either 1/x or |x|, take the pair
     square root, then add x before logk2f.  Special values are intentionally
     left to the source's late selection sequence.  */
  VFLOAT y = __riscv_vfabs (x, vlen);
  VBOOL use_recip = __riscv_vmfgt (y, 1.0f, vlen);

  VFLOAT rec_hi, rec_lo;
  VFLOAT one = VFMV_VF (1.0f, vlen);
  rec_hi = VFDIV_VV (one, x, vlen);
  VFLOAT correction = VFNMSUB_VV (x, rec_hi, one, vlen);
  rec_lo = VFMUL_VV (rec_hi, correction, vlen);
  VFLOAT d_hi = VMERGE_VVM_F (y, rec_hi, use_recip, vlen);
  VFLOAT d_lo = VMERGE_VVM_F
    (VFMV_VF (0.0f, vlen), rec_lo, use_recip, vlen);

  /* The source calls dfsqrt(dfadd2(dfsqu(d), 1)), rather than taking the
     square root of d itself.  Keep the pair square/add order explicit here;
     dropping it changes the finite function, not merely its rounding.  */
  VFLOAT d_sq_hi, d_sq_lo;
  RVV_DFSQU_VF2
    (d_hi, d_lo, d_sq_hi, d_sq_lo, vlen);

  VFLOAT d_one_hi, d_one_lo;
  RVV_DFADD2_VF2_VF_S
    (d_sq_hi, d_sq_lo, 1.0f, d_one_hi, d_one_lo, vlen);

  VFLOAT sqrt_hi, sqrt_lo;
  /* Evaluate the pinned source float-pair square root.  */
  {
    VFLOAT t = __riscv_vfsqrt (VFADD_VV (d_one_hi, d_one_lo, vlen), vlen);

    VFLOAT tsq_hi, tsq_lo;
    RVV_DFMUL_VF_VF (t, t, tsq_hi, tsq_lo, vlen);

    VFLOAT sum_hi, sum_lo;
    RVV_DFADD2_VF2_VF2
      (d_one_hi, d_one_lo, tsq_hi, tsq_lo, sum_hi, sum_lo, vlen);

    VFLOAT rec_hi, rec_lo;
    VFLOAT one = VFMV_VF (1.0f, vlen);
    rec_hi = VFDIV_VV (one, t, vlen);
    VFLOAT correction = VFNMSUB_VV (t, rec_hi, one, vlen);
    rec_lo = VFMUL_VV (rec_hi, correction, vlen);

    VFLOAT q_hi, q_lo;
    RVV_DFMUL_VF2_VF2
      (sum_hi, sum_lo, rec_hi, rec_lo, q_hi, q_lo, vlen);

    sqrt_hi = VFMUL_VF (q_hi, 0.5f, vlen);
    sqrt_lo = VFMUL_VF (q_lo, 0.5f, vlen);
  }

  VFLOAT scaled_hi, scaled_lo;
  RVV_DFMUL_VF2_VF
    (sqrt_hi, sqrt_lo, y, scaled_hi, scaled_lo, vlen);
  d_hi = VMERGE_VVM_F (sqrt_hi, scaled_hi, use_recip, vlen);
  d_lo = VMERGE_VVM_F (sqrt_lo, scaled_lo, use_recip, vlen);

  VFLOAT arg_hi, arg_lo;
  RVV_DFADD2_VF2_VF
    (d_hi, d_lo, x, arg_hi, arg_lo, vlen);
  VFLOAT norm_hi, norm_lo;
  RVV_DFNORMALIZE_VF2
    (arg_hi, arg_lo, norm_hi, norm_lo, vlen);

  VFLOAT log_hi, log_lo;
  RVV_LIBMVEC_IMPL_NAME (sleef_f32_log_pair, LMUL)
    (norm_hi, norm_lo, &log_hi, &log_lo, vlen);
  VFLOAT result = VFADD_VV (log_hi, log_lo, vlen);

  /* xasinhf late source selects: large/result-NaN -> signed Inf, then input
     NaN bitwise propagation, then the negative-zero repair.  */
  VBOOL y_nan = __riscv_vmfne (result, result, vlen);
  VBOOL x_large = __riscv_vmfgt
    (y, RVV_SQRT_FLT_MAX_F, vlen);
  VBOOL inf_result = __riscv_vmor (x_large, y_nan, vlen);
  /* SLEEF vmulsign(+Inf, x): preserve the source sign-XOR primitive.  */
  VFLOAT signed_inf = __riscv_vfsgnjx
    (VFMV_VF (fp_posInf, vlen), x, vlen);
  result = __riscv_vmerge (result, signed_inf, inf_result, vlen);

  VBOOL x_nan = __riscv_vmfne (x, x, vlen);
  VUINT nan_bits = __riscv_vmerge
    (VMVU_VX (0, vlen), VMVU_VX (~(uint32_t) 0, vlen), x_nan, vlen);
  result = U_AS_F (__riscv_vor (F_AS_U (result), nan_bits, vlen));

  VBOOL negzero = __riscv_vmseq (F_AS_U (x), 0x80000000u, vlen);
  result = __riscv_vfmerge (result, fp_negZero, negzero, vlen);
  return result;
}

#undef LMUL
#undef SIMDLEN
