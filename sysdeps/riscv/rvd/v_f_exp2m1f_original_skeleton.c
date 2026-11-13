/* Single-precision SLEEF-component composite for exp2m1f.

   SLEEF has no native whole-routine exp2m1f entry.  This comparator therefore
   defines its contract as a source-shaped composition: form a float-rounded
   x*ln(2) using the source split, then run the target-owned translation of
   SLEEF xexpm1f (expk2f followed by the source late selections).  It is not
   presented as a direct SLEEF exp2m1f port and does not copy clean-side EH
   quarantine or endpoint repairs.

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

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  /* This is the explicitly declared composite boundary: the transformed
     argument is evaluated as binary32 under the caller's FRM before entering
     the source-shaped xexpm1f component.  */
  VFLOAT a = VFMUL_VF (x, RVV_LN2_SPLIT_HI_F, vlen);
  a = VFMADD_VV (VFMV_VF (RVV_LN2_LO_F, vlen), x, a, vlen);

  VFLOAT exp_hi, exp_lo;
  RVV_LIBMVEC_IMPL_NAME (sleef_f32_exp_pair, LMUL)
    (a, VFMV_VF (0.0f, vlen), &exp_hi, &exp_lo, vlen);

  VFLOAT d_hi, d_lo;
  RVV_DFADD2_VF2_VF_S
    (exp_hi, exp_lo, -1.0f, d_hi, d_lo, vlen);
  VFLOAT result = VFADD_VV (d_hi, d_lo, vlen);

  /* xexpm1f's source late-selection order, applied to the transformed
     argument.  */
  VBOOL overflow = __riscv_vmfgt
    (a, RVV_EXPM1F_MAX, vlen);
  result = VFMERGE_VFM (result, fp_posInf_f, overflow, vlen);

  VBOOL underflow = __riscv_vmflt
    (a, RVV_EXPM1F_MIN, vlen);
  result = VFMERGE_VFM (result, fp_negOne_f, underflow, vlen);

  VBOOL negzero = __riscv_vmseq
    (F_AS_U (a), VMVU_VX (0x80000000u, vlen), vlen);
  result = VFMERGE_VFM (result, fp_negZero_f, negzero, vlen);

  /* The split x*ln(2) transform is a target-authored composite boundary,
     rather than a native SLEEF whole-routine entry.  For raw infinities,
     multiplying the low split by infinity can produce the opposite
     infinity and make the addition NaN.  Restore the composite endpoint
     from the original input.  The same is required for raw -0: the low
     split product is +0 and can erase the sign when added to -0.  Finite
     lanes retain the source-shaped xexpm1f component above.  */
  VBOOL x_inf = __riscv_vmfeq
    (__riscv_vfabs (x, vlen), fp_posInf_f, vlen);
  VBOOL x_pos_inf = __riscv_vmfeq (x, fp_posInf_f, vlen);
  VFLOAT inf_endpoint = VFMERGE_VFM
    (VFMV_VF (fp_negOne_f, vlen), fp_posInf_f, x_pos_inf, vlen);
  result = VMERGE_VVM_F (result, inf_endpoint, x_inf, vlen);

  VBOOL raw_negzero = __riscv_vmseq
    (F_AS_U (x), VMVU_VX (0x80000000u, vlen), vlen);
  result = VFMERGE_VFM (result, fp_negZero_f, raw_negzero, vlen);

  return result;
}

#undef LMUL
#undef SIMDLEN
