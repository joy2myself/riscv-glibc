/* Single-precision source-original SLEEF atanhf skeleton.

   The finite path follows SLEEF xatanhf/logk2f.  Special values are handled
   in the source entry's post-core bitwise style; clean's early quarantine and
   repair policy is intentionally not included.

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
  VFLOAT y = __riscv_vfabs (x, vlen);
  VFLOAT neg_y = VFNEG_V (y, vlen);

  VFLOAT num_hi, num_lo, den_hi, den_lo;
  RVV_DFADD2_VF_VF (VFMV_VF (1.0f, vlen), y,
                    num_hi, num_lo, vlen);
  RVV_DFADD2_VF_VF (VFMV_VF (1.0f, vlen), neg_y,
                    den_hi, den_lo, vlen);

  VFLOAT log_hi, log_lo;
  VFLOAT ratio_hi, ratio_lo;
  RVV_DFDIV_VF2_VF2 (num_hi, num_lo, den_hi, den_lo,
                     ratio_hi, ratio_lo, vlen);
  RVV_LIBMVEC_IMPL_NAME (sleef_f32_log_pair, LMUL)
    (ratio_hi, ratio_lo, &log_hi, &log_lo, vlen);

  VFLOAT finite = VFMUL_VF (VFADD_VV (log_hi, log_lo, vlen), 0.5f, vlen);
  VUINT ax = __riscv_vand (F_AS_U (y), 0x7fffffff, vlen);
  VBOOL y_gt_one = __riscv_vmsgtu (ax, 0x3f800000, vlen);
  VBOOL y_eq_one = __riscv_vmseq (ax, 0x3f800000, vlen);
  VFLOAT result = __riscv_vmerge (finite, VFMV_VF (fp_posInf, vlen),
                                  y_eq_one, vlen);

  VUINT all_ones = VMVU_VX (~(uint32_t) 0, vlen);
  VUINT domain_bits = __riscv_vmerge (VMVU_VX (0, vlen), all_ones,
                                      y_gt_one, vlen);
  result = U_AS_F (__riscv_vor (F_AS_U (result), domain_bits, vlen));

  VUINT ax_result = __riscv_vand (F_AS_U (result), 0x7fffffff, vlen);
  VBOOL result_nan = __riscv_vmsgtu (ax_result, 0x7f800000, vlen);
  VUINT inf_or_nan_bits = __riscv_vmerge (VMVU_VX (0, vlen), all_ones,
                                          __riscv_vmor (
                                            __riscv_vmseq (ax, 0x7f800000,
                                                           vlen),
                                            result_nan, vlen), vlen);
  result = U_AS_F (__riscv_vor (F_AS_U (result), inf_or_nan_bits, vlen));
  result = __riscv_vfsgnjx (result, x, vlen);

  VUINT ax_input = __riscv_vand (F_AS_U (x), 0x7fffffff, vlen);
  VBOOL x_nan = __riscv_vmsgtu (ax_input, 0x7f800000, vlen);
  VUINT input_nan_bits = __riscv_vmerge (VMVU_VX (0, vlen), all_ones,
                                         x_nan, vlen);
  return U_AS_F (__riscv_vor (F_AS_U (result), input_nan_bits, vlen));
}

#undef LMUL
#undef SIMDLEN
