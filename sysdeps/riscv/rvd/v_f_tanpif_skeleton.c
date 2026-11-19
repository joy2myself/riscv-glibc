/* Single-precision vector tanpif function.
   tanpif(x) computes tan(pi * x).

   Implemented as tan(pi*x) = sin(pi*x) / cos(pi*x) using the SLEEF-shaped
   vector component reconstruction (no scalar fallbacks).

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

/* The pair reconstruction is used for both numerator and denominator.
   The shared trig-pi polynomial keeps its source operation order; the
   quarantine boundary belongs to tanpif.  */
#define RVV_TANPIF_CLEAN_LARGE_EXPONENT 150u

static inline void
RVV_LIBMVEC_IMPL_NAME (tanpif_component_pair, LMUL)
  (VFLOAT t, VFLOAT s,
   VFLOAT s2_hi, VFLOAT s2_lo, VBOOL use_cos, VBOOL flip,
   VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  VFLOAT p = VFMERGE_VFM
    (VFMV_VF_F (RVV_TRIGPI_POLY_COS0_F, vlen),
     RVV_TRIGPI_POLY_SIN0_F,
     use_cos, vlen);
  p = VFMADD_VV
    (p, s,
     VFMERGE_VFM (VFMV_VF_F (RVV_TRIGPI_POLY_COS1_F, vlen),
                  RVV_TRIGPI_POLY_SIN1_F, use_cos, vlen),
     vlen);
  p = VFMADD_VV
    (p, s,
     VFMERGE_VFM (VFMV_VF_F (RVV_TRIGPI_POLY_COS2_F, vlen),
                  RVV_TRIGPI_POLY_SIN2_F, use_cos, vlen),
     vlen);

  VFLOAT c_hi = VFMERGE_VFM
    (VFMV_VF_F (RVV_TRIGPI_DF_FIRST_COS_HI_F, vlen),
     RVV_TRIGPI_DF_FIRST_SIN_HI_F, use_cos, vlen);
  VFLOAT c_lo = VFMERGE_VFM
    (VFMV_VF_F (RVV_TRIGPI_DF_FIRST_COS_LO_F, vlen),
     RVV_TRIGPI_DF_FIRST_SIN_LO_F, use_cos, vlen);
  VFLOAT x_hi, x_lo;
  RVV_DFADD2_VF_VF2
    (VFMUL_VV (p, s, vlen), c_hi, c_lo, x_hi, x_lo, vlen);

  VFLOAT tmp_hi, tmp_lo;
  RVV_DFMUL_VF2_VF2
    (s2_hi, s2_lo, x_hi, x_lo, tmp_hi, tmp_lo, vlen);
  c_hi = VFMERGE_VFM
    (VFMV_VF_F (RVV_TRIGPI_DF_SECOND_COS_HI_F, vlen),
     RVV_TRIGPI_DF_SECOND_SIN_HI_F, use_cos, vlen);
  c_lo = VFMERGE_VFM
    (VFMV_VF_F (RVV_TRIGPI_DF_SECOND_COS_LO_F, vlen),
     RVV_TRIGPI_DF_SECOND_SIN_LO_F, use_cos, vlen);
  RVV_DFADD2_VF2_VF2
    (tmp_hi, tmp_lo, c_hi, c_lo, x_hi, x_lo, vlen);

  VFLOAT mul_hi = VMERGE_VVM_F (t, s2_hi, use_cos, vlen);
  VFLOAT mul_lo = VMERGE_VVM_F
    (VFMV_VF_F (fp_posZero_f, vlen), s2_lo, use_cos, vlen);
  RVV_DFMUL_VF2_VF2
    (x_hi, x_lo, mul_hi, mul_lo, tmp_hi, tmp_lo, vlen);
  x_hi = tmp_hi;
  x_lo = tmp_lo;

  VFLOAT add_hi, add_lo;
  RVV_DFADD2_VF2_VF_S
    (x_hi, x_lo, 1.0f, add_hi, add_lo, vlen);
  x_hi = VMERGE_VVM_F (x_hi, add_hi, use_cos, vlen);
  x_lo = VMERGE_VVM_F (x_lo, add_lo, use_cos, vlen);

  VUINT sign_bit = VMVU_VX_F (0x80000000u, vlen);
  VUINT flip_bits = __riscv_vmerge
    (VMVU_VX_F (0, vlen), sign_bit, flip, vlen);
  x_hi = U_AS_F_F (__riscv_vxor (F_AS_U_F (x_hi), flip_bits, vlen));
  x_lo = U_AS_F_F (__riscv_vxor (F_AS_U_F (x_lo), flip_bits, vlen));

  *r_hi = x_hi;
  *r_lo = x_lo;
}

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx_orig = x;
  VFLOAT vy, vy_special = VFMV_VF_F (fp_posZero_f, vlen);
  VBOOL special_args;

  SET_ROUNDTONEAREST;

  /* Classify before any ordered floating-point comparison or conversion.  */
  VUINT vclass = __riscv_vfclass (vx_orig, vlen);
  VBOOL NaN_Inf;
  IDENTIFY_F (vclass, class_NaN | class_Inf, NaN_Inf, vlen);

  VFLOAT ax = __riscv_vfabs (vx_orig, vlen);
  VUINT ax_bits = F_AS_U_F (ax);
  VUINT expo_x = __riscv_vsrl (ax_bits, MAN_LEN_F, vlen);
  expo_x = __riscv_vand (expo_x, 0xff, vlen);

  VBOOL tiny_x = __riscv_vmsleu
    (expo_x, 99u, vlen);
  /* At 2^23 and above every binary32 input is an integer.  Quarantine these
     lanes before the 4*x conversion; the result is the signed periodic zero. */
  VBOOL x_large = __riscv_vmsgeu
    (expo_x, RVV_TANPIF_CLEAN_LARGE_EXPONENT, vlen);
  special_args = __riscv_vmor (NaN_Inf, __riscv_vmor (tiny_x, x_large, vlen),
                               vlen);

  /* Prepare special results without allowing discarded lanes into the
     source finite graph.  qNaN is propagated bitwise; only sNaN/Inf use the
     masked arithmetic that supplies the scalar invalid flag.  */
  VFLOAT signed_zero
      = __riscv_vfsgnj (VFMV_VF_F (fp_posZero_f, vlen), vx_orig, vlen);
  VBOOL large_exponent = __riscv_vmseq
    (expo_x, EXP_BIAS_F + 23, vlen);
  VBOOL large_mantissa_odd = __riscv_vmsne
    (__riscv_vand (ax_bits, 1, vlen), 0, vlen);
  VBOOL large_integer_odd = __riscv_vmand
    (large_exponent, large_mantissa_odd, vlen);
  VFLOAT large_zero_flip = __riscv_vfsgnjn (signed_zero, signed_zero, vlen);
  VFLOAT large_zero = VMERGE_VVM_F
    (signed_zero, large_zero_flip, large_integer_odd, vlen);
  vy_special = VMERGE_VVM_F (vy_special, large_zero, x_large, vlen);

  VFLOAT tiny_input
      = VFMERGE_VFM (vx_orig, fp_posZero_f, __riscv_vmnot (tiny_x, vlen),
                     vlen);
  VFLOAT tan_tiny = __riscv_vfmul
    (tiny_input, RVV_PI_F, vlen);
  tan_tiny = __riscv_vfmacc
    (tan_tiny, tiny_input, VFMV_VF_F (RVV_PI_LO_F, vlen), vlen);
  vy_special = VMERGE_VVM_F (vy_special, tan_tiny, tiny_x, vlen);

  VBOOL x_zero;
  IDENTIFY_F (vclass, class_Zero, x_zero, vlen);
  vy_special = VMERGE_VVM_F (vy_special, vx_orig, x_zero, vlen);

  VBOOL inf_mask;
  IDENTIFY_F (vclass, class_Inf, inf_mask, vlen);
  VFLOAT inf_result = __riscv_vfmerge (vx_orig, fp_sNaN_f, inf_mask, vlen);
  inf_result = VFADD_VV_M (inf_mask, inf_result, inf_result, vlen);
  vy_special = VMERGE_VVM_F (vy_special, inf_result, inf_mask, vlen);

  VBOOL x_nan;
  IDENTIFY_F (vclass, class_NaN, x_nan, vlen);
  vy_special = VMERGE_VVM_F (vy_special, vx_orig, x_nan, vlen);
  VBOOL x_snan;
  IDENTIFY_F (vclass, class_sNaN, x_snan, vlen);
  VFLOAT snan_result = VFADD_VV_M (x_snan, vx_orig, vx_orig, vlen);
  vy_special = VMERGE_VVM_F (vy_special, snan_result, x_snan, vlen);

  VFLOAT vx_core = VFMERGE_VFM
    (vx_orig, fp_posZero_f, special_args, vlen);

  /* Pinned SLEEF reduction: q is the even RTZ quotient of 4*x.  The
     conversion mode is explicit so caller FRM cannot alter source meaning. */
  VFLOAT u4 = VFMUL_VF (vx_core, RVV_TRIG_REMPI_FOUR, vlen);
  VINT q = __riscv_vfcvt_rtz_x (u4, vlen);
  VUINT q_bits = I_AS_U_F (q);
  VUINT q_sign = __riscv_vsrl (q_bits, BIT_WIDTH_F - 1, vlen);
  VUINT q_correction = __riscv_vxor
    (q_sign, VMVU_VX_F (1, vlen), vlen);
  q = __riscv_vand
    (__riscv_vadd (q, U_AS_I_F (q_correction), vlen),
     VMVI_VX_F (~1, vlen), vlen);
  VFLOAT q_float = __riscv_vfcvt_f (q, vlen);
  VFLOAT t_arg = VFSUB_VV (u4, q_float, vlen);
  VBOOL exact_reduced = __riscv_vmfeq (t_arg, 0.0f, vlen);

  VBOOL sin_use_cos = __riscv_vmseq
    (__riscv_vand (q, 2, vlen), 2, vlen);
  VBOOL sin_lattice = __riscv_vmandn
    (exact_reduced, sin_use_cos, vlen);
  VBOOL cos_lattice = __riscv_vmand (exact_reduced, sin_use_cos, vlen);
  /* vx_core is sanitized to zero on all special lanes.  Consequently its
     reduced value is an apparent lattice point there; do not let that
     synthetic point overwrite a result already prepared for a tiny, large,
     NaN, or infinity lane.  */
  VBOOL finite_sin_lattice
      = __riscv_vmandn (sin_lattice, special_args, vlen);
  VBOOL finite_cos_lattice
      = __riscv_vmandn (cos_lattice, special_args, vlen);
  VBOOL lattice_mask = __riscv_vmor
    (finite_sin_lattice, finite_cos_lattice, vlen);

  /* Exact integer and half-integer lanes are prepared before the finite
     polynomial/division graph.  q&4 is both the integer parity bit and the
     half-integer pole sign in the source reduction. */
  VBOOL odd_integer = __riscv_vmseq
    (__riscv_vand (q, 4, vlen), 4, vlen);
  VFLOAT integer_zero_flip = __riscv_vfsgnjn (signed_zero, signed_zero, vlen);
  VFLOAT integer_zero = VMERGE_VVM_F
    (signed_zero, integer_zero_flip, odd_integer, vlen);
  vy_special = VMERGE_VVM_F
    (vy_special, integer_zero, finite_sin_lattice, vlen);

  VUINT q_parity = __riscv_vand (I_AS_U_F (q), 4, vlen);
  VFLOAT pole_sign = U_AS_F_F
    (__riscv_vsll (q_parity, BIT_WIDTH_F - 3, vlen));
  /* Construct pole infinities by a real, masked division so exact
     half-integers also produce the required divide-by-zero exception.  */
  VFLOAT pole_zero
      = __riscv_vfsgnj (VFMV_VF_F (fp_posZero_f, vlen), pole_sign, vlen);
  VFLOAT pole_result = VFRDIV_VF_M
    (finite_cos_lattice, pole_zero, fp_posOne_f, vlen);
  vy_special = VMERGE_VVM_F
    (vy_special, pole_result, finite_cos_lattice, vlen);
  special_args = __riscv_vmor (special_args, lattice_mask, vlen);

  /* Sanitize exact lattice lanes after classification and before the source
     polynomial.  q/t themselves are already safe because vx_core excludes
     NaN/Inf/tiny/large lanes. */
  VFLOAT t_core = VFMERGE_VFM (t_arg, fp_posZero_f, lattice_mask, vlen);
  VFLOAT s = VFMUL_VV (t_core, t_core, vlen);
  VFLOAT s2_hi, s2_lo;
  RVV_DFMUL_VF_VF
    (t_core, t_core, s2_hi, s2_lo, vlen);

  VBOOL cos_use_cos = __riscv_vmnot (sin_use_cos, vlen);
  VBOOL sin_flip = __riscv_vmseq
    (__riscv_vand (q, 4, vlen), 4, vlen);
  VUINT q_plus2 = I_AS_U_F (__riscv_vadd (q, 2, vlen));
  VBOOL cos_flip = __riscv_vmseq
    (__riscv_vand (q_plus2, 4, vlen), 4, vlen);

  VFLOAT sin_hi, sin_lo, cos_hi, cos_lo;
  RVV_LIBMVEC_IMPL_NAME (tanpif_component_pair, LMUL)
    (t_core, s, s2_hi, s2_lo, sin_use_cos, sin_flip,
     &sin_hi, &sin_lo, vlen);
  RVV_LIBMVEC_IMPL_NAME (tanpif_component_pair, LMUL)
    (t_core, s, s2_hi, s2_lo, cos_use_cos, cos_flip,
     &cos_hi, &cos_lo, vlen);

  VFLOAT sinpi = VFADD_VV (sin_hi, sin_lo, vlen);
  VFLOAT cospi = VFADD_VV (cos_hi, cos_lo, vlen);

  /* Avoid 0/0 on prepared pole lanes.  The final merge supplies the signed
     infinity; all ordinary lanes use exactly one source-shaped binary32
     division before the clean-side compensated quotient refinement. */
  VFLOAT sin_safe = VFMERGE_VFM (sinpi, 1.0f, cos_lattice, vlen);
  VFLOAT cos_safe = VFMERGE_VFM (cospi, 1.0f, cos_lattice, vlen);
  VFLOAT y0 = VFDIV_VV (sin_safe, cos_safe, vlen);

  /* Keep the source component outputs as double-floats for the quotient
     correction.  This is a clean-only numerical finish: it does not change
     the SLEEF reduction, polynomial, or source component reconstruction, and
     it is disabled on every lane whose result was prepared by the EH path. */
  VBOOL refine_mask = __riscv_vmnot (special_args, vlen);
  VFLOAT y_safe = VMERGE_VVM_F
    (VFMV_VF_F (fp_posZero_f, vlen), y0, refine_mask, vlen);
  VFLOAT a_hi = VMERGE_VVM_F
    (VFMV_VF_F (fp_posZero_f, vlen), sin_hi, refine_mask, vlen);
  VFLOAT a_lo = VMERGE_VVM_F
    (VFMV_VF_F (fp_posZero_f, vlen), sin_lo, refine_mask, vlen);
  VFLOAT b_hi = VMERGE_VVM_F
    (VFMV_VF_F (fp_posOne_f, vlen), cos_hi, refine_mask, vlen);
  VFLOAT b_lo = VMERGE_VVM_F
    (VFMV_VF_F (fp_posZero_f, vlen), cos_lo, refine_mask, vlen);
  VFLOAT b = VFADD_VV (b_hi, b_lo, vlen);

  VFLOAT correction = __riscv_vfnmsac (a_hi, y_safe, b_hi, vlen);
  correction = VFADD_VV (correction, a_lo, vlen);
  correction = __riscv_vfnmsac (correction, y_safe, b_lo, vlen);
  VFLOAT y1 = VFADD_VV (y_safe, VFDIV_VV (correction, b, vlen), vlen);
  vy = VMERGE_VVM_F (y0, y1, refine_mask, vlen);
  vy = VMERGE_VVM_F (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}
#undef RVV_TANPIF_CLEAN_LARGE_EXPONENT

#undef LMUL
#undef SIMDLEN
