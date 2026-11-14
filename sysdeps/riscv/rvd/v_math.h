/* Utilities for RVV libmvec routines.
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

/* The importer re-includes the width/LMUL-dependent part of this header for
   each vector instance.  Shared scalar definitions are guarded once below.
   vecmath_config.h supplies intrinsic/FRM adapters and indexed-data layouts;
   this header supplies vector types, shared constants and math components.
   Entry translation units declare their component dependencies before the
   importer, including dependencies of any private fallback skeleton.  */

#ifndef _V_MATH_H
#define _V_MATH_H

#include <riscv_vector.h>
#include <math_private.h>
#include <assert.h>

#include <v_math_names.h>

#include <math.h>

#define __PASTE2_BASE(A, B) A##B
#define __PASTE2(A, B) __PASTE2_BASE (A, B)
#define __PASTE3_BASE(A, B, C) A##B##C
#define __PASTE3(A, B, C) __PASTE3_BASE (A, B, C)
#define __PASTE4_BASE(A, B, C, D) A##B##C##D
#define __PASTE4(A, B, C, D) __PASTE4_BASE (A, B, C, D)
#define __PASTE5_BASE(A, B, C, D, E) A##B##C##D##E
#define __PASTE5(A, B, C, D, E) __PASTE5_BASE (A, B, C, D, E)

static const uint64_t class_sNaN = 0x100;
static const uint64_t class_NaN = 0x300;
static const uint64_t class_negInf = 0x1;
static const uint64_t class_posInf = 0x80;
static const uint64_t class_Inf = 0x81;
static const uint64_t class_negZero = 0x8;
static const uint64_t class_Zero = 0x18;
static const uint64_t class_posZero = 0x10;
static const uint64_t class_Denorm = 0x24;
static const uint64_t class_posDenorm = 0x20;
static const uint64_t class_Subnormal = 0x24;
static const uint64_t class_negative = 0x7;
static const uint64_t class_finite_neg = 0x6;
static const uint64_t class_finite_pos = 0x60;

/* Compile-time constants shared by the source-shaped single-precision
   expm1-family graphs.  These values are scalar constants, rather than
   indexed data, so keep them in the math header instead of a data TU.  */
#define RVV_LN2_INV_F 0x1.715476p+0f
#define RVV_LN2_SPLIT_HI_F 0x1.62e400p-1f
#define RVV_LN2_SPLIT_LO_F 0x1.7f7d1cp-20f
#define RVV_EXPM1F_MAX 88.72283172607421875f
#define RVV_EXPM1F_MIN -16.635532333438687f
#define RVV_EXPM1F_POLY0 0.1980960224e-3f
#define RVV_EXPM1F_POLY1 0.1394256484e-2f
#define RVV_EXPM1F_POLY2 0.8333456703e-2f
#define RVV_EXPM1F_POLY3 0.4166637361e-1f
#define RVV_EXPM1F_TAYLOR_C \
  0.166666659414234244790680580464e+0f
#define RVV_EXPM1F_MIN_SUBNORMAL 0x1.0p-149f

/* Exponential polynomial used by expf and the fastpowf reconstruction.
   The expm1 pair graph above has a distinct coefficient set.  */
#define RVV_EXP_POLY0_F 0.000198527617612853646278381f
#define RVV_EXP_POLY1_F 0.00139304355252534151077271f
#define RVV_EXP_POLY2_F 0.00833336077630519866943359f
#define RVV_EXP_POLY3_F 0.0416664853692054748535156f
#define RVV_EXP_POLY4_F 0.166666671633720397949219f
#define RVV_EXP_POLY5_F 0.5f

#define RVV_HALF_F 0.5f
#define RVV_TWO_F 2.0f

#define RVV_LIBMVEC_HYPERBOLIC_LARGE_INPUT 88.0f
#define RVV_LIBMVEC_HYPERBOLIC_OVERFLOW 89.415985f
#define RVV_HYPERBOLIC_SATURATION_LIMIT_F 89.0f

#define RVV_EXP2_MAX_INPUT_F 128.0f

/* Scalar constants shared by single-precision trigonometric reductions.
   The exponent-selected rempif table remains indexed data; the values
   below are compile-time constants.  */
#define RVV_ONE_OVER_PI_F 0x1.45f306p-2f
#define RVV_ONE_OVER_PI_LO_F 0x1.b93910p-27f
#define RVV_PI_F 0x1.921fb6p+1f
#define RVV_PI_LO_F -0x1.777a5cp-24f
#define RVV_PIBY2_F 0x1.921fb6p+0f
#define RVV_PIBY2_LO_F -0x1.777a5cp-25f
#define RVV_PIBY4_F 0x1.921fb6p-1f
#define RVV_PIBY4_LO_F -0x1.777a5cp-26f
#define RVV_TRIG_RANGE_MAX2 125.0f
#define RVV_TRIG_U35_RANGE_MAX_F 39000.0f
#define RVV_TRIG_TWO_OVER_PI 0x1.45f306p-1f
#define RVV_TRIG_REMPI_TWO23 8388608.0f
#define RVV_TRIG_REMPI_FOUR 4.0f
#define RVV_TRIG_REMPI_NEG_QUARTER -0.25f
#define RVV_TRIG_REMPI_NEG_FOUR -4.0f
#define RVV_TRIG_REMPI_SMALL 0.7f

#define RVV_TRIG_NEG_PI_A2_F -3.1414794921875f
#define RVV_TRIG_NEG_PI_B2_F -0.00011315941810607910156f
#define RVV_TRIG_NEG_PI_C2_F -1.9841872589410058936e-09f
/* Four-part split used by the u35 fallbacks outside the small interval.  */
#define RVV_TRIG_NEG_PI_A_F -3.140625f
#define RVV_TRIG_NEG_PI_B_F -0.0009670257568359375f
#define RVV_TRIG_NEG_PI_C_F -6.2771141529083251953e-07f
#define RVV_TRIG_NEG_PI_D_F -1.2154201256553420762e-10f

#define RVV_SINF_REMPI_EXPONENT_BIAS 25
#define RVV_SINF_REMPI_SCALE_LIMIT (90 - 25)
#define RVV_SINF_REMPI_SCALE -64
#define RVV_SINF_REMPI_INDEX_SHIFT 4

#define RVV_TRIG_NEG_PIBY2_A2_F \
  (-3.1414794921875f * 0.5f)
#define RVV_TRIG_NEG_PIBY2_B2_F \
  (-0.00011315941810607910156f * 0.5f)
#define RVV_TRIG_NEG_PIBY2_C2_F \
  (-1.9841872589410058936e-09f * 0.5f)

/* Shared fast sine polynomial, also used after the fast cosine
   phase reduction.  Float and source double spellings remain distinct.  */
#ifndef RVV_FASTCOSF_CONSTANTS
# define RVV_FASTCOSF_CONSTANTS
# define RVV_FASTTRIG_POLY0_F -0.1881748176e-3f
# define RVV_FASTTRIG_POLY1_F +0.8323502727e-2f
# define RVV_FASTTRIG_POLY2_F -0.1666651368e+0f
# define RVV_FASTTRIG_POLY0_D -0.1881748176e-3
# define RVV_FASTTRIG_POLY1_D +0.8323502727e-2
# define RVV_FASTTRIG_POLY2_D -0.1666651368e+0
#endif

#ifndef RVV_ERFF_CONSTANTS
# define RVV_ERFF_CONSTANTS

# define RVV_ERFF_TINY_THRESHOLD_F 1e-4f

#endif

/* Reduced-angle sine polynomial shared by sine/cosine and u35 fallback.  */
#define RVV_TRIG_SIN_POLY0_F 2.6083159809786593541503e-06f
#define RVV_TRIG_SIN_POLY1_F -0.0001981069071916863322258f
#define RVV_TRIG_SIN_POLY2_F 0.00833307858556509017944336f
#define RVV_TRIG_SIN_POLY3_F -0.166666597127914428710938f

/* Shared constants for the source-original single-precision vilogbk graph.  */
#define RVV_F32_EXPONENT_MASK 0xffu
#define RVV_F32_EXPONENT_BIAS 0x7f
#define RVV_F32_EXPONENT_SCALED_BIAS (64 + 0x7f)

#endif

/* Undefine previous LMUL-dependent macros to allow redefinition */
#undef MAKE_VTYPE
#undef MAKE_TYPE
#undef MAKE_FUNC
#undef MAKE_VBOOL
#undef MAKE_REINTERPRET
#undef VFLOAT
#undef VFLOAT_F
#undef INT
#undef VINT
#undef VINT_F
#undef UINT
#undef VUINT
#undef VUINT_F
#undef VBOOL
#undef VBOOL_F
#undef F_AS_I
#undef F_AS_I_F
#undef F_AS_U
#undef F_AS_U_F
#undef I_AS_F
#undef I_AS_F_F
#undef U_AS_F
#undef U_AS_F_F
#undef I_AS_U
#undef I_AS_U_F
#undef U_AS_I
#undef U_AS_I_F
#undef VMVI_VX
#undef VMVI_VX_F
#undef VMVU_VX
#undef VMVU_VX_F
#undef VFMV_VF
#undef VFMV_VF_F
#undef EXP_BIAS
#undef MAN_LEN
#undef EXP_BIAS_F
#undef MAN_LEN_F
#undef BIT_WIDTH_F
#undef fp_negOne_f
#undef fp_sNaN_f
#undef fp_qNaN_f
#undef VGATHER_F64
#undef VGATHER_U64
#undef RVV_F32_WIDE_LMUL
#undef RVV_F32_WIDE_D
#undef RVV_F32_WIDE_U
#undef RVV_F32_WIDE_I
#undef RVV_F32_WIDE_IMV
#undef RVV_F32_WIDE_U2I
#undef RVV_F32_WIDE_VL
#undef RVV_F32_WIDE_NC
#undef RVV_F32_WIDE_MV
#undef RVV_F32_WIDE_F2U
#undef RVV_F32_WIDE_U2F

#define MAKE_VTYPE(A) __PASTE3 (A, BIT_WIDTH, __PASTE3 (m, LMUL, _t))
#define MAKE_TYPE(A) __PASTE3 (A, BIT_WIDTH, _t)
#define MAKE_FUNC(A) __PASTE3 (A, BIT_WIDTH, __PASTE2 (m, LMUL))

#if (BIT_WIDTH == 64)
# define EXP_BIAS 1023
# define MAN_LEN 52
# ifndef _V_MATH_SCALAR_64
#  define _V_MATH_SCALAR_64
typedef double scalar_t;
static const scalar_t fp_sNaN = __builtin_nans ("");
static const scalar_t fp_qNaN = __builtin_nan ("");
static const scalar_t fp_negInf = -__builtin_inf ();
static const scalar_t fp_negZero = -0.;
static const scalar_t fp_posZero = 0.0;
static const scalar_t fp_posOne = 0x1.0p0;
static const scalar_t fp_negOne = -0x1.0p0;
static const scalar_t fp_posHalf = 0x1.0p-1;
static const scalar_t fp_posInf = __builtin_inf ();
# endif
#elif (BIT_WIDTH == 32)
# define EXP_BIAS 127
# define MAN_LEN 23
# ifndef _V_MATH_SCALAR_32
#  define _V_MATH_SCALAR_32
typedef float scalar_t;
static const scalar_t fp_sNaN = __builtin_nansf ("");
static const scalar_t fp_qNaN = __builtin_nanf ("");
static const scalar_t fp_negInf = -__builtin_inff ();
static const scalar_t fp_negZero = -0.f;
static const scalar_t fp_posZero = 0.0f;
static const scalar_t fp_posOne = 0x1.0p0f;
static const scalar_t fp_negOne = -0x1.0p0f;
static const scalar_t fp_posHalf = 0x1.0p-1f;
static const scalar_t fp_posInf = __builtin_inff ();
# endif
#else
# error "requested BIT_WIDTH unsupported"
#endif

#define EXP_BIAS_F EXP_BIAS
#define MAN_LEN_F MAN_LEN
#define BIT_WIDTH_F BIT_WIDTH
#define fp_posOne_f fp_posOne
#define fp_posZero_f fp_posZero
#define fp_posInf_f fp_posInf
#define fp_negInf_f fp_negInf
#define fp_negZero_f fp_negZero
#define fp_negOne_f fp_negOne
#define fp_sNaN_f fp_sNaN
#define fp_qNaN_f fp_qNaN

/* For MAKE_VBOOL, the value is BIT_WIDTH/LMUL for the current element size. */
#if (BIT_WIDTH == 64)
# if (LMUL == 1)
#  define MAKE_VBOOL(A) __PASTE3 (A, 64, _t)
# elif (LMUL == 2)
#  define MAKE_VBOOL(A) __PASTE3 (A, 32, _t)
# elif (LMUL == 4)
#  define MAKE_VBOOL(A) __PASTE3 (A, 16, _t)
# elif (LMUL == 8)
#  define MAKE_VBOOL(A) __PASTE3 (A, 8, _t)
# else
#  error "requested LMUL unsupported"
# endif
#elif (BIT_WIDTH == 32)
# if (LMUL == 1)
#  define MAKE_VBOOL(A) __PASTE3 (A, 32, _t)
# elif (LMUL == 2)
#  define MAKE_VBOOL(A) __PASTE3 (A, 16, _t)
# elif (LMUL == 4)
#  define MAKE_VBOOL(A) __PASTE3 (A, 8, _t)
# elif (LMUL == 8)
#  define MAKE_VBOOL(A) __PASTE3 (A, 4, _t)
# else
#  error "requested LMUL unsupported"
# endif
#else
# error "requested BIT_WIDTH unsupported"
#endif
#define MAKE_REINTERPRET(A, B)                                                \
  __PASTE5 (__riscv_vreinterpret_v_, A, __PASTE4 (BIT_WIDTH, m, LMUL, _), B,  \
            __PASTE3 (BIT_WIDTH, m, LMUL))
#define VFLOAT MAKE_VTYPE (vfloat)
#define VFLOAT_F VFLOAT
#define INT MAKE_TYPE (int)
#define VINT MAKE_VTYPE (vint)
#define VINT_F VINT
#define UINT MAKE_TYPE (uint)
#define VUINT MAKE_VTYPE (vuint)
#define VUINT_F VUINT
#define VBOOL MAKE_VBOOL (vbool)
#define VBOOL_F VBOOL

#define F_AS_I MAKE_REINTERPRET (f, i)
#define F_AS_U MAKE_REINTERPRET (f, u)
#define I_AS_F MAKE_REINTERPRET (i, f)
#define U_AS_F MAKE_REINTERPRET (u, f)
#define I_AS_U MAKE_REINTERPRET (i, u)
#define U_AS_I MAKE_REINTERPRET (u, i)

#define VMVI_VX MAKE_FUNC (__riscv_vmv_v_x_i)
#define VMVU_VX MAKE_FUNC (__riscv_vmv_v_x_u)
#define VFMV_VF MAKE_FUNC (__riscv_vfmv_v_f_f)

/* Float-qualified spellings used by single-precision kernels.  The
   importer already selects the element width, so these are aliases rather
   than a second intrinsic family.  */
#define F_AS_I_F F_AS_I
#define F_AS_U_F F_AS_U
#define I_AS_F_F I_AS_F
#define U_AS_F_F U_AS_F
#define I_AS_U_F I_AS_U
#define U_AS_I_F U_AS_I
#define VMVI_VX_F VMVI_VX
#define VMVU_VX_F VMVU_VX
#define VFMV_VF_F VFMV_VF

#define IDENTIFY_F IDENTIFY

/* Binary32 lanes widened to binary64, shared by powf and gamma repair.
   LMUL=8 stays with the importers' existing split/fallback paths.  */
#if (BIT_WIDTH == 32) && ((LMUL == 1) || (LMUL == 2) || (LMUL == 4))
# if LMUL == 1
#  define RVV_F32_WIDE_LMUL 2
# elif LMUL == 2
#  define RVV_F32_WIDE_LMUL 4
# else
#  define RVV_F32_WIDE_LMUL 8
# endif
/* Widened loads use 32-bit byte offsets for floating data, and 64-bit
   byte offsets for integer data.  No widened register group exists at m8.  */
# define VGATHER_F64 \
  __PASTE2 (__riscv_vluxei32_v_f64m, RVV_F32_WIDE_LMUL)
# define VGATHER_U64 \
  __PASTE2 (__riscv_vluxei64_v_u64m, RVV_F32_WIDE_LMUL)
# define RVV_F32_WIDE_D __PASTE3 (vfloat64m, RVV_F32_WIDE_LMUL, _t)
# define RVV_F32_WIDE_U __PASTE3 (vuint64m, RVV_F32_WIDE_LMUL, _t)
# define RVV_F32_WIDE_I __PASTE3 (vint64m, RVV_F32_WIDE_LMUL, _t)
# define RVV_F32_WIDE_IMV __PASTE2 (__riscv_vmv_v_x_i64m, RVV_F32_WIDE_LMUL)
# define RVV_F32_WIDE_U2I                                                     \
  __PASTE4 (__riscv_vreinterpret_v_u64m, RVV_F32_WIDE_LMUL,                   \
            _i64m, RVV_F32_WIDE_LMUL)
# define RVV_F32_WIDE_VL \
  __PASTE2 (__riscv_vfwcvt_f_f_v_f64m, RVV_F32_WIDE_LMUL)
# define RVV_F32_WIDE_NC __PASTE2 (__riscv_vfncvt_f_f_w_f32m, LMUL)
# define RVV_F32_WIDE_MV __PASTE2 (__riscv_vfmv_v_f_f64m, RVV_F32_WIDE_LMUL)
# define RVV_F32_WIDE_F2U                                                     \
  __PASTE4 (__riscv_vreinterpret_v_f64m, RVV_F32_WIDE_LMUL,                   \
            _u64m, RVV_F32_WIDE_LMUL)
# define RVV_F32_WIDE_U2F                                                     \
  __PASTE4 (__riscv_vreinterpret_v_u64m, RVV_F32_WIDE_LMUL,                   \
            _f64m, RVV_F32_WIDE_LMUL)
#endif

#ifndef RVV_LIBMVEC_TRIG_DOUBLE_HELPERS
#define RVV_LIBMVEC_TRIG_DOUBLE_HELPERS

#define PIBY2_INV 0x1.45f306dc9c883p-1
#define PIBY2_HI 0x1.921fb54442d18p+0
#define PIBY2_MID 0x1.1a62633145c07p-54
#define PIBY2_LO -0x1.f1976b7ed8fbcp-110
#define RVV_PI_HI_D 0x1.921fb54442d18p+1
#define RVV_PI_MID_D 0x1.1a62633145c07p-53
#define RVV_PI_Q60 0x3243f6a8885a308dLL
#define RVV_PIBY2_Q60 0x1921fb54442d1847LL
#define RVV_PIBY2_Q61 0x3243f6a8885a308dLL
#define RVV_ONE_OVER_PI_HI_D 0x1.45f306dc9c883p-2
#define RVV_ONE_OVER_PI_LO_D -0x1.6b01ec5417056p-56
#define RVV_ONE_OVER_PI_Q63 0x28be60db9391054aLL
#define RVV_LN2_INV_D 0x1.71547652b82fep+0
#define RVV_LN2_HI_D 0x1.62e42fefa39efp-1
#define RVV_LN2_LO_D 0x1.abc9e3b39803fp-56
#define RVV_LN2_INV_LO_D 0x1.777d0ffda0d24p-56
#define RVV_LOG10_2_HI_D 0x1.34413509f79ffp-2
#define RVV_LOG10_2_LO_D -0x1.9dc1da994fd00p-59
#define RVV_LOG10_E_HI_D 0x1.bcb7b1526e50ep-2
#define RVV_LOG10_E_LO_D 0x1.95355baaafad3p-57
#define RVV_EXP_X_MAX_D 0x1.65p+9
#define RVV_LOG2_HI_D 0x1.62e42fefa4000p-1
#define RVV_LOG2_LO_D -0x1.8432a1b0e2634p-43
#define RVV_LOG2_HI_NEG_D (-RVV_LOG2_HI_D)
#define RVV_LOG2_LO_NEG_D (-RVV_LOG2_LO_D)
#define RVV_LOG2_BY2_HI_D 0x1.62e42fefa4000p-2
#define RVV_LOG2_BY2_LO_D -0x1.8432a1b0e2634p-44

/* Fixed-point log coefficients shared by lgamma and tgamma.  Both use
   w = 2(x-1)/(x+1) in Q64 and the same mixed-Q Horner scaling.  */
#define RVV_GAMMA_LOG_P0_I 0x5555555555555090
#define RVV_GAMMA_LOG_P1_I 0x666666666686863a
#define RVV_GAMMA_LOG_P2_I 0x49249248fc99ba4b
#define RVV_GAMMA_LOG_P3_I 0x71c71ca402e164fa
#define RVV_GAMMA_LOG_P4_I 0x5d1733e3ae94dde0
#define RVV_GAMMA_LOG_P5_I 0x4ec8b69784234032
#define RVV_GAMMA_LOG_P6_I 0x43cc44a056dc3c93
#define RVV_GAMMA_LOG_P7_I 0x4432439bb76e7d74

#define RVV_ONE_Q60 0x1000000000000000LL
#define RVV_ONE_OVER_3_D 0x1.5555555555555p-2
#define RVV_THIRD_Q62 0x1555555555555555LL
#define RVV_ONE_Q62 0x4000000000000000LL
#define RVV_COSPI_POLY_RIGHT_SEED_A -0x1.8f5dd75850673p-37
#define RVV_COSPI_POLY_RIGHT_SEED_B 0x1.5d8b5ae12066ap-33
#define RVV_COSPI_POLY_RIGHT_OUTER_A -0x1.27e4f72551e3dp-22
#define RVV_COSPI_POLY_RIGHT_OUTER_B 0x1.71de35553ddb6p-19
#define RVV_COSPI_POLY_RIGHT_INNER_A 0x1.1ee950032f74cp-29
#define RVV_COSPI_POLY_RIGHT_INNER_B -0x1.ae5e4b94836f8p-26
#define RVV_COSPI_POLY_LEFT_SEED_A 0x1.a01a019b77545p-16
#define RVV_COSPI_POLY_LEFT_SEED_B -0x1.a01a019be932ap-13
#define RVV_COSPI_POLY_LEFT_OUTER_A 0x1.5555555555546p-5
#define RVV_COSPI_POLY_LEFT_OUTER_B -0x1.5555555555548p-3
#define RVV_COSPI_POLY_LEFT_INNER_A -0x1.6c16c16c1450cp-10
#define RVV_COSPI_POLY_LEFT_INNER_B 0x1.111111110f730p-7
#define RVV_FLT_MIN_F 0x1.0p-126f
#define RVV_FLT_MAX_F 0x1.fffffep+127f
#define RVV_FLT_EXACT_INT_LIMIT_F 0x1.0p24f
#define RVV_SQRT_FLT_MAX_F 1.8446743e19f
/* Exact power-of-two normalization preserves the matching exponent bias.  */
#define RVV_F32_NORMALIZE_SCALE_F 0x1.0p64f
#define RVV_F32_NORMALIZE_THRESHOLD_F 0x1.0p-64f
/* Scaling both ratio operands by 2^24 preserves the quotient.  */
#define RVV_F32_RATIO_SCALE_F 0x1.0p24f
#define RVV_LIBMVEC_HYPERBOLIC_TINY_CORRECTION_F 0x1.0p-60f
#define RVV_COSH_P_EVEN0_D 0x1.555555555555ap-3
#define RVV_COSH_P_EVEN1_D 0x1.111111110ef6ap-7
#define RVV_COSH_P_EVEN2_D 0x1.a01a01b32b633p-13
#define RVV_COSH_P_EVEN3_D 0x1.71ddef82f4beep-19
#define RVV_COSH_P_EVEN4_D 0x1.af6eacd796f0bp-26
#define RVV_COSH_P_ODD0_D 0x1.5555555553aefp-5
#define RVV_COSH_P_ODD1_D 0x1.6c16c17a09506p-10
#define RVV_COSH_P_ODD2_D 0x1.a019b37a2b3dfp-16
#define RVV_COSH_P_ODD3_D 0x1.289788d8bdadfp-22
#define RVV_TWO_D 0x1.0p1
#define RVV_Q63_SCALE_D 0x1.0p63
#define RVV_Q60_SCALE_D 0x1.0p-60
#define RVV_ERFC_MIN_CLIP_D 0x1.0p-60
#define RVV_Q63_INV_SCALE_D 0x1.0p-63
#define RVV_ERFC_EXP_P_RIGHT_BASE_I 0x1acc4c50c4
#define RVV_ERFC_EXP_P_LEFT_BASE_I 0x888888889fe9c4
#define RVV_ERFC_EXP_P_RIGHT0_I 0x16c16c185646e2LL
#define RVV_ERFC_EXP_P_RIGHT1_I 0x3403401a3f740LL
#define RVV_ERFC_EXP_P_RIGHT2_I 0x680665cc2958LL
#define RVV_ERFC_EXP_P_RIGHT3_I 0xb8efdcde680LL
#define RVV_ERFC_EXP_P_RIGHT4_I 0x128afc94c08LL
#define RVV_ERFC_EXP_P_LEFT0_I 0x4000000000000000LL
#define RVV_ERFC_EXP_P_LEFT1_I 0x40000000000000edLL
#define RVV_ERFC_EXP_P_LEFT2_I 0x2000000000001659LL
#define RVV_ERFC_EXP_P_LEFT3_I 0xaaaaaaaaaaa201bLL
#define RVV_ERFC_EXP_P_LEFT4_I 0x2aaaaaaaaa03367LL
#define RVV_ERFINV_P_LEFT0_I -0x48dbe9f5b3eabaaLL
#define RVV_ERFINV_P_LEFT1_I -0xb35279f1a626ae5LL
#define RVV_ERFINV_P_LEFT2_I 0x33789911873d184aLL
#define RVV_ERFINV_P_LEFT3_I -0x1bf9138fc77c0fbfLL
#define RVV_ERFINV_P_LEFT4_I -0x2d4ec43bc48403d4LL
#define RVV_ERFINV_P_LEFT5_I 0x2d61deb53842cca1LL
#define RVV_ERFINV_P_LEFT6_I 0x23324eca6b3ff02LL
#define RVV_ERFINV_P_LEFT7_I -0xd4ec1d31542c4fcLL
#define RVV_ERFINV_P_LEFT8_I 0x2ecf3c60308b0f2LL
#define RVV_ERFINV_P_LEFT9_I 0x7c917b3378071eLL
#define RVV_ERFINV_P_LEFT10_I -0x1e09b597f226caLL
#define RVV_ERFINV_Q_LEFT0_I -0x52366e5b14c0970LL
#define RVV_ERFINV_Q_LEFT1_I -0xca57e95abcc599bLL
#define RVV_ERFINV_Q_LEFT2_I 0x3b6c91ec67f5759cLL
#define RVV_ERFINV_Q_LEFT3_I -0x1c40d5daa3be22bcLL
#define RVV_ERFINV_Q_LEFT4_I -0x41f11eb5d837386cLL
#define RVV_ERFINV_Q_LEFT5_I 0x3c6ce478fcd75c9aLL
#define RVV_ERFINV_Q_LEFT6_I 0xbb1cd7270cfba1dLL
#define RVV_ERFINV_Q_LEFT7_I -0x1988a4116498f1afLL
#define RVV_ERFINV_Q_LEFT8_I 0x44dc3042f103d20LL
#define RVV_ERFINV_Q_LEFT9_I 0x2390e683d02edf3LL
#define RVV_ERFINV_Q_LEFT10_I -0x8ec66f2a7e410cLL
#define RVV_ERFINV_P_RIGHT0_I 0x17a0bb69321dfLL
#define RVV_ERFINV_P_RIGHT1_I 0x402eb416ae6015LL
#define RVV_ERFINV_P_RIGHT2_I 0x2973eb18028ce34LL
#define RVV_ERFINV_P_RIGHT3_I 0x8034a7ece1d5370LL
#define RVV_ERFINV_P_RIGHT4_I 0xa76c08a74dae273LL
#define RVV_ERFINV_P_RIGHT5_I 0x11dd3876b83dd078LL
#define RVV_ERFINV_P_RIGHT6_I 0xfdd7693c3b77653LL
#define RVV_ERFINV_P_RIGHT7_I 0xb33d66152b3c223LL
#define RVV_ERFINV_P_RIGHT8_I 0x5a564c28c6a41a9LL
#define RVV_ERFINV_P_RIGHT9_I 0x1190449fe630213LL
#define RVV_ERFINV_P_RIGHT10_I -0x659c784274e1LL
#define RVV_ERFINV_Q_RIGHT0_I 0x17a09aabf9ceeLL
#define RVV_ERFINV_Q_RIGHT1_I 0x4030b9059ffcadLL
#define RVV_ERFINV_Q_RIGHT2_I 0x29b26b0d87f7855LL
#define RVV_ERFINV_Q_RIGHT3_I 0x87572a13d3fa2ddLL
#define RVV_ERFINV_Q_RIGHT4_I 0xd7a728b5620ac3cLL
#define RVV_ERFINV_Q_RIGHT5_I 0x1754392b473fd439LL
#define RVV_ERFINV_Q_RIGHT6_I 0x1791b9a091a816c2LL
#define RVV_ERFINV_Q_RIGHT7_I 0x167f71db9e13b075LL
#define RVV_ERFINV_Q_RIGHT8_I 0xcb9f5f3e5e618a4LL
#define RVV_ERFINV_Q_RIGHT9_I 0x68271fae767c68eLL
#define RVV_ERFINV_Q_RIGHT10_I 0x13745c4fa224b25LL
#define RVV_ERFINV_LOG_POLY_RIGHT0_D 0x1.74681ff881228p-14
#define RVV_ERFINV_LOG_POLY_RIGHT1_D 0x1.39751be23e4a3p-16
#define RVV_ERFINV_LOG_POLY_RIGHT2_D 0x1.30a893993e73dp-18
#define RVV_ERFINV_LOG_POLY_LEFT0_D 0x1.999999996ce82p-7
#define RVV_ERFINV_LOG_POLY_LEFT1_D 0x1.249249501b1adp-9
#define RVV_ERFINV_LOG_POLY_LEFT2_D 0x1.c71c47e7189f6p-12
#define RVV_ERFINV_LOG_POLY_LEFT3_D 0x1.55555555555dbp-4
#define RVV_ERFCINV_P_TINY_HI0_I -0x8593442eLL
#define RVV_ERFCINV_P_TINY_HI1_I -0x7f3dc156b1LL
#define RVV_ERFCINV_P_TINY_HI2_I -0x20dbbc67b1b8LL
#define RVV_ERFCINV_P_TINY_HI3_I -0x30c75b8264d44LL
#define RVV_ERFCINV_P_TINY_HI4_I -0x1ab06f39e5addeLL
#define RVV_ERFCINV_P_TINY_HI5_I -0x3d698fc2964a9cLL
#define RVV_ERFCINV_P_TINY_HI6_I 0x7f7d6a748d0c2fLL
#define RVV_ERFCINV_P_TINY_HI7_I 0x18b100818c77848LL
#define RVV_ERFCINV_P_TINY_HI8_I 0x4be1ed5d031774LL
#define RVV_ERFCINV_P_TINY_HI9_I 0x156a7e2e54e260LL
#define RVV_ERFCINV_P_TINY_LO0_I -0x4e7245b3LL
#define RVV_ERFCINV_P_TINY_LO1_I -0x1f0300096LL
#define RVV_ERFCINV_P_TINY_LO2_I -0xbc59b742LL
#define RVV_ERFCINV_P_TINY_LO3_I -0x18a421ab9LL
#define RVV_ERFCINV_P_TINY_LO4_I -0x180f2a477LL
#define RVV_ERFCINV_P_TINY_LO5_I 0xc3d4ab0bLL
#define RVV_ERFCINV_P_TINY_LO6_I 0x1729754e9LL
#define RVV_ERFCINV_P_TINY_LO7_I 0x1aca73439LL
#define RVV_ERFCINV_P_TINY_LO8_I -0x3b6c5afbLL
#define RVV_ERFCINV_P_TINY_LO9_I 0x1a0c336beLL
#define RVV_ERFCINV_Q_TINY_HI0_I -0x85933cdaLL
#define RVV_ERFCINV_Q_TINY_HI1_I -0x7f3de4b69fLL
#define RVV_ERFCINV_Q_TINY_HI2_I -0x20dd8dc1da27LL
#define RVV_ERFCINV_Q_TINY_HI3_I -0x30dc92d1cd231LL
#define RVV_ERFCINV_Q_TINY_HI4_I -0x1af5fcee397d58LL
#define RVV_ERFCINV_Q_TINY_HI5_I -0x42639eeec1d051LL
#define RVV_ERFCINV_Q_TINY_HI6_I 0x6182b99f6ca998LL
#define RVV_ERFCINV_Q_TINY_HI7_I 0x17a6848dc07624aLL
#define RVV_ERFCINV_Q_TINY_HI8_I 0x105ecd6aac52b12LL
#define RVV_ERFCINV_Q_TINY_HI9_I 0xbc944d4f8282afLL
#define RVV_ERFCINV_Q_TINY_LO0_I -0xb5b39d61LL
#define RVV_ERFCINV_Q_TINY_LO1_I -0x151d1cd35LL
#define RVV_ERFCINV_Q_TINY_LO2_I -0x1706945d7LL
#define RVV_ERFCINV_Q_TINY_LO3_I 0xabde03f9LL
#define RVV_ERFCINV_Q_TINY_LO4_I -0xc3530d28LL
#define RVV_ERFCINV_Q_TINY_LO5_I 0x662b41ecLL
#define RVV_ERFCINV_Q_TINY_LO6_I 0x938a5e35LL
#define RVV_ERFCINV_Q_TINY_LO7_I 0x8a0484b7LL
#define RVV_ERFCINV_Q_TINY_LO8_I 0x1d1e38258LL
#define RVV_ERFCINV_Q_TINY_LO9_I -0x155b50b48LL
#define RVV_ERFINV_DELTA_P0_LEFT_D -0x1.ec7dc41c17860p-2
#define RVV_ERFINV_DELTA_Q0_LEFT_D -0x1.29a0161e99446p-3
#define RVV_ERFINV_DELTA_P0_RIGHT_D -0x1.d622f4cbe0eeep-2
#define RVV_ERFINV_DELTA_Q0_RIGHT_D 0x1.f7e7557a34ae6p-2
/* erfcinv uses the complementary branch labels for these same split
   correction constants.  */
#define RVV_ERFCINV_LEFT_THRESHOLD_D 0x1.2p-2
#define RVV_ERFCINV_TINY_THRESHOLD_D 0x1.0p-52
#define RVV_ERFCINV_LEFT_SEED_D 0x1.0p-3
#define RVV_ERFCINV_SCALE_X_D 0x1.0p60
#define RVV_ERFCINV_TINY_T_SCALE_D 0x1.0p64
#define RVV_ERFCINV_TINY_T_SCALE_INV_D 0x1.0p-64
#define RVV_ERFCINV_TINY_DF_SCALE_D 0x1.0p-34
#define RVV_LN10_HI_D 0x1.26bb1bbb55516p+1
#define RVV_LN10_LO_D -0x1.f48ad494ea3e9p-53
#define RVV_EXP10_X_MAX_D 0x1.36p+8
#define RVV_EXP10_X_MIN_D -0x1.46p+8
#define RVV_EXP_POLY_RIGHT0_D 0x1.71df804f1baa1p-19
#define RVV_EXP_POLY_RIGHT1_D 0x1.28aa3ea739296p-22
#define RVV_EXP_POLY_RIGHT2_D 0x1.acf86201fd199p-26
#define RVV_EXP_POLY_MID0_D 0x1.6c16c1825c970p-10
#define RVV_EXP_POLY_MID1_D 0x1.a01a00fe6f730p-13
#define RVV_EXP_POLY_MID2_D 0x1.a0199e1789c72p-16
#define RVV_EXP_POLY_LEFT0_D 0x1.55555555554d2p-3
#define RVV_EXP_POLY_LEFT1_D 0x1.5555555551307p-5
#define RVV_EXP_POLY_LEFT2_D 0x1.11111111309a4p-7
#define RVV_EXP_POLY_FINAL_D 0x1.0000000000007p-1
#define RVV_HALF_D 0x1.0p-1
/* Bit offsets for splitting exceptional exp2m1/exp10m1 scale factors.  */
#define RVV_EXPM1_SPECIAL_OFFSET 0x6000000000000000ULL
#define RVV_EXPM1_SPECIAL_BIAS1 0x7000000000000000ULL
#define RVV_EXPM1_SPECIAL_BIAS2 0x3010000000000000ULL
#define RVV_EXPM1_POLY_RIGHT0_D 0x1.71ddf7aef0679p-19
#define RVV_EXPM1_POLY_RIGHT1_D 0x1.27e4e210af311p-22
#define RVV_EXPM1_POLY_RIGHT2_D 0x1.af5ff637cd647p-26
#define RVV_EXPM1_POLY_RIGHT3_D 0x1.1f6562eae5ba9p-29
#define RVV_EXPM1_POLY_MID0_D 0x1.6c16c16c166f3p-10
#define RVV_EXPM1_POLY_MID1_D 0x1.a01a01b0207e3p-13
#define RVV_EXPM1_POLY_MID2_D 0x1.a01a01a4af90ap-16
#define RVV_EXPM1_POLY_LEFT0_D 0x1.5555555555559p-3
#define RVV_EXPM1_POLY_LEFT1_D 0x1.5555555555556p-5
#define RVV_EXPM1_POLY_LEFT2_D 0x1.111111110f62ap-7

#define RVV_EXPF_MIN_INPUT_F -104.0f
#define RVV_LOG_LARGE_INPUT_F 0x1.2ced32p+126f
#define RVV_LOG_INV_075_F 0x1.555556p0f

#define RVV_LN2_HI_F 0.69314718246459960938f
#define RVV_LN2_LO_F -1.904654323148236017e-09f
#define RVV_LOG_U1_POLY0_F 0.3027294874e+0f
#define RVV_LOG_U1_POLY1_F 0.3996108174e+0f
#define RVV_LOG_U1_POLY2_F 0.6666694880e+0f

#define RVV_LOG_LARGE_SCALE_F 0x1.0p-4f

#define RVV_LOG2F_SUBNORMAL_EXP_ADJUST 64
#define RVV_LOG2F_X_HI_F 2.8853900432586669922f
#define RVV_LOG2F_X_LO_F 3.2734474483568488616e-08f
#define RVV_LOG2_U1_POLY0_F 0.4374550283e+0f
#define RVV_LOG2_U1_POLY1_F 0.5764790177e+0f
#define RVV_LOG2_U1_POLY2_F 0.9618012905120f
#define RVV_LOG10F_SOURCE_LOG10_2_HI 0.30103001
#define RVV_LOG10F_SOURCE_LOG10_2_LO -1.432098889e-08
#define RVV_LOG10F_SOURCE_TWO_LOG10_E_HI 0.868588984
#define RVV_LOG10F_SOURCE_TWO_LOG10_E_LO -2.170757285e-08

#define RVV_LOG10F_SOURCE_INV_075 (1.0 / 0.75)
#define RVV_LOG10F_SOURCE_SUBNORMAL_EXP_ADJUST 64
#define RVV_LOG10F_SOURCE_POLY0_D 0.1314289868
#define RVV_LOG10F_SOURCE_POLY1_D 0.1735493541
#define RVV_LOG10F_SOURCE_POLY2_D 0.2895309627
#define RVV_LN10_HI_F 2.3025851249694824219f
#define RVV_LN10_LO_F -3.1705172516493593157e-08f
/* log10(2) split used by both exp10f reduction graphs.  */
#define RVV_EXP10F_MAX_INPUT_F 38.5318394191036238941387f
#define RVV_EXP10F_MIN_INPUT_F -50.0f
#define RVV_EXP10F_SOURCE_LN10_HI 2.3025851249694824219
#define RVV_EXP10F_SOURCE_LN10_LO -3.1705172516493593157e-08
/* The sine/cosine reconstruction is shared by the trig-pi graphs.
   Keep their common coefficients separate from routine EH boundaries.  */
#define RVV_LIBMVEC_TRIGPI_TINY_EXPONENT 99u
#define RVV_TRIGPI_RANGE_MAX4_F 8.0e6f
#define RVV_TRIGPI_RANGE_MAX_F 1.0e+7f
#define RVV_TRIGPI_POLY_COS0_F 0.3093842054e-6f
#define RVV_TRIGPI_POLY_SIN0_F -0.2430611801e-7f
#define RVV_TRIGPI_POLY_COS1_F -0.3657307388e-4f
#define RVV_TRIGPI_POLY_SIN1_F 0.3590577080e-5f
#define RVV_TRIGPI_POLY_COS2_F 0.2490393585e-2f
#define RVV_TRIGPI_POLY_SIN2_F -0.3259917721e-3f
#define RVV_TRIGPI_DF_FIRST_COS_HI_F -0.080745510756969451904f
#define RVV_TRIGPI_DF_FIRST_COS_LO_F -1.3373665339076936258e-09f
#define RVV_TRIGPI_DF_FIRST_SIN_HI_F 0.015854343771934509277f
#define RVV_TRIGPI_DF_FIRST_SIN_LO_F 4.4940051354032242811e-10f
#define RVV_TRIGPI_DF_SECOND_COS_HI_F 0.78539818525314331055f
#define RVV_TRIGPI_DF_SECOND_COS_LO_F -2.1857338617566484855e-08f
#define RVV_TRIGPI_DF_SECOND_SIN_HI_F -0.30842512845993041992f
#define RVV_TRIGPI_DF_SECOND_SIN_LO_F -9.0728339030733922277e-09f

/* Shared log-pair polynomial in the squared atanh variable.  */
#define RVV_LOGK2F_POLY0_F 0.2392828464508056640625f
#define RVV_LOGK2F_POLY1_F 0.28518211841583251953125f
#define RVV_LOGK2F_POLY2_F 0.400005877017974853515625f
#define RVV_LOGK2F_POLY3_F 0.666666686534881591796875f

#ifndef RVV_TGAMMAF_CONSTANTS
# define RVV_TGAMMAF_CONSTANTS
# define RVV_TGAMMAF_SOURCE_SINPIF_C_0_0_D +0.015854343771934509277
# define RVV_TGAMMAF_SOURCE_SINPIF_C_0_1_D -0.080745510756969451904
# define RVV_TGAMMAF_SOURCE_SINPIF_C_1_0_D +4.4940051354032242811e-10
# define RVV_TGAMMAF_SOURCE_SINPIF_C_1_1_D -1.3373665339076936258e-09
# define RVV_TGAMMAF_SOURCE_SINPIF_P_0_0_D -0.30842512845993041992
# define RVV_TGAMMAF_SOURCE_SINPIF_P_0_1_D +0.78539818525314331055
# define RVV_TGAMMAF_SOURCE_SINPIF_P_1_0_D -9.0728339030733922277e-09
# define RVV_TGAMMAF_SOURCE_SINPIF_P_1_1_D -2.1857338617566484855e-08
# define RVV_TGAMMAF_SOURCE_GAMMA_O2_0_D +0.000839498720672087279971000786
# define RVV_TGAMMAF_SOURCE_GAMMA_O2_1_D -5.17179090826059219329394422e-05
# define RVV_TGAMMAF_SOURCE_GAMMA_O2_2_D -0.000592166437353693882857342347
# define RVV_TGAMMAF_SOURCE_GAMMA_O2_3_D +6.97281375836585777403743539e-05
# define RVV_TGAMMAF_SOURCE_GAMMA_O2_4_D +0.000784039221720066627493314301
# define RVV_TGAMMAF_SOURCE_GAMMA_O2_5_D -0.000229472093621399176949318732
# define RVV_TGAMMAF_SOURCE_GAMMA_O2_6_D -0.002681327160493827160473958490
# define RVV_TGAMMAF_SOURCE_GAMMA_O2_7_D +0.003472222222222222222175164840
# define RVV_TGAMMAF_SOURCE_GAMMA_O2_8_D +0.083333333333333333335592087900
# define RVV_GAMMA_O0_POLY0_F +0.9435157776e+0f
# define RVV_GAMMA_O0_POLY1_F +0.8670063615e+0f
# define RVV_GAMMA_O0_POLY2_F +0.4826702476e+0f
# define RVV_GAMMA_O0_POLY3_F -0.8855129778e-1f
# define RVV_GAMMA_O0_POLY4_F +0.1013825238e+0f
# define RVV_GAMMA_O0_POLY5_F -0.1493408978e+0f
# define RVV_GAMMA_O0_POLY6_F +0.1697509140e+0f
# define RVV_GAMMA_O0_POLY7_F -0.2072454542e+0f
# define RVV_GAMMA_O0_POLY8_F +0.2705872357e+0f
# define RVV_GAMMA_O1_POLY0_F +0.1102489550e-3f
# define RVV_GAMMA_O1_POLY1_F +0.8160019934e-4f
# define RVV_GAMMA_O1_POLY2_F +0.1528468856e-3f
# define RVV_GAMMA_O1_POLY3_F -0.2355068718e-3f
# define RVV_GAMMA_O1_POLY4_F +0.4962242092e-3f
# define RVV_GAMMA_O1_POLY5_F -0.1193488017e-2f
# define RVV_GAMMA_O1_POLY6_F +0.2891599433e-2f
# define RVV_GAMMA_O1_POLY7_F -0.7385451812e-2f
# define RVV_GAMMA_O1_POLY8_F +0.2058077045e-1f
# define RVV_GAMMA_C_0_0_F -0.400686534596170958447352690395e+0f
# define RVV_GAMMA_C_0_1_F -0.673523028297382446749257758235e-1f
# define RVV_GAMMA_C_1_0_F +0.822466960142643054450325495997e+0f
# define RVV_GAMMA_C_1_1_F +0.322467033928981157743538726901e+0f
# define RVV_GAMMA_C_2_0_F -0.577215665946766039837398973297e+0f
# define RVV_GAMMA_C_2_1_F +0.422784335087484338986941629852e+0f

# define RVV_TGAMMAF_TINY_F 1e-30f
# define RVV_TGAMMAF_SIN_SCALE_F (1.0f / 4096.0f)
# define RVV_TGAMMAF_SIN_UNSCALE_F 4096.0f
# define RVV_TGAMMAF_TINY_SCALE_F 0x1.0p+60f

# define RVV_TGAMMAF_LOG_SQRT_2PI_D 0.91893853320467278056
# define RVV_TGAMMAF_LOG_PI_D 1.1447298858494001639
# define RVV_TGAMMAF_LOG2_60_D 41.58883083359671856503
# define RVV_TGAMMAF_GAMMA_O0_HI_F 1.2f
# define RVV_TGAMMAF_GAMMA_O2_LO_F 2.3f
# define RVV_TGAMMAF_GAMMA_O2_HI_F 7.0f

#endif

/* The 2^500 * (2/pi) table is owned by v_d_cos_data.c.  */

/* Trigonometric argument reduction for |x| >= 2^24.  */
#define LARGE_ARGUMENT_REDUCTION_Piby2(vx, vlen, x_large, n_xlarge, r_xlarge, \
                                       r_delta_xlarge)                        \
  do                                                                          \
    {                                                                         \
      VBOOL x_not_large = __riscv_vmnot ((x_large), vlen);                    \
      VFLOAT vx_work = __riscv_vfmerge ((vx), 0x1.0p30, x_not_large, vlen);   \
      VINT lsb_x = U_AS_I (__riscv_vsrl (F_AS_U (vx_work), 52, vlen));        \
      lsb_x = __riscv_vand (lsb_x, 0x7ff, vlen);                              \
      lsb_x = __riscv_vsub (lsb_x, 1075, vlen);                               \
      VUINT expo_mask = VMVU_VX (0x7ff, vlen);                                \
      expo_mask = __riscv_vsll (expo_mask, 52, vlen);                         \
      VFLOAT scale = U_AS_F (__riscv_vand (F_AS_U (vx_work), expo_mask,       \
                                           vlen));                            \
      scale = __riscv_vfmul (scale, 0x1.0p-500, vlen);                        \
      expo_mask = __riscv_vnot (expo_mask, vlen);                             \
      VUINT expo_1 = VMVU_VX (0x3ff, vlen);                                   \
      expo_1 = __riscv_vsll (expo_1, 52, vlen);                               \
      vx_work = U_AS_F (__riscv_vand (F_AS_U (vx_work), expo_mask, vlen));    \
      vx_work = U_AS_F (__riscv_vor (F_AS_U (vx_work), expo_1, vlen));        \
      VUINT j_start = I_AS_U (__riscv_vmax (lsb_x, 2, vlen));                 \
      j_start = __riscv_vsub (j_start, 2, vlen);                              \
      j_start = __riscv_vmul (j_start, 20165, vlen);                          \
      j_start = __riscv_vsrl (j_start, 20, vlen);                             \
      VUINT ind = __riscv_vsll (j_start, 3, vlen);                            \
      VFLOAT two_by_pi = __riscv_vluxei64 (__v_cos_data.two_over_pi, ind,     \
                                           vlen);                             \
      VUINT peg_expo = VMVU_VX (1524, vlen);                                  \
      peg_expo = __riscv_vnmsac (peg_expo, 52, j_start, vlen);                \
      VFLOAT peg = U_AS_F (__riscv_vsll (peg_expo, 52, vlen));                \
      peg = __riscv_vfsgnj (peg, two_by_pi, vlen);                            \
      peg = __riscv_vfsgnjx (peg, vx_work, vlen);                             \
      VFLOAT s = __riscv_vfmadd (vx_work, two_by_pi, peg, vlen);              \
      s = __riscv_vfsub (s, peg, vlen);                                       \
      VFLOAT ss = __riscv_vfmsub (vx_work, two_by_pi, s, vlen);               \
      VFLOAT prod_0 = s;                                                      \
      VFLOAT prod_1 = ss;                                                     \
      prod_0 = __riscv_vfmul (prod_0, scale, vlen);                           \
      ind = __riscv_vadd (ind, 8, vlen);                                      \
      two_by_pi = __riscv_vluxei64 (__v_cos_data.two_over_pi, ind, vlen);     \
      peg_expo = __riscv_vsub (peg_expo, 52, vlen);                           \
      peg = U_AS_F (__riscv_vsll (peg_expo, 52, vlen));                       \
      peg = __riscv_vfsgnj (peg, two_by_pi, vlen);                            \
      peg = __riscv_vfsgnjx (peg, vx_work, vlen);                             \
      s = __riscv_vfmadd (vx_work, two_by_pi, peg, vlen);                     \
      s = __riscv_vfsub (s, peg, vlen);                                       \
      ss = __riscv_vfmsub (vx_work, two_by_pi, s, vlen);                      \
      prod_1 = __riscv_vfadd (prod_1, s, vlen);                               \
      VFLOAT prod_2 = I_AS_F (__riscv_vor (F_AS_I (ss), F_AS_I (ss), vlen));  \
      prod_1 = __riscv_vfmul (prod_1, scale, vlen);                           \
      ind = __riscv_vadd (ind, 8, vlen);                                      \
      two_by_pi = __riscv_vluxei64 (__v_cos_data.two_over_pi, ind, vlen);     \
      peg_expo = __riscv_vsub (peg_expo, 52, vlen);                           \
      peg = U_AS_F (__riscv_vsll (peg_expo, 52, vlen));                       \
      peg = __riscv_vfsgnj (peg, two_by_pi, vlen);                            \
      peg = __riscv_vfsgnjx (peg, vx_work, vlen);                             \
      s = __riscv_vfmadd (vx_work, two_by_pi, peg, vlen);                     \
      s = __riscv_vfsub (s, peg, vlen);                                       \
      ss = __riscv_vfmsub (vx_work, two_by_pi, s, vlen);                      \
      prod_2 = __riscv_vfadd (prod_2, s, vlen);                               \
      VFLOAT prod_3 = I_AS_F (__riscv_vor (F_AS_I (ss), F_AS_I (ss), vlen));  \
      prod_2 = __riscv_vfmul (prod_2, scale, vlen);                           \
      VBOOL ignore_prod_0 = __riscv_vmfge (scale, 0x1.0p-446, vlen);          \
      prod_0 = __riscv_vfmerge (prod_0, 0.0, ignore_prod_0, vlen);            \
      VFLOAT flt_n = __riscv_vfmul (prod_0, 0x1.0p-12, vlen);                 \
      (n_xlarge) = __riscv_vfcvt_x (flt_n, vlen);                             \
      flt_n = __riscv_vfcvt_f ((n_xlarge), vlen);                             \
      prod_0 = __riscv_vfnmsac (prod_0, 0x1.0p12, flt_n, vlen);               \
      flt_n = __riscv_vfmul (prod_1, 0x1.0p-12, vlen);                        \
      (n_xlarge) = __riscv_vfcvt_x (flt_n, vlen);                             \
      flt_n = __riscv_vfcvt_f ((n_xlarge), vlen);                             \
      prod_1 = __riscv_vfnmsac (prod_1, 0x1.0p12, flt_n, vlen);               \
      flt_n = __riscv_vfadd (prod_1, prod_2, vlen);                           \
      flt_n = __riscv_vfadd (flt_n, prod_0, vlen);                            \
      (n_xlarge) = __riscv_vfcvt_x (flt_n, vlen);                             \
      flt_n = __riscv_vfcvt_f ((n_xlarge), vlen);                             \
      prod_0 = __riscv_vfsub (prod_0, flt_n, vlen);                           \
      VFLOAT r_hi_local = __riscv_vfadd (prod_0, prod_1, vlen);               \
      VFLOAT r_lo_local = __riscv_vfsub (prod_0, r_hi_local, vlen);           \
      r_lo_local = __riscv_vfadd (r_lo_local, prod_1, vlen);                  \
      VFLOAT tmp_1 = __riscv_vfadd (r_hi_local, prod_2, vlen);                \
      VFLOAT tmp_2 = __riscv_vfsub (r_hi_local, tmp_1, vlen);                 \
      tmp_2 = __riscv_vfadd (tmp_2, prod_2, vlen);                            \
      r_hi_local = tmp_1;                                                     \
      r_lo_local = __riscv_vfadd (r_lo_local, tmp_2, vlen);                   \
      ind = __riscv_vadd (ind, 8, vlen);                                      \
      two_by_pi = __riscv_vluxei64 (__v_cos_data.two_over_pi, ind, vlen);     \
      peg_expo = __riscv_vsub (peg_expo, 52, vlen);                           \
      peg = U_AS_F (__riscv_vsll (peg_expo, 52, vlen));                       \
      peg = __riscv_vfsgnj (peg, two_by_pi, vlen);                            \
      peg = __riscv_vfsgnjx (peg, vx_work, vlen);                             \
      s = __riscv_vfmadd (vx_work, two_by_pi, peg, vlen);                     \
      s = __riscv_vfsub (s, peg, vlen);                                       \
      ss = __riscv_vfmsub (vx_work, two_by_pi, s, vlen);                      \
      prod_3 = __riscv_vfadd (prod_3, s, vlen);                               \
      VFLOAT prod_4 = I_AS_F (__riscv_vor (F_AS_I (ss), F_AS_I (ss), vlen));  \
      prod_3 = __riscv_vfmul (prod_3, scale, vlen);                           \
      tmp_1 = __riscv_vfadd (r_hi_local, prod_3, vlen);                       \
      tmp_2 = __riscv_vfsub (r_hi_local, tmp_1, vlen);                        \
      tmp_2 = __riscv_vfadd (tmp_2, prod_3, vlen);                            \
      r_hi_local = tmp_1;                                                     \
      r_lo_local = __riscv_vfadd (r_lo_local, tmp_2, vlen);                   \
      ind = __riscv_vadd (ind, 8, vlen);                                      \
      two_by_pi = __riscv_vluxei64 (__v_cos_data.two_over_pi, ind, vlen);     \
      peg_expo = __riscv_vsub (peg_expo, 52, vlen);                           \
      peg = U_AS_F (__riscv_vsll (peg_expo, 52, vlen));                       \
      peg = __riscv_vfsgnj (peg, two_by_pi, vlen);                            \
      peg = __riscv_vfsgnjx (peg, vx_work, vlen);                             \
      s = __riscv_vfmadd (vx_work, two_by_pi, peg, vlen);                     \
      s = __riscv_vfsub (s, peg, vlen);                                       \
      prod_4 = __riscv_vfadd (prod_4, s, vlen);                               \
      prod_4 = __riscv_vfmul (prod_4, scale, vlen);                           \
      tmp_1 = __riscv_vfadd (r_hi_local, prod_4, vlen);                       \
      tmp_2 = __riscv_vfsub (r_hi_local, tmp_1, vlen);                        \
      tmp_2 = __riscv_vfadd (tmp_2, prod_4, vlen);                            \
      r_hi_local = tmp_1;                                                     \
      r_lo_local = __riscv_vfadd (r_lo_local, tmp_2, vlen);                   \
      (r_xlarge) = __riscv_vfmul (r_hi_local, PIBY2_HI, vlen);                \
      (r_delta_xlarge)                                                        \
        = __riscv_vfmsub (r_hi_local, PIBY2_HI, (r_xlarge), vlen);            \
      (r_delta_xlarge)                                                        \
        = __riscv_vfmacc ((r_delta_xlarge), PIBY2_MID, r_hi_local, vlen);     \
      (r_delta_xlarge)                                                        \
        = __riscv_vfmacc ((r_delta_xlarge), PIBY2_HI, r_lo_local, vlen);      \
    }                                                                         \
  while (0)

#endif /* RVV_LIBMVEC_TRIG_DOUBLE_HELPERS */

/* Scalar-plus-float-pair addition with an uncompensated high sum.
   Keep its correction order distinct from compensated DFADD2.  */
#ifndef RVV_ERFF_SOURCE_DF_HELPERS
# define RVV_ERFF_SOURCE_DF_HELPERS
# define DFADD_VF2_VF_VF2(a, b_hi, b_lo, r_hi, r_lo, vlen)                    \
  do                                                                          \
    {                                                                         \
      VFLOAT _a = (a);                                                        \
      VFLOAT _b_hi = (b_hi);                                                  \
      VFLOAT _b_lo = (b_lo);                                                  \
      VFLOAT _s = VFADD_VV (_a, _b_hi, (vlen));                               \
      VFLOAT _v = VFSUB_VV (_s, _a, (vlen));                                  \
      (r_hi) = _s;                                                            \
      (r_lo) = VFADD_VV (VFSUB_VV (_b_hi, _v, (vlen)), _b_lo, (vlen));        \
    }                                                                         \
  while (0)
#endif

/* The asin U1 polynomial is also used by the acos and pi-scaled
   reductions.  Float and double literals remain distinct to preserve
   scalar-to-vector conversion points.  */
#define RVV_ASIN_U1_C0_F 0.1666677296e+0f
#define RVV_ASIN_U1_C1_F 0.7495029271e-1f
#define RVV_ASIN_U1_C2_F 0.4547423869e-1f
#define RVV_ASIN_U1_C3_F 0.2424046025e-1f
#define RVV_ASIN_U1_C4_F 0.4197454825e-1f

/* Double polynomial literals pass through a float conversion at their
   use sites.  Keep them unsuffixed so the conversion remains observable
   under a non-RNE caller FRM.  */
#define RVV_ASIN_U1_C0_D 0.1666677296e+0
#define RVV_ASIN_U1_C1_D 0.7495029271e-1
#define RVV_ASIN_U1_C2_D 0.4547423869e-1
#define RVV_ASIN_U1_C3_D 0.2424046025e-1
#define RVV_ASIN_U1_C4_D 0.4197454825e-1

/* Unmasked float-float arithmetic shared by vector kernels.  Keep
   compensated sums, ordered corrections and nested FMA products
   distinct where their rounding and association differ.  */
#ifndef RVV_F32_DF_HELPERS
#define RVV_F32_DF_HELPERS

#define RVV_DFNORMALIZE_VF2(a_hi, a_lo, r_hi, r_lo, vlen)                     \
  do                                                                          \
    {                                                                         \
      VFLOAT _a_hi = (a_hi);                                                  \
      VFLOAT _a_lo = (a_lo);                                                  \
      VFLOAT _s = VFADD_VV (_a_hi, _a_lo, (vlen));                            \
      (r_hi) = _s;                                                            \
      (r_lo) = VFADD_VV (VFSUB_VV (_a_hi, _s, (vlen)), _a_lo, (vlen));        \
    }                                                                         \
  while (0)

#define RVV_DFNEG_VF2(a_hi, a_lo, r_hi, r_lo, vlen)                           \
  do                                                                          \
    {                                                                         \
      VFLOAT _a_hi = (a_hi);                                                  \
      VFLOAT _a_lo = (a_lo);                                                  \
      (r_hi) = VFNEG_V (_a_hi, (vlen));                                       \
      (r_lo) = VFNEG_V (_a_lo, (vlen));                                       \
    }                                                                         \
  while (0)

#define RVV_DFADD2_VF_VF(x, y, r_hi, r_lo, vlen)                              \
  do                                                                          \
    {                                                                         \
      VFLOAT _x = (x);                                                        \
      VFLOAT _y = (y);                                                        \
      VFLOAT _s = VFADD_VV (_x, _y, (vlen));                                  \
      VFLOAT _v = VFSUB_VV (_s, _x, (vlen));                                  \
      (r_hi) = _s;                                                            \
      (r_lo) = VFADD_VV (                                                     \
          VFSUB_VV (_x, VFSUB_VV (_s, _v, (vlen)), (vlen)),                   \
          VFSUB_VV (_y, _v, (vlen)), (vlen));                                 \
    }                                                                         \
  while (0)

#define RVV_DFADD_VF_VF(x, y, r_hi, r_lo, vlen)                               \
  do                                                                          \
    {                                                                         \
      VFLOAT _x = (x);                                                        \
      VFLOAT _y = (y);                                                        \
      VFLOAT _s = VFADD_VV (_x, _y, (vlen));                                  \
      (r_hi) = _s;                                                            \
      (r_lo) = VFADD_VV (VFSUB_VV (_x, _s, (vlen)), _y, (vlen));              \
    }                                                                         \
  while (0)

#define RVV_DFADD2_VF_VF2(x, y_hi, y_lo, r_hi, r_lo, vlen)                    \
  do                                                                          \
    {                                                                         \
      VFLOAT _x = (x);                                                        \
      VFLOAT _y_hi = (y_hi);                                                  \
      VFLOAT _y_lo = (y_lo);                                                  \
      VFLOAT _s = VFADD_VV (_x, _y_hi, (vlen));                               \
      VFLOAT _v = VFSUB_VV (_s, _x, (vlen));                                  \
      VFLOAT _t = VFADD_VV (                                                  \
          VFSUB_VV (_x, VFSUB_VV (_s, _v, (vlen)), (vlen)),                   \
          VFSUB_VV (_y_hi, _v, (vlen)), (vlen));                              \
      (r_hi) = _s;                                                            \
      (r_lo) = VFADD_VV (_t, _y_lo, (vlen));                                  \
    }                                                                         \
  while (0)

#define RVV_DFADD2_VF2_VF(x_hi, x_lo, y, r_hi, r_lo, vlen)                    \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _y = (y);                                                        \
      VFLOAT _s = VFADD_VV (_x_hi, _y, (vlen));                               \
      VFLOAT _v = VFSUB_VV (_s, _x_hi, (vlen));                               \
      VFLOAT _t = VFADD_VV (                                                  \
          VFSUB_VV (_x_hi, VFSUB_VV (_s, _v, (vlen)), (vlen)),                \
          VFSUB_VV (_y, _v, (vlen)), (vlen));                                 \
      (r_hi) = _s;                                                            \
      (r_lo) = VFADD_VV (_t, _x_lo, (vlen));                                  \
    }                                                                         \
  while (0)

#define RVV_DFADD2_VF2_VF_S(x_hi, x_lo, y, r_hi, r_lo, vlen)                  \
  RVV_DFADD2_VF2_VF ((x_hi), (x_lo), VFMV_VF ((y), (vlen)),                   \
                     (r_hi), (r_lo), (vlen))

#define RVV_DFADD_VF2_VF2_VF(x_hi, x_lo, y, r_hi, r_lo, vlen)                 \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _y = (y);                                                        \
      VFLOAT _s = VFADD_VV (_x_hi, _y, (vlen));                               \
      VFLOAT _t = VFADD_VV (VFSUB_VV (_x_hi, _s, (vlen)), _y, (vlen));        \
      (r_hi) = _s;                                                            \
      (r_lo) = VFADD_VV (_t, _x_lo, (vlen));                                  \
    }                                                                         \
  while (0)

#define RVV_DFADD_VF_VF2(x, y_hi, y_lo, r_hi, r_lo, vlen)                     \
  do                                                                          \
    {                                                                         \
      VFLOAT _x = (x);                                                        \
      VFLOAT _y_hi = (y_hi);                                                  \
      VFLOAT _y_lo = (y_lo);                                                  \
      VFLOAT _s = VFADD_VV (_x, _y_hi, (vlen));                               \
      VFLOAT _t = VFADD_VV (VFSUB_VV (_x, _s, (vlen)), _y_hi, (vlen));        \
      (r_hi) = _s;                                                            \
      (r_lo) = VFADD_VV (_t, _y_lo, (vlen));                                  \
    }                                                                         \
  while (0)

#define RVV_DFADD_VF2_VF2(x_hi, x_lo, y_hi, y_lo, r_hi, r_lo,                 \
                          vlen)                                               \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _y_hi = (y_hi);                                                  \
      VFLOAT _y_lo = (y_lo);                                                  \
      VFLOAT _s = VFADD_VV (_x_hi, _y_hi, (vlen));                            \
      VFLOAT _t = VFADD_VV (VFSUB_VV (_x_hi, _s, (vlen)), _y_hi, (vlen));     \
      _t = VFADD_VV (_t, _x_lo, (vlen));                                      \
      _t = VFADD_VV (_t, _y_lo, (vlen));                                      \
      (r_hi) = _s;                                                            \
      (r_lo) = _t;                                                            \
    }                                                                         \
  while (0)

/* Source dfadd2_vf2_vf2_vf2: compensated pair-plus-pair addition.  */
#define RVV_DFADD2_VF2_VF2(x_hi, x_lo, y_hi, y_lo, r_hi, r_lo,                \
                           vlen)                                              \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _y_hi = (y_hi);                                                  \
      VFLOAT _y_lo = (y_lo);                                                  \
      VFLOAT _s = VFADD_VV (_x_hi, _y_hi, (vlen));                            \
      VFLOAT _v = VFSUB_VV (_s, _x_hi, (vlen));                               \
      VFLOAT _t = VFADD_VV (                                                  \
          VFSUB_VV (_x_hi, VFSUB_VV (_s, _v, (vlen)), (vlen)),                \
          VFSUB_VV (_y_hi, _v, (vlen)), (vlen));                              \
      VFLOAT _lo = VFADD_VV (_x_lo, _y_lo, (vlen));                           \
      (r_hi) = _s;                                                            \
      (r_lo) = VFADD_VV (_t, _lo, (vlen));                                    \
    }                                                                         \
  while (0)

/* Source dfsub_vf2_vf2_vf2: pair subtraction with the source's sequential
   high-part subtraction and low-part correction order.  */
#define RVV_DFSUB_VF2_VF2(x_hi, x_lo, y_hi, y_lo, r_hi, r_lo,                 \
                          vlen)                                               \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _y_hi = (y_hi);                                                  \
      VFLOAT _y_lo = (y_lo);                                                  \
      VFLOAT _s = VFSUB_VV (_x_hi, _y_hi, (vlen));                            \
      VFLOAT _t = VFSUB_VV (_x_hi, _s, (vlen));                               \
      _t = VFSUB_VV (_t, _y_hi, (vlen));                                      \
      _t = VFADD_VV (_t, _x_lo, (vlen));                                      \
      (r_hi) = _s;                                                            \
      (r_lo) = VFSUB_VV (_t, _y_lo, (vlen));                                  \
    }                                                                         \
  while (0)

#define RVV_DFSCALE_VF2_VF(x_hi, x_lo, scale, r_hi, r_lo, vlen)               \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _scale = (scale);                                                \
      (r_hi) = VFMUL_VV (_x_hi, _scale, (vlen));                              \
      (r_lo) = VFMUL_VV (_x_lo, _scale, (vlen));                              \
    }                                                                         \
  while (0)

#define RVV_DFMUL_VF_VF(x, y, r_hi, r_lo, vlen)                               \
  do                                                                          \
    {                                                                         \
      VFLOAT _x = (x);                                                        \
      VFLOAT _y = (y);                                                        \
      VFLOAT _s = VFMUL_VV (_x, _y, (vlen));                                  \
      (r_hi) = _s;                                                            \
      (r_lo) = VFMSUB_VV (_x, _y, _s, (vlen));                                \
    }                                                                         \
  while (0)

#define RVV_DFMUL_VF2_VF(x_hi, x_lo, y, r_hi, r_lo, vlen)                     \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _y = (y);                                                        \
      VFLOAT _s = VFMUL_VV (_x_hi, _y, (vlen));                               \
      (r_hi) = _s;                                                            \
      (r_lo) = VFMADD_VV (_x_lo, _y, VFMSUB_VV (_x_hi, _y, _s, (vlen)),       \
                          (vlen));                                            \
    }                                                                         \
  while (0)

#define RVV_DFMUL_VF2_VF2(x_hi, x_lo, y_hi, y_lo, r_hi, r_lo,                 \
                          vlen)                                               \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _y_hi = (y_hi);                                                  \
      VFLOAT _y_lo = (y_lo);                                                  \
      VFLOAT _s = VFMUL_VV (_x_hi, _y_hi, (vlen));                            \
      VFLOAT _residual = VFMSUB_VV (_x_hi, _y_hi, _s, (vlen));                \
      VFLOAT _cross_hi = VFMADD_VV (_x_lo, _y_hi, _residual, (vlen));         \
      (r_hi) = _s;                                                            \
      (r_lo) = VFMADD_VV (_x_hi, _y_lo, _cross_hi, (vlen));                   \
    }                                                                         \
  while (0)

/* Source dfmul_vf_vf2_vf2: return the collapsed scalar product of two
   double-float pairs with the source's nested FMA association.  */
#define RVV_DFMUL_VF2_VF2_SCALAR(x_hi, x_lo, y_hi, y_lo, result,              \
                                 vlen)                                        \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _y_hi = (y_hi);                                                  \
      VFLOAT _y_lo = (y_lo);                                                  \
      VFLOAT _low = VFMADD_VV (_x_lo, _y_hi,                                  \
                               VFMUL_VV (_x_hi, _y_lo, (vlen)), (vlen));      \
      (result) = VFMADD_VV (_x_hi, _y_hi, _low, (vlen));                      \
    }                                                                         \
  while (0)

/* Source dfrec_vf2_vf in the FMA branch: reciprocal correction for a scalar
   high part retains the source's nested negative-product sequence.  */
#define RVV_DFREC_VF2_VF(x, r_hi, r_lo, vlen)                                 \
  do                                                                          \
    {                                                                         \
      VFLOAT _x = (x);                                                        \
      VFLOAT _t = VFDIV_VV (VFMV_VF (1.0f, (vlen)), _x, (vlen));              \
      VFLOAT _u = VFNMSUB_VV (_x, _t, VFMV_VF (1.0f, (vlen)), (vlen));        \
      (r_hi) = _t;                                                            \
      (r_lo) = VFMUL_VV (_t, _u, (vlen));                                     \
    }                                                                         \
  while (0)

/* Source dfrec_vf2_vf2 in the FMA branch: reciprocal correction retains the
   source's nested negative-product sequence.  */
#define RVV_DFREC_VF2_VF2(x_hi, x_lo, r_hi, r_lo, vlen)                       \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _t = VFDIV_VV (VFMV_VF (1.0f, (vlen)), _x_hi, (vlen));           \
      VFLOAT _u = VFNMSUB_VV (_x_hi, _t, VFMV_VF (1.0f, (vlen)), (vlen));     \
      _u = VFNMSAC_VV (_u, _x_lo, _t, (vlen));                                \
      (r_hi) = _t;                                                            \
      (r_lo) = VFMUL_VV (_t, _u, (vlen));                                     \
    }                                                                         \
  while (0)

#define RVV_DFDIV_VF2_VF2(n_hi, n_lo, d_hi, d_lo, r_hi, r_lo,                 \
                          vlen)                                               \
  do                                                                          \
    {                                                                         \
      VFLOAT _n_hi = (n_hi);                                                  \
      VFLOAT _n_lo = (n_lo);                                                  \
      VFLOAT _d_hi = (d_hi);                                                  \
      VFLOAT _d_lo = (d_lo);                                                  \
      VFLOAT _t = VFDIV_VV (VFMV_VF (1.0f, (vlen)), _d_hi, (vlen));           \
      VFLOAT _s = VFMUL_VV (_n_hi, _t, (vlen));                               \
      VFLOAT _u = VFMSUB_VV (_t, _n_hi, _s, (vlen));                          \
      VFLOAT _v = VFNMSUB_VV (_d_hi, _t, VFMV_VF (1.0f, (vlen)), (vlen));     \
      _v = VFNMSUB_VV (_d_lo, _t, _v, (vlen));                                \
      VFLOAT _nlo_t = VFMADD_VV (_n_lo, _t, _u, (vlen));                      \
      (r_hi) = _s;                                                            \
      (r_lo) = VFMADD_VV (_s, _v, _nlo_t, (vlen));                            \
    }                                                                         \
  while (0)

#define RVV_DFSQU_VF2(x_hi, x_lo, r_hi, r_lo, vlen)                           \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _s = VFMUL_VV (_x_hi, _x_hi, (vlen));                            \
      (r_hi) = _s;                                                            \
      (r_lo) = VFMADD_VV (VFADD_VV (_x_hi, _x_hi, (vlen)), _x_lo,             \
                          VFMSUB_VV (_x_hi, _x_hi, _s, (vlen)), (vlen));      \
    }                                                                         \
  while (0)

/* Source dfsqrt_vf2_vf2 in common/df.h.  The pinned RVV source does not
   define ENABLE_RECSQRT_SP, so this is the source's sqrt/reciprocal branch:
   sqrt(high+low), square it as a source DF pair, add it to the input pair,
   multiply by the source DF reciprocal, then scale by one half.  */
#define RVV_DFSQRT_VF2_VF2(d_hi, d_lo, r_hi, r_lo, vlen)                      \
  do                                                                          \
    {                                                                         \
      VFLOAT _d_hi = (d_hi);                                                  \
      VFLOAT _d_lo = (d_lo);                                                  \
      VFLOAT _t = __riscv_vfsqrt (VFADD_VV (_d_hi, _d_lo, (vlen)), (vlen));   \
      VFLOAT _tsq_hi, _tsq_lo;                                                \
      RVV_DFMUL_VF_VF (_t, _t, _tsq_hi, _tsq_lo, (vlen));                     \
      VFLOAT _sum_hi, _sum_lo;                                                \
      RVV_DFADD2_VF2_VF2                                                      \
        (_d_hi, _d_lo, _tsq_hi, _tsq_lo, _sum_hi, _sum_lo, (vlen));           \
      VFLOAT _rec_hi, _rec_lo;                                                \
      RVV_DFREC_VF2_VF (_t, _rec_hi, _rec_lo, (vlen));                        \
      VFLOAT _root_hi, _root_lo;                                              \
      RVV_DFMUL_VF2_VF2                                                       \
        (_sum_hi, _sum_lo, _rec_hi, _rec_lo, _root_hi, _root_lo, (vlen));     \
      RVV_DFSCALE_VF2_VF                                                      \
        (_root_hi, _root_lo, VFMV_VF (0.5f, (vlen)),                          \
         (r_hi), (r_lo), (vlen));                                             \
    }                                                                         \
  while (0)

#endif /* RVV_F32_DF_HELPERS */

/* Generic masked double-float primitives.  These preserve the clean
   inactive-lane behavior while keeping routine skeletons focused on their
   mathematical graphs.  */
#define RVV_DFADD2_VF_VF_M(mask, x, y, r_hi, r_lo, vlen)                      \
  do                                                                          \
    {                                                                         \
      VFLOAT _x = (x);                                                        \
      VFLOAT _y = (y);                                                        \
      VFLOAT _s = RVV_VFADD_M ((mask), _x, _y, (vlen));                       \
      VFLOAT _v = RVV_VFSUB_M ((mask), _s, _x, (vlen));                       \
      (r_hi) = _s;                                                            \
      (r_lo) = RVV_VFADD_M                                                    \
        ((mask),                                                              \
         RVV_VFSUB_M                                                          \
           ((mask), _x, RVV_VFSUB_M ((mask), _s, _v, (vlen)), (vlen)),        \
         RVV_VFSUB_M ((mask), _y, _v, (vlen)), (vlen));                       \
    }                                                                         \
  while (0)

#define RVV_DFADD2_VF2_VF_M(mask, x_hi, x_lo, y, r_hi, r_lo, vlen)            \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _y = (y);                                                        \
      VFLOAT _s = RVV_VFADD_M ((mask), _x_hi, _y, (vlen));                    \
      VFLOAT _v = RVV_VFSUB_M ((mask), _s, _x_hi, (vlen));                    \
      VFLOAT _t = RVV_VFADD_M                                                 \
        ((mask),                                                              \
         RVV_VFSUB_M                                                          \
           ((mask), _x_hi, RVV_VFSUB_M ((mask), _s, _v, (vlen)), (vlen)),     \
         RVV_VFSUB_M ((mask), _y, _v, (vlen)), (vlen));                       \
      (r_hi) = _s;                                                            \
      (r_lo) = RVV_VFADD_M ((mask), _t, _x_lo, (vlen));                       \
    }                                                                         \
  while (0)

#define RVV_DFADD2_VF2_VF2_M(mask, x_hi, x_lo, y_hi, y_lo, r_hi, r_lo,        \
                             vlen)                                            \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _y_hi = (y_hi);                                                  \
      VFLOAT _y_lo = (y_lo);                                                  \
      VFLOAT _s = RVV_VFADD_M ((mask), _x_hi, _y_hi, (vlen));                 \
      VFLOAT _v = RVV_VFSUB_M ((mask), _s, _x_hi, (vlen));                    \
      VFLOAT _t = RVV_VFADD_M                                                 \
        ((mask),                                                              \
         RVV_VFSUB_M                                                          \
           ((mask), _x_hi, RVV_VFSUB_M ((mask), _s, _v, (vlen)), (vlen)),     \
         RVV_VFSUB_M ((mask), _y_hi, _v, (vlen)), (vlen));                    \
      VFLOAT _lo = RVV_VFADD_M ((mask), _x_lo, _y_lo, (vlen));                \
      (r_hi) = _s;                                                            \
      (r_lo) = RVV_VFADD_M ((mask), _t, _lo, (vlen));                         \
    }                                                                         \
  while (0)

#define RVV_DFADD_VF2_VF2_M(mask, x_hi, x_lo, y_hi, y_lo, r_hi, r_lo,         \
                            vlen)                                             \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _y_hi = (y_hi);                                                  \
      VFLOAT _y_lo = (y_lo);                                                  \
      VFLOAT _s = RVV_VFADD_M ((mask), _x_hi, _y_hi, (vlen));                 \
      VFLOAT _t = RVV_VFADD_M ((mask),                                        \
                               RVV_VFSUB_M ((mask), _x_hi, _s, (vlen)),       \
                               _y_hi, (vlen));                                \
      (r_hi) = _s;                                                            \
      (r_lo) = RVV_VFADD_M ((mask),                                           \
                            RVV_VFADD_M ((mask), _t, _x_lo, (vlen)),          \
                            _y_lo, (vlen));                                   \
    }                                                                         \
  while (0)

#define RVV_DFMUL_VF_VF_M(mask, x, y, r_hi, r_lo, vlen)                       \
  do                                                                          \
    {                                                                         \
      VFLOAT _x = (x);                                                        \
      VFLOAT _y = (y);                                                        \
      VFLOAT _s = RVV_VFMUL_M ((mask), _x, _y, (vlen));                       \
      (r_hi) = _s;                                                            \
      (r_lo) = RVV_VFMSUB_M ((mask), _x, _y, _s, (vlen));                     \
    }                                                                         \
  while (0)

#define RVV_DFMUL_VF2_VF_M(mask, x_hi, x_lo, y, r_hi, r_lo, vlen)             \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _y = (y);                                                        \
      VFLOAT _s = RVV_VFMUL_M ((mask), _x_hi, _y, (vlen));                    \
      (r_hi) = _s;                                                            \
      (r_lo) = RVV_VFMADD_M                                                   \
        ((mask), _x_lo, _y, RVV_VFMSUB_M ((mask), _x_hi, _y, _s, (vlen)),     \
         (vlen));                                                             \
    }                                                                         \
  while (0)

#define RVV_DFMUL_VF2_VF2_M(mask, x_hi, x_lo, y_hi, y_lo, r_hi, r_lo,         \
                            vlen)                                             \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _y_hi = (y_hi);                                                  \
      VFLOAT _y_lo = (y_lo);                                                  \
      VFLOAT _s = RVV_VFMUL_M ((mask), _x_hi, _y_hi, (vlen));                 \
      VFLOAT _residual = RVV_VFMSUB_M ((mask), _x_hi, _y_hi, _s, (vlen));     \
      VFLOAT _cross_hi = RVV_VFMADD_M                                         \
        ((mask), _x_lo, _y_hi, _residual, (vlen));                            \
      (r_hi) = _s;                                                            \
      (r_lo) = RVV_VFMADD_M ((mask), _x_hi, _y_lo, _cross_hi, (vlen));        \
    }                                                                         \
  while (0)

#define RVV_DFREC_VF_M(mask, x, r_hi, r_lo, vlen)                             \
  do                                                                          \
    {                                                                         \
      VFLOAT _x = (x);                                                        \
      VFLOAT _one = VFMV_VF (1.0f, (vlen));                                   \
      VFLOAT _t = RVV_VFDIV_M ((mask), _one, _x, (vlen));                     \
      VFLOAT _u = RVV_VFNMSUB_M ((mask), _x, _t, _one, (vlen));               \
      (r_hi) = _t;                                                            \
      (r_lo) = RVV_VFMUL_M ((mask), _t, _u, (vlen));                          \
    }                                                                         \
  while (0)

#define RVV_DFDIV_VF2_VF2_M(mask, n_hi, n_lo, d_hi, d_lo, r_hi, r_lo,         \
                            vlen)                                             \
  do                                                                          \
    {                                                                         \
      VFLOAT _n_hi = (n_hi);                                                  \
      VFLOAT _n_lo = (n_lo);                                                  \
      VFLOAT _d_hi = (d_hi);                                                  \
      VFLOAT _d_lo = (d_lo);                                                  \
      VFLOAT _one = VFMV_VF (1.0f, (vlen));                                   \
      VFLOAT _t = RVV_VFDIV_M ((mask), _one, _d_hi, (vlen));                  \
      VFLOAT _s = RVV_VFMUL_M ((mask), _n_hi, _t, (vlen));                    \
      VFLOAT _u = RVV_VFMSUB_M ((mask), _t, _n_hi, _s, (vlen));               \
      VFLOAT _v = RVV_VFNMSUB_M ((mask), _d_hi, _t, _one, (vlen));            \
      _v = RVV_VFNMSUB_M ((mask), _d_lo, _t, _v, (vlen));                     \
      VFLOAT _nlo_t = RVV_VFMADD_M ((mask), _n_lo, _t, _u, (vlen));           \
      (r_hi) = _s;                                                            \
      (r_lo) = RVV_VFMADD_M ((mask), _s, _v, _nlo_t, (vlen));                 \
    }                                                                         \
  while (0)

#define RVV_DFSQU_VF2_M(mask, x_hi, x_lo, r_hi, r_lo, vlen)                   \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _s = RVV_VFMUL_M ((mask), _x_hi, _x_hi, (vlen));                 \
      (r_hi) = _s;                                                            \
      (r_lo) = RVV_VFMADD_M ((mask),                                          \
                             RVV_VFADD_M ((mask), _x_hi, _x_hi, (vlen)),      \
                             _x_lo, RVV_VFMSUB_M ((mask), _x_hi, _x_hi, _s,   \
                                                  (vlen)), (vlen));           \
    }                                                                         \
  while (0)

#define RVV_DFSCALE_VF2_VF_M(mask, x_hi, x_lo, scale, r_hi, r_lo, vlen)       \
  do                                                                          \
    {                                                                         \
      VFLOAT _x_hi = (x_hi);                                                  \
      VFLOAT _x_lo = (x_lo);                                                  \
      VFLOAT _scale = (scale);                                                \
      (r_hi) = RVV_VFMUL_M ((mask), _x_hi, _scale, (vlen));                   \
      (r_lo) = RVV_VFMUL_M ((mask), _x_lo, _scale, (vlen));                   \
    }                                                                         \
  while (0)

/* Shared source-shaped binary32 components.  Entry translation units declare
   the requests once for all LMUL instances.  Resolve transitive mathematical
   dependencies on each inclusion, then instantiate each helper once per
   LMUL; repeated fallback includes must not redefine the same functions.  */
#if defined (RVV_NEED_F32_LOG) || defined (RVV_NEED_F32_GAMMA)
# define RVV_F32_LOAD_LOG 1
#else
# define RVV_F32_LOAD_LOG 0
#endif
#ifdef RVV_NEED_F32_EXP
# define RVV_F32_LOAD_EXP 1
#else
# define RVV_F32_LOAD_EXP 0
#endif

#if (BIT_WIDTH == 32) \
  && (defined (RVV_NEED_F32_POWER_OF_TWO) \
      || defined (RVV_NEED_F32_SCALE_TWO_STEPS) \
      || defined (RVV_NEED_CLEAN_F32_HYPERBOLIC_EXP) \
      || RVV_F32_LOAD_LOG || RVV_F32_LOAD_EXP)
# if (LMUL == 1)
#  ifndef RVV_F32_POWER_OF_TWO_HELPERS_M1
#   define RVV_F32_POWER_OF_TWO_HELPERS_M1
#   define RVV_F32_POWER_OF_TWO_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 2)
#  ifndef RVV_F32_POWER_OF_TWO_HELPERS_M2
#   define RVV_F32_POWER_OF_TWO_HELPERS_M2
#   define RVV_F32_POWER_OF_TWO_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 4)
#  ifndef RVV_F32_POWER_OF_TWO_HELPERS_M4
#   define RVV_F32_POWER_OF_TWO_HELPERS_M4
#   define RVV_F32_POWER_OF_TWO_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 8)
#  ifndef RVV_F32_POWER_OF_TWO_HELPERS_M8
#   define RVV_F32_POWER_OF_TWO_HELPERS_M8
#   define RVV_F32_POWER_OF_TWO_HELPERS_THIS_LMUL
#  endif
# endif
# ifdef RVV_F32_POWER_OF_TWO_HELPERS_THIS_LMUL
static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (sleef_f32_power_of_two, LMUL) (VINT q, size_t vlen)
{
  VINT biased = __riscv_vadd (q, EXP_BIAS_F, vlen);
  return I_AS_F (__riscv_vsll (biased, MAN_LEN_F, vlen));
}
#  undef RVV_F32_POWER_OF_TWO_HELPERS_THIS_LMUL
# endif
#endif

#if (BIT_WIDTH == 32) && (defined (RVV_NEED_F32_SCALE_TWO_STEPS) || RVV_F32_LOAD_EXP)
# if (LMUL == 1)
#  ifndef RVV_F32_SCALE_TWO_STEPS_HELPERS_M1
#   define RVV_F32_SCALE_TWO_STEPS_HELPERS_M1
#   define RVV_F32_SCALE_TWO_STEPS_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 2)
#  ifndef RVV_F32_SCALE_TWO_STEPS_HELPERS_M2
#   define RVV_F32_SCALE_TWO_STEPS_HELPERS_M2
#   define RVV_F32_SCALE_TWO_STEPS_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 4)
#  ifndef RVV_F32_SCALE_TWO_STEPS_HELPERS_M4
#   define RVV_F32_SCALE_TWO_STEPS_HELPERS_M4
#   define RVV_F32_SCALE_TWO_STEPS_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 8)
#  ifndef RVV_F32_SCALE_TWO_STEPS_HELPERS_M8
#   define RVV_F32_SCALE_TWO_STEPS_HELPERS_M8
#   define RVV_F32_SCALE_TWO_STEPS_HELPERS_THIS_LMUL
#  endif
# endif
# ifdef RVV_F32_SCALE_TWO_STEPS_HELPERS_THIS_LMUL
static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (sleef_f32_scale_two_steps, LMUL)
  (VFLOAT d, VINT q, size_t vlen)
{
  VINT q_half = __riscv_vsra (q, 1, vlen);
  VINT q_rest = __riscv_vsub (q, q_half, vlen);
  VFLOAT p_half = RVV_LIBMVEC_IMPL_NAME (sleef_f32_power_of_two, LMUL) (q_half, vlen);
  VFLOAT p_rest = RVV_LIBMVEC_IMPL_NAME (sleef_f32_power_of_two, LMUL) (q_rest, vlen);
  return VFMUL_VV (VFMUL_VV (d, p_half, vlen), p_rest, vlen);
}
#  undef RVV_F32_SCALE_TWO_STEPS_HELPERS_THIS_LMUL
# endif
#endif

#if (BIT_WIDTH == 32) && (defined (RVV_NEED_F32_EXPONENT) || RVV_F32_LOAD_LOG)
# if (LMUL == 1)
#  ifndef RVV_F32_EXPONENT_HELPERS_M1
#   define RVV_F32_EXPONENT_HELPERS_M1
#   define RVV_F32_EXPONENT_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 2)
#  ifndef RVV_F32_EXPONENT_HELPERS_M2
#   define RVV_F32_EXPONENT_HELPERS_M2
#   define RVV_F32_EXPONENT_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 4)
#  ifndef RVV_F32_EXPONENT_HELPERS_M4
#   define RVV_F32_EXPONENT_HELPERS_M4
#   define RVV_F32_EXPONENT_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 8)
#  ifndef RVV_F32_EXPONENT_HELPERS_M8
#   define RVV_F32_EXPONENT_HELPERS_M8
#   define RVV_F32_EXPONENT_HELPERS_THIS_LMUL
#  endif
# endif
# ifdef RVV_F32_EXPONENT_HELPERS_THIS_LMUL
static inline VINT
RVV_LIBMVEC_IMPL_NAME (sleef_f32_exponent, LMUL)
  (VFLOAT d, size_t vlen)
{
  VBOOL small = __riscv_vmflt
    (d, RVV_F32_NORMALIZE_THRESHOLD_F, vlen);
  VFLOAT scaled = VFMUL_VF
    (d, RVV_F32_NORMALIZE_SCALE_F, vlen);
  d = VMERGE_VVM_F (d, scaled, small, vlen);

  VUINT q = __riscv_vsrl (F_AS_U (d), MAN_LEN_F, vlen);
  q = __riscv_vand (q, RVV_F32_EXPONENT_MASK, vlen);
  VINT bias = VMERGE_VVM_I
    (VMVI_VX (RVV_F32_EXPONENT_BIAS, vlen),
     VMVI_VX (RVV_F32_EXPONENT_SCALED_BIAS, vlen), small, vlen);
  return __riscv_vsub (U_AS_I (q), bias, vlen);
}
#  undef RVV_F32_EXPONENT_HELPERS_THIS_LMUL
# endif
#endif

#if (BIT_WIDTH == 32) && (RVV_F32_LOAD_LOG)
# if (LMUL == 1)
#  ifndef RVV_F32_LOG_HELPERS_M1
#   define RVV_F32_LOG_HELPERS_M1
#   define RVV_F32_LOG_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 2)
#  ifndef RVV_F32_LOG_HELPERS_M2
#   define RVV_F32_LOG_HELPERS_M2
#   define RVV_F32_LOG_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 4)
#  ifndef RVV_F32_LOG_HELPERS_M4
#   define RVV_F32_LOG_HELPERS_M4
#   define RVV_F32_LOG_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 8)
#  ifndef RVV_F32_LOG_HELPERS_M8
#   define RVV_F32_LOG_HELPERS_M8
#   define RVV_F32_LOG_HELPERS_THIS_LMUL
#  endif
# endif
# ifdef RVV_F32_LOG_HELPERS_THIS_LMUL
static inline void
RVV_LIBMVEC_IMPL_NAME (sleef_f32_log_pair, LMUL)
  (VFLOAT d_hi, VFLOAT d_lo, VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  VFLOAT d_adj = VFMUL_VF (d_hi, 1.0f / 0.75f, vlen);
  VINT e = RVV_LIBMVEC_IMPL_NAME (sleef_f32_exponent, LMUL) (d_adj, vlen);

  VFLOAT scale
    = RVV_LIBMVEC_IMPL_NAME (sleef_f32_power_of_two, LMUL) (__riscv_vneg (e, vlen), vlen);
  VFLOAT m_hi, m_lo;
  RVV_DFSCALE_VF2_VF (d_hi, d_lo, scale, m_hi, m_lo, vlen);

  VFLOAT num_hi, num_lo;
  RVV_DFADD2_VF2_VF_S (m_hi, m_lo, -1.0f,
                       num_hi, num_lo, vlen);
  VFLOAT den_hi, den_lo;
  RVV_DFADD2_VF2_VF_S (m_hi, m_lo, 1.0f,
                       den_hi, den_lo, vlen);

  VFLOAT x_hi, x_lo;
  RVV_DFDIV_VF2_VF2 (num_hi, num_lo, den_hi, den_lo,
                     x_hi, x_lo, vlen);
  VFLOAT x2_hi, x2_lo;
  RVV_DFSQU_VF2 (x_hi, x_lo, x2_hi, x2_lo, vlen);

  VFLOAT poly = VFMV_VF (RVV_LOGK2F_POLY0_F, vlen);
  poly = VFMADD_VV
    (poly, x2_hi, VFMV_VF (RVV_LOGK2F_POLY1_F, vlen), vlen);
  poly = VFMADD_VV
    (poly, x2_hi, VFMV_VF (RVV_LOGK2F_POLY2_F, vlen), vlen);
  poly = VFMADD_VV
    (poly, x2_hi, VFMV_VF (RVV_LOGK2F_POLY3_F, vlen), vlen);

  VFLOAT e_f = __riscv_vfcvt_f (e, vlen);
  VFLOAT log2_hi, log2_lo;
  RVV_DFMUL_VF2_VF
    (VFMV_VF (RVV_LN2_HI_F, vlen),
     VFMV_VF (RVV_LN2_LO_F, vlen), e_f,
     log2_hi, log2_lo, vlen);

  VFLOAT two_x_hi, two_x_lo;
  RVV_DFSCALE_VF2_VF
    (x_hi, x_lo, VFMV_VF (2.0f, vlen), two_x_hi, two_x_lo, vlen);
  RVV_DFADD_VF2_VF2
    (log2_hi, log2_lo, two_x_hi, two_x_lo, log2_hi, log2_lo, vlen);

  VFLOAT x2x_hi, x2x_lo;
  RVV_DFMUL_VF2_VF2
    (x2_hi, x2_lo, x_hi, x_lo, x2x_hi, x2x_lo, vlen);
  VFLOAT tail_hi, tail_lo;
  RVV_DFMUL_VF2_VF
    (x2x_hi, x2x_lo, poly, tail_hi, tail_lo, vlen);
  RVV_DFADD_VF2_VF2
    (log2_hi, log2_lo, tail_hi, tail_lo, *r_hi, *r_lo, vlen);
}
#  undef RVV_F32_LOG_HELPERS_THIS_LMUL
# endif
#endif

#if (BIT_WIDTH == 32) && (RVV_F32_LOAD_EXP)
# if (LMUL == 1)
#  ifndef RVV_F32_EXP_HELPERS_M1
#   define RVV_F32_EXP_HELPERS_M1
#   define RVV_F32_EXP_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 2)
#  ifndef RVV_F32_EXP_HELPERS_M2
#   define RVV_F32_EXP_HELPERS_M2
#   define RVV_F32_EXP_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 4)
#  ifndef RVV_F32_EXP_HELPERS_M4
#   define RVV_F32_EXP_HELPERS_M4
#   define RVV_F32_EXP_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 8)
#  ifndef RVV_F32_EXP_HELPERS_M8
#   define RVV_F32_EXP_HELPERS_M8
#   define RVV_F32_EXP_HELPERS_THIS_LMUL
#  endif
# endif
# ifdef RVV_F32_EXP_HELPERS_THIS_LMUL
static inline void
RVV_LIBMVEC_IMPL_NAME (sleef_f32_exp_pair, LMUL)
  (VFLOAT d_hi, VFLOAT d_lo, VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  VFLOAT d = VFADD_VV (d_hi, d_lo, vlen);
  VFLOAT u = VFMUL_VF (d, RVV_LN2_INV_F, vlen);
  VINT q = RVV_VFCVT_X_F_RNE (u, vlen);
  VFLOAT q_f = __riscv_vfcvt_f (q, vlen);

  VFLOAT s_hi, s_lo;
  VFLOAT q_l2u = VFMUL_VF (q_f, -RVV_LN2_SPLIT_HI_F, vlen);
  RVV_DFADD2_VF2_VF (d_hi, d_lo, q_l2u,
                     s_hi, s_lo, vlen);
  VFLOAT q_l2l = VFMUL_VF (q_f, -RVV_LN2_SPLIT_LO_F, vlen);
  RVV_DFADD2_VF2_VF (s_hi, s_lo, q_l2l,
                     s_hi, s_lo, vlen);

  u = VFMV_VF (RVV_EXPM1F_POLY0, vlen);
  u = VFMADD_VV (u, s_hi, VFMV_VF (RVV_EXPM1F_POLY1, vlen), vlen);
  u = VFMADD_VV (u, s_hi, VFMV_VF (RVV_EXPM1F_POLY2, vlen), vlen);
  u = VFMADD_VV (u, s_hi, VFMV_VF (RVV_EXPM1F_POLY3, vlen), vlen);

  VFLOAT t_hi, t_lo;
  RVV_DFMUL_VF2_VF (s_hi, s_lo, u, t_hi, t_lo, vlen);
  RVV_DFADD2_VF2_VF_S
    (t_hi, t_lo, RVV_EXPM1F_TAYLOR_C, t_hi, t_lo, vlen);

  VFLOAT tmp_hi, tmp_lo;
  RVV_DFMUL_VF2_VF2
    (s_hi, s_lo, t_hi, t_lo, tmp_hi, tmp_lo, vlen);
  RVV_DFADD2_VF2_VF_S
    (tmp_hi, tmp_lo, RVV_HALF_F, t_hi, t_lo, vlen);

  VFLOAT s2_hi, s2_lo;
  RVV_DFSQU_VF2 (s_hi, s_lo, s2_hi, s2_lo, vlen);
  RVV_DFMUL_VF2_VF2
    (s2_hi, s2_lo, t_hi, t_lo, tmp_hi, tmp_lo, vlen);
  RVV_DFADD2_VF2_VF2
    (s_hi, s_lo, tmp_hi, tmp_lo, t_hi, t_lo, vlen);

  RVV_DFADD_VF_VF2
    (VFMV_VF (1.0f, vlen), t_hi, t_lo, t_hi, t_lo, vlen);

  t_hi = RVV_LIBMVEC_IMPL_NAME (sleef_f32_scale_two_steps, LMUL) (t_hi, q, vlen);
  t_lo = RVV_LIBMVEC_IMPL_NAME (sleef_f32_scale_two_steps, LMUL) (t_lo, q, vlen);

  VBOOL underflow = __riscv_vmflt
    (d_hi, RVV_EXPF_MIN_INPUT_F, vlen);
  t_hi = VFMERGE_VFM (t_hi, fp_posZero_f, underflow, vlen);
  t_lo = VFMERGE_VFM (t_lo, fp_posZero_f, underflow, vlen);

  *r_hi = t_hi;
  *r_lo = t_lo;
}
#  undef RVV_F32_EXP_HELPERS_THIS_LMUL
# endif
#endif

#undef RVV_F32_LOAD_LOG
#undef RVV_F32_LOAD_EXP

/* Source-shaped gamma helpers shared by tgammaf_original and the lgammaf
   pair.  The request also loads source LOG and VTRUNCATE above.  Public
   entries and clean tgammaf's different finite graph remain independent.  */
#if (BIT_WIDTH == 32) && defined (RVV_NEED_F32_GAMMA)
# if (LMUL == 1)
#  ifndef RVV_F32_GAMMA_HELPERS_M1
#   define RVV_F32_GAMMA_HELPERS_M1
#   define RVV_F32_GAMMA_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 2)
#  ifndef RVV_F32_GAMMA_HELPERS_M2
#   define RVV_F32_GAMMA_HELPERS_M2
#   define RVV_F32_GAMMA_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 4)
#  ifndef RVV_F32_GAMMA_HELPERS_M4
#   define RVV_F32_GAMMA_HELPERS_M4
#   define RVV_F32_GAMMA_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 8)
#  ifndef RVV_F32_GAMMA_HELPERS_M8
#   define RVV_F32_GAMMA_HELPERS_M8
#   define RVV_F32_GAMMA_HELPERS_THIS_LMUL
#  endif
# endif
# ifdef RVV_F32_GAMMA_HELPERS_THIS_LMUL

static inline void
RVV_LIBMVEC_IMPL_NAME (tgammaf_original_reduction, LMUL)
  (VFLOAT a, VFLOAT *out_clc_hi,
   VFLOAT *out_clc_lo, VFLOAT *out_clln_hi, VFLOAT *out_clln_lo,
   VFLOAT *out_clld_hi, VFLOAT *out_clld_lo, size_t vlen)
{
  VFLOAT clc_hi = VFMV_VF (0.0f, vlen);
  VFLOAT clc_lo = VFMV_VF (0.0f, vlen);
  VFLOAT clln_hi = VFMV_VF (1.0f, vlen);
  VFLOAT clln_lo = VFMV_VF (0.0f, vlen);
  VFLOAT clld_hi = VFMV_VF (1.0f, vlen);
  VFLOAT clld_lo = VFMV_VF (0.0f, vlen);
  VFLOAT x_hi = a;
  VFLOAT x_lo = VFMV_VF (0.0f, vlen);
  VFLOAT y_hi, y_lo, z_hi, z_lo;
  VFLOAT t, u;

  VBOOL otiny = __riscv_vmflt
    (__riscv_vfabs (a, vlen), RVV_TGAMMAF_TINY_F, vlen);
  VBOOL oref = __riscv_vmflt (a, RVV_HALF_F, vlen);

  VFLOAT one_minus_a_hi, one_minus_a_lo;
  RVV_DFADD2_VF_VF
    (VFMV_VF (1.0f, vlen), VFNEG_V (a, vlen),
     one_minus_a_hi, one_minus_a_lo, vlen);
  x_hi = VMERGE_VVM_F (x_hi, one_minus_a_hi, oref, vlen);
  x_lo = VMERGE_VVM_F (x_lo, one_minus_a_lo, oref, vlen);
  x_hi = VMERGE_VVM_F (x_hi, VFMV_VF (0.0f, vlen), otiny, vlen);
  x_lo = VMERGE_VVM_F (x_lo, VFMV_VF (0.0f, vlen), otiny, vlen);

  VBOOL o0 = __riscv_vmand
    (__riscv_vmfge (x_hi, RVV_HALF_F, vlen),
     __riscv_vmfle (x_hi, RVV_TGAMMAF_GAMMA_O0_HI_F, vlen), vlen);
  VBOOL o2 = __riscv_vmfge
    (x_hi, RVV_TGAMMAF_GAMMA_O2_LO_F, vlen);

  VFLOAT tmp_hi, tmp_lo;
  RVV_DFADD2_VF2_VF_S
    (x_hi, x_lo, 1.0f, tmp_hi, tmp_lo, vlen);
  RVV_DFMUL_VF2_VF2
    (tmp_hi, tmp_lo, x_hi, x_lo, y_hi, y_lo, vlen);
  RVV_DFNORMALIZE_VF2
    (y_hi, y_lo, y_hi, y_lo, vlen);

  RVV_DFADD2_VF2_VF_S
    (x_hi, x_lo, 2.0f, tmp_hi, tmp_lo, vlen);
  RVV_DFMUL_VF2_VF2
    (tmp_hi, tmp_lo, y_hi, y_lo, y_hi, y_lo, vlen);
  RVV_DFNORMALIZE_VF2
    (y_hi, y_lo, y_hi, y_lo, vlen);

  VBOOL o = __riscv_vmand
    (o2, __riscv_vmfle
       (x_hi, RVV_TGAMMAF_GAMMA_O2_HI_F, vlen), vlen);
  clln_hi = VMERGE_VVM_F (clln_hi, y_hi, o, vlen);
  clln_lo = VMERGE_VVM_F (clln_lo, y_lo, o, vlen);

  VFLOAT x3_hi, x3_lo;
  RVV_DFADD2_VF2_VF_S
    (x_hi, x_lo, 3.0f, x3_hi, x3_lo, vlen);
  x_hi = VMERGE_VVM_F (x_hi, x3_hi, o, vlen);
  x_lo = VMERGE_VVM_F (x_lo, x3_lo, o, vlen);

  VFLOAT t1 = VFDIV_VV (VFMV_VF (1.0f, vlen), x_hi, vlen);
  VFLOAT add = VFMERGE_VFM
    (VFMV_VF (-2.0f, vlen), -1.0f, o0, vlen);
  RVV_DFADD2_VF2_VF
    (x_hi, x_lo, add, tmp_hi, tmp_lo, vlen);
  RVV_DFNORMALIZE_VF2
    (tmp_hi, tmp_lo, tmp_hi, tmp_lo, vlen);
  t = VMERGE_VVM_F (tmp_hi, t1, o2, vlen);

  VFLOAT coefficient = VFMERGE_VFM
    (VFMERGE_VFM
       (VFMV_VF (RVV_GAMMA_O1_POLY0_F, vlen),
        RVV_GAMMA_O0_POLY0_F, o0, vlen),
     rvv_f64_to_f32_dynamic
       (RVV_TGAMMAF_SOURCE_GAMMA_O2_0_D), o2, vlen);
  u = coefficient;
  coefficient = VFMERGE_VFM
    (VFMERGE_VFM
       (VFMV_VF (RVV_GAMMA_O1_POLY1_F, vlen),
        RVV_GAMMA_O0_POLY1_F, o0, vlen),
     rvv_f64_to_f32_dynamic
       (RVV_TGAMMAF_SOURCE_GAMMA_O2_1_D), o2, vlen);
  u = VFMADD_VV (u, t, coefficient, vlen);
  coefficient = VFMERGE_VFM
    (VFMERGE_VFM
       (VFMV_VF (RVV_GAMMA_O1_POLY2_F, vlen),
        RVV_GAMMA_O0_POLY2_F, o0, vlen),
     rvv_f64_to_f32_dynamic
       (RVV_TGAMMAF_SOURCE_GAMMA_O2_2_D), o2, vlen);
  u = VFMADD_VV (u, t, coefficient, vlen);
  coefficient = VFMERGE_VFM
    (VFMERGE_VFM
       (VFMV_VF (RVV_GAMMA_O1_POLY3_F, vlen),
        RVV_GAMMA_O0_POLY3_F, o0, vlen),
     rvv_f64_to_f32_dynamic
       (RVV_TGAMMAF_SOURCE_GAMMA_O2_3_D), o2, vlen);
  u = VFMADD_VV (u, t, coefficient, vlen);
  coefficient = VFMERGE_VFM
    (VFMERGE_VFM
       (VFMV_VF (RVV_GAMMA_O1_POLY4_F, vlen),
        RVV_GAMMA_O0_POLY4_F, o0, vlen),
     rvv_f64_to_f32_dynamic
       (RVV_TGAMMAF_SOURCE_GAMMA_O2_4_D), o2, vlen);
  u = VFMADD_VV (u, t, coefficient, vlen);
  coefficient = VFMERGE_VFM
    (VFMERGE_VFM
       (VFMV_VF (RVV_GAMMA_O1_POLY5_F, vlen),
        RVV_GAMMA_O0_POLY5_F, o0, vlen),
     rvv_f64_to_f32_dynamic
       (RVV_TGAMMAF_SOURCE_GAMMA_O2_5_D), o2, vlen);
  u = VFMADD_VV (u, t, coefficient, vlen);
  coefficient = VFMERGE_VFM
    (VFMERGE_VFM
       (VFMV_VF (RVV_GAMMA_O1_POLY6_F, vlen),
        RVV_GAMMA_O0_POLY6_F, o0, vlen),
     rvv_f64_to_f32_dynamic
       (RVV_TGAMMAF_SOURCE_GAMMA_O2_6_D), o2, vlen);
  u = VFMADD_VV (u, t, coefficient, vlen);
  coefficient = VFMERGE_VFM
    (VFMERGE_VFM
       (VFMV_VF (RVV_GAMMA_O1_POLY7_F, vlen),
        RVV_GAMMA_O0_POLY7_F, o0, vlen),
     rvv_f64_to_f32_dynamic
       (RVV_TGAMMAF_SOURCE_GAMMA_O2_7_D), o2, vlen);
  u = VFMADD_VV (u, t, coefficient, vlen);
  coefficient = VFMERGE_VFM
    (VFMERGE_VFM
       (VFMV_VF (RVV_GAMMA_O1_POLY8_F, vlen),
        RVV_GAMMA_O0_POLY8_F, o0, vlen),
     rvv_f64_to_f32_dynamic
       (RVV_TGAMMAF_SOURCE_GAMMA_O2_8_D), o2, vlen);
  u = VFMADD_VV (u, t, coefficient, vlen);

  VFLOAT logx_hi, logx_lo;
  RVV_LIBMVEC_IMPL_NAME (sleef_f32_log_pair, LMUL)
    (x_hi, x_lo, &logx_hi, &logx_lo, vlen);
  RVV_DFADD2_VF2_VF_S
    (x_hi, x_lo, -0.5f, tmp_hi, tmp_lo, vlen);
  RVV_DFMUL_VF2_VF2
    (tmp_hi, tmp_lo, logx_hi, logx_lo, y_hi, y_lo, vlen);
  VFLOAT neg_x_hi, neg_x_lo;
  RVV_DFNEG_VF2
    (x_hi, x_lo, neg_x_hi, neg_x_lo, vlen);
  RVV_DFADD2_VF2_VF2
    (y_hi, y_lo, neg_x_hi, neg_x_lo, y_hi, y_lo, vlen);

  float log_sqrt_hi_s
    = rvv_f64_to_f32_dynamic (RVV_TGAMMAF_LOG_SQRT_2PI_D);
  float log_sqrt_lo_s
    = rvv_f64_to_f32_dynamic
      (RVV_TGAMMAF_LOG_SQRT_2PI_D - (double) log_sqrt_hi_s);
  RVV_DFADD2_VF2_VF2
    (y_hi, y_lo, VFMV_VF (log_sqrt_hi_s, vlen),
     VFMV_VF (log_sqrt_lo_s, vlen), y_hi, y_lo, vlen);

  VFLOAT ut_hi, ut_lo;
  RVV_DFMUL_VF_VF (u, t, ut_hi, ut_lo, vlen);
  VFLOAT c = VFMERGE_VFM
    (VFMV_VF (RVV_GAMMA_C_0_1_F, vlen),
     RVV_GAMMA_C_0_0_F, o0, vlen);
  RVV_DFADD2_VF2_VF
    (ut_hi, ut_lo, c, z_hi, z_lo, vlen);
  RVV_DFMUL_VF2_VF
    (z_hi, z_lo, t, z_hi, z_lo, vlen);
  c = VFMERGE_VFM
    (VFMV_VF (RVV_GAMMA_C_1_1_F, vlen),
     RVV_GAMMA_C_1_0_F, o0, vlen);
  RVV_DFADD2_VF2_VF
    (z_hi, z_lo, c, z_hi, z_lo, vlen);
  RVV_DFMUL_VF2_VF
    (z_hi, z_lo, t, z_hi, z_lo, vlen);
  c = VFMERGE_VFM
    (VFMV_VF (RVV_GAMMA_C_2_1_F, vlen),
     RVV_GAMMA_C_2_0_F, o0, vlen);
  RVV_DFADD2_VF2_VF
    (z_hi, z_lo, c, z_hi, z_lo, vlen);
  RVV_DFMUL_VF2_VF
    (z_hi, z_lo, t, z_hi, z_lo, vlen);

  clc_hi = VMERGE_VVM_F (z_hi, y_hi, o2, vlen);
  clc_lo = VMERGE_VVM_F (z_lo, y_lo, o2, vlen);

  VFLOAT one_ut_hi, one_ut_lo;
  RVV_DFADD2_VF2_VF_S
    (ut_hi, ut_lo, 1.0f, one_ut_hi, one_ut_lo, vlen);
  clld_hi = VMERGE_VVM_F (clld_hi, one_ut_hi, o2, vlen);
  clld_lo = VMERGE_VVM_F (clld_lo, one_ut_lo, o2, vlen);

  float logpi_hi_s
    = rvv_f64_to_f32_dynamic (RVV_TGAMMAF_LOG_PI_D);
  float logpi_lo_s = rvv_f64_to_f32_dynamic
    (RVV_TGAMMAF_LOG_PI_D - (double) logpi_hi_s);
  VFLOAT logpi_hi = VFMV_VF (logpi_hi_s, vlen);
  VFLOAT logpi_lo = VFMV_VF (logpi_lo_s, vlen);
  RVV_DFNEG_VF2
    (clc_hi, clc_lo, neg_x_hi, neg_x_lo, vlen);
  VFLOAT clc_ref_hi, clc_ref_lo;
  RVV_DFADD2_VF2_VF2
    (logpi_hi, logpi_lo, neg_x_hi, neg_x_lo, clc_ref_hi, clc_ref_lo, vlen);
  clc_hi = VMERGE_VVM_F (clc_hi, clc_ref_hi, oref, vlen);
  clc_lo = VMERGE_VVM_F (clc_lo, clc_ref_lo, oref, vlen);

  float log2_60_hi_s
    = rvv_f64_to_f32_dynamic (RVV_TGAMMAF_LOG2_60_D);
  float log2_60_lo_s = rvv_f64_to_f32_dynamic
    (RVV_TGAMMAF_LOG2_60_D - (double) log2_60_hi_s);
  clc_hi = VMERGE_VVM_F
    (clc_hi, VFMV_VF (log2_60_hi_s, vlen), otiny, vlen);
  clc_lo = VMERGE_VVM_F
    (clc_lo, VFMV_VF (log2_60_lo_s, vlen), otiny, vlen);

  VFLOAT y_base_hi = clln_hi;
  VFLOAT y_base_lo = clln_lo;
  VFLOAT clln_sel_hi = VMERGE_VVM_F (clld_hi, clln_hi, oref, vlen);
  VFLOAT clln_sel_lo = VMERGE_VVM_F (clld_lo, clln_lo, oref, vlen);
  clln_hi = VMERGE_VVM_F
    (clln_sel_hi, VFMV_VF (1.0f, vlen), otiny, vlen);
  clln_lo = VMERGE_VVM_F
    (clln_sel_lo, VFMV_VF (0.0f, vlen), otiny, vlen);

  VFLOAT x_ref_hi = VFMV_VF (0.0f, vlen);
  VFLOAT x_ref_lo = VFMV_VF (0.0f, vlen);
  if (__riscv_vcpop (oref, vlen) > 0)
    {
      VFLOAT a_q = VFMUL_VF (a, RVV_TGAMMAF_SIN_SCALE_F, vlen);
      VINT q = __riscv_vfcvt_rtz_x (a_q, vlen);
      VFLOAT q_f = __riscv_vfcvt_f (q, vlen);
      VFLOAT t_rem = VFSUB_VV
        (a, VFMUL_VF (q_f, RVV_TGAMMAF_SIN_UNSCALE_F, vlen), vlen);
      VFLOAT sin_hi, sin_lo;
      /* Source reflection sine pair.  */
      {
        VFLOAT u = VFMUL_VF (t_rem, 4.0f, vlen);
        VINT q = __riscv_vfcvt_rtz_x (u, vlen);

        VUINT q_u = I_AS_U (q);
        VUINT q_sign = __riscv_vsrl (q_u, 31, vlen);
        VUINT q_sign_x1 = VXOR_VV (q_sign, VMVU_VX (1, vlen), vlen);
        q = __riscv_vadd (q, U_AS_I (q_sign_x1), vlen);
        q = __riscv_vand (q, VMVI_VX (~1, vlen), vlen);

        VBOOL o = __riscv_vmseq (__riscv_vand (q, 2, vlen), 2, vlen);
        VFLOAT q_f = __riscv_vfcvt_f (q, vlen);
        VFLOAT s = VFSUB_VV (u, q_f, vlen);
        VFLOAT t = s;
        s = VFMUL_VV (s, s, vlen);

        VFLOAT s2_hi, s2_lo;
        RVV_DFMUL_VF_VF (t, t, s2_hi, s2_lo, vlen);

        VFLOAT uu = VFMERGE_VFM
          (VFMV_VF (RVV_TRIGPI_POLY_COS0_F, vlen),
           RVV_TRIGPI_POLY_SIN0_F, o, vlen);
        uu = VFMADD_VV
          (uu, s, VFMERGE_VFM
             (VFMV_VF (RVV_TRIGPI_POLY_COS1_F, vlen),
              RVV_TRIGPI_POLY_SIN1_F, o, vlen), vlen);
        uu = VFMADD_VV
          (uu, s, VFMERGE_VFM
             (VFMV_VF (RVV_TRIGPI_POLY_COS2_F, vlen),
              RVV_TRIGPI_POLY_SIN2_F, o, vlen), vlen);

        VFLOAT x_hi, x_lo;
        VFLOAT us = VFMUL_VV (uu, s, vlen);
        VFLOAT c_hi = VFMERGE_VFM
          (VFMV_VF
             (rvv_f64_to_f32_dynamic
                (RVV_TGAMMAF_SOURCE_SINPIF_C_0_1_D), vlen),
           rvv_f64_to_f32_dynamic
             (RVV_TGAMMAF_SOURCE_SINPIF_C_0_0_D), o, vlen);
        VFLOAT c_lo = VFMERGE_VFM
          (VFMV_VF
             (rvv_f64_to_f32_dynamic
                (RVV_TGAMMAF_SOURCE_SINPIF_C_1_1_D), vlen),
           rvv_f64_to_f32_dynamic
             (RVV_TGAMMAF_SOURCE_SINPIF_C_1_0_D), o, vlen);
        RVV_DFADD2_VF_VF2
          (us, c_hi, c_lo, x_hi, x_lo, vlen);

        VFLOAT s2x_hi, s2x_lo;
        RVV_DFMUL_VF2_VF2
          (s2_hi, s2_lo, x_hi, x_lo, s2x_hi, s2x_lo, vlen);
        VFLOAT p_hi = VFMERGE_VFM
          (VFMV_VF
             (rvv_f64_to_f32_dynamic
                (RVV_TGAMMAF_SOURCE_SINPIF_P_0_1_D), vlen),
           rvv_f64_to_f32_dynamic
             (RVV_TGAMMAF_SOURCE_SINPIF_P_0_0_D), o, vlen);
        VFLOAT p_lo = VFMERGE_VFM
          (VFMV_VF
             (rvv_f64_to_f32_dynamic
                (RVV_TGAMMAF_SOURCE_SINPIF_P_1_1_D), vlen),
           rvv_f64_to_f32_dynamic
             (RVV_TGAMMAF_SOURCE_SINPIF_P_1_0_D), o, vlen);
        VFLOAT x2_hi, x2_lo;
        RVV_DFADD2_VF2_VF2
          (s2x_hi, s2x_lo, p_hi, p_lo, x2_hi, x2_lo, vlen);

        VFLOAT m_hi = VMERGE_VVM_F (t, s2_hi, o, vlen);
        VFLOAT m_lo = VMERGE_VVM_F (VFMV_VF (0.0f, vlen), s2_lo, o, vlen);
        RVV_DFMUL_VF2_VF2
          (x2_hi, x2_lo, m_hi, m_lo, x_hi, x_lo, vlen);

        VFLOAT one_hi, one_lo;
        RVV_DFADD2_VF2_VF_S
          (x_hi, x_lo, 1.0f, one_hi, one_lo, vlen);
        x_hi = VMERGE_VVM_F (x_hi, one_hi, o, vlen);
        x_lo = VMERGE_VVM_F (x_lo, one_lo, o, vlen);

        VBOOL flip = __riscv_vmseq (__riscv_vand (q, 4, vlen), 4, vlen);
        VINT flip_bits = VMERGE_VVM_I
          (VMVI_VX (0, vlen), VMVI_VX (0x80000000, vlen), flip, vlen);
        VFLOAT flip_f = I_AS_F (flip_bits);
        x_hi = __riscv_vfsgnjx (x_hi, flip_f, vlen);
        x_lo = __riscv_vfsgnjx (x_lo, flip_f, vlen);

        sin_hi = x_hi;
        sin_lo = x_lo;
      }
      RVV_DFMUL_VF2_VF2
        (clld_hi, clld_lo, sin_hi, sin_lo, x_ref_hi, x_ref_lo, vlen);
    }

  VFLOAT clld_sel_hi = VMERGE_VVM_F
    (y_base_hi, x_ref_hi, oref, vlen);
  VFLOAT clld_sel_lo = VMERGE_VVM_F
    (y_base_lo, x_ref_lo, oref, vlen);
  VFLOAT a_scaled = VFMUL_VF (a, RVV_TGAMMAF_TINY_SCALE_F, vlen);
  clld_hi = VMERGE_VVM_F
    (clld_sel_hi, a_scaled, otiny, vlen);
  clld_lo = VMERGE_VVM_F
    (clld_sel_lo, VFMV_VF (0.0f, vlen), otiny, vlen);

  *out_clc_hi = clc_hi;
  *out_clc_lo = clc_lo;
  *out_clln_hi = clln_hi;
  *out_clln_lo = clln_lo;
  *out_clld_hi = clld_hi;
  *out_clld_lo = clld_lo;
}

#  undef RVV_F32_GAMMA_HELPERS_THIS_LMUL
# endif
#endif

/* Exact exponent-field adapters shared by log2f and log2p1f.  Emit only
   the requested LMUL; unrelated v_math.h inclusions cannot suppress them.  */
#if (BIT_WIDTH == 32) \
    && (defined (RVV_NEED_F32_LOG2_EXPONENT) \
        || defined (RVV_NEED_F32_LOG2))
# if LMUL == 1
#  ifndef RVV_LOG2F_EXPONENT_M1
#   define RVV_LOG2F_EXPONENT_M1
#   define RVV_LOG2F_EXPONENT_THIS_LMUL
#  endif
# elif LMUL == 2
#  ifndef RVV_LOG2F_EXPONENT_M2
#   define RVV_LOG2F_EXPONENT_M2
#   define RVV_LOG2F_EXPONENT_THIS_LMUL
#  endif
# elif LMUL == 4
#  ifndef RVV_LOG2F_EXPONENT_M4
#   define RVV_LOG2F_EXPONENT_M4
#   define RVV_LOG2F_EXPONENT_THIS_LMUL
#  endif
# elif LMUL == 8
#  ifndef RVV_LOG2F_EXPONENT_M8
#   define RVV_LOG2F_EXPONENT_M8
#   define RVV_LOG2F_EXPONENT_THIS_LMUL
#  endif
# endif
# ifdef RVV_LOG2F_EXPONENT_THIS_LMUL
static inline VINT
RVV_LIBMVEC_IMPL_NAME (log2f_normalized_exponent, LMUL)
  (VFLOAT d, size_t vlen)
{
  /* Extract the unbiased exponent of a normalized float.  */
  VUINT q = __riscv_vsrl (F_AS_U (d), 23, vlen);
  q = __riscv_vand (q, 0xff, vlen);
  return __riscv_vsub (U_AS_I (q), 127, vlen);
}

static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (log2f_scale_bits, LMUL)
  (VFLOAT d, VINT q, size_t vlen)
{
  /* Add q to the exponent field of a normalized float.  */
  return I_AS_F (__riscv_vadd
    (F_AS_I (d), __riscv_vsll (q, 23, vlen), vlen));
}
#  undef RVV_LOG2F_EXPONENT_THIS_LMUL
# endif
#endif

/* Float-float by float product shared by the clean helper families.  */
#ifndef RVV_DFMUL_VF2_VF2_VF_HELPER
# define RVV_DFMUL_VF2_VF2_VF_HELPER

# define DFMUL_VF2_VF2_VF(a_hi, a_lo, b, r_hi, r_lo, vlen)                    \
  do                                                                          \
    {                                                                         \
      VFLOAT _a_hi = (a_hi);                                                  \
      VFLOAT _a_lo = (a_lo);                                                  \
      VFLOAT _b = (b);                                                        \
      VFLOAT _s = VFMUL_VV (_a_hi, _b, (vlen));                               \
      VFLOAT _t = VFMSUB_VV (_a_hi, _b, _s, (vlen));                          \
      _t = VFMACC_VV (_t, _a_lo, _b, (vlen));                                 \
      (r_hi) = _s;                                                            \
      (r_lo) = _t;                                                            \
    }                                                                         \
  while (0)

#endif

/* Unmasked float-pair primitives shared by the clean float routines.  Keep
   these operation graphs distinct from source primitives where they differ.  */
#ifndef RVV_CLEAN_F32_DF_HELPERS
# define RVV_CLEAN_F32_DF_HELPERS

# define DFADD2_VF2_VF_S(a_hi, a_lo, b, r_hi, r_lo, vlen)                     \
  do                                                                          \
    {                                                                         \
      VFLOAT _a_hi = (a_hi);                                                  \
      VFLOAT _a_lo = (a_lo);                                                  \
      VFLOAT _s = VFADD_VV (_a_hi, VFMV_VF ((b), (vlen)), (vlen));            \
      VFLOAT _v = VFSUB_VV (_s, _a_hi, (vlen));                               \
      (r_hi) = _s;                                                            \
      (r_lo) = VFADD_VV (                                                     \
          VFADD_VV (VFSUB_VV (_a_hi, VFSUB_VV (_s, _v, (vlen)), (vlen)),      \
                     VFRSUB_VF (_v, (b), (vlen)), (vlen)),                    \
          _a_lo, (vlen));                                                     \
    }                                                                         \
  while (0)

# define DFADD_VF2_VF2_VF2(a_hi, a_lo, b_hi, b_lo, r_hi, r_lo, vlen)          \
  do                                                                          \
    {                                                                         \
      VFLOAT _a_hi = (a_hi);                                                  \
      VFLOAT _a_lo = (a_lo);                                                  \
      VFLOAT _b_hi = (b_hi);                                                  \
      VFLOAT _b_lo = (b_lo);                                                  \
      VFLOAT _s = VFADD_VV (_a_hi, _b_hi, (vlen));                            \
      (r_hi) = _s;                                                            \
      (r_lo) = VFADD_VV (                                                     \
          VFADD_VV (VFSUB_VV (_a_hi, _s, (vlen)), _b_hi, (vlen)),             \
          VFADD_VV (_a_lo, _b_lo, (vlen)), (vlen));                           \
    }                                                                         \
  while (0)

# define DFSQU_VF2_VF2(a_hi, a_lo, r_hi, r_lo, vlen)                          \
  do                                                                          \
    {                                                                         \
      VFLOAT _a_hi = (a_hi);                                                  \
      VFLOAT _a_lo = (a_lo);                                                  \
      (r_hi) = VFMUL_VV (_a_hi, _a_hi, (vlen));                               \
      (r_lo) = VFMSUB_VV (_a_hi, _a_hi, (r_hi), (vlen));                      \
      (r_lo) = VFMACC_VV ((r_lo), VFADD_VV (_a_hi, _a_hi, (vlen)), _a_lo,     \
                          (vlen));                                            \
    }                                                                         \
  while (0)

# define DFMUL_VF2_VF2_VF2(a_hi, a_lo, b_hi, b_lo, r_hi, r_lo, vlen)          \
  do                                                                          \
    {                                                                         \
      VFLOAT _a_hi = (a_hi);                                                  \
      VFLOAT _a_lo = (a_lo);                                                  \
      VFLOAT _b_hi = (b_hi);                                                  \
      VFLOAT _b_lo = (b_lo);                                                  \
      VFLOAT _s = VFMUL_VV (_a_hi, _b_hi, (vlen));                            \
      VFLOAT _t = VFMSUB_VV (_a_hi, _b_hi, _s, (vlen));                       \
      _t = VFMACC_VV (_t, _a_hi, _b_lo, (vlen));                              \
      _t = VFMACC_VV (_t, _a_lo, _b_hi, (vlen));                              \
      (r_hi) = _s;                                                            \
      (r_lo) = _t;                                                            \
    }                                                                         \
  while (0)

# define DFDIV_VF2_VF2_VF2(n_hi, n_lo, d_hi, d_lo, r_hi, r_lo, vlen)          \
  do                                                                          \
    {                                                                         \
      VFLOAT _n_hi = (n_hi);                                                  \
      VFLOAT _n_lo = (n_lo);                                                  \
      VFLOAT _d_hi = (d_hi);                                                  \
      VFLOAT _d_lo = (d_lo);                                                  \
      VFLOAT _t = VFDIV_VV (VFMV_VF (1.0f, (vlen)), _d_hi, (vlen));           \
      VFLOAT _s = VFMUL_VV (_n_hi, _t, (vlen));                               \
      VFLOAT _u = VFNMSUB_VV (_s, _d_hi, _n_hi, (vlen));                      \
      _u = VFNMSAC_VV (_u, _s, _d_lo, (vlen));                                \
      _u = VFADD_VV (_u, _n_lo, (vlen));                                      \
      (r_hi) = _s;                                                            \
      (r_lo) = VFMUL_VV (_u, _t, (vlen));                                     \
    }                                                                         \
  while (0)

# define DFSCALE_VF2_VF2_S(a_hi, a_lo, s, r_hi, r_lo, vlen)                   \
  do                                                                          \
    {                                                                         \
      (r_hi) = VFMUL_VF ((a_hi), (s), (vlen));                                \
      (r_lo) = VFMUL_VF ((a_lo), (s), (vlen));                                \
    }                                                                         \
  while (0)

#endif /* RVV_CLEAN_F32_DF_HELPERS */

/* The atanf family uses these two generic float-float operations from the
   common helper family.  Keep them in v_math.h so the routine skeletons do
   not need a private helper header; the remaining generic operations can be
   added here by their first real user.  */
#ifndef RVV_VFLOAT2_COMMON_HELPERS
# define RVV_VFLOAT2_COMMON_HELPERS

# define VSEL_VF2_VO(o, a_hi, a_lo, b_hi, b_lo, r_hi, r_lo, vlen)             \
  do                                                                          \
    {                                                                         \
      (r_hi) = __riscv_vmerge ((b_hi), (a_hi), (o), (vlen));                  \
      (r_lo) = __riscv_vmerge ((b_lo), (a_lo), (o), (vlen));                  \
    }                                                                         \
  while (0)

#endif /* RVV_VFLOAT2_COMMON_HELPERS */

/* Float-float reciprocal used by the clean coshf kernel.  Keep this
   importer-dependent operation in the common math header; the skeleton
   itself should expose only the algorithm and its data accesses.  */
#ifndef RVV_COSHF_CLEAN_DF_HELPERS
# define RVV_COSHF_CLEAN_DF_HELPERS

# define DFREC_VF2_VF2(d_hi, d_lo, r_hi, r_lo, vlen)                          \
  do                                                                          \
    {                                                                         \
      VFLOAT _d_hi = (d_hi);                                                  \
      VFLOAT _d_lo = (d_lo);                                                  \
      VFLOAT _t = VFDIV_VV (VFMV_VF (1.0f, (vlen)), _d_hi, (vlen));           \
      VFLOAT _u = VFNMSUB_VV (_t, _d_hi, VFMV_VF (1.0f, (vlen)), (vlen));     \
      _u = VFNMSAC_VV (_u, _t, _d_lo, (vlen));                                \
      (r_hi) = _t;                                                            \
      (r_lo) = VFMUL_VV (_u, _t, (vlen));                                     \
    }                                                                         \
  while (0)

#endif /* RVV_COSHF_CLEAN_DF_HELPERS */

/* Fixed scalar coefficients and endpoint constants for the single-precision
   atan family.  */
#ifndef RVV_ATANF_CONSTANTS
# define RVV_ATANF_CONSTANTS
/* Polynomial shared by the single-precision atan kernels.  */
# define RVV_ATANF_POLY0_F -0.00176397908944636583328247f
# define RVV_ATANF_POLY1_F 0.0107900900766253471374512f
# define RVV_ATANF_POLY2_F -0.0309564601629972457885742f
# define RVV_ATANF_POLY3_F 0.0577365085482597351074219f
# define RVV_ATANF_POLY4_F -0.0838950723409652709960938f
# define RVV_ATANF_POLY5_F 0.109463557600975036621094f
# define RVV_ATANF_POLY6_F -0.142626821994781494140625f
# define RVV_ATANF_POLY7_F 0.199983194470405578613281f
# define RVV_ATANF_POLY8_F -0.333332866430282592773438f

# define RVV_ATANF_NORM_PI2_F 0.5f
#endif

/* Shared clean sinhf/tanhf exp reconstruction.  This complete component
   depends on VPOW2I above, not the independent source DF exp graph.  Each
   caller retains its own entry-point EH envelope.  */
#if (BIT_WIDTH == 32) \
  && defined (RVV_NEED_CLEAN_F32_HYPERBOLIC_EXP)
# if (LMUL == 1)
#  ifndef RVV_LIBMVEC_SINHF_CLEAN_HELPERS_M1
#   define RVV_LIBMVEC_SINHF_CLEAN_HELPERS_M1
#   define RVV_LIBMVEC_SINHF_CLEAN_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 2)
#  ifndef RVV_LIBMVEC_SINHF_CLEAN_HELPERS_M2
#   define RVV_LIBMVEC_SINHF_CLEAN_HELPERS_M2
#   define RVV_LIBMVEC_SINHF_CLEAN_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 4)
#  ifndef RVV_LIBMVEC_SINHF_CLEAN_HELPERS_M4
#   define RVV_LIBMVEC_SINHF_CLEAN_HELPERS_M4
#   define RVV_LIBMVEC_SINHF_CLEAN_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 8)
#  ifndef RVV_LIBMVEC_SINHF_CLEAN_HELPERS_M8
#   define RVV_LIBMVEC_SINHF_CLEAN_HELPERS_M8
#   define RVV_LIBMVEC_SINHF_CLEAN_HELPERS_THIS_LMUL
#  endif
# endif
# ifdef RVV_LIBMVEC_SINHF_CLEAN_HELPERS_THIS_LMUL
static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (sinhf_scale_split, LMUL)
  (VFLOAT d, VINT e, size_t vlen)
{
  VINT e_half = __riscv_vsra (e, 1, vlen);
  VINT e_rest = __riscv_vsub (e, e_half, vlen);
  VFLOAT p_half = RVV_LIBMVEC_IMPL_NAME (sleef_f32_power_of_two, LMUL) (e_half, vlen);
  VFLOAT p_rest = RVV_LIBMVEC_IMPL_NAME (sleef_f32_power_of_two, LMUL) (e_rest, vlen);
  return VFMUL_VV (VFMUL_VV (d, p_half, vlen), p_rest, vlen);
}

static inline void
RVV_LIBMVEC_IMPL_NAME (sinhf_exp_pair, LMUL)
  (VFLOAT d_hi, VFLOAT d_lo, VFLOAT *r_hi, VFLOAT *r_lo, size_t vlen)
{
  VFLOAT u = __riscv_vfmul
    (__riscv_vfadd (d_hi, d_lo, vlen), RVV_LN2_INV_F, vlen);
  VINT q = RVV_VFCVT_X_F_RNE (u, vlen);
  VFLOAT q_flt = __riscv_vfcvt_f (q, vlen);

  VFLOAT s_hi, s_lo;
  VFLOAT tmp = __riscv_vfmul
    (q_flt, -RVV_LN2_SPLIT_HI_F, vlen);
  RVV_DFADD2_VF2_VF
    (d_hi, d_lo, tmp, s_hi, s_lo, vlen);

  tmp = __riscv_vfmul (q_flt, -RVV_LN2_SPLIT_LO_F, vlen);
  RVV_DFADD2_VF2_VF
    (s_hi, s_lo, tmp, s_hi, s_lo, vlen);

  u = VFMV_VF (RVV_EXPM1F_POLY0, vlen);
  u = VFMADD_VV (u, s_hi, VFMV_VF (RVV_EXPM1F_POLY1, vlen), vlen);
  u = VFMADD_VV (u, s_hi, VFMV_VF (RVV_EXPM1F_POLY2, vlen), vlen);
  u = VFMADD_VV (u, s_hi, VFMV_VF (RVV_EXPM1F_POLY3, vlen), vlen);

  VFLOAT t_hi, t_lo;
  RVV_DFMUL_VF2_VF
    (s_hi, s_lo, u, t_hi, t_lo, vlen);
  RVV_DFADD2_VF2_VF_S
    (t_hi, t_lo, RVV_EXPM1F_TAYLOR_C, t_hi, t_lo, vlen);

  VFLOAT tmp_hi, tmp_lo;
  RVV_DFMUL_VF2_VF2
    (s_hi, s_lo, t_hi, t_lo, tmp_hi, tmp_lo, vlen);
  RVV_DFADD2_VF2_VF_S
    (tmp_hi, tmp_lo, RVV_HALF_F, t_hi, t_lo, vlen);

  VFLOAT s2_hi, s2_lo;
  RVV_DFSQU_VF2
    (s_hi, s_lo, s2_hi, s2_lo, vlen);
  RVV_DFMUL_VF2_VF2
    (s2_hi, s2_lo, t_hi, t_lo, tmp_hi, tmp_lo, vlen);
  RVV_DFADD2_VF2_VF2
    (s_hi, s_lo, tmp_hi, tmp_lo, t_hi, t_lo, vlen);

  RVV_DFADD_VF_VF2
    (VFMV_VF (1.0f, vlen), t_hi, t_lo, t_hi, t_lo, vlen);

  t_hi = RVV_LIBMVEC_IMPL_NAME (sinhf_scale_split, LMUL) (t_hi, q, vlen);
  t_lo = RVV_LIBMVEC_IMPL_NAME (sinhf_scale_split, LMUL) (t_lo, q, vlen);

  VBOOL underflow = __riscv_vmflt
    (d_hi, RVV_EXPF_MIN_INPUT_F, vlen);
  t_hi = __riscv_vfmerge (t_hi, fp_posZero_f, underflow, vlen);
  t_lo = __riscv_vfmerge (t_lo, fp_posZero_f, underflow, vlen);

  *r_hi = t_hi;
  *r_lo = t_lo;
}
#  undef RVV_LIBMVEC_SINHF_CLEAN_HELPERS_THIS_LMUL
# endif
#endif

/* Exact small binary32 operations shared by clean and source kernels.  */
#if BIT_WIDTH == 32
# if (LMUL == 1)
#  ifndef RVV_F32_COMMON_HELPERS_M1
#   define RVV_F32_COMMON_HELPERS_M1
#   define RVV_F32_COMMON_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 2)
#  ifndef RVV_F32_COMMON_HELPERS_M2
#   define RVV_F32_COMMON_HELPERS_M2
#   define RVV_F32_COMMON_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 4)
#  ifndef RVV_F32_COMMON_HELPERS_M4
#   define RVV_F32_COMMON_HELPERS_M4
#   define RVV_F32_COMMON_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 8)
#  ifndef RVV_F32_COMMON_HELPERS_M8
#   define RVV_F32_COMMON_HELPERS_M8
#   define RVV_F32_COMMON_HELPERS_THIS_LMUL
#  endif
# endif
# ifdef RVV_F32_COMMON_HELPERS_THIS_LMUL
static inline VINT
RVV_LIBMVEC_IMPL_NAME (rvv_select_i_lt_f32, LMUL)
  (VFLOAT f0, VFLOAT f1, VINT x, VINT y, size_t vlen)
{
  VBOOL m = __riscv_vmflt (f0, f1, vlen);
  return __riscv_vmerge (y, x, m, vlen);
}
static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (rvv_vrint_f32, LMUL)
  (VFLOAT value, size_t vlen)
{
  VINT rounded = RVV_VFCVT_X_F_RNE (value, vlen);
  return __riscv_vfcvt_f (rounded, vlen);
}

#  undef RVV_F32_COMMON_HELPERS_THIS_LMUL
# endif
#endif

/* Shared clean atan2f graph requested by atanf and the atan2f pair.  The
   distinct source atan graph below is not selected by entry naming.  */
#if (BIT_WIDTH == 32) && defined (RVV_NEED_CLEAN_F32_ATAN)
# if (LMUL == 1)
#  ifndef RVV_LIBMVEC_ATAN2F_HELPERS_M1
#   define RVV_LIBMVEC_ATAN2F_HELPERS_M1
#   define RVV_LIBMVEC_ATAN2F_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 2)
#  ifndef RVV_LIBMVEC_ATAN2F_HELPERS_M2
#   define RVV_LIBMVEC_ATAN2F_HELPERS_M2
#   define RVV_LIBMVEC_ATAN2F_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 4)
#  ifndef RVV_LIBMVEC_ATAN2F_HELPERS_M4
#   define RVV_LIBMVEC_ATAN2F_HELPERS_M4
#   define RVV_LIBMVEC_ATAN2F_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 8)
#  ifndef RVV_LIBMVEC_ATAN2F_HELPERS_M8
#   define RVV_LIBMVEC_ATAN2F_HELPERS_M8
#   define RVV_LIBMVEC_ATAN2F_HELPERS_THIS_LMUL
#  endif
# endif
# ifdef RVV_LIBMVEC_ATAN2F_HELPERS_THIS_LMUL
static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (atan2f_inf_value, LMUL)
  (VFLOAT d, VFLOAT m, size_t vlen)
{
  VUINT abs_d = __riscv_vand (F_AS_U (d), 0x7fffffff, vlen);
  VBOOL is_inf = __riscv_vmseq (abs_d, 0x7f800000, vlen);
  VUINT sign = __riscv_vand (F_AS_U (d), 0x80000000, vlen);
  VUINT out_bits = __riscv_vor (F_AS_U (m), sign, vlen);
  VFLOAT out = U_AS_F (out_bits);
  return __riscv_vmerge (VFMV_VF (0.0f, vlen), out, is_inf, vlen);
}

static inline void
RVV_LIBMVEC_IMPL_NAME (atan2f_finite_pair, LMUL)
  (VFLOAT y_hi, VFLOAT y_lo, VFLOAT x_hi, VFLOAT x_lo, VFLOAT *r_hi,
   VFLOAT *r_lo, size_t vlen)
{
  VINT q = RVV_LIBMVEC_IMPL_NAME (rvv_select_i_lt_f32, LMUL)
    (x_hi, VFMV_VF (0.0f, vlen), VMVI_VX (-2, vlen), VMVI_VX (0, vlen),
     vlen);
  VBOOL p = __riscv_vmflt (x_hi, 0.0f, vlen);
  VUINT sign = VMVU_VX (0x80000000, vlen);
  VUINT flip = __riscv_vmerge (VMVU_VX (0, vlen), sign, p, vlen);
  x_hi = U_AS_F (__riscv_vxor (F_AS_U (x_hi), flip, vlen));
  x_lo = U_AS_F (__riscv_vxor (F_AS_U (x_lo), flip, vlen));

  q = RVV_LIBMVEC_IMPL_NAME (rvv_select_i_lt_f32, LMUL)
    (x_hi, y_hi, __riscv_vadd (q, 1, vlen), q, vlen);
  p = __riscv_vmflt (x_hi, y_hi, vlen);

  VFLOAT neg_x_hi, neg_x_lo;
  RVV_DFNEG_VF2 (x_hi, x_lo, neg_x_hi, neg_x_lo, vlen);

  VFLOAT s_hi, s_lo, t_hi, t_lo;
  VSEL_VF2_VO (p, neg_x_hi, neg_x_lo, y_hi, y_lo, s_hi, s_lo, vlen);
  VSEL_VF2_VO (p, y_hi, y_lo, x_hi, x_lo, t_hi, t_lo, vlen);

  RVV_DFDIV_VF2_VF2
    (s_hi, s_lo, t_hi, t_lo, s_hi, s_lo, vlen);
  RVV_DFSQU_VF2
    (s_hi, s_lo, t_hi, t_lo, vlen);
  RVV_DFNORMALIZE_VF2
    (t_hi, t_lo, t_hi, t_lo, vlen);

  VFLOAT u = VFMV_VF (RVV_ATANF_POLY0_F, vlen);
  u = __riscv_vfmadd (u, t_hi, VFMV_VF (RVV_ATANF_POLY1_F, vlen), vlen);
  u = __riscv_vfmadd (u, t_hi, VFMV_VF (RVV_ATANF_POLY2_F, vlen), vlen);
  u = __riscv_vfmadd (u, t_hi, VFMV_VF (RVV_ATANF_POLY3_F, vlen), vlen);
  u = __riscv_vfmadd (u, t_hi, VFMV_VF (RVV_ATANF_POLY4_F, vlen), vlen);
  u = __riscv_vfmadd (u, t_hi, VFMV_VF (RVV_ATANF_POLY5_F, vlen), vlen);
  u = __riscv_vfmadd (u, t_hi, VFMV_VF (RVV_ATANF_POLY6_F, vlen), vlen);
  u = __riscv_vfmadd (u, t_hi, VFMV_VF (RVV_ATANF_POLY7_F, vlen), vlen);

  VFLOAT u_t = __riscv_vfmul (u, t_hi, vlen);
  VFLOAT poly_hi, poly_lo;
  RVV_DFADD_VF_VF
    (VFMV_VF (RVV_ATANF_POLY8_F, vlen), u_t, poly_hi, poly_lo, vlen);
  RVV_DFMUL_VF2_VF2
    (t_hi, t_lo, poly_hi, poly_lo, t_hi, t_lo, vlen);

  VFLOAT sum_hi, sum_lo;
  RVV_DFADD_VF_VF2
    (VFMV_VF (1.0f, vlen), t_hi, t_lo, sum_hi, sum_lo, vlen);
  RVV_DFMUL_VF2_VF2
    (s_hi, s_lo, sum_hi, sum_lo, t_hi, t_lo, vlen);

  VFLOAT qf = __riscv_vfcvt_f (q, vlen);
  VFLOAT add_hi, add_lo;
  RVV_DFMUL_VF2_VF
    (VFMV_VF (RVV_PIBY2_F, vlen),
     VFMV_VF (RVV_PIBY2_LO_F, vlen), qf,
     add_hi, add_lo, vlen);

  RVV_DFADD_VF2_VF2
    (add_hi, add_lo, t_hi, t_lo, *r_hi, *r_lo, vlen);
}
#  undef RVV_LIBMVEC_ATAN2F_HELPERS_THIS_LMUL
# endif
#endif

/* Shared original atan2f graph used by atan2f/atan2pif and atanf/atanpif.
   Retain its source operation graph independently of the clean core.  */
#if (BIT_WIDTH == 32) && defined (RVV_NEED_F32_ATAN)
# if (LMUL == 1)
#  ifndef RVV_ATAN_HELPERS_M1
#   define RVV_ATAN_HELPERS_M1
#   define RVV_ATAN_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 2)
#  ifndef RVV_ATAN_HELPERS_M2
#   define RVV_ATAN_HELPERS_M2
#   define RVV_ATAN_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 4)
#  ifndef RVV_ATAN_HELPERS_M4
#   define RVV_ATAN_HELPERS_M4
#   define RVV_ATAN_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 8)
#  ifndef RVV_ATAN_HELPERS_M8
#   define RVV_ATAN_HELPERS_M8
#   define RVV_ATAN_HELPERS_THIS_LMUL
#  endif
# endif
# ifdef RVV_ATAN_HELPERS_THIS_LMUL
static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (atan2f_original_inf_value, LMUL)
  (VFLOAT d, VFLOAT m, size_t vlen)
{
  VUINT abs_d = __riscv_vand (F_AS_U (d), 0x7fffffff, vlen);
  VBOOL is_inf = __riscv_vmseq (abs_d, 0x7f800000, vlen);
  VUINT sign = __riscv_vand (F_AS_U (d), 0x80000000, vlen);
  VUINT out_bits = __riscv_vor (F_AS_U (m), sign, vlen);
  VUINT selected = __riscv_vmerge (VMVU_VX (0, vlen), out_bits, is_inf,
                                   vlen);
  return U_AS_F (selected);
}

static inline void
RVV_LIBMVEC_IMPL_NAME (atan2f_original_finite_pair, LMUL)
  (VFLOAT y_hi, VFLOAT y_lo, VFLOAT x_hi, VFLOAT x_lo,
   VFLOAT *r_hi, VFLOAT *r_lo,
   size_t vlen)
{
  VINT q = RVV_LIBMVEC_IMPL_NAME (rvv_select_i_lt_f32, LMUL)
    (x_hi, VFMV_VF (0.0f, vlen), VMVI_VX (-2, vlen), VMVI_VX (0, vlen),
     vlen);
  VBOOL p = __riscv_vmflt (x_hi, 0.0f, vlen);
  VUINT sign = VMVU_VX (0x80000000, vlen);
  VUINT flip = __riscv_vmerge (VMVU_VX (0, vlen), sign, p, vlen);
  x_hi = U_AS_F (__riscv_vxor (F_AS_U (x_hi), flip, vlen));
  x_lo = U_AS_F (__riscv_vxor (F_AS_U (x_lo), flip, vlen));

  q = RVV_LIBMVEC_IMPL_NAME (rvv_select_i_lt_f32, LMUL)
    (x_hi, y_hi, __riscv_vadd (q, 1, vlen), q, vlen);
  p = __riscv_vmflt (x_hi, y_hi, vlen);

  VFLOAT neg_x_hi, neg_x_lo;
  RVV_DFNEG_VF2 (x_hi, x_lo, neg_x_hi, neg_x_lo, vlen);

  VFLOAT s_hi = __riscv_vmerge (y_hi, neg_x_hi, p, vlen);
  VFLOAT s_lo = __riscv_vmerge (y_lo, neg_x_lo, p, vlen);
  VFLOAT t_hi = __riscv_vmerge (x_hi, y_hi, p, vlen);
  VFLOAT t_lo = __riscv_vmerge (x_lo, y_lo, p, vlen);

  RVV_DFDIV_VF2_VF2 (s_hi, s_lo, t_hi, t_lo,
                     s_hi, s_lo, vlen);
  RVV_DFSQU_VF2 (s_hi, s_lo, t_hi, t_lo, vlen);
  RVV_DFNORMALIZE_VF2 (t_hi, t_lo, t_hi, t_lo, vlen);

  VFLOAT u = VFMV_VF (RVV_ATANF_POLY0_F, vlen);
  u = VFMADD_VV (u, t_hi, VFMV_VF (RVV_ATANF_POLY1_F, vlen), vlen);
  u = VFMADD_VV (u, t_hi, VFMV_VF (RVV_ATANF_POLY2_F, vlen), vlen);
  u = VFMADD_VV (u, t_hi, VFMV_VF (RVV_ATANF_POLY3_F, vlen), vlen);
  u = VFMADD_VV (u, t_hi, VFMV_VF (RVV_ATANF_POLY4_F, vlen), vlen);
  u = VFMADD_VV (u, t_hi, VFMV_VF (RVV_ATANF_POLY5_F, vlen), vlen);
  u = VFMADD_VV (u, t_hi, VFMV_VF (RVV_ATANF_POLY6_F, vlen), vlen);
  u = VFMADD_VV (u, t_hi, VFMV_VF (RVV_ATANF_POLY7_F, vlen), vlen);

  VFLOAT u_t = VFMUL_VV (u, t_hi, vlen);
  VFLOAT poly_hi, poly_lo;
  RVV_DFADD_VF_VF
    (VFMV_VF (RVV_ATANF_POLY8_F, vlen), u_t, poly_hi, poly_lo, vlen);
  RVV_DFMUL_VF2_VF2 (t_hi, t_lo, poly_hi, poly_lo,
                     t_hi, t_lo, vlen);

  VFLOAT sum_hi, sum_lo;
  RVV_DFADD_VF_VF2 (VFMV_VF (1.0f, vlen), t_hi, t_lo,
                    sum_hi, sum_lo, vlen);
  RVV_DFMUL_VF2_VF2 (s_hi, s_lo, sum_hi, sum_lo,
                     t_hi, t_lo, vlen);

  VFLOAT qf = __riscv_vfcvt_f (q, vlen);
  VFLOAT add_hi, add_lo;
  RVV_DFMUL_VF2_VF
    (VFMV_VF (RVV_PIBY2_F, vlen),
     VFMV_VF (RVV_PIBY2_LO_F, vlen), qf,
     add_hi, add_lo, vlen);
  RVV_DFADD_VF2_VF2 (add_hi, add_lo, t_hi, t_lo,
                     *r_hi, *r_lo, vlen);
}
#  undef RVV_ATAN_HELPERS_THIS_LMUL
# endif
#endif

/* Shared double-precision cdfnorm/erfc finite helpers.  The translation-unit
   entry requests this complete component around its skeleton imports; EH is
   independent of the loading contract.  */
#if (BIT_WIDTH == 64) && defined (RVV_NEED_F64_CDF_ERFC_FINITE)
# if (LMUL == 1)
#  ifndef RVV_CDF_ERFC_HELPERS_M1
#   define RVV_CDF_ERFC_HELPERS_M1
#   define RVV_CDF_ERFC_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 2)
#  ifndef RVV_CDF_ERFC_HELPERS_M2
#   define RVV_CDF_ERFC_HELPERS_M2
#   define RVV_CDF_ERFC_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 4)
#  ifndef RVV_CDF_ERFC_HELPERS_M4
#   define RVV_CDF_ERFC_HELPERS_M4
#   define RVV_CDF_ERFC_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 8)
#  ifndef RVV_CDF_ERFC_HELPERS_M8
#   define RVV_CDF_ERFC_HELPERS_M8
#   define RVV_CDF_ERFC_HELPERS_THIS_LMUL
#  endif
# endif
# ifdef RVV_CDF_ERFC_HELPERS_THIS_LMUL
static inline void
RVV_LIBMVEC_IMPL_NAME (cdfnorm_erfc_exp_neg_ab, LMUL)
  (VFLOAT va, VFLOAT vb, VINT *n, VINT *z, size_t vlen)
{
  VFLOAT r = __riscv_vfmul (va, vb, vlen);
  VFLOAT delta_r = __riscv_vfmsub (va, vb, r, vlen);
  VFLOAT n_flt = __riscv_vfmul (r, -RVV_LN2_INV_D, vlen);
  *n = __riscv_vfcvt_x (n_flt, vlen);
  n_flt = __riscv_vfcvt_f (*n, vlen);
  r = __riscv_vfnmacc (r, RVV_LN2_HI_D, n_flt, vlen);
  delta_r = __riscv_vfnmacc (delta_r, RVV_LN2_LO_D, n_flt, vlen);

  VINT r_fixed = __riscv_vfcvt_x
    (__riscv_vfmul (r, RVV_Q63_SCALE_D, vlen), vlen);
  VINT delta_r_fixed = __riscv_vfcvt_x
    (__riscv_vfmul (delta_r, RVV_Q63_SCALE_D, vlen), vlen);
  r_fixed = __riscv_vadd (r_fixed, delta_r_fixed, vlen);

  VINT p_right
    = PSTEP_I (RVV_ERFC_EXP_P_RIGHT0_I, r_fixed,
        PSTEP_I (RVV_ERFC_EXP_P_RIGHT1_I, r_fixed,
          PSTEP_I (RVV_ERFC_EXP_P_RIGHT2_I, r_fixed,
            PSTEP_I (RVV_ERFC_EXP_P_RIGHT3_I, r_fixed,
              PSTEP_I (RVV_ERFC_EXP_P_RIGHT4_I,
                       RVV_ERFC_EXP_P_RIGHT_BASE_I, r_fixed, vlen), vlen), vlen), vlen), vlen);
  VINT rsq = __riscv_vsmul (r_fixed, r_fixed, 1, vlen);
  VINT r6 = __riscv_vsmul (rsq, rsq, 1, vlen);
  r6 = __riscv_vsmul (r6, rsq, 1, vlen);
  VINT p_left
    = PSTEP_I (RVV_ERFC_EXP_P_LEFT0_I, r_fixed,
        PSTEP_I (RVV_ERFC_EXP_P_LEFT1_I, r_fixed,
          PSTEP_I (RVV_ERFC_EXP_P_LEFT2_I, r_fixed,
            PSTEP_I (RVV_ERFC_EXP_P_LEFT3_I, r_fixed,
              PSTEP_I (RVV_ERFC_EXP_P_LEFT4_I,
                       RVV_ERFC_EXP_P_LEFT_BASE_I, r_fixed, vlen), vlen), vlen), vlen), vlen);
  p_right = __riscv_vsmul (p_right, r6, 1, vlen);
  p_right = __riscv_vadd (p_left, p_right, vlen);
  *z = p_right;
}

static inline void
RVV_LIBMVEC_IMPL_NAME (cdfnorm_erfc_recip_scale, LMUL)
  (VFLOAT vx, VINT *b, VINT *m, size_t vlen)
{
  VFLOAT one = VFMV_VF (fp_posOne, vlen);
  VFLOAT denom = __riscv_vfmadd (vx, RVV_TWO_D, one, vlen);
  VFLOAT delta_denom = __riscv_vfsub (one, denom, vlen);
  delta_denom = __riscv_vfmacc (delta_denom, RVV_TWO_D, vx, vlen);
  VFLOAT recip, delta_recip;
  DIV_N1D2 (one, denom, delta_denom, recip, delta_recip, vlen);
  *m = __riscv_vsra (F_AS_I (vx), MAN_LEN, vlen);
  *m = __riscv_vmax (*m, EXP_BIAS - 1, vlen);
  *m = __riscv_vadd (*m, 63, vlen);
  VFLOAT scale = I_AS_F (__riscv_vsll (*m, MAN_LEN, vlen));
  *m = __riscv_vsub (*m, EXP_BIAS, vlen);
  *b = __riscv_vfcvt_x (__riscv_vfmul (recip, scale, vlen), vlen);
  delta_recip = __riscv_vfmul (delta_recip, scale, vlen);
  *b = __riscv_vadd (*b, __riscv_vfcvt_x (delta_recip, vlen), vlen);
}

#  undef RVV_CDF_ERFC_HELPERS_THIS_LMUL
# endif
#endif

/* Shared double-precision inverse-family helpers, once per LMUL and only
   on the translation-unit entry's explicit request.  Private tail/EH graphs are
   separate in each consumer.  */
#if (BIT_WIDTH == 64) && defined (RVV_NEED_F64_INVERSE_FINITE)
# if (LMUL == 1)
#  ifndef RVV_INVERSE_HELPERS_M1
#   define RVV_INVERSE_HELPERS_M1
#   define RVV_INVERSE_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 2)
#  ifndef RVV_INVERSE_HELPERS_M2
#   define RVV_INVERSE_HELPERS_M2
#   define RVV_INVERSE_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 4)
#  ifndef RVV_INVERSE_HELPERS_M4
#   define RVV_INVERSE_HELPERS_M4
#   define RVV_INVERSE_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 8)
#  ifndef RVV_INVERSE_HELPERS_M8
#   define RVV_INVERSE_HELPERS_M8
#   define RVV_INVERSE_HELPERS_THIS_LMUL
#  endif
# endif
# ifdef RVV_INVERSE_HELPERS_THIS_LMUL
static inline void
RVV_LIBMVEC_IMPL_NAME (inverse_sqrtx, LMUL)
  (VFLOAT y_hi, VFLOAT y_lo, VFLOAT *w_hi, VFLOAT *w_lo, VINT *t,
   double t_scale, double t_scale_inv, size_t vlen)
{
  *w_hi = __riscv_vfsqrt (y_hi, vlen);
  *w_lo = __riscv_vfnmsub (*w_hi, *w_hi, y_hi, vlen);
  *w_lo = __riscv_vfadd (*w_lo, y_lo, vlen);
  VFLOAT recip = __riscv_vfadd (y_hi, y_hi, vlen);
  recip = __riscv_vfrec7 (recip, vlen);
  recip = __riscv_vfmul (recip, *w_hi, vlen);
  *w_lo = __riscv_vfmul (*w_lo, recip, vlen);
  VFLOAT t_lo = VFMV_VF (t_scale, vlen);
  VFLOAT t_hi = __riscv_vfdiv (t_lo, *w_hi, vlen);
  *t = __riscv_vfcvt_x (t_hi, vlen);
  t_lo = __riscv_vfnmsac (t_lo, *w_hi, t_hi, vlen);
  t_lo = __riscv_vfnmsac (t_lo, *w_lo, t_hi, vlen);
  t_lo = __riscv_vfmul (t_lo, t_hi, vlen);
  t_lo = __riscv_vfmul (t_lo, t_scale_inv, vlen);
  *t = __riscv_vadd (*t, __riscv_vfcvt_x (t_lo, vlen), vlen);
}
static inline VINT
RVV_LIBMVEC_IMPL_NAME (inverse_update_p_lo, LMUL)
  (int64_t coeff, VINT t, VINT p_hi, VINT p_lo, size_t vlen)
{
  p_lo = PSTEP_I_HI (coeff, t, p_lo, vlen);
  VINT p_tmp = __riscv_vmul (t, p_hi, vlen);
  p_tmp = VSRL_I_AS_U (p_tmp, 30, vlen);
  return __riscv_vadd (p_lo, p_tmp, vlen);
}

#  undef RVV_INVERSE_HELPERS_THIS_LMUL
# endif
#endif

/* Quarter-period reduction shared by clean sinf, fastsinf and tanf.  */

#if (BIT_WIDTH == 32) \
  && defined (RVV_NEED_CLEAN_F32_TRIG_REDUCTION)
# if (LMUL == 1)
#  ifndef RVV_LIBMVEC_TRIG_HELPERS_M1
#   define RVV_LIBMVEC_TRIG_HELPERS_M1
#   define RVV_LIBMVEC_TRIG_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 2)
#  ifndef RVV_LIBMVEC_TRIG_HELPERS_M2
#   define RVV_LIBMVEC_TRIG_HELPERS_M2
#   define RVV_LIBMVEC_TRIG_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 4)
#  ifndef RVV_LIBMVEC_TRIG_HELPERS_M4
#   define RVV_LIBMVEC_TRIG_HELPERS_M4
#   define RVV_LIBMVEC_TRIG_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 8)
#  ifndef RVV_LIBMVEC_TRIG_HELPERS_M8
#   define RVV_LIBMVEC_TRIG_HELPERS_M8
#   define RVV_LIBMVEC_TRIG_HELPERS_THIS_LMUL
#  endif
# endif
# ifdef RVV_LIBMVEC_TRIG_HELPERS_THIS_LMUL
static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (sinf_or_sign, LMUL)
  (VFLOAT x, VFLOAT y, size_t vlen)
{
  VUINT sign = __riscv_vand (F_AS_U_F (y), 0x80000000u, vlen);
  return U_AS_F_F (__riscv_vor (F_AS_U_F (x), sign, vlen));
}

static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (sinf_reduce_quarter, LMUL)
  (VFLOAT x, VINT *q_out, size_t vlen)
{
  VFLOAT c = __riscv_vfsgnjx
    (VFMV_VF_F (RVV_TRIG_REMPI_TWO23, vlen), x, vlen);
  VFLOAT x4 = VFMUL_VF (x, RVV_TRIG_REMPI_FOUR, vlen);
  VFLOAT abs_x4 = __riscv_vfabs (x4, vlen);
  VFLOAT abs_x = __riscv_vfabs (x, vlen);
  VBOOL x4_large = __riscv_vmfgt
    (abs_x4, RVV_TRIG_REMPI_TWO23, vlen);
  VBOOL x_large = __riscv_vmfgt
    (abs_x, RVV_TRIG_REMPI_TWO23, vlen);

  VFLOAT rint4x = VFMADD_VV
    (VFMV_VF_F (RVV_TRIG_REMPI_FOUR, vlen), x, c, vlen);
  rint4x = VFSUB_VV (rint4x, c, vlen);
  rint4x = RVV_LIBMVEC_IMPL_NAME (sinf_or_sign, LMUL) (rint4x, x, vlen);
  rint4x = VMERGE_VVM_F (rint4x, x4, x4_large, vlen);

  VFLOAT rintx = VFADD_VV (x, c, vlen);
  rintx = VFSUB_VV (rintx, c, vlen);
  rintx = RVV_LIBMVEC_IMPL_NAME (sinf_or_sign, LMUL) (rintx, x, vlen);
  rintx = VMERGE_VVM_F (rintx, x, x_large, vlen);

  VFLOAT rem = VFMADD_VV
    (VFMV_VF_F (RVV_TRIG_REMPI_NEG_QUARTER, vlen), rint4x, x,
     vlen);
  *q_out = __riscv_vfcvt_rtz_x
    (VFMADD_VV (VFMV_VF_F (RVV_TRIG_REMPI_NEG_FOUR, vlen), rintx,
                rint4x, vlen), vlen);
  return rem;
}
#  undef RVV_LIBMVEC_TRIG_HELPERS_THIS_LMUL
# endif
#endif

/* Shared single-precision table-based trigonometric reduction.  Keep
   its conversion points, bitwise sign insertion, table reduction and
   late special-value selection order intact.  */
#if (BIT_WIDTH == 32) \
  && defined (RVV_NEED_F32_TRIG_REDUCTION)
# if (LMUL == 1)
#  ifndef RVV_F32_TRIG_REDUCTION_HELPERS_M1
#   define RVV_F32_TRIG_REDUCTION_HELPERS_M1
#   define RVV_F32_TRIG_REDUCTION_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 2)
#  ifndef RVV_F32_TRIG_REDUCTION_HELPERS_M2
#   define RVV_F32_TRIG_REDUCTION_HELPERS_M2
#   define RVV_F32_TRIG_REDUCTION_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 4)
#  ifndef RVV_F32_TRIG_REDUCTION_HELPERS_M4
#   define RVV_F32_TRIG_REDUCTION_HELPERS_M4
#   define RVV_F32_TRIG_REDUCTION_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 8)
#  ifndef RVV_F32_TRIG_REDUCTION_HELPERS_M8
#   define RVV_F32_TRIG_REDUCTION_HELPERS_M8
#   define RVV_F32_TRIG_REDUCTION_HELPERS_THIS_LMUL
#  endif
# endif
# ifdef RVV_F32_TRIG_REDUCTION_HELPERS_THIS_LMUL

static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (sinf_original_or_sign, LMUL)
  (VFLOAT x, VFLOAT y, size_t vlen)
{
  VUINT sign = __riscv_vand (F_AS_U (y), 0x80000000u, vlen);
  return U_AS_F (__riscv_vor (F_AS_U (x), sign, vlen));
}

static inline VFLOAT
RVV_LIBMVEC_IMPL_NAME (sinf_original_reduce_quarter, LMUL)
  (VFLOAT x, VINT *q_out, size_t vlen)
{
  VFLOAT c = __riscv_vfsgnjx
    (VFMV_VF (RVV_TRIG_REMPI_TWO23, vlen), x, vlen);
  VFLOAT x4 = VFMUL_VF (x, RVV_TRIG_REMPI_FOUR, vlen);
  VFLOAT abs_x4 = __riscv_vfabs (x4, vlen);
  VFLOAT abs_x = __riscv_vfabs (x, vlen);
  VBOOL x4_large = __riscv_vmfgt
    (abs_x4, RVV_TRIG_REMPI_TWO23, vlen);
  VBOOL x_large = __riscv_vmfgt
    (abs_x, RVV_TRIG_REMPI_TWO23, vlen);

  VFLOAT rint4x = VFMADD_VV
    (VFMV_VF (RVV_TRIG_REMPI_FOUR, vlen), x, c, vlen);
  rint4x = VFSUB_VV (rint4x, c, vlen);
  rint4x = RVV_LIBMVEC_IMPL_NAME (sinf_original_or_sign, LMUL)
    (rint4x, x, vlen);
  rint4x = VMERGE_VVM_F (rint4x, x4, x4_large, vlen);

  VFLOAT rintx = VFADD_VV (x, c, vlen);
  rintx = VFSUB_VV (rintx, c, vlen);
  rintx = RVV_LIBMVEC_IMPL_NAME (sinf_original_or_sign, LMUL)
    (rintx, x, vlen);
  rintx = VMERGE_VVM_F (rintx, x, x_large, vlen);

  VFLOAT rem = VFMADD_VV
    (VFMV_VF (RVV_TRIG_REMPI_NEG_QUARTER, vlen), rint4x, x,
              vlen);
  *q_out = __riscv_vfcvt_rtz_x
    (VFMADD_VV (VFMV_VF (RVV_TRIG_REMPI_NEG_FOUR, vlen), rintx,
                rint4x,
                vlen), vlen);
  return rem;
}

static inline void
RVV_LIBMVEC_IMPL_NAME (sinf_original_reduce_large, LMUL)
  (VFLOAT a, VFLOAT *out_hi, VFLOAT *out_lo, VINT *out_q, size_t vlen)
{
  const struct v_sleef_trig_data *trig_data =
    ptr_barrier (&__v_sleef_trig_data);

  /* Exact exponent-field adapter for the source reduction.  */
  VINT ex;
  {
    VUINT bits = F_AS_U (a);
    VUINT exponent = __riscv_vsrl (bits, MAN_LEN_F, vlen);
    exponent = __riscv_vand (exponent, 0xff, vlen);
    ex = __riscv_vsub (U_AS_I (exponent), EXP_BIAS_F, vlen);
  }
  ex = __riscv_vsub (ex, RVV_SINF_REMPI_EXPONENT_BIAS, vlen);

  VBOOL scale_mask = __riscv_vmsgt
    (ex, RVV_SINF_REMPI_SCALE_LIMIT, vlen);
  VINT scale = VMERGE_VXM_I
    (VMVI_VX (0, vlen), RVV_SINF_REMPI_SCALE, scale_mask, vlen);
  /* Apply the exact exponent-field scaling.  */
  a = I_AS_F (__riscv_vadd
    (F_AS_I (a), __riscv_vsll (scale, MAN_LEN_F, vlen), vlen));

  VBOOL ex_negative = __riscv_vmslt (ex, 0, vlen);
  ex = VMERGE_VXM_I (ex, 0, ex_negative, vlen);
  ex = __riscv_vsll (ex, RVV_SINF_REMPI_INDEX_SHIFT, vlen);
  VUINT ex_u = I_AS_U (ex);

  VFLOAT tab0 = RVV_VLUXEI32_F (trig_data->rempitabsp, ex_u, vlen);
  VFLOAT tab1 = RVV_VLUXEI32_F (trig_data->rempitabsp + 1, ex_u, vlen);
  VFLOAT tab2 = RVV_VLUXEI32_F (trig_data->rempitabsp + 2, ex_u, vlen);
  VFLOAT tab3 = RVV_VLUXEI32_F (trig_data->rempitabsp + 3, ex_u, vlen);

  VFLOAT x_hi, x_lo;
  RVV_DFMUL_VF_VF (a, tab0, x_hi, x_lo, vlen);
  VINT q;
  x_hi = RVV_LIBMVEC_IMPL_NAME (sinf_original_reduce_quarter, LMUL)
    (x_hi, &q, vlen);
  RVV_DFNORMALIZE_VF2 (x_hi, x_lo, x_hi, x_lo, vlen);

  VFLOAT y_hi, y_lo;
  RVV_DFMUL_VF_VF (a, tab1, y_hi, y_lo, vlen);
  RVV_DFADD2_VF2_VF2
    (x_hi, x_lo, y_hi, y_lo, x_hi, x_lo, vlen);
  VINT q_part;
  x_hi = RVV_LIBMVEC_IMPL_NAME (sinf_original_reduce_quarter, LMUL)
    (x_hi, &q_part, vlen);
  q = __riscv_vadd (q, q_part, vlen);
  RVV_DFNORMALIZE_VF2 (x_hi, x_lo, x_hi, x_lo, vlen);

  y_hi = tab2;
  y_lo = tab3;
  RVV_DFMUL_VF2_VF
    (y_hi, y_lo, a, y_hi, y_lo, vlen);
  RVV_DFADD2_VF2_VF2
    (x_hi, x_lo, y_hi, y_lo, x_hi, x_lo, vlen);
  RVV_DFNORMALIZE_VF2 (x_hi, x_lo, x_hi, x_lo, vlen);

  RVV_DFMUL_VF2_VF2
    (x_hi, x_lo,
     VFMV_VF ((RVV_PI_F * 2.0f), vlen),
     VFMV_VF ((RVV_PI_LO_F * 2.0f), vlen),
     x_hi, x_lo, vlen);

  VBOOL a_small = __riscv_vmflt
    (__riscv_vfabs (a, vlen), RVV_TRIG_REMPI_SMALL, vlen);
  x_hi = VMERGE_VVM_F (x_hi, a, a_small, vlen);
  x_lo = VFMERGE_VFM (x_lo, fp_posZero_f, a_small, vlen);

  *out_hi = x_hi;
  *out_lo = x_lo;
  *out_q = q;
}

#  undef RVV_F32_TRIG_REDUCTION_HELPERS_THIS_LMUL
# endif
#endif

/* Source sinpif kernel shared by sinpif_original and tanpif_original.  */
#if (BIT_WIDTH == 32) \
  && defined (RVV_NEED_F32_SINPI)
# if (LMUL == 1)
#  ifndef RVV_F32_SINPI_HELPERS_M1
#   define RVV_F32_SINPI_HELPERS_M1
#   define RVV_F32_SINPI_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 2)
#  ifndef RVV_F32_SINPI_HELPERS_M2
#   define RVV_F32_SINPI_HELPERS_M2
#   define RVV_F32_SINPI_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 4)
#  ifndef RVV_F32_SINPI_HELPERS_M4
#   define RVV_F32_SINPI_HELPERS_M4
#   define RVV_F32_SINPI_HELPERS_THIS_LMUL
#  endif
# elif (LMUL == 8)
#  ifndef RVV_F32_SINPI_HELPERS_M8
#   define RVV_F32_SINPI_HELPERS_M8
#   define RVV_F32_SINPI_HELPERS_THIS_LMUL
#  endif
# endif
# ifdef RVV_F32_SINPI_HELPERS_THIS_LMUL
static VFLOAT
RVV_LIBMVEC_IMPL_NAME (sinpif_original_kernel, LMUL)
  (VFLOAT d, size_t vlen)
{
  VFLOAT u = VFMUL_VF (d, RVV_TRIG_REMPI_FOUR, vlen);

  /* Source sinpifk: q = truncate(u), then apply the signed correction and
     the even-quotient reduction.  The logical shift is intentional.  */
  VINT q = __riscv_vfcvt_rtz_x (u, vlen);
  VUINT q_u = I_AS_U (q);
  VUINT q_sign = __riscv_vsrl (q_u, 31, vlen);
  VUINT q_correction = VXOR_VV (q_sign, VMVU_VX (1, vlen), vlen);
  q = __riscv_vadd (q, U_AS_I (q_correction), vlen);
  q = __riscv_vand (q, VMVI_VX (~1, vlen), vlen);

  VBOOL use_cos = __riscv_vmseq (__riscv_vand (q, 2, vlen), 2, vlen);
  VFLOAT q_f = __riscv_vfcvt_f (q, vlen);
  VFLOAT s = VFSUB_VV (u, q_f, vlen);
  VFLOAT t = s;
  s = VFMUL_VV (s, s, vlen);

  VFLOAT s2_hi, s2_lo;
  RVV_DFMUL_VF_VF (t, t, s2_hi, s2_lo, vlen);

  VFLOAT p = VFMERGE_VFM
    (VFMV_VF (RVV_TRIGPI_POLY_COS0_F, vlen),
     RVV_TRIGPI_POLY_SIN0_F,
     use_cos, vlen);
  p = VFMADD_VV
    (p, s,
     VFMERGE_VFM (VFMV_VF (RVV_TRIGPI_POLY_COS1_F, vlen),
                  RVV_TRIGPI_POLY_SIN1_F, use_cos, vlen),
     vlen);
  p = VFMADD_VV
    (p, s,
     VFMERGE_VFM (VFMV_VF (RVV_TRIGPI_POLY_COS2_F, vlen),
                  RVV_TRIGPI_POLY_SIN2_F, use_cos, vlen),
     vlen);

  VFLOAT x_hi, x_lo;
  VFLOAT c_hi = VFMERGE_VFM
    (VFMV_VF (RVV_TRIGPI_DF_FIRST_COS_HI_F, vlen),
     RVV_TRIGPI_DF_FIRST_SIN_HI_F,
     use_cos, vlen);
  VFLOAT c_lo = VFMERGE_VFM
    (VFMV_VF (RVV_TRIGPI_DF_FIRST_COS_LO_F, vlen),
     RVV_TRIGPI_DF_FIRST_SIN_LO_F,
     use_cos, vlen);
  RVV_DFADD2_VF_VF2
    (VFMUL_VV (p, s, vlen), c_hi, c_lo, x_hi, x_lo, vlen);

  VFLOAT tmp_hi, tmp_lo;
  RVV_DFMUL_VF2_VF2
    (s2_hi, s2_lo, x_hi, x_lo, tmp_hi, tmp_lo, vlen);

  c_hi = VFMERGE_VFM
    (VFMV_VF (RVV_TRIGPI_DF_SECOND_COS_HI_F, vlen),
     RVV_TRIGPI_DF_SECOND_SIN_HI_F,
     use_cos, vlen);
  c_lo = VFMERGE_VFM
    (VFMV_VF (RVV_TRIGPI_DF_SECOND_COS_LO_F, vlen),
     RVV_TRIGPI_DF_SECOND_SIN_LO_F,
     use_cos, vlen);
  RVV_DFADD2_VF2_VF2
    (tmp_hi, tmp_lo, c_hi, c_lo, x_hi, x_lo, vlen);

  VFLOAT mul_hi = VMERGE_VVM_F
    (t, s2_hi, use_cos, vlen);
  VFLOAT mul_lo = VMERGE_VVM_F
    (VFMV_VF (fp_posZero_f, vlen), s2_lo, use_cos, vlen);
  RVV_DFMUL_VF2_VF2
    (x_hi, x_lo, mul_hi, mul_lo, tmp_hi, tmp_lo, vlen);
  x_hi = tmp_hi;
  x_lo = tmp_lo;

  VFLOAT one_hi, one_lo;
  RVV_DFADD2_VF2_VF_S
    (x_hi, x_lo, 1.0f, one_hi, one_lo, vlen);
  x_hi = VMERGE_VVM_F (x_hi, one_hi, use_cos, vlen);
  x_lo = VMERGE_VVM_F (x_lo, one_lo, use_cos, vlen);

  /* Source flips both double-float components when q&4 is set.  */
  VBOOL flip = __riscv_vmseq (__riscv_vand (q, 4, vlen), 4, vlen);
  VUINT sign_bit = VMVU_VX (0x80000000u, vlen);
  VUINT flip_bits = __riscv_vmerge
    (VMVU_VX (0, vlen), sign_bit, flip, vlen);
  x_hi = U_AS_F (__riscv_vxor (F_AS_U (x_hi), flip_bits, vlen));
  x_lo = U_AS_F (__riscv_vxor (F_AS_U (x_lo), flip_bits, vlen));

  VFLOAT r = VFADD_VV (x_hi, x_lo, vlen);

  /* The late fixup preserves only raw negative zero.  */
  VBOOL negative_zero_input = __riscv_vmseq
    (F_AS_U (d), 0x80000000u, vlen);
  r = VFMERGE_VFM (r, fp_negZero_f, negative_zero_input, vlen);

  /* The source range operation is bitwise and-not, not a numerical select.  */
  VBOOL out_of_range = __riscv_vmfgt
    (__riscv_vfabs (d, vlen), RVV_TRIGPI_RANGE_MAX4_F, vlen);
  VUINT keep_bits = __riscv_vmerge
    (VMVU_VX (~0u, vlen), VMVU_VX (0, vlen), out_of_range, vlen);
  VUINT r_bits = __riscv_vand (F_AS_U (r), keep_bits, vlen);

  /* Source ORs an all-one mask into the result for either infinity.  */
  VBOOL input_inf = __riscv_vmfeq
    (__riscv_vfabs (d, vlen), fp_posInf_f, vlen);
  VUINT inf_bits = __riscv_vmerge
    (VMVU_VX (0, vlen), VMVU_VX (~0u, vlen), input_inf, vlen);
  r_bits = __riscv_vor (r_bits, inf_bits, vlen);

  return U_AS_F (r_bits);
}
#  undef RVV_F32_SINPI_HELPERS_THIS_LMUL
# endif
#endif

/* Ordinary source log2f kernel shared only by the two original entries.
   Clean log2p1f has its own masked-scale kernel in its skeleton.  */
#if (BIT_WIDTH == 32) && defined (RVV_NEED_F32_LOG2)
# if LMUL == 1
#  ifndef RVV_F32_LOG2_KERNEL_M1
#   define RVV_F32_LOG2_KERNEL_M1
#   define RVV_F32_LOG2_KERNEL_THIS_LMUL
#  endif
# elif LMUL == 2
#  ifndef RVV_F32_LOG2_KERNEL_M2
#   define RVV_F32_LOG2_KERNEL_M2
#   define RVV_F32_LOG2_KERNEL_THIS_LMUL
#  endif
# elif LMUL == 4
#  ifndef RVV_F32_LOG2_KERNEL_M4
#   define RVV_F32_LOG2_KERNEL_M4
#   define RVV_F32_LOG2_KERNEL_THIS_LMUL
#  endif
# elif LMUL == 8
#  ifndef RVV_F32_LOG2_KERNEL_M8
#   define RVV_F32_LOG2_KERNEL_M8
#   define RVV_F32_LOG2_KERNEL_THIS_LMUL
#  endif
# endif
# ifdef RVV_F32_LOG2_KERNEL_THIS_LMUL
/* Shared log2 reduction and late fixups.  */
static VFLOAT
RVV_LIBMVEC_IMPL_NAME (log2f_original_kernel, LMUL)
  (VFLOAT d, size_t vlen)
{
  /* Keep the adjusted d operand: late fixups inspect this value.  */
  VBOOL scaled_input = __riscv_vmflt
    (d, RVV_FLT_MIN_F, vlen);
  VFLOAT d_scaled = VFMUL_VF (d, RVV_F32_NORMALIZE_SCALE_F, vlen);
  d = VMERGE_VVM_F (d, d_scaled, scaled_input, vlen);

  VFLOAT d_adj = VFMUL_VF (d, RVV_LOG_INV_075_F, vlen);
  VINT e = RVV_LIBMVEC_IMPL_NAME (log2f_normalized_exponent, LMUL) (d_adj, vlen);
  VFLOAT m = RVV_LIBMVEC_IMPL_NAME (log2f_scale_bits, LMUL)
    (d, __riscv_vneg (e, vlen), vlen);
  e = VMERGE_VVM_I
    (e, __riscv_vsub (e, RVV_LOG2F_SUBNORMAL_EXP_ADJUST, vlen), scaled_input,
     vlen);

  /* x = (m - 1) / (m + 1), retaining scalar-first compensated sums.  */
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

  /* Horner order: t=C0; t=vmla(t,x2,C1); t=vmla(t,x2,C2).
     With vmla(x,y,z) = z + x*y this is C2 + x2*(C1 + x2*C0).  */
  VFLOAT t = VFMV_VF (RVV_LOG2_U1_POLY0_F, vlen);
  t = VFMADD_VV (t, x2,
                 VFMV_VF (RVV_LOG2_U1_POLY1_F, vlen), vlen);
  t = VFMADD_VV (t, x2,
                 VFMV_VF (RVV_LOG2_U1_POLY2_F, vlen), vlen);

  VFLOAT ef = __riscv_vfcvt_f (e, vlen);
  VFLOAT scale_hi, scale_lo;
  RVV_DFMUL_VF2_VF2
     (x_hi, x_lo,
     VFMV_VF (RVV_LOG2F_X_HI_F, vlen),
     VFMV_VF (RVV_LOG2F_X_LO_F, vlen),
     scale_hi, scale_lo, vlen);

  /* Add float(e) before the float-float pair, retaining this association.  */
  VFLOAT s_hi, s_lo;
  RVV_DFADD2_VF_VF2 (ef, scale_hi, scale_lo,
                     s_hi, s_lo, vlen);

  VFLOAT poly_tail = VFMUL_VV
    (VFMUL_VV (x2, x_hi, vlen), t, vlen);
  RVV_DFADD2_VF2_VF (s_hi, s_lo, poly_tail,
                     s_hi, s_lo, vlen);
  VFLOAT result = VFADD_VV (s_hi, s_lo, vlen);

  /* Late fixup order: +Inf, negative/NaN, then zero.  */
  VUINT vclass = __riscv_vfclass (d, vlen);
  VBOOL is_inf, is_nan, is_zero;
  IDENTIFY_F (vclass, class_posInf, is_inf, vlen);
  IDENTIFY_F (vclass, class_NaN, is_nan, vlen);
  VBOOL is_negative = __riscv_vmflt (d, fp_posZero_f, vlen);
  VBOOL invalid = __riscv_vmor (is_negative, is_nan, vlen);
  is_zero = __riscv_vmfeq (d, fp_posZero_f, vlen);

  result = VFMERGE_VFM (result, fp_posInf_f, is_inf, vlen);
  result = VFMERGE_VFM (result, fp_qNaN_f, invalid, vlen);
  result = VFMERGE_VFM (result, fp_negInf_f, is_zero, vlen);

  return result;
}

#  undef RVV_F32_LOG2_KERNEL_THIS_LMUL
# endif
#endif

/* Source-shaped log10f components: the shared finite graph and its source
   scalar-cast wrapper have independent requests and per-LMUL guards.  */

#if (BIT_WIDTH == 32) \
    && (defined (RVV_NEED_F32_LOG10_CORE) \
        || defined (RVV_NEED_F32_LOG10_SOURCE))
# if LMUL == 1
#  ifndef RVV_F32_LOG10_CORE_M1
#   define RVV_F32_LOG10_CORE_M1
#   define RVV_F32_LOG10_CORE_THIS_LMUL
#  endif
# elif LMUL == 2
#  ifndef RVV_F32_LOG10_CORE_M2
#   define RVV_F32_LOG10_CORE_M2
#   define RVV_F32_LOG10_CORE_THIS_LMUL
#  endif
# elif LMUL == 4
#  ifndef RVV_F32_LOG10_CORE_M4
#   define RVV_F32_LOG10_CORE_M4
#   define RVV_F32_LOG10_CORE_THIS_LMUL
#  endif
# elif LMUL == 8
#  ifndef RVV_F32_LOG10_CORE_M8
#   define RVV_F32_LOG10_CORE_M8
#   define RVV_F32_LOG10_CORE_THIS_LMUL
#  endif
# endif
# ifdef RVV_F32_LOG10_CORE_THIS_LMUL

/* The two log10 entry variants share a finite graph with different
   scalar constant representations.  The original variant converts
   doubles to floats under the caller's FRM; clean receives materialized
   float constants so its entry EH path gains no conversion NX effects.  */

/* Shared log10 reduction and late fixups.  */
static VFLOAT
RVV_LIBMVEC_IMPL_NAME (log10f_finite_with_coefficients, LMUL)
  (VFLOAT d, float poly0, float poly1, float poly2, size_t vlen)
{
  /* Normalize positive subnormals before extracting e/m.  */
  VBOOL subnormal = __riscv_vmflt (d, RVV_FLT_MIN_F, vlen);
  VFLOAT d_scaled = VFMUL_VF (d, RVV_F32_NORMALIZE_SCALE_F, vlen);
  d = VMERGE_VVM_F (d, d_scaled, subnormal, vlen);

  /* e = ilogb((4/3)*d), m = d * 2^(-e).  */
  VFLOAT d_adj = VFMUL_VF (d, RVV_LOG10F_SOURCE_INV_075, vlen);
  /* Extract the normalized exponent.  */
  VINT e;
  {
    VUINT q = __riscv_vsrl (F_AS_U (d_adj), MAN_LEN_F, vlen);
    q = __riscv_vand (q, 0xff, vlen);
    e = __riscv_vsub (U_AS_I (q), EXP_BIAS_F, vlen);
  }
  /* Apply the source exponent-bit adjustment.  */
  VFLOAT m;
  {
    VINT input_q = __riscv_vneg (e, vlen);

    /* Add the exponent to an already-normalized float.  */
    m = I_AS_F (__riscv_vadd (
        F_AS_I (d), __riscv_vsll (input_q, MAN_LEN_F, vlen), vlen));
  }
  e = VMERGE_VVM_I
    (e, __riscv_vsub (e, RVV_LOG10F_SOURCE_SUBNORMAL_EXP_ADJUST, vlen),
     subnormal, vlen);

  /* x = (m - 1) / (m + 1), retaining the source double-float pair.  */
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

  VFLOAT t = VFMV_VF (poly0, vlen);
  t = VFMADD_VV (t, x2,
                 VFMV_VF (poly1, vlen),
                 vlen);
  t = VFMADD_VV (t, x2,
                 VFMV_VF (poly2, vlen),
                 vlen);

  /* s = e*log10(2) + x*(2*log10(e)) + x^3*t.  */
  VFLOAT ef = __riscv_vfcvt_f (e, vlen);
  VFLOAT s_hi, s_lo;
  RVV_DFMUL_VF2_VF (
                    VFMV_VF (rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_LOG10_2_HI), vlen),
                    VFMV_VF (rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_LOG10_2_LO), vlen),
                    ef,
                    s_hi, s_lo, vlen);

  VFLOAT x_scale_hi, x_scale_lo;
  RVV_DFMUL_VF2_VF2 (
                     x_hi, x_lo,
                     VFMV_VF
                     (rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_TWO_LOG10_E_HI), vlen),
                     VFMV_VF
                     (rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_TWO_LOG10_E_LO), vlen),
                     x_scale_hi, x_scale_lo, vlen);
  RVV_DFADD_VF2_VF2 (s_hi, s_lo, x_scale_hi, x_scale_lo,
                     s_hi, s_lo, vlen);

  VFLOAT poly_tail = VFMUL_VV (VFMUL_VV (x2, x_hi, vlen), t, vlen);
  RVV_DFADD_VF2_VF2_VF (s_hi, s_lo, poly_tail,
                        s_hi, s_lo, vlen);

  VFLOAT result = VFADD_VV (s_hi, s_lo, vlen);

  /* Late fixup order: +Inf, negative/NaN, then zero.  */
  VUINT vclass = __riscv_vfclass (d, vlen);
  VBOOL pos_inf, nan, zero;
  IDENTIFY_F (vclass, class_Inf, pos_inf, vlen);
  VBOOL neg = __riscv_vmflt (d, fp_posZero_f, vlen);
  IDENTIFY_F (vclass, class_NaN, nan, vlen);
  IDENTIFY_F (vclass, class_Zero, zero, vlen);
  VBOOL invalid = __riscv_vmor (neg, nan, vlen);

  result = VMERGE_VVM_F (result, VFMV_VF (fp_posInf_f, vlen),
                         pos_inf, vlen);
  result = VMERGE_VVM_F (result, VFMV_VF (fp_qNaN_f, vlen),
                         invalid, vlen);
  result = VMERGE_VVM_F (result, VFMV_VF (fp_negInf_f, vlen),
                         zero, vlen);

  return result;
}
#  undef RVV_F32_LOG10_CORE_THIS_LMUL
# endif
#endif

#if (BIT_WIDTH == 32) && defined (RVV_NEED_F32_LOG10_SOURCE)
# if LMUL == 1
#  ifndef RVV_F32_LOG10_SOURCE_M1
#   define RVV_F32_LOG10_SOURCE_M1
#   define RVV_F32_LOG10_SOURCE_THIS_LMUL
#  endif
# elif LMUL == 2
#  ifndef RVV_F32_LOG10_SOURCE_M2
#   define RVV_F32_LOG10_SOURCE_M2
#   define RVV_F32_LOG10_SOURCE_THIS_LMUL
#  endif
# elif LMUL == 4
#  ifndef RVV_F32_LOG10_SOURCE_M4
#   define RVV_F32_LOG10_SOURCE_M4
#   define RVV_F32_LOG10_SOURCE_THIS_LMUL
#  endif
# elif LMUL == 8
#  ifndef RVV_F32_LOG10_SOURCE_M8
#   define RVV_F32_LOG10_SOURCE_M8
#   define RVV_F32_LOG10_SOURCE_THIS_LMUL
#  endif
# endif
# ifdef RVV_F32_LOG10_SOURCE_THIS_LMUL
/* Source-facing wrapper.  The casts are performed before entering the finite
   graph; all observe the caller's FRM, and the sticky exception state is
   equivalent to the source cast sites.  */
static VFLOAT
RVV_LIBMVEC_IMPL_NAME (log10f_original_kernel, LMUL)
  (VFLOAT d, size_t vlen)
{
  /* Retain the pre-kernel scalar conversions and their exception effects.
     Their discarded values previously occupied unused structure fields.  */
  (void) rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_INV_075);
  float poly0 = rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_POLY0_D);
  float poly1 = rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_POLY1_D);
  float poly2 = rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_POLY2_D);
  (void) rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_LOG10_2_HI);
  (void) rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_LOG10_2_LO);
  (void) rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_TWO_LOG10_E_HI);
  (void) rvv_f64_to_f32_dynamic (RVV_LOG10F_SOURCE_TWO_LOG10_E_LO);
  return RVV_LIBMVEC_IMPL_NAME (log10f_finite_with_coefficients, LMUL)
    (d, poly0, poly1, poly2, vlen);
}
#  undef RVV_F32_LOG10_SOURCE_THIS_LMUL
# endif
#endif
