/* SLEEF-component composite comparison entry for exp10m1f.
   There is no native whole-routine SLEEF exp10m1f entry.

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

#define LIBMVEC_TYPE float
#define LIBMVEC_FUNC exp10m1f_original
#define LIBMVEC_IMPL "v_f_exp10m1f_original_skeleton.c"
/* Shared components for this translation unit and all LMUL instances.  */
#define RVV_NEED_F32_EXP 1
#define RVV_NEED_F32_SCALE_TWO_STEPS 1
#include "v_math_importer.h"
