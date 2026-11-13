/* Source-derived composite comparison entry for atan2pif.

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
#define LIBMVEC_FUNC atan2pif_original
#define LIBMVEC_IMPL "v_f_atan2f_original_skeleton.c"
#define COMPILE_FOR_ATAN2PI_ORIGINAL 1
/* Shared components for this translation unit and all LMUL instances.  */
#define RVV_NEED_F32_ATAN 1
#include "v_math_importer_arg2.h"
