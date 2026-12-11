/* RVV optimized strcat.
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

#include <sysdep.h>
#include <sys/asm.h>
# define dst a0
# define src a1
# define dst_ptr a2
# define ivl a3
# define cur_vl a4
# define nul_index a5
# define vmask1 v0
# define vmask2 v1
# define vstr v8

ENTRY (__strcat_vector)
.option push
.option arch, +v
	mv	dst_ptr, dst

/* Use m1 for the first chunk to keep short strings inexpensive.  */
L(strlen_probe):
	vsetvli	ivl, zero, e8, m1, ta, ma
	vle8ff.v vstr, (dst_ptr)
	vmseq.vi vmask1, vstr, 0
	csrr	cur_vl, vl
	vfirst.m nul_index, vmask1
	add	dst_ptr, dst_ptr, cur_vl
	bltz	nul_index, L(strlen_probe2)
	sub	dst_ptr, dst_ptr, cur_vl
	add	dst_ptr, dst_ptr, nul_index
	j	L(strcpy_probe_current_vl)

/* Increase the scan width for medium-length destination strings.  */
L(strlen_probe2):
	/* Catch a terminator exactly at the m1 boundary without widening.  */
	lbu	t0, 0(dst_ptr)
	beqz	t0, L(strcpy_probe_current_vl)
	vsetvli	ivl, zero, e8, m2, ta, ma
	vle8ff.v vstr, (dst_ptr)
	vmseq.vi vmask1, vstr, 0
	csrr	cur_vl, vl
	vfirst.m nul_index, vmask1
	add	dst_ptr, dst_ptr, cur_vl
	bltz	nul_index, L(strlen_probe4)
	sub	dst_ptr, dst_ptr, cur_vl
	add	dst_ptr, dst_ptr, nul_index
	j	L(strcpy_probe_current_vl)

/* Increase the scan width again before switching to m8.  */
L(strlen_probe4):
	vsetvli	ivl, zero, e8, m4, ta, ma
	vle8ff.v vstr, (dst_ptr)
	vmseq.vi vmask1, vstr, 0
	csrr	cur_vl, vl
	vfirst.m nul_index, vmask1
	add	dst_ptr, dst_ptr, cur_vl
	bltz	nul_index, L(strlen_loop)
	sub	dst_ptr, dst_ptr, cur_vl
	add	dst_ptr, dst_ptr, nul_index
	j	L(strcpy_probe_current_vl)

/* Continue long destination scans with wide fault-first loads.  */
L(strlen_loop):
	vsetvli	ivl, zero, e8, m8, ta, ma
	vle8ff.v vstr, (dst_ptr)
	vmseq.vi vmask1, vstr, 0
	csrr	cur_vl, vl
	vfirst.m nul_index, vmask1
	add	dst_ptr, dst_ptr, cur_vl
	bltz	nul_index, L(strlen_loop)
	sub	dst_ptr, dst_ptr, cur_vl
	add	dst_ptr, dst_ptr, nul_index

/* Copy the first source chunk using the active vector width.  */
L(strcpy_probe):
	vsetvli	ivl, zero, e8, m1, ta, ma
L(strcpy_probe_current_vl):
	vle8ff.v vstr, (src)
	vmseq.vi vmask2, vstr, 0
	csrr	cur_vl, vl
	vfirst.m nul_index, vmask2
	bltz	nul_index, L(store_full_probe_chunk)
	vmsif.m vmask1, vmask2
	vse8.v	vstr, (dst_ptr), vmask1.t
	ret

L(store_full_probe_chunk):
	vse8.v	vstr, (dst_ptr)
	add	src, src, cur_vl
	add	dst_ptr, dst_ptr, cur_vl
	lbu	t0, 0(src)
	bnez	t0, L(strcpy_loop)
	sb	t0, 0(dst_ptr)
	ret

/* Store complete wide chunks directly, masking only the final chunk.  */
L(strcpy_loop):
	vsetvli	ivl, zero, e8, m8, ta, ma
	vle8ff.v vstr, (src)
	vmseq.vi vmask2, vstr, 0
	csrr	cur_vl, vl
	vfirst.m nul_index, vmask2
	bltz	nul_index, L(store_full_chunk)
	vmsif.m vmask1, vmask2
	vse8.v	vstr, (dst_ptr), vmask1.t
	ret

L(store_full_chunk):
	vse8.v	vstr, (dst_ptr)
	add	src, src, cur_vl
	add	dst_ptr, dst_ptr, cur_vl
	j	L(strcpy_loop)
.option pop
END (__strcat_vector)
