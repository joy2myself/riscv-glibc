/* RVV optimized memcmp.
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
# define result a0
# define src1 a0
# define src2 a1
# define num a2
# define ivl a3
# define temp a4
# define byte1 t0
# define byte2 t1
# define ptr1 t2
# define ptr2 t3
# define vdata1 v0
# define vdata2 v8
# define vmask v16

ENTRY (__memcmp_vector)
.option push
.option arch, +v
	beqz	num, L(equal)
	li	temp, 16
	bleu	num, temp, L(small)

L(vector_loop):
	vsetvli	ivl, num, e8, m8, ta, ma
	vle8.v	vdata1, (src1)
	vle8.v	vdata2, (src2)
	vmsne.vv vmask, vdata1, vdata2
	sub	num, num, ivl
	vfirst.m temp, vmask
	bgez	temp, L(found)
	add	src1, src1, ivl
	add	src2, src2, ivl
	bnez	num, L(vector_loop)

L(equal):
	li	result, 0
	ret

L(found):
	add	ptr1, src1, temp
	add	ptr2, src2, temp
	lbu	byte1, 0(ptr1)
	lbu	byte2, 0(ptr2)
	sub	result, byte1, byte2
	ret

/* Small comparisons avoid RVV setup and vector-index extraction.  */
L(small):
	mv	ptr1, src1
	mv	ptr2, src2

L(small_loop):
	lbu	byte1, 0(ptr1)
	lbu	byte2, 0(ptr2)
	bne	byte1, byte2, L(small_diff)
	addi	ptr1, ptr1, 1
	addi	ptr2, ptr2, 1
	addi	num, num, -1
	bnez	num, L(small_loop)
	li	result, 0
	ret

L(small_diff):
	sub	result, byte1, byte2
	ret
.option pop
END (__memcmp_vector)
