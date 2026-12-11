/* RVV optimized strnlen.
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
# define str a0
# define ret_value a0
# define max_len a1
# define copy_str a2
# define remaining a3
# define actual_vl a4
# define end_offset a5
# define vstr v8
# define vmask_end v0

ENTRY (__strnlen_vector)
.option push
.option arch, +v
	mv	copy_str, str
	mv	remaining, max_len
	beqz	remaining, L(return_max_len)
L(loop):
	vsetvli	zero, remaining, e8, m8, ta, ma
	vle8ff.v vstr, (copy_str)
	vmseq.vi vmask_end, vstr, 0
	vfirst.m end_offset, vmask_end
	csrr	actual_vl, vl
	bgez	end_offset, L(found)
	add	copy_str, copy_str, actual_vl
	sub	remaining, remaining, actual_vl
	bnez	remaining, L(loop)

L(return_max_len):
	mv	ret_value, max_len
	ret

L(found):
	sub	ret_value, max_len, remaining
	add	ret_value, ret_value, end_offset
	ret
.option pop
END (__strnlen_vector)
