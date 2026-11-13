#!/usr/bin/python3
# Copyright (C) 2026 Free Software Foundation, Inc.
# This file is part of the GNU C Library.
#
# The GNU C Library is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public
# License as published by the Free Software Foundation; either
# version 2.1 of the License, or (at your option) any later version.
#
# The GNU C Library is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public
# License along with the GNU C Library; if not, see
# <https://www.gnu.org/licenses/>.

"""Print a patch for finite ABI fixtures, independently computed with MPFR.

This optional host tool needs libmpfr, not an RVV machine or a built libmvec.
The checked-in test fixtures have no MPFR runtime or build dependency.  MPFR
is called through its public C ABI using ctypes, at 256-bit precision.
"""

import ctypes as ct
import ctypes.util
from pathlib import Path
import re
import struct


class Mpfr(ct.Structure):
    _fields_ = [("precision", ct.c_long), ("sign", ct.c_int),
                ("exponent", ct.c_long), ("limbs", ct.POINTER(ct.c_ulong))]


library = ctypes.util.find_library("mpfr")
if library is None:
    raise SystemExit("the optional fixture generator requires host libmpfr")
lib = ct.CDLL(library)
pointer = ct.POINTER(Mpfr)
lib.mpfr_init2.argtypes = [pointer, ct.c_long]
lib.mpfr_clear.argtypes = [pointer]
lib.mpfr_set_d.argtypes = [pointer, ct.c_double, ct.c_int]
lib.mpfr_get_d.argtypes = [pointer, ct.c_int]
lib.mpfr_get_d.restype = ct.c_double
lib.mpfr_get_flt.argtypes = [pointer, ct.c_int]
lib.mpfr_get_flt.restype = ct.c_float
lib.mpfr_const_pi.argtypes = [pointer, ct.c_int]
UNARY = ("acos acosh asin asinh atan atanh cbrt cos cosh erf erfc exp exp10 "
         "exp2 expm1 log log10 log1p log2 sin sinh sqrt tan tanh gamma lngamma "
         "neg eint").split()
for name in UNARY:
    getattr(lib, "mpfr_" + name).argtypes = [pointer, pointer, ct.c_int]
for name in ("add", "sub", "mul", "div", "pow", "atan2", "hypot"):
    getattr(lib, "mpfr_" + name).argtypes = [pointer, pointer, pointer, ct.c_int]


class Value:
    def __init__(self, value=0):
        self.value = Mpfr()
        lib.mpfr_init2(ct.byref(self.value), 256)
        lib.mpfr_set_d(ct.byref(self.value), value, 0)

    def __del__(self):
        lib.mpfr_clear(ct.byref(self.value))

    def unary(self, op):
        result = Value()
        getattr(lib, "mpfr_" + op)(ct.byref(result.value), ct.byref(self.value), 0)
        return result

    def binary(self, op, other):
        result = Value()
        getattr(lib, "mpfr_" + op)(ct.byref(result.value), ct.byref(self.value),
                                  ct.byref(other.value), 0)
        return result

    def rounded(self, precision):
        getter = lib.mpfr_get_flt if precision == "float" else lib.mpfr_get_d
        return getter(ct.byref(self.value), 0)


pi = Value()
lib.mpfr_const_pi(ct.byref(pi.value), 0)
one, two = Value(1), Value(2)


def inverse(op, x):
    # Bisection at high precision avoids reusing the target's approximation.
    lo, hi = -12.0, 12.0
    a, b = Value(lo), Value(hi)
    probe = Value(x)
    lib.mpfr_cmp.argtypes = [pointer, pointer]
    for _ in range(280):
        mid = a.binary("add", b).binary("div", two)
        result = mid.unary(op)
        smaller = lib.mpfr_cmp(ct.byref(result.value), ct.byref(probe.value)) < 0
        if smaller == (op == "erf"):
            a = mid
        else:
            b = mid
    return a.binary("add", b).binary("div", two)


def reference(func, x, y):
    a, b = Value(x), Value(y)
    if func in ("pow", "fastpow"):
        return a.binary("pow", b)
    if func in ("atan2", "atan2pi"):
        result = a.binary("atan2", b)
        return result.binary("div", pi) if func == "atan2pi" else result
    if func == "hypot":
        return a.binary("hypot", b)
    if func in ("acospi", "asinpi", "atanpi"):
        return a.unary(func[:-2]).binary("div", pi)
    if func in ("sinpi", "cospi", "tanpi", "sincospi"):
        a = a.binary("mul", pi)
        if func == "sincospi":
            return a.unary("sin"), a.unary("cos")
        return a.unary(func[:-2])
    if func == "sincos":
        return a.unary("sin"), a.unary("cos")
    if func in ("logp1", "log2p1", "log10p1"):
        # Fixtures use exact binary fractions, so 1+x is exactly representable
        # in both target formats, including source-shaped composites.
        return a.binary("add", one).unary(
            {"logp1": "log", "log2p1": "log2", "log10p1": "log10"}[func])
    if func in ("exp2m1", "exp10m1"):
        return a.unary(func[:-2]).binary("sub", one)
    if func == "rsqrt":
        return one.binary("div", a.unary("sqrt"))
    if func == "cdfnorm":
        return (a.unary("neg").binary("div", two.unary("sqrt"))
                .unary("erfc").binary("div", two))
    if func == "cdfnorminv":
        return inverse("erf", 2 * x - 1).binary("mul", two.unary("sqrt"))
    if func in ("erfinv", "erfcinv"):
        return inverse(func[:-3], x)
    if func == "expint1":
        return a.unary("neg").unary("eint").unary("neg")
    return a.unary({"tgamma": "gamma", "lgamma": "lngamma",
                    "fastsin": "sin", "fastcos": "cos"}.get(func, func))


def literal(value, precision):
    if precision == "float":
        value = struct.unpack("f", struct.pack("f", value))[0]
    return value.hex() + ("f" if precision == "float" else "")


def array(name, values, precision):
    text = f"static const LIBMVEC_TYPE {name}[] =\n  {{\n"
    for i in range(0, len(values), 2):
        text += "    " + ", ".join(literal(v, precision) for v in values[i:i+2]) + ",\n"
    return text + "  };\n\n"


def main():
    root = Path(__file__).resolve().parent.parent
    print("*** Begin Patch")
    for path in sorted(root.glob("test-*-libmvec-*.c")):
        text = path.read_text()
        match = re.search(r"#define LIBMVEC_TYPE (float|double)\n"
                          r"#define LIBMVEC_FUNC (\w+)\n", text)
        if not match:
            continue
        precision, name = match.groups()
        func = name[:-1] if precision == "float" else name
        binary = '"test-vector-abi-arg2.h"' in text
        x = [(i + 1) / 32 for i in range(8)]
        y = [(i + 2) / 8 for i in range(8)]
        if func in ("acosh", "lgamma", "tgamma"):
            x = [1.25 + i / 4 for i in range(8)]
        if func in ("pow", "fastpow"):
            x = [1.25 + i / 8 for i in range(8)]
        refs = [reference(func, a, b) for a, b in zip(x, y)]
        new = "/* Finite ABI fixtures generated independently with 256-bit MPFR.\n"
        new += "   This is an entry/lane smoke check, not the full accuracy suite.  */\n"
        new += array("libmvec_test_input", x, precision)
        if binary:
            new += array("libmvec_test_input2", y, precision)
        ret2 = isinstance(refs[0], tuple)
        expected = [r[0].rounded(precision) if ret2 else r.rounded(precision)
                    for r in refs]
        new += array("libmvec_test_expected", expected, precision)
        if ret2:
            new += array("libmvec_test_expected2",
                         [r[1].rounded(precision) for r in refs], precision)
        # Bounds are deliberately ABI-smoke bounds.  They do not replace or
        # relax the separately specified MPFR algorithm accuracy contract.
        tolerance = (0.00001 if func.startswith("fast")
                     else 0.000003 if precision == "float" else 2e-14)
        new += f"#define LIBMVEC_ABI_TOLERANCE {tolerance.hex()}\n"
        prefix = "v_f_" if precision == "float" else "v_d_"
        if (root / f"{prefix}{name}_original.c").is_file():
            new += f"#define LIBMVEC_ORIGINAL {name}_original\n"
        old_fixture = re.search(r"/\* Finite ABI fixtures.*?"
                                r"(?=#include \"test-vector-abi-)", text, re.S)
        old = old_fixture[0] if old_fixture else ""
        print(f"*** Update File: {path}")
        print("@@")
        print(" #define LIBMVEC_FUNC " + name)
        for line in old.splitlines():
            print("-" + line)
        for line in new.splitlines():
            print("+" + line)
        include = re.search(r'#include "test-vector-abi-[^\"]+"', text)[0]
        print(" " + include)
    print("*** End Patch")


if __name__ == "__main__":
    main()
