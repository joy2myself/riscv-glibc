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

"""Host-only registration/generation checks; does not execute RVV code."""

import contextlib
import io
from pathlib import Path
import re
import unittest

import bench_libmvec_rvv as bench


RVD = Path(__file__).resolve().parent.parent


def make_list(path, name):
    # These source registration lists contain literal names, not Make
    # expressions.  Join only continued lines before finding the assignment.
    text = path.read_text().replace("\\\n", " ")
    match = re.search(rf"^{re.escape(name)}[ \t]*=[ \t]*([^\n]*)", text, re.M)
    if match is None:
        raise AssertionError(f"missing registration list: {name}")
    return match[1].split()


class BenchGenerationTest(unittest.TestCase):
    def test_spaced_define(self):
        self.assertEqual(
            bench._parse_variants_macro(
                ["# define TEST(X) \\", "  X (1, 2)"], "TEST"
            ),
            [(1, 2)],
        )

    def test_original_registration(self):
        registered = set(make_list(RVD / "Makefile", "libmvec-source-original-routines"))
        present = {p.stem for p in RVD.glob("v_*_original.c")}
        self.assertEqual(registered, present)

    def test_all_benchmarks(self):
        exports = set(re.findall(r"\b(_ZGVr\w+)\s*;", (RVD / "Versions").read_text()))
        generated_exports = set()
        for precision in ("double", "float"):
            funcs = make_list(RVD / "Makeconfig", f"libmvec-{precision}-bench-funcs")
            registered = (
                make_list(RVD / "Makeconfig", f"libmvec-{precision}-funcs-bare")
                + make_list(RVD / "Makeconfig", f"libmvec-{precision}-funcs-with-data")
            )
            self.assertEqual(set(funcs), set(registered))
            self.assertEqual(len(funcs), len(set(funcs)))
            for func in funcs:
                with self.subTest(precision=precision, func=func):
                    config = bench._func_config(func)
                    _, count, arity = bench._load_input_data(func, config)
                    self.assertGreater(count, 0)
                    self.assertEqual(count % 64, 0)
                    binary = {"atan2", "atan2f", "atan2pi", "atan2pif",
                              "hypot", "hypotf", "pow", "powf", "fastpowf"}
                    ret2 = {"sincos", "sincosf", "sincospi", "sincospif"}
                    expected_abi = ("ret2" if func in ret2
                                    else "arg2" if func in binary else "ret1")
                    self.assertEqual(config["abi"], expected_abi)
                    out = io.StringIO()
                    with contextlib.redirect_stdout(out):
                        bench.main(f"{precision}-{func}")
                    source = out.getvalue()
                    self.assertIn("#define RVV_BENCH_PAIRED 1", source)
                    self.assertIn("#define RVV_BENCH_ROUNDS 20", source)
                    self.assertIn("tail_padding=", source)
                    entries = re.findall(r'  \{"([^\"]+)", (\d+), call_\d+, &in0, (\w+)\}', source)
                    names = [row[0] for row in entries]
                    offset = 0
                    if config["scalar_impl"] is not None:
                        self.assertEqual(names[0], "scalar")
                        offset = 1
                    else:
                        self.assertNotIn("scalar", names)
                        self.assertIn("N/A (vector-only)", source)
                    prefix = "v_d_" if precision == "double" else "v_f_"
                    has_original = (RVD / f"{prefix}{func}_original.c").is_file()
                    self.assertEqual(len(names) - offset, 22 if has_original else 11)
                    self.assertTrue(all(not name.endswith("_original") for name in names[offset:offset + 11]))
                    if has_original:
                        self.assertTrue(all(name.endswith("_original") for name in names[offset + 11:]))
                    self.assertEqual(len(names), len(set(names)))
                    for name, stride, supported in entries[offset:]:
                        self.assertIn(name, exports)
                        self.assertNotEqual(supported, "NULL")
                        self.assertEqual(int(stride), int(re.search(r"N(\d+)", name)[1]))
                        generated_exports.add(name)
        self.assertEqual(generated_exports, exports)


if __name__ == "__main__":
    unittest.main()
